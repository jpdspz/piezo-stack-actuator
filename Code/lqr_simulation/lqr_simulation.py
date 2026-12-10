"""
Closed-loop simulation of LQR controllers for a cantilever beam actuated by a
piezoelectric stack actuator.

Extracts modal parameters (f_n, ζ) and resonant steady-state peak angular velocity (θ̇_ss)
from measure_resonant_amplitude/outputs.

Simulates and compares three post-excitation decay scenarios:
  (i):   Uncontrolled free decay (u(t) = 0);
  (ii):  Continuous-time LQR (u(t) = u_LQR(t) = -K * X(t));
  (iii): Hardware-constrained switched LQR (u(t) = {0 if u_LQR ≤ V_th, V_max if u_LQR > V_th}),
where V_th is a deadband threshold to prevent switching chatter.
"""

import os
import time
import glob
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from scipy.linalg import solve_continuous_are
from scipy.integrate import solve_ivp
from datetime import datetime

# Start of runtime counting
start_time = time.time()
now = datetime.now()
print(now.strftime("%d/%m/%Y %H:%M:%S"))

DEFAULT_F_N = 7.27                  # Falback value for undamped natural frequency (Hz)
DEFAULT_ZETA = 0.0190               # Fallback value for damping ratio (-)
DEFAULT_THETA_DOT_SS_DEG = 1.88     # Fallback value for steady-state velocity θ̇_ss (deg/s) at 250 V
V_MAX = 250.0                       # Maximum driving voltage (V)
T_EXCITE_START = 2.0                # Start of piezo excitation in forced test (s)
T_EXCITE_END = 12.0                 # End of piezo excitation in forced test (s)
V_TH = 5.0                          # Deadband threshold voltage (V) to prevent switching chatter near zero
T_SIM = 8.0                         # Post-excitation free-decay window (s)
DT_OUT = 0.001                      # Simulation time step (s)

# LQR tuning
Q = np.diag([1.0, 1.0])             # State-weighting matrix Q = diag(q1, q2)
R = np.array([[7.5e-9]])            # Control-effort-weighting scalar R

BASE_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FREE_VIB_DIR = os.path.join(BASE_CODE_DIR, "measure_natural_frequency", "outputs")
FORCED_RES_DIR = os.path.join(BASE_CODE_DIR, "measure_resonant_amplitude", "outputs")

OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
os.makedirs(OUTPUT_DIR, exist_ok=True)


def load_experimental_parameters():
    """
    Load raw data from measure_resonant_amplitude/outputs/ and calculate f_n, ζ, and θ̇_ss.
    Obs.: uses DEFAULT_* constants if files are not yet available.
    """
    f_n = DEFAULT_F_N
    zeta = DEFAULT_ZETA
    theta_dot_ss_deg = DEFAULT_THETA_DOT_SS_DEG
    exp_full_t, exp_full_gy = None, None
    exp_decay_t, exp_decay_gy = None, None    

    forced_csvs = sorted(glob.glob(os.path.join(FORCED_RES_DIR, "resonant_amp_*.csv")))
    if forced_csvs:
        data = np.loadtxt(forced_csvs[-1], delimiter=",", skiprows=1)
        t_s = data[:, 0] * 0.001
        gy = data[:, 1]
        gy = gy - np.mean(gy[t_s < (T_EXCITE_START - 0.2)])

        # Store full 0-20 s forced-resonance time series
        exp_full_t = t_s
        exp_full_gy = gy

        # Damped natural frequency (f_d) from PSD
        T = t_s[-1]
        N = len(t_s)
        t_u = np.linspace(0, T, N)
        gy_u = np.interp(t_u, t_s, gy)
        f_s = N / T
        X = np.fft.rfft(gy_u, N * 16)
        freqs = np.fft.rfftfreq(N * 16, d=1.0 / f_s)
        psd = (np.abs(X) ** 2) / (N * f_s)
        valid = freqs > 0.5
        f_d = freqs[valid][np.argmax(psd[valid])]

        # Steady-state resonant velocity amplitude (θ̇_ss) across 7.9-11.9 s
        mask_ss = (t_s >= 7.9) & (t_s <= (T_EXCITE_END - 0.1))
        t_ss = t_s[mask_ss]
        gy_ss = gy[mask_ss]
        min_dist_ss = max(1, int((0.75 / DEFAULT_F_N) / (t_ss[1] - t_ss[0])))
        pos_p, _ = find_peaks(gy_ss, distance=min_dist_ss)
        neg_p, _ = find_peaks(-gy_ss, distance=min_dist_ss)
        theta_dot_ss_deg = float(0.5 * (np.mean(gy_ss[pos_p]) - np.mean(gy_ss[neg_p])))

        # Damping ratio (ζ) and undamped natural frequency (f_n)
        idx_dec_start = np.searchsorted(t_u, T_EXCITE_END)
        x_dec = np.abs(gy_u[idx_dec_start:])
        min_dist_dec = max(1, int((0.35 / f_d) / (t_u[1] - t_u[0])))
        peaks, _ = find_peaks(x_dec, distance=min_dist_dec, prominence=0.05 * np.max(x_dec))
        if len(peaks) >= 6:
            m = min(4, (len(peaks) - 1) // 2)
            delta = (1.0 / m) * np.log(x_dec[peaks[0]] / x_dec[peaks[2 * m]])
            zeta = float(delta / np.sqrt((2.0 * np.pi) ** 2 + delta ** 2))
            f_n = float(f_d / np.sqrt(1.0 - zeta ** 2))

        # Align t = 0 fom the experimental signal with the first positive velocity peak of the simulations
        mask_dec = t_s >= T_EXCITE_END
        t_dec_raw = t_s[mask_dec]
        gy_dec_raw = gy[mask_dec]
        min_dist_align = max(1, int((0.5 / DEFAULT_F_N) / (t_dec_raw[1] - t_dec_raw[0])))
        dec_peaks, _ = find_peaks(gy_dec_raw, distance=min_dist_align)
        t0_peak = t_dec_raw[dec_peaks[0]] if len(dec_peaks) > 0 else T_EXCITE_END

        mask_aligned = t_s >= t0_peak
        exp_decay_t = t_s[mask_aligned] - t0_peak
        exp_decay_gy = gy[mask_aligned]

        T_dec = exp_decay_t[-1]
        N_dec = len(exp_decay_t)
        t_u = np.linspace(0, T_dec, N_dec)
        gy_u = np.interp(t_u, exp_decay_t, exp_decay_gy)
        f_s = N_dec / T_dec
        X = np.fft.rfft(gy_u, N_dec * 16)
        freqs = np.fft.rfftfreq(N_dec * 16, d=1.0 / f_s)
        psd = (np.abs(X) ** 2) / (N_dec * f_s)
        valid = freqs > 0.5
        f_d = freqs[valid][np.argmax(psd[valid])]

        x_dec = np.abs(gy_u)
        min_dist_dec = max(1, int((0.35 / f_d) / (t_u[1] - t_u[0])))
        peaks, _ = find_peaks(x_dec, distance=min_dist_dec, prominence=0.05 * np.max(x_dec))
        if len(peaks) >= 6:
            m = min(4, (len(peaks) - 1) // 2)
            delta = (1.0 / m) * np.log(x_dec[peaks[0]] / x_dec[peaks[2 * m]])
            zeta = float(delta / np.sqrt((2.0 * np.pi) ** 2 + delta ** 2))
            f_n = float(f_d / np.sqrt(1.0 - zeta ** 2))

    print(f"Experimentally obtained parameters: f_n = {f_n:.2f} Hz, ζ = {zeta:.4f}, θ̇_ss = {theta_dot_ss_deg:.2f} deg/s")

    return f_n, zeta, theta_dot_ss_deg, (exp_decay_t, exp_decay_gy), (exp_full_t, exp_full_gy)


def build_system_matrices(f_n, zeta, theta_dot_ss_deg, v_max):
    """
    Build the state-space system matrices A and B from experimental data.
    """
    omega_n = 2.0 * np.pi * f_n                                 # Natural angular frequency (rad/s)
    theta_dot_ss_rad = np.deg2rad(theta_dot_ss_deg)             # Resonant steady-state peak amplitude (rad/s)
    b_u = (np.pi * zeta * omega_n * theta_dot_ss_rad) / v_max   # Modal actuator gain

    A = np.array([
        [0.0, 1.0],
        [-omega_n**2, -2.0 * zeta * omega_n]
    ])
    B = np.array([
        [0.0],
        [b_u]
    ])
    return A, B, omega_n, theta_dot_ss_rad


def compute_lqr_gain(A, B, Q, R):
    """Solve the algebraic Riccati equation for optimal gain K."""
    P = solve_continuous_are(A, B, Q, R)
    K = np.linalg.inv(R) @ B.T @ P
    return K, P


def simulate_scenarios(A, B, K, x0, v_max, v_th, t_sim, dt_out):
    """Solve the differential equation of motion to find the system response
    for scenarios (i), (ii), and (iii) starting from a common initial state x0."""
    t_eval = np.arange(0.0, t_sim + dt_out, dt_out)

    # Scenario (i): Uncontrolled (u = 0)
    sol_unctrl = solve_ivp(
        fun=lambda t, x: A @ x,
        t_span=(0.0, t_sim),
        y0=x0,
        t_eval=t_eval,
        rtol=1e-8,
        atol=1e-10
    )
    u_unctrl = np.zeros_like(t_eval)

    # Scenario (ii): continuous LQR (u = -K @ x)
    A_cl = A - B @ K
    sol_cont = solve_ivp(
        fun=lambda t, x: A_cl @ x,
        t_span=(0.0, t_sim),
        y0=x0,
        t_eval=t_eval,
        rtol=1e-8,
        atol=1e-10
    )
    u_cont = -(K @ sol_cont.y).flatten()

    # Scenario (iii): hardware-constrained switching LQR (u = {0 if u_LQR ≤ V_th, V_max if u_LQR > V_th}),
    dt_sw = 0.0002  # 0.2 ms internal fixed step
    n_steps = int(np.round(t_sim / dt_sw))
    t_sw_full = np.linspace(0.0, t_sim, n_steps + 1)
    x_sw_full = np.zeros((2, n_steps + 1))
    u_sw_full = np.zeros(n_steps + 1)

    x_curr = x0.copy()
    x_sw_full[:, 0] = x_curr
    B_vec = B.flatten()

    for i in range(n_steps):
        u_lqr_cmd = float(-(K @ x_curr)[0])

        # Unipolar comparator rule
        u_curr = v_max if u_lqr_cmd > v_th else 0.0
        u_sw_full[i] = u_curr

        # Single RK4 step with piecewise-constant u_curr
        k1 = A @ x_curr + B_vec * u_curr
        k2 = A @ (x_curr + 0.5 * dt_sw * k1) + B_vec * u_curr
        k3 = A @ (x_curr + 0.5 * dt_sw * k2) + B_vec * u_curr
        k4 = A @ (x_curr + dt_sw * k3) + B_vec * u_curr
        x_curr = x_curr + (dt_sw / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        x_sw_full[:, i + 1] = x_curr

    u_sw_full[-1] = u_curr

    stride = int(np.round(dt_out / dt_sw))
    x_sw = x_sw_full[:, ::stride]
    u_sw = u_sw_full[::stride]

    return {
        "t": t_eval,
        "unctrl": {"x": sol_unctrl.y, "u": u_unctrl},
        "cont": {"x": sol_cont.y, "u": u_cont},
        "sw": {"x": x_sw, "u": u_sw},
    }


def compute_settling_time(t, signal, initial_amp, tol=0.02):
    """Compute settling time t_s (last instant |signal(t)| exceeds tol * initial_amp)."""
    threshold = tol * initial_amp
    outside = np.where(np.abs(signal) > threshold)[0]
    if len(outside) == 0:
        return 0.0
    last_idx = outside[-1]
    if last_idx >= len(t) - 1:
        return None
    return float(t[last_idx])


def print_metrics(results, theta_dot_ss_deg):
    """Print formatted performance metrics."""
    t = results["t"]
    scenarios = [
        ("Scenario (i): uncontrolled", results["unctrl"]),
        ("Scenario (ii): continuous LQR", results["cont"]),
        ("Scenario (iii): switching LQR", results["sw"]),
    ]

    ts2_base = compute_settling_time(t, np.rad2deg(results["unctrl"]["x"][1]), theta_dot_ss_deg, 0.02)

    print("\n" + "=" * 88)
    print("Closed-loop vibration suppression performance summary")
    print("=" * 88)
    header = f"{'Control strategy':<30} | {'ts,5% (s)':<10} | {'ts,2% (s)':<10} | {'Red. 2%':<9} | {'|u|_max (V)':<11} | {'Switches'}"
    print(header)
    print("-" * 88)

    for name, data in scenarios:
        vel_deg = np.rad2deg(data["x"][1])
        u = data["u"]
        ts5 = compute_settling_time(t, vel_deg, theta_dot_ss_deg, 0.05)
        ts2 = compute_settling_time(t, vel_deg, theta_dot_ss_deg, 0.02)
        u_max = np.max(np.abs(u))
        n_switches = int(np.sum(np.diff(u > 0.5 * V_MAX) != 0))

        ts5_str = f"{ts5:.3f}" if ts5 is not None else f">{t[-1]:.1f}"
        ts2_str = f"{ts2:.3f}" if ts2 is not None else f">{t[-1]:.1f}"

        if ts2 is not None and ts2_base is not None and ts2_base > 0:
            red_str = f"{(1.0 - ts2 / ts2_base) * 100.0:.1f}%"
        else:
            red_str = "---"

        print(f"{name:<30} | {ts5_str:<10} | {ts2_str:<10} | {red_str:<9} | {u_max:<11.1f} | {n_switches}")
    print("=" * 88 + "\n")


def generate_figures(results, exp_decay=None, exp_full=None):
    plt.style.use("classic")
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman"],
        "mathtext.fontset": "stix",
        "axes.labelsize": 14,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "legend.fontsize": 9.5,
    })
    t = results["t"]
    t_plot_max = 2.0

    # Forced-resonance plot (20 s)
    if exp_full is not None and exp_full[0] is not None:
        fig_res, ax_res = plt.subplots(figsize=(6.5, 5.2))
        ax_res.grid(True, dashes=(2, 3), linewidth=0.6)
        ax_res.plot(exp_full[0], exp_full[1], color="tab:blue", linewidth=1.0, label=r"$\omega_y(t)$")
        ax_res.axvline(T_EXCITE_START, color="k", dashes=(5, 4), linewidth=1.1, label="Excitation window")
        ax_res.axvline(T_EXCITE_END, color="k", dashes=(5, 4), linewidth=1.1)
        ax_res.set_xlabel(r"$t\;\;[\mathrm{s}]$", fontsize=14, fontname="Times New Roman")
        ax_res.set_ylabel(r"$\omega_y(t)\;\;[\mathrm{deg/s}]$", fontsize=14, fontname="Times New Roman")
        ax_res.set_xlim([0, exp_full[0][-1]])
        ax_res.legend(loc="lower right", prop={"family": "Times New Roman", "size": 9.5})
        for label in ax_res.get_xticklabels() + ax_res.get_yticklabels():
            label.set_fontname("Times New Roman")
        plt.tight_layout()
        res_path = os.path.join(OUTPUT_DIR, "forced_resonance_response.jpg")
        plt.savefig(res_path, dpi=300)
        print(f"Saved forced-resonance figure to:\n- {res_path}\n")

    # Control voltage waveforms u(t) and angular velocity response comparison
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.5, 5.2), sharex=True)

    # Top panel: Control voltage waveforms u(t)
    ax1.grid(True)
    ax1.axhline(V_MAX, color="#969595", dashes=(4.5, 4), linestyle="--", linewidth=1.0, label=r"$V_{\max}$/-$V_{\max}$")
    ax1.axhline(-V_MAX, color="#969595", dashes=(4.5, 4), linestyle="--", linewidth=1.0)
    ax1.plot(t, results["cont"]["u"], color="tab:blue", linewidth=1.4, label="Continuous LQR")
    ax1.plot(t, results["sw"]["u"], color="tab:red", linewidth=1.1, alpha=0.85, label="Switching LQR")
    ax1.set_ylabel(r"$u(t)\;\;[\mathrm{V}]$", fontsize=14)
    ax1.set_ylim([-300, 300])
    ax1.legend(loc="upper right", fontsize=10)
    ax1.tick_params(labelsize=12)

    # Bottom panel: Angular velocity response
    ax2.grid(True)
    if exp_decay is not None and exp_decay[0] is not None:
        ax2.plot(exp_decay[0], exp_decay[1], color="#A8A6A6", alpha=0.65, linewidth=1.5, label="Experimental")
    ax2.plot(t, np.rad2deg(results["unctrl"]["x"][1]), color="#2e7d32", dashes=(4.5, 4), linestyle="--", linewidth=1.3, label="Uncontrolled")
    ax2.plot(t, np.rad2deg(results["cont"]["x"][1]), color="tab:blue", linewidth=1.5, label="Continuous LQR")
    ax2.plot(t, np.rad2deg(results["sw"]["x"][1]), color="tab:red", linewidth=1.3, label="Switching LQR")
    ax2.set_ylabel(r"$\dot{\theta}(t)\;\;[\mathrm{deg/s}]$", fontsize=14)
    ax2.set_xlabel(r"$t\;\;[\mathrm{s}]$", fontsize=14)
    ax2.set_xlim([0, t_plot_max])
    ax2.set_ylim([-2.5, 2.5])
    ax2.legend(loc="upper right", fontsize=10)
    ax2.tick_params(labelsize=12)
    
    plt.tight_layout()
    fig_path = os.path.join(OUTPUT_DIR, "closed_loop_lqr_comparison.jpg")
    plt.savefig(fig_path, dpi=300)

    print(f"Saved figure to:\n- {fig_path}\n")
    plt.show()
    plt.close("all")


# Main execution
if __name__ == "__main__":
    f_n, zeta, theta_dot_ss_deg, exp_decay, exp_full = load_experimental_parameters()
    A, B, omega_n, theta_dot_ss_rad = build_system_matrices(f_n, zeta, theta_dot_ss_deg, V_MAX)
    K, P = compute_lqr_gain(A, B, Q, R)

    print(f"\nExperimentally calibrated actuator gain:  b_u = {B[1, 0]:.4f} rad/(s²V)")
    print(f"State-weighting matrix:                     Q   = [{Q[0, 0]:.2f}, {Q[1, 1]:.2f}]")
    print(f"Control-effort-weighting term:              R   = {R[0, 0]:.2e}")
    print(f"Optimal LQR gain vector:                    K   = [{K[0, 0]:.2f}, {K[0, 1]:.2f}]")

    # Initial state: zero displacement, peak angular velocity
    x0 = np.array([0.0, theta_dot_ss_rad])

    results = simulate_scenarios(A, B, K, x0, V_MAX, V_TH, T_SIM, DT_OUT)
    print_metrics(results, theta_dot_ss_deg)
    generate_figures(results, exp_decay, exp_full)
    
now = datetime.now()
print(now.strftime("%d/%m/%Y %H:%M:%S"))
print("Total runtime: %s seconds\n" % (int(time.time() - start_time)))
