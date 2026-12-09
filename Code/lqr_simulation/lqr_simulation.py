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
import glob
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from scipy.linalg import solve_continuous_are
from scipy.integrate import solve_ivp

DEFAULT_F_N = 7.28                  # Falback value for undamped natural frequency (Hz)
DEFAULT_ZETA = 0.0250               # Fallback value for damping ratio (-)
DEFAULT_THETA_DOT_SS_DEG = 25.0     # Fallback value for steady-state velocity Θ̇_ss (deg/s) at 250 V
V_MAX = 250.0                       # Maximum driving voltage (V)
T_EXCITE_START = 2.0                # Start of piezo excitation in forced test (s)
T_EXCITE_END = 12.0                 # End of piezo excitation in forced test (s)
V_TH = 5.0                          # Deadband threshold voltage (V) to prevent switching chatter near zero
T_SIM = 8.0                         # Post-excitation free-decay window (s)
DT_OUT = 0.001                      # Simulation time step (s)

# =============================================================================
# LQR tuning
# =============================================================================
Q = np.diag([1.0, 1.0])             # State-weighting matrix Q = diag(q1, q2)
R = np.array([[1.0]])               # Control-effort-weighting scalar R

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
    exp_decay_t, exp_decay_gy = None, None

    forced_csvs = sorted(glob.glob(os.path.join(FORCED_RES_DIR, "resonant_amp_*.csv")))
    if forced_csvs:
        data = np.loadtxt(forced_csvs[-1], delimiter=",", skiprows=1)
        t_s = data[:, 0] * 0.001
        gy = data[:, 1]
        gy = gy - np.mean(gy[t_s < (T_EXCITE_START - 0.2)])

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
        min_dist_ss = max(1, int((0.75 / f_d) / (t_ss[1] - t_ss[0])))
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

        mask_dec = t_s >= T_EXCITE_END
        exp_decay_t = t_s[mask_dec] - T_EXCITE_END
        exp_decay_gy = gy[mask_dec]
    print(f"Experimentally obtained parameters: f_n = {f_n:.2f} Hz, ζ = {zeta:.4f}, θ̇_ss = {theta_dot_ss_deg:.2f} deg/s")

    return f_n, zeta, theta_dot_ss_deg, (exp_decay_t, exp_decay_gy)
