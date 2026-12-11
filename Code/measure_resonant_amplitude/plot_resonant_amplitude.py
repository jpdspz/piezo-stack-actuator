"""
Loads the experimental data from measure_resonant_amplitude/outputs/ and plots the
forced-resonance time-domain response.
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

MEASURE_DURATION = 20.0
T_EXCITE_START = 2.0
T_EXCITE_END = 12.0

BASE_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_CODE_DIR, "measure_resonant_amplitude", "outputs")

csv_files = sorted(glob.glob(os.path.join(DATA_DIR, "resonant_amp_*.csv")))
if not csv_files:
    raise FileNotFoundError(f"No CSV files found in {DATA_DIR}")

latest_csv = csv_files[-1]
print(f"Loading: {os.path.basename(latest_csv)}")

# Load raw data, remove initial rest bias, and interpolate onto uniform time grid
raw = np.loadtxt(latest_csv, delimiter=",", skiprows=1)
t_raw = raw[:, 0] * 0.001
gy_raw = raw[:, 1]

bias = np.mean(gy_raw[t_raw < (T_EXCITE_START - 0.2)])
gy_raw = gy_raw - bias

N = len(t_raw)
t_unif = np.linspace(0, MEASURE_DURATION, N)
gy_unif = np.interp(t_unif, t_raw, gy_raw)

# Compute one-sided PSD to identify excitation frequency f_exc
f_s = N / MEASURE_DURATION
x = gy_unif - np.mean(gy_unif)
zero_padding_factor = 16

X = np.fft.rfft(x, N * zero_padding_factor)
f = np.fft.rfftfreq(N * zero_padding_factor, d=1.0 / f_s)
psd = (np.abs(X) ** 2) / (N * f_s)
psd[1:-1] *= 2

valid = f > 0.5
f_exc = f[valid][np.argmax(psd[valid])]

# Extract steady-state resonant angular velocity amplitude (θ̇_ss)
t_ss_start = T_EXCITE_END - 6.0
t_ss_end = T_EXCITE_END - 0.0
mask_ss = (t_unif >= t_ss_start) & (t_unif <= t_ss_end)
t_ss = t_unif[mask_ss]
gy_ss = gy_unif[mask_ss]

dt = t_ss[1] - t_ss[0]
min_dist = max(1, int((0.75 / f_exc) / dt))
pos_peaks, _ = find_peaks(gy_ss, distance=min_dist)
neg_peaks, _ = find_peaks(-gy_ss, distance=min_dist)

theta_dot_ss_deg = 0.5 * (np.mean(gy_ss[pos_peaks]) - np.mean(gy_ss[neg_peaks]))
print(f"Excitation frequency: f_exc = {f_exc:.2f} Hz")
print(f"Steady-state amplitude: θ̇_ss = {theta_dot_ss_deg:.2f} deg/s")

# Plot time-domain forced-resonance response
plt.style.use("classic")
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
})

lim_x_t = MEASURE_DURATION
lim_y_t = 5.0  # Plenty of clean headroom above +2.71 and below -2.71 for both slim boxes

plt.figure(figsize=(6.5, 5.2))
plt.grid(True, zorder=1)
plt.ylabel(r"$\dot{\theta}\,(t)\;[\mathrm{deg/s}]$", fontsize=24, labelpad=8)
plt.xlabel(r"$t\;[\mathrm{s}]$", fontsize=24, labelpad=12)
plt.xlim([0, lim_x_t])
plt.xticks(np.arange(0, lim_x_t + 1, 2))
plt.ylim([-lim_y_t, lim_y_t])
plt.tick_params(labelsize=22, pad=8)

ax = plt.gca()
for label in ax.get_xticklabels() + ax.get_yticklabels():
    label.set_fontname("Times New Roman")

# Plot line handles (for top legend box)
line_sig, = plt.plot(t_unif, gy_unif, color="blue", linewidth=1.2, zorder=3, label=r"$\dot{\theta}(t)$")
line_ss, = plt.axhline(theta_dot_ss_deg, color="g", linestyle="--", linewidth=1.8, zorder=4,
                       label=fr"$\dot{{\mathit{{\Theta}}}}_{{\mathrm{{ss}}}} = \pm \, {theta_dot_ss_deg:.2f}\;\mathrm{{deg/s}}$"),
plt.axhline(-theta_dot_ss_deg, color="g", linestyle="--", linewidth=1.8, zorder=4)

# Plot shaded region handles (for bottom legend box)
span_ts = plt.axvspan(2.0, 6.0, facecolor="#ffe082", edgecolor="none", alpha=0.45, zorder=0, label="Transient state")
plt.axvspan(12.0, 16.0, facecolor="#ffe082", edgecolor="none", alpha=0.45, zorder=0)
span_ss = plt.axvspan(6.0, 12.0, facecolor="#ce93d8", edgecolor="none", alpha=0.35, zorder=0, label="Steady state")

# 1. Top legend box: Lines (single horizontal row above +2.71 deg/s)
leg_top = ax.legend(
    handles=[line_sig, line_ss],
    loc="upper center",
    bbox_to_anchor=(0.5, 1.005),
    ncol=2,
    numpoints=1,
    prop={"family": "Times New Roman", "size": 22},
    frameon=True,
    facecolor="white",
    edgecolor="black",
    handlelength=1.2,
    handletextpad=0.3,
    columnspacing=0.85,
    borderpad=0.25,
)
ax.add_artist(leg_top)  # Keep the first legend visible when adding the second one

# 2. Bottom legend box: Shaded regions (single horizontal row below -2.71 deg/s)
ax.legend(
    handles=[span_ts, span_ss],
    loc="lower center",
    bbox_to_anchor=(0.5, 0.000),
    ncol=2,
    prop={"family": "Times New Roman", "size": 22},
    frameon=True,
    facecolor="white",
    edgecolor="black",
    handlelength=1.2,
    handletextpad=0.3,
    columnspacing=0.85,
    borderpad=0.25,
)

plt.subplots_adjust(left=0.20, right=0.96, bottom=0.2025, top=0.9375)
out_path = os.path.join(DATA_DIR, "resonant_time_resp.jpg")
plt.savefig(out_path, dpi=300)
print(f"Saved forced-resonance time plot to: {out_path}")
# plt.show()
