"""
Loads the experimental data from measure_natural_frequency/outputs/ and plots the
free-vibration time-domain response matching the visual style of free_vibration_PSD.py.
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

BASE_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_CODE_DIR, "measure_natural_frequency", "outputs")

csv_files = sorted(glob.glob(os.path.join(DATA_DIR, "*.csv")))
if not csv_files:
    raise FileNotFoundError(f"No CSV files found in {DATA_DIR}")

latest_csv = csv_files[-1]
print(f"Loading: {os.path.basename(latest_csv)}")

# Load raw data and interpolate onto uniform time grid
raw = np.loadtxt(latest_csv, delimiter=",", skiprows=1)
t_raw = raw[:, 0] * 0.001
gy_raw = raw[:, 1]

T = t_raw[-1] - t_raw[0]
N = len(t_raw)
t_unif = np.linspace(0, T, N)
gy_unif = np.interp(t_unif, t_raw - t_raw[0], gy_raw)

# Compute one-sided PSD to identify damped natural frequency f_d
f_s = N / T
x = gy_unif - np.mean(gy_unif)
zero_padding_factor = 16

X = np.fft.rfft(x, N * zero_padding_factor)
f = np.fft.rfftfreq(N * zero_padding_factor, d=1.0 / f_s)
psd = (np.abs(X) ** 2) / (N * f_s)
psd[1:-1] *= 2

valid = f > 0.5
f_d = f[valid][np.argmax(psd[valid])]

# Calculate viscous damping ratio (ζ) via logarithmic decrement
idx_peak = np.argmax(np.abs(gy_unif))
x_free_decay = np.abs(gy_unif[idx_peak:])
dt = t_unif[1] - t_unif[0]
min_dist = max(1, int((0.35 / f_d) / dt))
peaks, _ = find_peaks(x_free_decay, distance=min_dist, prominence=0.05 * np.max(x_free_decay))

zeta = None
damping_peaks = None
if len(peaks) >= 6:
    m = min(4, (len(peaks) - 1) // 2)
    idx_end = 2 * m
    delta = (1.0 / m) * np.log(x_free_decay[peaks[0]] / x_free_decay[peaks[idx_end]])
    zeta = delta / np.sqrt((2 * np.pi) ** 2 + delta ** 2)
    damping_peaks = [idx_peak + peaks[0], idx_peak + peaks[idx_end]]

# Plot time-domain free-vibration response
plt.style.use("classic")
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
})

lim_x_t = np.ceil(T)          # 10.0 s
lim_y_t = 150 # 1.15 * np.max(np.abs(gy_unif))

plt.figure(figsize=(6.5, 5.2))
plt.grid(True)
plt.ylabel(r"$\dot{\theta}\,(t)\;[\mathrm{deg/s}]$", fontsize=24, labelpad=6)
plt.xlabel(r"$t\;[\mathrm{s}]$", fontsize=24, labelpad=11)
plt.xlim([0, lim_x_t])
plt.ylim([-lim_y_t, lim_y_t])
plt.tick_params(labelsize=22, pad=8)

ax = plt.gca()
for label in ax.get_xticklabels() + ax.get_yticklabels():
    label.set_fontname("Times New Roman")

text_t = (
    fr"$\dot{{\theta}}_{{\max}} = {gy_unif[idx_peak]:.0f}\;\mathrm{{deg/s}}$" + "\n"
    fr"$t_{{\max}} = {t_unif[idx_peak]:.2f}\;\mathrm{{s}}$"
)
if zeta is not None:
    text_t += "\n" + fr"$\zeta_1 = {zeta:.3f}$"

plt.text(
    0.96 * lim_x_t, 0.9 * lim_y_t, text_t,
    ha="right", va="top", fontsize=21,
    bbox=dict(facecolor="white", edgecolor="black", alpha=1.0)
)

# Time-series curve, impulse peak marker, and logarithmic decrement peak markers
plt.plot(t_unif, gy_unif, color="blue", linewidth=1.3, label=r"$\mathrm{{\dot{\theta}(t)}}$")
plt.plot(t_unif[idx_peak], gy_unif[idx_peak], "wo", markeredgecolor="black", markersize=9,
         label="Impulse peak")

if damping_peaks is not None:
    plt.plot(t_unif[damping_peaks], gy_unif[damping_peaks], "r^", markersize=10,
             markeredgecolor="black", label="Log-dec peaks")

plt.legend(
    loc="lower right",
    bbox_to_anchor=(0.999, 0.002),
    numpoints=1,
    prop={"family": "Times New Roman", "size": 20},
    frameon=True,
    edgecolor="black",
    handlelength=1.0,
    handletextpad=0.2,
    borderpad=0.3,
    labelspacing=0.25
)

plt.subplots_adjust(left=0.20, right=0.96, bottom=0.2025, top=0.9375)
out_path = os.path.join(DATA_DIR, "free_vibration_time.jpg")
plt.savefig(out_path, dpi=300)
print(f"Saved time-domain plot to: {out_path}")
# plt.show()
