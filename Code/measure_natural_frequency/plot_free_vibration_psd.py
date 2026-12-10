"""
Loads the experimental data from measure_natural_frequencyoutputs/ and plots the
one-sided PSD up to the Nyquist frequency (~100 Hz).
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt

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

# Compute one-sided PSD
f_s = N / T
f_nyquist = 0.5 * f_s
x = gy_unif - np.mean(gy_unif)
zero_padding_factor = 16

X = np.fft.rfft(x, N * zero_padding_factor)
f = np.fft.rfftfreq(N * zero_padding_factor, d=1.0 / f_s)
psd = (np.abs(X) ** 2) / (N * f_s)
psd[1:-1] *= 2

# Quantify the fundamental mode (n = 1) with respect to higher bending modes
valid = f > 0.5
f_d = f[valid][np.argmax(psd[valid])]
s_max = np.max(psd[valid])

f_2_est = 6.267 * f_d
f_3_est = 17.548 * f_d
mask_m2 = (f >= f_2_est - 5.0) & (f <= f_2_est + 5.0)
s_2 = np.max(psd[mask_m2]) if np.any(mask_m2) else 0.0

print(f"Sampling rate f_s = {f_s:.2f} Hz (Nyquist limit = {f_nyquist:.2f} Hz)")
print(f"Mode 1 peak: f_d = {f_d:.2f} Hz, S_max = {s_max:.2f} (deg/s)^2 s")
print(f"Theoretical Mode 2: ~{f_2_est:.1f} Hz | Max PSD near Mode 2: S2 = {s_2:.4f} ({(s_2/s_max)*100:.3f}% of Mode 1)")
print(f"Theoretical Mode 3: ~{f_3_est:.1f} Hz")

# Plot one-sided PSD up to Nyquist frequency
plt.style.use("classic")
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
})

lim_x_f = f_nyquist         # Upper limit of the discrete FFT
lim_y_f = 300 # 1.15 * s_max

plt.figure(figsize=(6.5, 5.2))
plt.grid(True)
plt.ylabel(r"$S\;(f)\;[\mathrm{(deg/s)^2s}]$", fontsize=24, labelpad=18)
plt.xlabel(r"$f\,\,[\mathrm{Hz}]$", fontsize=24, labelpad=14)
plt.xlim([0, lim_x_f])
plt.ylim([0, lim_y_f])
plt.gca().yaxis.get_major_ticks()[0].label1.set_visible(False)
plt.tick_params(labelsize=22, pad=8)

ax = plt.gca()
for label in ax.get_xticklabels() + ax.get_yticklabels():
    label.set_fontname("Times New Roman")

text_f = (
    fr"$S_{{max}} = {s_max:.0f}\,\mathrm{{(deg/s)^2s}}$" + "\n"
    # fr"$\omega_{{d,1}} = {2*3.1415*f_d:.1f}\,\mathrm{{rad/s}}$" + "\n"
    fr"$f_{{d,1}} = {f_d:.2f}\,\mathrm{{Hz}}$"
)
plt.text(
    0.96 * lim_x_f, 0.945 * lim_y_f, text_f,
    ha="right", va="top", fontsize=22,
    bbox=dict(facecolor="white", edgecolor="black", alpha=1.0)
)

plt.plot(f, psd, color="blue", linewidth=1.5)
plt.plot(f_d, s_max, "wo", markeredgecolor="black", markersize=8)

plt.subplots_adjust(left=0.20, right=0.96, bottom=0.2025, top=0.9375)
out_path = os.path.join(DATA_DIR, "free_vibration_PSD.jpg")
plt.savefig(out_path, dpi=300)
print(f"Saved wideband PSD plot to: {out_path}")
# plt.show()
