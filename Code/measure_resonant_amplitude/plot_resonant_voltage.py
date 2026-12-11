"""
Loads the experimental data from measure_resonant_amplitude/outputs/ and plots a
steady-state zoom from 9.0 to 9.5 s comparing the 0-250 V square-wave input voltage u(t)
and the sinusoidal output angular velocity θ̇(t).
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt

MEASURE_DURATION = 20.0
T_EXCITE_START = 2.0
T_EXCITE_END = 12.0
V_MAX = 250.0

t_start_zoom = 9.0
t_end_zoom = 9.5

BASE_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_CODE_DIR, "measure_resonant_amplitude", "outputs")

csv_files = sorted(glob.glob(os.path.join(DATA_DIR, "resonant_amp_*.csv")))
if not csv_files:
    raise FileNotFoundError(f"No CSV files found in {DATA_DIR}")

latest_csv = csv_files[-1]
print(f"Loading: {os.path.basename(latest_csv)}")

# 1. Load raw data, remove initial rest bias, and interpolate onto uniform time grid
raw = np.loadtxt(latest_csv, delimiter=",", skiprows=1)
t_raw = raw[:, 0] * 0.001
gy_raw = raw[:, 1]

bias = np.mean(gy_raw[t_raw < (T_EXCITE_START - 0.2)])
gy_raw = gy_raw - bias

N = len(t_raw)
t_unif = np.linspace(0, MEASURE_DURATION, N)
gy_unif = np.interp(t_unif, t_raw, gy_raw)

# 2. Identify excitation frequency f_exc from steady-state window (7.9–11.9 s)
mask_ss = (t_unif >= (T_EXCITE_END - 4.1)) & (t_unif <= (T_EXCITE_END - 0.1))
t_ss = t_unif[mask_ss]
gy_ss = gy_unif[mask_ss]

f_s = N / MEASURE_DURATION
X = np.fft.rfft(gy_ss - np.mean(gy_ss), len(gy_ss) * 32)
f_grid = np.fft.rfftfreq(len(gy_ss) * 32, d=1.0 / f_s)
psd = np.abs(X) ** 2
valid = f_grid > 0.5
f_exc = f_grid[valid][np.argmax(psd[valid])]
omega_exc = 2.0 * np.pi * f_exc

# 3. Extract [9.0, 9.5] s window and reconstruct phase-locked 0–250 V square wave
mask_zoom = (t_unif >= t_start_zoom) & (t_unif <= t_end_zoom)
t_z = t_unif[mask_zoom]
gy_z = gy_unif[mask_zoom]

c_sin = np.mean(gy_z * np.sin(omega_exc * (t_z - t_start_zoom)))
c_cos = np.mean(gy_z * np.cos(omega_exc * (t_z - t_start_zoom)))
phase_vel = np.arctan2(c_cos, c_sin)

t_dense = np.linspace(t_start_zoom, t_end_zoom, 2500)
u_sq = np.where(np.sin(omega_exc * (t_dense - t_start_zoom) + phase_vel) >= 0.0, V_MAX, 0.0)

# 4. Plot dual-axis steady-state comparison with aligned grid lines
plt.style.use("classic")
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
})

fig, ax1 = plt.subplots(figsize=(7.54, 5.2))
ax1.grid(True, zorder=1)

# Left axis: Output angular velocity θ̇(t)
l1, = ax1.plot(t_z, gy_z, color="blue", linewidth=1.8, zorder=4, label=r"$\dot{\theta}(t)$")
ax1.set_ylabel(r"$\dot{\theta}\,(t)\;[\mathrm{deg/s}]$", fontsize=24, labelpad=8)
ax1.set_xlabel(r"$t\;[\mathrm{s}]$", fontsize=24, labelpad=12)
ax1.set_xlim([t_start_zoom, t_end_zoom])
ax1.set_xticks([9.0, 9.1, 9.2, 9.3, 9.4, 9.5])
ax1.set_ylim([-5, 5])
ax1.set_yticks([-5, -2.5, 0, 2.5, 5])
ax1.tick_params(labelsize=22, pad=8)

# Right axis: Input square-wave voltage u(t)
# Scaled to [-75, 325] so 0 V and 250 V sit at ±2.81 deg/s (matching the ±2.71 deg/s sine peaks)
ax2 = ax1.twinx()
l2, = ax2.plot(t_dense, u_sq, color="r", linestyle="--", dashes=(10, 7), linewidth=1.8, zorder=3, label=r"$u(t)$")
ax2.set_ylabel(r"$u\,(t)\;[\mathrm{V}]$", fontsize=24, labelpad=10)
ax2.set_ylim([-125, 375])
ax2.set_yticks([0, 250])
ax2.grid(True, axis="y", linestyle=":", color="#272727")
ax2.tick_params(labelsize=22, pad=8)

for label in ax1.get_xticklabels() + ax1.get_yticklabels() + ax2.get_yticklabels():
    label.set_fontname("Times New Roman")

# Combined 2-column top legend box
ax1.legend(
    handles=[l1, l2],
    loc="upper center",
    bbox_to_anchor=(0.5, 0.995),
    ncol=2,
    numpoints=1,
    prop={"family": "Times New Roman", "size": 23},
    frameon=True,
    facecolor="white",
    edgecolor="black",
    handlelength=1.4,
    handletextpad=0.4,
    columnspacing=1.0,
    borderpad=0.2,
)

plt.subplots_adjust(left=0.1724, right=0.8276, bottom=0.2025, top=0.9375)
out_path = os.path.join(DATA_DIR, "resonant_steady_state_zoom.jpg")
plt.savefig(out_path, dpi=300)
print(f"Saved steady-state [9.0, 9.5] s zoom plot to: {out_path}")
# plt.show()
