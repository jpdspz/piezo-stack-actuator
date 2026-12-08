"""
Collects Y-axis angular velocity data from the ESP32 + BMI160 over Serial during
an open-loop forced-resonance test (actuate_and_collect_gy_data.ino), saves the
raw time-series to outputs/, extracts the steady-state resonant velocity amplitude
(Theta_dot_ss), and plots the time-domain and frequency-domain (PSD) responses.
"""

import serial
import time
import csv
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from datetime import datetime

# Start of runtime counting
start_time = time.time()
now = datetime.now()
print(now.strftime("%d/%m/%Y %H:%M:%S"))

COM_PORT = 'COM3'           # Must match ESP32's COM port in Arduino IDE
BAUD_RATE = 115200          # Must match ESP32's configured baud rate
MEASURE_DURATION = 20.0     # Must match T_TOTAL_US / 1e6 from actuate_and_collect_gy_data.ino
T_EXCITE_START = 2.0        # Start of piezo excitation (s)
T_EXCITE_END = 12.0         # End of piezo excitation (s)

# Subfolder to store the CSV file with the measured data, the time-domain and the PSD plots
OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'outputs')
os.makedirs(OUTPUT_DIR, exist_ok=True)


def collect_gy_data(port, baud, duration):
    """
    Trigger the ESP32 to run the forced-resonance test and send Y-axis angular
    velocity data from the BMI160 gyroscope over serial, saving to a CSV file.
    """
    print(f"\nConnecting to ESP32 on {port}...")

    ser = serial.Serial(port, baud, timeout=1)
    time.sleep(2.0)
    ser.reset_input_buffer()

    print("Sensor calibrated and ready for the measurement.\n")
    print(">>> Starting", MEASURE_DURATION, "s forced-resonance recording. <<<\n")

    ser.write(b's')

    data = []
    start_timeout = time.time()

    while True:
        if (time.time() - start_timeout) > (duration + 3.0):
            print("Warning: Timeout reached. Recording has been finished without receiving the stop signal.")
            print("Check USB connection or the ESP32's loop() script for potential errors.\n")
            break

        line = ser.readline().decode('utf-8', errors='ignore').strip()
        if line == "END":
            break
        if line:
            parts = line.split(',')
            if len(parts) == 2:
                try:
                    t_ms = float(parts[0])
                    gy = float(parts[1])
                    data.append([t_ms, gy])
                except ValueError:
                    pass

    ser.close()

    if len(data) < 50:
        insufficient_data_error_message = (
            f"Insufficient data received ({len(data)} measurements). "
            "Check USB connection and ensure the Arduino Serial Monitor is closed.\n"
        )
        raise RuntimeError(insufficient_data_error_message)

    data_array = np.array(data)

    # Save collected data to a timestamped CSV file inside outputs/
    timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    csv_path = os.path.join(OUTPUT_DIR, f"resonant_amp_{timestamp}.csv")
    with open(csv_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Time (ms)', 'Angular velocity (deg/s)'])
        writer.writerows(data_array)

    print("Recording complete.\n")
    return data_array, timestamp


def interpolate_uniform(t, x, T):
    """
    Resample the measurements onto a uniform (evenly-spaced) time vector using linear
    interpolation, so they can be processed by a Fast Fourier Transform (FFT).
    """
    N = len(t)
    t_unif = np.linspace(0, T, N)
    x_unif = np.interp(t_unif, t, x)
    return t_unif, x_unif


def compute_psd(x, T):
    """
    Compute the one-sided Power Spectral Density (PSD) of a uniformly sampled,
    zero-mean signal using a zero-padded Fast Fourier Transform (FFT).
    """
    print(">>> Starting frequency-domain analysis. <<<\n")
    N = len(x)
    f_s = N / T
    x = x - np.mean(x)
    zero_padding_factor = 16

    X = np.fft.rfft(x, N * zero_padding_factor)
    f = np.fft.rfftfreq(N * zero_padding_factor, d=1.0 / f_s)
    psd = (np.abs(X) ** 2) / (N * f_s)
    psd[1:-1] *= 2

    print(f"Analysis window: T = {T} s\nNumber of samples: N = {N}\nEffective sampling rate: f_s = {f_s:.2f} Hz\n")
    return f, psd


def calculate_steady_state_amplitude(t, gy, t_ss_start=9.0, t_ss_end=12.0):
    """
    Compute the steady-state peak angular velocity amplitude (Theta_dot_ss)
    during the final cycles of open-loop resonant excitation.
    """
    mask = (t >= t_ss_start) & (t <= t_ss_end)
    gy_ss = gy[mask]
    theta_dot_ss_deg = 0.5 * (np.max(gy_ss) - np.min(gy_ss))
    return theta_dot_ss_deg


def calculate_damping(t, x, f_d, t_decay_start=12.0):
    """
    Calculate the viscous damping ratio (zeta) from the post-excitation free-decay
    region (t >= t_decay_start) using the Logarithmic Decrement method.
    """
    print(">>> Starting post-excitation damping calculation. <<<\n")

    idx_start = np.searchsorted(t, t_decay_start)
    x_free_decay = np.abs(x[idx_start:])

    dt = t[1] - t[0]
    min_dist = max(1, int((0.35 / f_d) / dt))
    peaks, _ = find_peaks(x_free_decay, distance=min_dist, prominence=0.05 * np.max(x_free_decay))

    if len(peaks) >= 6:
        m = min(4, (len(peaks) - 1) // 2)
        idx_end = 2 * m
        delta = (1.0 / m) * np.log(x_free_decay[peaks[0]] / x_free_decay[peaks[idx_end]])
        zeta = delta / np.sqrt((2 * np.pi) ** 2 + delta ** 2)

        damping_peaks = [idx_start + peaks[0], idx_start + peaks[idx_end]]
        return zeta, damping_peaks
    else:
        print(f"Warning: insufficient oscillation peaks ({len(peaks)} detected).\n")
        return None, None


def plot_results(t, gy, f, psd, f_d, s_max, theta_dot_ss_deg, zeta, damping_peaks, timestamp):
    """
    Generates and saves time-domain and frequency-domain (PSD) plots of the
    forced-resonance signal, matching the style of the free-vibration script.
    """
    print(">>> Generating time-domain and frequency-domain plots. <<<\n")

    plt.style.use('classic')

    # Plot 1: Time domain
    lim_y_t = 1.25 * np.max(np.abs(gy))

    plt.figure(1, figsize=(6.5, 5.2))
    plt.grid(True)
    plt.ylabel(r'$\omega_y\,(t)\;\;[deg/s]$', fontsize=18)
    plt.xlabel(r'$t\;\;[s]$', fontsize=18)
    plt.xlim([0, MEASURE_DURATION])
    plt.ylim([-lim_y_t, lim_y_t])
    plt.tick_params(labelsize=14)

    text_t = (f"$\\dot{{\\Theta}}_{{ss}} = {theta_dot_ss_deg:.2f}\\,deg/s$\n"
              f"$({np.deg2rad(theta_dot_ss_deg):.4f}\\,rad/s)$")
    if zeta is not None:
        text_t += f"\n$\\zeta_{{decay}} = {zeta:.4f}$"

    plt.text(0.03 * MEASURE_DURATION, 0.92 * lim_y_t, text_t, ha='left', va='top',
             fontsize=13, bbox=dict(facecolor="white", alpha=1))

    plt.plot(t, gy, linewidth=1.2, label=r'$\omega_y(t)$')
    plt.axvline(T_EXCITE_START, color='k', linestyle='--', linewidth=1.0, label='Excitation window')
    plt.axvline(T_EXCITE_END, color='k', linestyle='--', linewidth=1.0)
    plt.axhline(theta_dot_ss_deg, color='g', linestyle=':', linewidth=1.2, label=r'$\pm \dot{\Theta}_{ss}$')
    plt.axhline(-theta_dot_ss_deg, color='g', linestyle=':', linewidth=1.2)

    if damping_peaks is not None:
        plt.plot(t[damping_peaks], gy[damping_peaks], 'r^', markersize=8,
                 markeredgecolor='black', label=r'Log-dec peaks ($x_1, x_{m+1}$)')

    plt.legend(loc='lower right', fontsize=10, numpoints=1)
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f'resonant_time_resp_{timestamp}.jpg'), dpi=200)

    # Plot 2: Frequency domain (PSD)
    lim_x_f = 15.0
    lim_y_f = 1.15 * s_max

    plt.figure(2, figsize=(6.5, 5.2))
    plt.grid(True)
    plt.ylabel(r'$S\,(f)\;\;[(deg/s)^2\,s]$', fontsize=18)
    plt.xlabel(r'$f\;\;[Hz]$', fontsize=18)
    plt.xlim([0, lim_x_f])
    plt.ylim([0, lim_y_f])
    plt.tick_params(labelsize=14)

    text_f = (f"$S_{{max}} = {s_max:.2f}\\,(deg/s)^2\\,s$\n"
              f"$f_{{exc}} = {f_d:.2f}\\,Hz$")
    plt.text(0.03 * lim_x_f, 0.92 * lim_y_f, text_f, ha='left', va='top',
             fontsize=14, bbox=dict(facecolor="white", alpha=1))

    plt.plot(f, psd, linewidth=1.5)
    plt.plot(f_d, s_max, 'wo', markeredgecolor='black')
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f'resonant_freq_resp_{timestamp}.jpg'), dpi=200)

    plt.show()
    plt.close('all')


# Main execution
if __name__ == '__main__':
    raw_data, timestamp = collect_gy_data(COM_PORT, BAUD_RATE, MEASURE_DURATION)

    t_raw = raw_data[:, 0] * 0.001  # Convert ms to s
    gy_raw = raw_data[:, 1]         # Deg/s

    # Remove DC offset measured during the initial 2 s rest baseline
    bias = np.mean(gy_raw[t_raw < (T_EXCITE_START - 0.2)])
    gy_raw = gy_raw - bias

    t_unif, gy_unif = interpolate_uniform(t_raw, gy_raw, MEASURE_DURATION)
    f, psd = compute_psd(gy_unif, MEASURE_DURATION)

    valid = f > 0.5
    f_d = f[valid][np.argmax(psd[valid])]
    s_max = np.max(psd[valid])

    theta_dot_ss_deg = calculate_steady_state_amplitude(
        t_unif, gy_unif, t_ss_start=T_EXCITE_END - 3.0, t_ss_end=T_EXCITE_END
    )
    print(f"Steady-state amplitude:         Theta_dot_ss = {theta_dot_ss_deg:.2f} deg/s ({np.deg2rad(theta_dot_ss_deg):.4f} rad/s)")

    zeta, damping_peaks = calculate_damping(t_unif, gy_unif, f_d, t_decay_start=T_EXCITE_END)
    if zeta is not None:
        print(f"Post-excitation damping ratio:  zeta = {zeta:.4f} ({zeta*100:.1f}%)\n")

    plot_results(t_unif, gy_unif, f, psd, f_d, s_max, theta_dot_ss_deg, zeta, damping_peaks, timestamp)

    now = datetime.now()
    print(now.strftime("%d/%m/%Y %H:%M:%S"))
    print("Total runtime: %s seconds\n" % (int(time.time() - start_time)))
