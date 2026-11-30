"""
Collects Y-axis angular velocity data from the ESP32 + BMI160 over Serial,
saves the raw time-series to a CSV file, and computes the damped natural
frequency (f_d), damping ratio (ζ), and undamped natural frequency (f_n).
"""

import serial
import time
import csv
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from datetime import datetime


COM_PORT = 'COM3'           # Must match ESP32's COM port in Arduino IDE
BAUD_RATE = 115200          # Must match ESP32's configured baud rate
MEASURE_DURATION = 10.0     # Must match MEASURE_DURATION / 1000 from collect_gy_data.ino

# Subfolder to store the CSV file with the measured data, the time-domain and the PSD plots of the signal
OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'outputs')
os.makedirs(OUTPUT_DIR, exist_ok=True)


def collect_esp32_data(port, baud, duration):

    print(f"Connecting to ESP32 on {port}...\n")

    # Open the serial port, which reboots the ESP32
    ser = serial.Serial(port, baud, timeout=1)

    # Wait 2 s for the ESP32 to finish rebooting and run setup()
    time.sleep(2.0)

    # Discard any bootloader/diagnostic messages sent by the ESP32 during its reboot
    ser.reset_input_buffer()

    print(">>> Sensor calibrated and ready for the measurement. <<<")
    print(">>> Starting", MEASURE_DURATION, "s recording of measurements. <<<\n")

    # Send trigger signal to the ESP32 to start recording the measurements
    ser.write(b's')  

    data = []   # List to store the measured data
    start_timeout = time.time() # Reference timestamp for the safety timeout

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
                    pass    # Ignore ESP32 boot messages

    ser.close()

    if len(data) < 50:
        insufficient_data_error_message = (
            f"Insufficient data received ({len(data)} measurements). "
            "Check USB connection and ensure the Arduino Serial Monitor is closed.\n"
        )
        raise RuntimeError(insufficient_data_error_message)

    data_array = np.array(data)

    # Save collected data to a timestamped CSV file for backup and reproducibility
    timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    csv_path = os.path.join(OUTPUT_DIR, f"gy_data_{timestamp}.csv")
    with open(csv_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Time (ms)', 'Angular velocity (deg/s)'])
        writer.writerows(data_array)

    print(f"Recording complete: {len(data_array)} samples saved to:\n  {csv_path}")
    return data_array, timestamp

