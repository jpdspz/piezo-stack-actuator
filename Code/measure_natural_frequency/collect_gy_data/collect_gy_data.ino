/*
 * Collects Y-axis angular velocity data from BMI160's gyroscope.
 * The code is to be started by a Python file, which will then process the
 * collected data and find the frequency-domain response of the structure.
 */

#include <BMI160Gen.h>

const int I2C_ADDR = 0x68;
const int GYRO_RANGE = 125;   // (125, 250, 500, 1000, or 2000 deg/s)
const int MEASURE_DURATION = 10000;    // Duration of the measurement in ms
const int DELAY = 5;    // Obs.: Sampling rate = 1/(loop execution time + DELAY)

void setup() {
  Serial.begin(115200);   // Initialize serial communication
  delay(500);           // Gives the BMI160 time to stabilize

  // Initialize device
  BMI160.begin(BMI160GenClass::I2C_MODE, I2C_ADDR);
  BMI160.setGyroRate(400);  // Set the IMU's sampling speed to 400 Hz (2.5 ms period)

  // Set the gyroscope range and calibrate it at start position
  BMI160.setGyroRange(GYRO_RANGE);
  BMI160.autoCalibrateGyroOffset();
}

void loop() {
  // Wait for the Python script to send the signal 's' to start recording data
  if (Serial.available() > 0) {
    char cmd = Serial.read();
    if (cmd == 's') {
      unsigned long startTime = micros();

      while (true) {
        float elapsedTimeInMs = (micros() - startTime) / 1000.0;
        if (elapsedTimeInMs > MEASURE_DURATION) break;

        int gxRaw, gyRaw, gzRaw;

        BMI160.readGyro(gxRaw, gyRaw, gzRaw); // Read raw gyro value
        
        float gy = (gyRaw * GYRO_RANGE) / 32768.0;  // Convert raw gyro value to deg/s

        Serial.print(elapsedTimeInMs, 3);
        Serial.print(",");
        Serial.println(gy, 4);

        delay(DELAY);
      }
      Serial.println("END"); // Informs Python that the measurement is over
    }
  }
}