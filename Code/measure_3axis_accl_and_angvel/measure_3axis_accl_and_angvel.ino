#include <BMI160Gen.h>

const int select_pin = 10;
const int i2c_addr = 0x68;
const int accl_range = 2;       // (+/- 2g, 4g, 8g, or 16g)
const int gyro_range = 250;     // (125, 250, 500, 1000, or 2000 deg/s)
const float grav_accl = 9.81;   // Acceleration of gravity

void setup() {
  Serial.begin(9600);   // Initialize serial communication
  delay(500);           // Gives the BMI160 time to stabilize

  // Initialize device
  BMI160.begin(BMI160GenClass::I2C_MODE, i2c_addr);

  // Set accelerometer and gyroscope ranges
  BMI160.setAccelerometerRange(accl_range);
  BMI160.setGyroRange(gyro_range);

  // Calibrate at start position
  BMI160.autoCalibrateGyroOffset();
  BMI160.autoCalibrateAccelerometerOffset(X_AXIS, 0);
  BMI160.autoCalibrateAccelerometerOffset(Y_AXIS, 0);
  BMI160.autoCalibrateAccelerometerOffset(Z_AXIS, 1);
}

void loop() {
  int axRaw, ayRaw, azRaw, gxRaw, gyRaw, gzRaw;

  // Read raw accelerometer and gyro values
  BMI160.readMotionSensor(axRaw, ayRaw, azRaw, gxRaw, gyRaw, gzRaw);

  // Convert raw accel to m/s²
  float ax = convertRawAccl(axRaw);
  float ay = convertRawAccl(ayRaw);
  float az = convertRawAccl(azRaw) - grav_accl; // Remove the bias of gravity's acceleration for the Z-axis

  // Convert raw gyro to deg/s
  float gx = convertRawGyro(gxRaw);
  float gy = convertRawGyro(gyRaw);
  float gz = convertRawGyro(gzRaw);

  // Serial Plotter output
  Serial.print("ax:"); Serial.print(ax); Serial.print("\t");
  Serial.print("ay:"); Serial.print(ay); Serial.print("\t");
  Serial.print("az:"); Serial.print(az); Serial.print("\t");
  Serial.print("gx:"); Serial.print(gx); Serial.print("\t");
  Serial.print("gy:"); Serial.print(gy); Serial.print("\t");
  Serial.print("gz:"); Serial.println(gz);

  // Lock the Y-axis scale between -20 and +20
  Serial.print("min:-20\t");
  Serial.println("max:20");

  delay(30);
}

float convertRawAccl(int aRaw) {
  // -32768 maps to -accl_range, +32767 maps to +accl_range
  return (aRaw * accl_range * grav_accl) / 32768.0;   // Multiply by g to get the output in SI units (m/s²)
}

float convertRawGyro(int gRaw) {
  // -32768 maps to -gyro_range, +32767 maps to +gyro_range
  return (gRaw * gyro_range) / 32768.0;
}