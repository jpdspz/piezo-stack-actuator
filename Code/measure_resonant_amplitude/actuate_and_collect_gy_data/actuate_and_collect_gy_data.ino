/*
 * Collects Y-axis angular velocity data from BMI160's gyroscope while driving
 * the piezoelectric stack actuator in open-loop forced resonance.
 * Merges collect_gy_data.ino and full_circuit_test_2.ino using micros() timers instead
 * of delay(), so the gyroscope acquisition is not paused during the piezo driving.
 */

#include <BMI160Gen.h>

const int I2C_ADDR = 0x68;                    // Sensor address               
const int GYRO_RANGE = 125;                   // (125, 250, 500, 1000, or 2000 deg/s)
const unsigned long SAMPLE_PERIOD_US = 5000;  // Sampling period (µs)
const int PIN_O1 = 18;                        // Optocoupler O1 output pin
const int PIN_O2 = 19;                        // Optocoupler O2 output pin
const float RES_FREQ = 7.28;                  // Excitation frequency (Hz)
const unsigned long HALF_PERIOD_US = (unsigned long)(0.5 * 1E6/ RES_FREQ);  // Half-period (µs)

// Timing parameters of the piezo-switching state machine (µs)
const unsigned long t1 = 10;                                // Phase 1a: O2 ON alone (safety dead time)
const unsigned long t2 = 10;                                // Phase 1b: O1 & O2 ON together to charge C1
const unsigned long t3 = 50;                                // Phase 2a: O1 OFF first (safety dead time)
const unsigned long t4 = 850;                               // Phase 2b: O1 & O2 OFF to turn Q1 on and charge the piezos
const unsigned long t5 = 10;                                // Phase 3a: O2 ON first to turn Q1 off
const unsigned long t6 = HALF_PERIOD_US - (t3 + t4 + t5);   // Phase 3b: charge retention interval
const unsigned long t7 = 10;                                // Phase 4a: O2 ON first (safety dead time)
const unsigned long t8 = 740;                               // Phase 4b: O1 & O2 ON to discharge piezos
const unsigned long t0 = HALF_PERIOD_US - (t7 + t8);        // Phase 4c: discharged idle interval

// Experiment schedule (µs)
const unsigned long T_BASELINE_US = 2000000UL;   // 0 to 2 s: actuator off (baseline)
const unsigned long T_EXCITE_US   = 12000000UL;  // 2 to 12 s: 10 s forced resonance
const unsigned long T_TOTAL_US    = 20000000UL;  // 12 to 20 s: 8 s free decay

enum PiezoState {
  INITIAL_IDLE_STATE,
  PHASE_1A_DEADTIME,
  PHASE_1B_CHARGE_C1,
  PHASE_2A_DEADTIME,
  PHASE_2B_CHARGE_PIEZOS,
  PHASE_3A_Q1_OFF,
  PHASE_3B_HOLD_CHARGE,
  PHASE_4A_DEADTIME,
  PHASE_4B_DISCHARGE_PIEZOS,
  PHASE_4C_DISCHARGED_IDLE,
  FINAL_DISCHARGE_STATE
};

void setup() {
  // Initialize control pins OFF before energizing
  pinMode(PIN_O1, OUTPUT);
  pinMode(PIN_O2, OUTPUT);
  digitalWrite(PIN_O1, LOW);
  digitalWrite(PIN_O2, LOW);

  Serial.begin(115200);   // Initialize serial communication
  delay(100);             // Gives the BMI160 time to stabilize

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
      unsigned long lastSampleUs = startTime;
      unsigned long stateStartUs = startTime;
      unsigned long stepDurationUs = 0;
      PiezoState state = INITIAL_IDLE_STATE;

      while (true) {
        unsigned long nowUs = micros();
        unsigned long elapsedUs = nowUs - startTime;
        if (elapsedUs >= T_TOTAL_US) break;

        // -------------------------------------------------------------------
        // Piezo-switching state machine (2 s to 12 s)
        // -------------------------------------------------------------------
        if (elapsedUs >= T_BASELINE_US && elapsedUs < T_EXCITE_US) {
          if (state == INITIAL_IDLE_STATE) {
            // Phase 1a: Turn O2 ON first for safety
            digitalWrite(PIN_O2, HIGH);
            digitalWrite(PIN_O1, LOW);
            state = PHASE_1A_DEADTIME;
            stateStartUs = nowUs;
            stepDurationUs = t1;
          } else if ((nowUs - stateStartUs) >= stepDurationUs) {
            stateStartUs += stepDurationUs;
            switch (state) {
              case PHASE_1A_DEADTIME:
                // Phase 1b: Turn O1 ON to charge bootstrap capacitor C1
                digitalWrite(PIN_O1, HIGH);
                state = PHASE_1B_CHARGE_C1;
                stepDurationUs = t2;
                break;

              case PHASE_1B_CHARGE_C1:
              case PHASE_4C_DISCHARGED_IDLE:
                // Phase 2a: Turn O1 OFF first to isolate bootstrap circuit
                digitalWrite(PIN_O1, LOW);
                state = PHASE_2A_DEADTIME;
                stepDurationUs = t3;
                break;

              case PHASE_2A_DEADTIME:
                // Phase 2b: Turn O2 OFF to turn Q1 ON and charge piezos
                digitalWrite(PIN_O2, LOW);
                state = PHASE_2B_CHARGE_PIEZOS;
                stepDurationUs = t4;
                break;

              case PHASE_2B_CHARGE_PIEZOS:
                // Phase 3a: Turn O2 ON to discharge Q1 gate and turn Q1 OFF
                digitalWrite(PIN_O2, HIGH);
                state = PHASE_3A_Q1_OFF;
                stepDurationUs = t5;
                break;

              case PHASE_3A_Q1_OFF:
                // Phase 3b: Turn O2 OFF so piezos retain their charge
                digitalWrite(PIN_O2, LOW);
                state = PHASE_3B_HOLD_CHARGE;
                stepDurationUs = t6;
                break;

              case PHASE_3B_HOLD_CHARGE:
                // Phase 4a: Turn O2 ON first for safety before discharging
                digitalWrite(PIN_O2, HIGH);
                state = PHASE_4A_DEADTIME;
                stepDurationUs = t7;
                break;

              case PHASE_4A_DEADTIME:
                // Phase 4b: Turn O1 ON alongside O2 to discharge piezos
                digitalWrite(PIN_O1, HIGH);
                state = PHASE_4B_DISCHARGE_PIEZOS;
                stepDurationUs = t8;
                break;

              case PHASE_4B_DISCHARGE_PIEZOS:
                // Phase 4c: Keep O1 & O2 ON during discharged idle interval
                state = PHASE_4C_DISCHARGED_IDLE;
                stepDurationUs = t0;
                break;

              default:
                break;
            }
          }
        } else if (elapsedUs >= T_EXCITE_US && state != FINAL_DISCHARGE_STATE) {
          // Safe shutdown at t = 12 s: hold O2 & O1 HIGH (Phase 4) so Q1 stays OFF
          // and piezos remain discharged to GND during the 12-20 s free decay
          digitalWrite(PIN_O2, HIGH);
          delayMicroseconds(t7);
          digitalWrite(PIN_O1, HIGH);
          state = FINAL_DISCHARGE_STATE;
        }

        // -------------------------------------------------------------------
        // Sensor data acquisition         
        // -------------------------------------------------------------------
        if ((nowUs - lastSampleUs) >= SAMPLE_PERIOD_US) {
          lastSampleUs += SAMPLE_PERIOD_US;
          float elapsedTimeInMs = elapsedUs / 1000.0;

          int gxRaw, gyRaw, gzRaw;
          BMI160.readGyro(gxRaw, gyRaw, gzRaw);  // Read raw gyro value

          float gy = (gyRaw * GYRO_RANGE) / 32768.0;  // Convert raw gyro value to deg/s

          Serial.print(elapsedTimeInMs, 3);
          Serial.print(",");
          Serial.println(gy, 4);
        }
      }

      // Keep O1 & O2 HIGH at end of test to safely hold piezos discharged until high voltage supply is turned off
      digitalWrite(PIN_O2, HIGH);
      digitalWrite(PIN_O1, HIGH);
      Serial.println("END");  // Informs Python that the measurement is over
    }
  }
}
