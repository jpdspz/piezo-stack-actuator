"""
Closed-loop simulation of LQR controllers for a cantilever beam actuated by a
piezoelectric stack actuator.

Extracts modal parameters (f_n, ζ) from measure_natural_frequency/outputs and resonant
steady-state peak angular velocity (Θ̇_ss) from measure_natural_frequency/outputs.

Simulates and compares three post-excitation decay scenarios:
  (i):   Uncontrolled free decay (u(t) = 0);
  (ii):  Continuous-time LQR (u(t) = u_LQR(t) = -K * X(t));
  (iii): Hardware-constrained switched LQR (u(t) = {0 if u_LQR ≤ V_th, V_max if u_LQR > V_th}),
where V_th is a deadband threshold to prevent switching chatter.
"""