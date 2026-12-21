%% Reference Generator: Computes the feedforward yaw-moment from reference slip angles, derivative yaw rate, and Magic Formula lateral tyre forces interpolated over vertical wheel loads.


function [r_ref, delta_eff, Vy_ref, V] = RefGen(delta, Vx, Ku, L, a, b, m, Car, ay_lim, V_min_ref)

V = max(Vx, V_min_ref);
den = L + Ku*V^2;		% Ku = 0 (neutral) or Ku = Ku_ref (passive)
delta_max = ay_lim*den/V^2;	% ay_lim = 1.1g in the model
delta_eff = min(max(delta, -delta_max), delta_max);
r_ref = V*delta_eff/den;
Vy_ref = V*delta_eff*(b - m*a*V^2/(L*Car))/den; 

end