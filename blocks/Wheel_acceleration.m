%% Wheel Acceleration: Computes omega_dot to feed into the Slip Ratio Calculator


function Omega_dot = WheelAccel(T_net, Fx_wheel, Rw, Jw)

Omega_dot = (T_net - Rw .* Fx_wheel) ./ Jw;

end




