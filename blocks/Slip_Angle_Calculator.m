%% Slip Angle Calculator: Computes each wheel's slip angle via atan2 using wheel-frame lateral velocity and a floored magnitude of longitudinal velocity.


function Alpha = SlipAngleCalculation(Vx_wheel, Vy_wheel, V_min_slip)	% V_min_slip = 0.5 m/s in the model

Alpha = atan2(Vy_wheel, max(abs(Vx_wheel), V_min_slip));

end
