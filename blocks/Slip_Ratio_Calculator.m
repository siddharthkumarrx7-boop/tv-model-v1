%% Slip Ratio Calculator: Computes longitudinal Slip ratio


function Kappa = SlipRatio(Vx_wheel, Omega, Rw, V_min_slip)

Kappa = (Rw .* Omega - Vx_wheel) ./ max(abs(Vx_wheel), V_min_slip);	%V_min_slip = 0.5 m/s in the model'

end
