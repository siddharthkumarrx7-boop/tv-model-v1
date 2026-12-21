%% Mz Torque Vectoring: Calculates the actual net yaw moment Yaw-moment produced by the left–right longitudinal tyre force differences across the front and rear axles.   


function Mz_TV_actual = MzTorqueVectoring(Fx_wheel, tf, tr)

Mz_TV_actual = (Fx_wheel(1) - Fx_wheel(2))*tf/2 + (Fx_wheel(3) - Fx_wheel(4))*tr/2;

end