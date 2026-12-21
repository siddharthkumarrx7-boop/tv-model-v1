%% Yaw-Moment Limiter: Splits the demanded yaw moment between the front and rear axles by fixed ratios (kf, kr), enforces propulsion-only motor torque headroom limits, and redistributes any overflow capacity to the other axle. 


function [Mz_f, Mz_r, Mz_max] = MzLimit(Mz_out, T_front, T_rear, Tmax_w, Rw, tf, tr, kf, kr)

T0f = T_front/2;   T0r = T_rear/2;
capf = 2*max(0, min(T0f, Tmax_w - T0f))*tf/(2*Rw);   
capr = 2*max(0, min(T0r, Tmax_w - T0r))*tr/(2*Rw);   
Mz_max = capf + capr;


Mz_f = kf*Mz_out;   Mz_r = kr*Mz_out;	% kf = 0.4, kr = 0.6 in the model


Mz_f_s = max(-capf, min(Mz_f, capf));
Mz_r_s = max(-capr, min(Mz_r, capr));
left_f = Mz_f - Mz_f_s;    left_r = Mz_r - Mz_r_s;
Mz_r = max(-capr, min(Mz_r_s + left_f, capr));
Mz_f = max(-capf, min(Mz_f_s + left_r, capf));

end