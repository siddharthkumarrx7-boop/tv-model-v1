%% Feedforward Controller: Computes the feedforward yaw moment from reference slip angles, derivative yaw rate, and Magic Formula lateral tyre forces interpolated over vertical wheel loads


function Mz_ff = Feedforward_Controller(Vx, Vy_ref, r_ref, r_ref_dot, delta_eff, Fz_FL, Fz_FR, Fz_RL, Fz_RR, Iz, a, b, Fz_y_table, By_table, Cy_table, Dy_table, Ey_table, V_min_ref)

if Vx < V_min_ref
    Mz_ff = 0;
    return;
end

alpha_f = delta_eff - (Vy_ref + a*r_ref)/Vx;
alpha_r = -(Vy_ref - b*r_ref)/Vx;

% Local Function TyreCoefficients is defined at the end.

[By_FL,Cy_FL,Dy_FL,Ey_FL] = TyreCoefficients(Fz_FL,Fz_y_table,By_table,Cy_table,Dy_table,Ey_table);

[By_FR,Cy_FR,Dy_FR,Ey_FR] = TyreCoefficients(Fz_FR,Fz_y_table,By_table,Cy_table,Dy_table,Ey_table);

[By_RL,Cy_RL,Dy_RL,Ey_RL] = TyreCoefficients(Fz_RL,Fz_y_table,By_table,Cy_table,Dy_table,Ey_table);

[By_RR,Cy_RR,Dy_RR,Ey_RR] = TyreCoefficients(Fz_RR,Fz_y_table,By_table,Cy_table,Dy_table,Ey_table);


Fy_FL = Dy_FL * sin(Cy_FL * atan(By_FL*alpha_f - Ey_FL*(By_FL*alpha_f - atan(By_FL*alpha_f))));

Fy_FR = Dy_FR * sin(Cy_FR * atan(By_FR*alpha_f - Ey_FR*(By_FR*alpha_f - atan(By_FR*alpha_f))));


Fy_RL = Dy_RL * sin(Cy_RL * atan(By_RL*alpha_r - Ey_RL*(By_RL*alpha_r - atan(By_RL*alpha_r))));

Fy_RR = Dy_RR * sin(Cy_RR * atan(By_RR*alpha_r - Ey_RR*(By_RR*alpha_r - atan(By_RR*alpha_r))));


Fy_front = Fy_FL + Fy_FR;
Fy_rear  = Fy_RL + Fy_RR;


Mz_ref = Iz * r_ref_dot;
Mz_ff = Mz_ref - (a*Fy_front - b*Fy_rear);

end


%% Local function: load-dependent tyre coefficient interpolation
function [B,C,D,E] = TyreCoefficients(Fz,Fz_table,B_table,C_table,D_table,E_table)


Fz = max(Fz, Fz_table(1));
Fz = min(Fz, Fz_table(end));


idx = 1;
for k = 1:3
    if Fz >= Fz_table(k) && Fz <= Fz_table(k+1)
        idx = k;
    end
end

lambda = (Fz - Fz_table(idx)) / ...
    (Fz_table(idx+1) - Fz_table(idx));

B = B_table(idx) + lambda*(B_table(idx+1)-B_table(idx));
C = C_table(idx) + lambda*(C_table(idx+1)-C_table(idx));
D = D_table(idx) + lambda*(D_table(idx+1)-D_table(idx));
E = E_table(idx) + lambda*(E_table(idx+1)-E_table(idx));

end

