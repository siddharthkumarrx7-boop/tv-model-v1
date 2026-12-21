%% Four Wheel Tyre Model: Computes combined-slip longitudinal and lateral tyre forces (Fx, Fy) for all four wheels using load-interpolated Pacejka Magic Formula curves scaled by a friction ellipse.


function [Fx, Fy] = FourWheelTyreModel(Alpha, Fz, Kappa, Fz_y_table, By_table, Cy_table, Dy_table, Ey_table, Fz_x_table, Bx_table, Cx_table, Dx_table, Ex_table)

Fzi = max(Fz(:), 0);

% Local Function lin4 is defined at the end

[By,Cy,Dy,Ey] = lin4(Fzi, Fz_y_table, By_table, Cy_table, Dy_table, Ey_table);
[Bx,Cx,Dx,Ex] = lin4(Fzi, Fz_x_table, Bx_table, Cx_table, Dx_table, Ex_table);


Fzy = min(max(Fzi, Fz_y_table(1)), Fz_y_table(end));   
Fzx = min(max(Fzi, Fz_x_table(1)), Fz_x_table(end));
Dy = Dy .* (Fzi ./ Fzy);
Dx = Dx .* (Fzi ./ Fzx);


K = Kappa(:);   A = Alpha(:);
BK = Bx.*K;     BA = By.*A;
Fx_pure =  Dx .* sin(Cx .* atan(BK - Ex.*(BK - atan(BK))));
Fy_pure = -Dy .* sin(Cy .* atan(BA - Ey.*(BA - atan(BA))));


combined_demand = sqrt((Fx_pure./max(Dx,1e-6)).^2 + (Fy_pure./max(Dy,1e-6)).^2);
scale = (Fzi > 0) ./ max(1, combined_demand);
Fx = scale .* Fx_pure;
Fy = scale .* Fy_pure;

end


function [B,C,D,E] = lin4(Fz, Ft, Bt, Ct, Dt, Et)

Fz  = min(max(Fz, Ft(1)), Ft(end));
idx = 1 + (Fz >= Ft(2)) + (Fz >= Ft(3));
lam = (Fz - Ft(idx)) ./ (Ft(idx+1) - Ft(idx));
B = Bt(idx) + lam.*(Bt(idx+1) - Bt(idx));
C = Ct(idx) + lam.*(Ct(idx+1) - Ct(idx));
D = Dt(idx) + lam.*(Dt(idx+1) - Dt(idx));
E = Et(idx) + lam.*(Et(idx+1) - Et(idx));

end