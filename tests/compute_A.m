function A_rw = compute_A(t, delta_deg, ay) %#ok<INUSL>

% Keep it in the same folder as run_sis.m and Values.m
% Road-wheel angle [deg] for 0.3 g from one slowly-increasing-steer run.
% Fit |ay| vs |delta| over 0.1-0.2 g and extrapolate to 0.3 g (check against S7.6.1).
% Run left and right ramps, then average the two absolute values.

g  = 9.81;
ag = abs(ay)/g;
k  = ag >= 0.1 & ag <= 0.2;
p  = polyfit(abs(delta_deg(k)), ag(k), 1);       % ag = p(1)*delta + p(2)
A_rw = (0.3 - p(2))/p(1);

end
