%% Wheel Forces: Packs four-wheel longitudinal and lateral force vectors into front and rear axle matrices for the 3-DOF dual-track chassis block

function [FwF, FwR] = WheelForces(Fx, Fy)

% Wheel order: FL, FR, RL, RR

% Front axle
FwF = [Fx(1), Fy(1); Fx(2), Fy(2)];

% Rear axle
FwR = [Fx(3), Fy(3); Fx(4), Fy(4)];

end