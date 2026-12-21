%% Wheel Velocity Kinematics: Maps chassis CG velocities and yaw rate to corner velocities and projects them into each wheel's steered frame


function [Vx_wheel, Vy_wheel] = WheelVelocityKinematics(xdot, ydot, r, WhlAngAll, a, b, tf, tr)

x = [ a;  a; -b; -b];
y = [-tf/2; tf/2; -tr/2; tr/2];         

Vx_body = xdot - r.*y;
Vy_body = ydot + r.*x;

c = cos(WhlAngAll);   s = sin(WhlAngAll);
Vx_wheel =  Vx_body.*c + Vy_body.*s;
Vy_wheel = -Vx_body.*s + Vy_body.*c;

end