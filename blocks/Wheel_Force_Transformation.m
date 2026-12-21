%% Wheel Force Transformation: Rotates wheel-frame longitudinal and lateral tyre forces into the vehicle body frame using each wheel's steering angle.


function [Fx_body, Fy_body] = WheelForceTransformation(Fx_wheel, Fy_wheel, WhlAng)

c = cos(WhlAng);   s = sin(WhlAng);
Fx_body = Fx_wheel.*c - Fy_wheel.*s;
Fy_body = Fx_wheel.*s + Fy_wheel.*c;

end
