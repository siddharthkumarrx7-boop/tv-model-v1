%% Ackermann:  Computes ideal Ackermann inner and outer front road-wheel steering angles from the road-wheel angle delta, wheelbase L, and front track width tf, returning front ([FL; FR]) and four-wheel ([FL; FR; 0; 0]) angle vectors. 


function [WhlAngF, WhlAngAll] = Ackermann(delta, L, tf)

t = tan(abs(delta));
delta_inside = atan(L*t/(L-0.5*tf*t));
delta_outside = atan(L*t/(L+0.5*tf*t));

if delta >= 0
    delta_FL = delta_outside; delta_FR = delta_inside;
else
    delta_FL = -delta_inside; delta_FR = -delta_outside;
end

WhlAngF = [delta_FL; delta_FR];
WhlAngAll = [delta_FL; delta_FR; 0; 0];
end