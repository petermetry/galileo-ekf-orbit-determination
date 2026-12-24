function [r, v] = galileo_state(t, c)
%GALILEO_STATE  Position [km] and velocity [km/s] of Galileo E11 at time t [s].

n     = sqrt(c.GM / c.sat.a^3);
angle = c.sat.angle * pi/180 + n * (t - c.sat.epoch);
r     = c.sat.a * [cos(angle); sin(angle)];
v     = c.sat.a * n * [-sin(angle); cos(angle)];
end
