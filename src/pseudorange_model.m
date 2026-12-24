function [z, H] = pseudorange_model(x, t, c)
%PSEUDORANGE_MODEL  Computed pseudo-range and pseudo-range-rate, and their partials.
%
% x = [x; y; vx; vy; rho0; b; d]: b and d are the clock bias and drift times the
% speed of light, in km and km/s, so all distances share one unit.

[rs, vs] = galileo_state(t, c);
q   = x(1:2) - rs;
w   = x(3:4) - vs;
rho = norm(q);
u   = q / rho;
pr  = rho + x(6);

if c.rate_over_pseudorange
    s = pr;
else
    s = rho;
end
rate = (q' * w) / s;
z    = [pr; rate + x(7)];

H = zeros(2, 7);
H(1, 1:2) = u';
H(1, 6)   = 1;
H(2, 1:2) = w'/s - rate/s * u';
H(2, 3:4) = q'/s;
H(2, 7)   = 1;
if c.rate_over_pseudorange, H(2, 6) = -rate/s; end
end
