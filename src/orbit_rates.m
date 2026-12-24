function d = orbit_rates(y, c)
%ORBIT_RATES  Time derivative of the orbit state and, if present, of its transition matrix.
%
% State: [x; y; vx; vy; rho0], or [x; y; vx; vy; rho0; Cd] if the drag
% coefficient is estimated too, optionally followed by the transition matrix.
% Forces: point-mass gravity and drag in an exponential atmosphere at rest.

switch numel(y)
    case {5, 30}
        n = 5;  Cd = c.Cd;
    case {6, 42}
        n = 6;  Cd = y(6);
    otherwise
        error('orbit_rates:size', 'unexpected state of length %d', numel(y));
end

r = y(1:2);   v = y(3:4);   rho0 = y(5);
R = norm(r);  V = norm(v);

shape = -0.5 * c.area/c.mass * exp(-(R - c.R - c.z0) / c.H) * V * v;   % drag for rho0*Cd = 1
drag  = rho0 * Cd * shape;

d = zeros(size(y));
d(1:2) = v;
d(3:4) = -c.GM * r / R^3 + drag;

if numel(y) > n
    A = zeros(n);
    A(1:2, 3:4) = eye(2);
    A(3:4, 1:2) = c.GM/R^3 * (3*(r*r')/R^2 - eye(2)) - drag * r' / (R*c.H);
    A(3:4, 3:4) = drag * v' / V^2 + (drag' * v)/V^2 * eye(2);
    A(3:4, 5)   = Cd * shape;
    if n == 6, A(3:4, 6) = rho0 * shape; end
    d(n+1:end) = reshape(A * reshape(y(n+1:end), n, n), n^2, 1);
end
end
