function [z, H] = ground_model(Y, c)
%GROUND_MODEL  Range and range-rate from the station, and partials with respect to the state at t = 0.
%
% Y: one row per observation, state followed by the transition matrix.
% z: k-by-2 [km, km/s].   H: 2-by-n-by-k.

k    = size(Y, 1);
n    = round((sqrt(1 + 4*size(Y, 2)) - 1) / 2);      % n + n^2 columns
d    = Y(:, 1:2) - repmat(c.station', k, 1);
v    = Y(:, 3:4);
rho  = sqrt(sum(d.^2, 2));
u    = d ./ [rho, rho];
rate = sum(u .* v, 2);
z    = [rho, rate];

H = zeros(2, n, k);
for i = 1:k
    local = zeros(2, n);
    local(1, 1:2) = u(i, :);
    local(2, 1:2) = (v(i, :) - rate(i)*u(i, :)) / rho(i);
    local(2, 3:4) = u(i, :);
    H(:, :, i) = local * reshape(Y(i, n+1:end), n, n);
end
end
