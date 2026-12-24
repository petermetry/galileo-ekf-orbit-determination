function run = navigation_filter(obs, x0, P0, c)
%NAVIGATION_FILTER  Extended Kalman filter on pseudo-range and pseudo-range-rate.
%
% x0, P0: orbit state and covariance at t = 0 from ground tracking. The filter
% adds the clock bias and drift and carries them as distances (km, km/s).
% There is no process noise: the dynamic model is taken as exact.

k = c.light;
x = [x0; k * c.clock.x0];
P = blkdiag(P0, k^2 * diag(c.clock.sigma0.^2));
R = diag(c.sigma_gnss.^2);

N = numel(obs.t);
run.t = obs.t;
run.x = zeros(N, 7);   run.sigma = zeros(N, 7);
run.innovation = zeros(N, 2);   run.expected = zeros(N, 2);   run.residual = zeros(N, 2);
run.nis = zeros(N, 1);

t_orbit = 0;
t_clock = c.clock.t0;
for i = 1:N
    t = obs.t(i);

    % Prediction
    Y   = propagate(@(t, y) orbit_rates(y, c), t_orbit, t, [x(1:5); reshape(eye(5), 25, 1)]);
    F   = blkdiag(reshape(Y(6:30), 5, 5), [1, t - t_clock; 0, 1]);
    x   = [Y(1:5)'; F(6:7, 6:7) * x(6:7)];
    P   = F * P * F';
    t_orbit = t;   t_clock = t;

    % Update. The first pseudo-range shrinks the variance of the clock bias by
    % twenty orders of magnitude, more than double precision holds. The short
    % form (I - KH)P is then no longer positive definite; the Joseph form is.
    [z, H] = pseudorange_model(x, t, c);
    e = [obs.range(i); obs.rate(i)] - z;
    S = H * P * H' + R;
    K = P * H' / S;
    J = eye(7) - K * H;
    x = x + K * e;
    P = J * P * J' + K * R * K';
    P = (P + P') / 2;

    run.x(i, :)          = [x(1:5)', x(6:7)'/k];
    run.sigma(i, :)      = sqrt(diag(P))' ./ [1, 1, 1, 1, 1, k, k];
    run.innovation(i, :) = e';
    run.expected(i, :)   = sqrt(diag(S))';
    run.nis(i)           = e' * (S \ e);
    run.residual(i, :)   = [obs.range(i), obs.rate(i)] - pseudorange_model(x, t, c)';
end
run.P = P;

% Clock bias at clock.t0 and drift from a straight line through the bias history
line      = polyfit(obs.t - c.clock.t0, run.x(:, 6), 1);
run.drift = line(1);
run.bias  = line(2);
end
