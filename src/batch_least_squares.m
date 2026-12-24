function fit = batch_least_squares(obs, x0, sigma0, c, use)
%BATCH_LEAST_SQUARES  Orbit from ground tracking: iterated weighted least squares.
%
% x0, sigma0: a priori state (5 or 6 components) and its uncertainty.
% use = [1 1]: range and range-rate (default), [1 0]: range only, [0 1]: range-rate only.
%
% fit.P is the formal covariance. fit.factor is the size of the residuals
% relative to the stated accuracy: 1 if the accuracy is right.

if nargin < 5, use = [1, 1]; end
n  = numel(x0);
W0 = diag(1 ./ sigma0.^2);
w  = use(:) ./ c.sigma_ground.^2;
x  = x0;

for k = 1:20
    Y      = propagate(@(t, y) orbit_rates(y, c), 0, obs.t, [x; reshape(eye(n), n^2, 1)]);
    [z, H] = ground_model(Y, c);
    e      = [obs.range, obs.rate] - z;

    L = W0;
    b = W0 * (x0 - x);
    for i = 1:numel(obs.t)
        L = L + H(:, :, i)' * diag(w) * H(:, :, i);
        b = b + H(:, :, i)' * (w .* e(i, :)');
    end

    D  = diag(1 ./ sqrt(diag(L)));                   % scaling: the units differ by many orders
    P  = D * inv(D*L*D) * D;                         %#ok<MINV>
    P  = (P + P') / 2;
    dx = D * ((D*L*D) \ (D*b));
    x  = x + dx;

    change = max(abs(dx) ./ sqrt(diag(P)));
    fit.history(k, :) = [sqrt(mean(e.^2, 1)), change];
    if change < 0.01, break, end
end

fit.x         = x;
fit.P         = P;
fit.sigma     = sqrt(diag(P));
fit.residuals = e;
fit.partials  = H;
fit.factor    = sqrt(sum(e.^2, 1) * w / (sum(use)*numel(obs.t) - n));
end
