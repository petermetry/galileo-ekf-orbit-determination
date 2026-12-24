function sigma = uncertainty_timeline(t, obs, fit, c)
%UNCERTAINTY_TIMELINE  Position uncertainty at the times t, using only the tracking received so far.
%
% Linear covariance analysis around the batch solution. The result is the
% root sum square of the two position components in km, scaled with the size
% of the residuals (fit.factor).

n = numel(fit.x);
Y = propagate(@(t, y) orbit_rates(y, c), 0, t, [fit.x; reshape(eye(n), n^2, 1)]);
W = diag(1 ./ (c.sigma_ground * fit.factor).^2);
L = diag(1 ./ c.sigma0.^2);
sigma = zeros(size(t));
j = 1;
for i = 1:numel(t)
    while j <= numel(obs.t) && obs.t(j) <= t(i)
        L = L + fit.partials(:, :, j)' * W * fit.partials(:, :, j);
        j = j + 1;
    end
    D = diag(1 ./ sqrt(diag(L)));
    F = reshape(Y(i, n+1:end), n, n);
    P = F * (D * inv(D*L*D) * D) * F';               %#ok<MINV>
    sigma(i) = sqrt(P(1, 1) + P(2, 2));
end
end
