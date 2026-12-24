function run_tests()
%RUN_TESTS  Checks of the dynamics, the partials, the estimators and the data geometry.
%
% Run it from anywhere: run('tests/run_tests.m') or run_tests.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'src'));

transition_matrix();
pseudorange_partials();
synthetic_mission();
joseph_form();
view_of_galileo(root);
fprintf('all tests passed\n');
end


function transition_matrix()
% The integrated transition matrix agrees with central differences, with and without Cd.
c    = earth_case();
T    = 12000;
x    = [c.x0; c.Cd];
step = [1e-3; 1e-3; 1e-6; 1e-6; 2e-3; 2e-1];   % drag acts weakly, hence the large steps
for n = 5:6
    Y   = propagate(@(t, y) orbit_rates(y, c), 0, T, [x(1:n); reshape(eye(n), n^2, 1)]);
    Phi = reshape(Y(n+1:end), n, n);
    D   = zeros(n);
    for j = 1:n
        e = zeros(n, 1);  e(j) = step(j);
        p = propagate(@(t, y) orbit_rates(y, c), 0, T, x(1:n) + e);
        m = propagate(@(t, y) orbit_rates(y, c), 0, T, x(1:n) - e);
        D(:, j) = (p - m)' / (2*step(j));
    end
    worst = max(max(abs(Phi(1:4, :) - D(1:4, :)) ./ repmat(max(abs(D(1:4, :))), 4, 1)));
    check(worst < 1e-4, 'transition matrix, %d states, against central differences: %.1e', n, worst);
end
end


function pseudorange_partials()
% The partials of the pseudo-range model agree with central differences, for both conventions.
c    = earth_case();
x    = [7100; -2300; 3.1; 6.9; 0.017; 25; 0.003];
step = [1e-2; 1e-2; 1e-5; 1e-5; 1e-3; 1e-2; 1e-5];
for flag = [true, false]
    c.rate_over_pseudorange = flag;
    [~, H] = pseudorange_model(x, 22000, c);
    D = zeros(2, 7);
    for j = 1:7
        e = zeros(7, 1);  e(j) = step(j);
        D(:, j) = (pseudorange_model(x + e, 22000, c) - pseudorange_model(x - e, 22000, c)) / (2*step(j));
    end
    check(max(abs(H(:) - D(:))) < 1e-8, 'pseudo-range partials against central differences: %.1e', ...
        max(abs(H(:) - D(:))));
end
end


function synthetic_mission()
% Ground tracking and filter recover a known orbit and clock, with errors that match their covariance.
c = earth_case();
rng(2);
runs = 8;
ground_nees = zeros(1, runs);   filter_nees = zeros(1, runs);   nis = zeros(1, runs);
true_clock = [3e-6; 1.5e-8];
for k = 1:runs
    truth = c.x0 + [c.sigma0(1:4); 1e-3] .* randn(5, 1);

    ground.t = [2470:30:6800, 11740:30:16080]';      % one pass alone cannot see the density
    Y = propagate(@(t, y) orbit_rates(y, c), 0, ground.t, [truth; reshape(eye(5), 25, 1)]);
    q = ground_model(Y, c);
    ground.range = q(:, 1) + c.sigma_ground(1) * randn(size(ground.t));
    ground.rate  = q(:, 2) + c.sigma_ground(2) * randn(size(ground.t));
    fit = batch_least_squares(ground, c.x0, c.sigma0, c);
    ground_nees(k) = nees(fit.x - truth, fit.P);

    gnss.t = (21070:20:23070)';
    Y = propagate(@(t, y) orbit_rates(y, c), 0, gnss.t, truth);
    q = zeros(numel(gnss.t), 2);
    for i = 1:numel(gnss.t)
        bias    = true_clock(1) + true_clock(2) * (gnss.t(i) - c.clock.t0);
        q(i, :) = pseudorange_model([Y(i, :)'; c.light*bias; c.light*true_clock(2)], gnss.t(i), c)';
    end
    gnss.range = q(:, 1) + c.sigma_gnss(1) * randn(size(gnss.t));
    gnss.rate  = q(:, 2) + c.sigma_gnss(2) * randn(size(gnss.t));
    nav = navigation_filter(gnss, fit.x, fit.P, c);
    last = [Y(end, :), c.light*bias, c.light*true_clock(2)]';
    filter_nees(k) = nees([nav.x(end, 1:5)'; c.light*nav.x(end, 6:7)'] - last, nav.P);
    nis(k)   = mean(nav.nis(3:end));
end
check(mean(ground_nees) > 0.4 && mean(ground_nees) < 1.9, ...
    'synthetic ground tracking: squared error over covariance %.2f (1 expected)', mean(ground_nees));
check(mean(filter_nees) > 0.4 && mean(filter_nees) < 1.8, ...
    'synthetic navigation: squared error over covariance %.2f (1 expected)', mean(filter_nees));
check(abs(mean(nis) - 2) < 0.35, 'normalised innovation squared: %.2f (2 expected)', mean(nis));
end


function value = nees(e, P)
% Normalised estimation error squared per component: 1 on average if P is right.
s     = sqrt(diag(P));
value = (e./s)' * ((P ./ (s*s')) \ (e./s)) / numel(e);
end


function joseph_form()
% The short covariance update fails on the first pseudo-range, the Joseph form does not.
c = earth_case();
P = blkdiag(diag([1e-4, 2e-4, 1e-7, 1e-7, 1e-6].^2), c.light^2 * [25.7, 4.97e-3; 4.97e-3, 1e-6]);
[~, H] = pseudorange_model([7100; -2300; 3.1; 6.9; 0.017; 25; 0.003], 21070, c);
R = diag(c.sigma_gnss.^2);
K = P * H' / (H * P * H' + R);
J = eye(7) - K * H;
check(~positive(J * P) && positive(J * P * J' + K * R * K'), ...
    'first update: (I - KH)P is not positive definite, the Joseph form is');
end


function yes = positive(P)
P = (P + P') / 2;
d = diag(P);
yes = all(d > 0) && min(eig(P ./ sqrt(d * d'))) > 0;
end


function view_of_galileo(root)
% With the angle of E11 referred to t = 0 the Earth is never in the way of the signal.
c = earth_case();
g = read_observables(fullfile(root, 'data', 'ground.txt'));
s = read_observables(fullfile(root, 'data', 'galileo.txt'));
f = batch_least_squares(g, c.x0, c.sigma0, c);
Y = propagate(@(t, y) orbit_rates(y, c), 0, s.t, f.x);
seen = sum(sees_satellite(Y(:, 1:2)', s.t, c));
c.sat.epoch = c.clock.t0;
late = sum(sees_satellite(Y(:, 1:2)', s.t, c));
check(seen == numel(s.t) && late < seen, ...
    'clear view of E11 on %d of %d epochs (%d if its angle is referred to %g s)', seen, numel(s.t), late, c.clock.t0);
end


function check(ok, varargin)
text = sprintf(varargin{:});
if ~ok, error('run_tests:failed', 'FAILED  %s', text); end
fprintf('ok  %s\n', text);
end
