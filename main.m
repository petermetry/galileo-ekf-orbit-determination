% Orbit determination of an Earth satellite in two stages:
%   1. ground tracking (range, range-rate), batch least squares
%   2. onboard navigation with one Galileo satellite, extended Kalman filter
%
% Run this file in MATLAB or GNU Octave. It prints the tables, draws the
% plots and writes the numbers to results/.

clear; clc; close all
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));
out = fullfile(root, 'results');
if ~exist(out, 'dir'), mkdir(out); end
fid = fopen(fullfile(out, 'summary.txt'), 'w');
say = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];

c      = earth_case();
ground = read_observables(fullfile(root, 'data', 'ground.txt'));
gnss   = read_observables(fullfile(root, 'data', 'galileo.txt'));

%% Stage 1: ground tracking
fit        = batch_least_squares(ground, c.x0, c.sigma0, c);
range_only = batch_least_squares(ground, c.x0, c.sigma0, c, [1 0]);
rate_only  = batch_least_squares(ground, c.x0, c.sigma0, c, [0 1]);

say('STAGE 1: %d pairs of range and range-rate from the ground, t = %g to %g s\n\n', ...
    numel(ground.t), ground.t(1), ground.t(end));
say('iteration   rms range [km]   rms range-rate [km/s]   largest change / sigma\n');
for k = 1:size(fit.history, 1)
    say('%6d %18.4e %21.4e %23.2e\n', k, fit.history(k, :));
end
say('\nresiduals are %.1f times larger than the stated 1 cm and 1 mm/s\n', fit.factor);
name = {'x [km]', 'y [km]', 'vx [km/s]', 'vy [km/s]', 'rho0 [kg/km^3]'};
say('\n%-15s %14s %18s %13s %13s %11s %11s\n', 'state at t = 0', 'a priori', 'estimate', ...
    'formal sigma', 'scaled sigma', 'range only', 'rate only');
for i = 1:5
    say('%-15s %14.7f %18.10f %13.2e %13.2e %11.2e %11.2e\n', name{i}, c.x0(i), fit.x(i), ...
        fit.sigma(i), fit.factor*fit.sigma(i), range_only.sigma(i), rate_only.sigma(i));
end

% The drag coefficient as a sixth unknown, known beforehand to 0.01. Weights from the real noise.
c6   = c;   c6.sigma_ground = fit.factor * c.sigma_ground;
six  = batch_least_squares(ground, [c.x0; 2.014], [c.sigma0; 0.01], c6);
g    = [six.x(6), six.x(5)];                            % gradient of rho0*Cd
prod_sigma = sqrt(g * six.P(5:6, 5:6) * g');
say('\nwith Cd estimated too: rho0 = %.5e +/- %.1e, Cd = %.4f +/- %.4f, correlation %.6f\n', ...
    six.x(5), six.sigma(5), six.x(6), six.sigma(6), six.P(5, 6)/(six.sigma(5)*six.sigma(6)));
say('product rho0*Cd = %.6e +/- %.1e (%.6e with Cd fixed)\n', six.x(5)*six.x(6), prod_sigma, fit.x(5)*c.Cd);

%% Stage 2: Galileo
P0  = fit.factor^2 * fit.P;
nav = navigation_filter(gnss, fit.x, P0, c);

% Reference: the ground solution carried forward, no Galileo data
Yref = propagate(@(t, y) orbit_rates(y, c), 0, gnss.t, [fit.x; reshape(eye(5), 25, 1)]);
off  = @(run) 1e3 * sqrt(sum((run.x(:, 1:2) - Yref(:, 1:2)).^2, 2));         % metres

% The same filter with one thing wrong at a time
wrong_epoch  = c;   wrong_epoch.sat.epoch = c.clock.t0;
geometric    = c;   geometric.rate_over_pseudorange = false;
nav_epoch    = navigation_filter(gnss, fit.x, P0, wrong_epoch);
nav_textbook = navigation_filter(gnss, fit.x, P0, geometric);

say('\nSTAGE 2: %d pairs of pseudo-range and pseudo-range-rate from Galileo E11, t = %g to %g s\n\n', ...
    numel(gnss.t), gnss.t(1), gnss.t(end));
say('%-40s %11s %11s %12s %12s %14s\n', '', 'bias at t0', 'drift', 'innovation', 'innovation', 'largest offset');
say('%-40s %11s %11s %12s %12s %14s\n', 'filter', '[us]', '[1e-8 s/s]', 'range [m]', 'rate [m/s]', 'to ground [m]');
cases = {'final', nav; ...
         'range-rate over the geometric range', nav_textbook; ...
         'E11 angle referred to 16100 s, not to 0', nav_epoch};
for i = 1:size(cases, 1)
    r = cases{i, 2};
    k = 20:numel(r.t);                                  % after the clock has settled
    say('%-40s %11.5g %11.6g %12.3g %12.3g %14.3g\n', cases{i, 1}, 1e6*r.bias, 1e8*r.drift, ...
        1e3*sqrt(mean(r.innovation(k, 1).^2)), 1e3*sqrt(mean(r.innovation(k, 2).^2)), max(off(r)));
end
k = 20:numel(gnss.t);
say('\nfinal position uncertainty: %.1f cm and %.1f cm; clock bias %.2f ns\n', ...
    1e5*nav.sigma(end, 1:2), 1e9*nav.sigma(end, 6));
say('innovations: range %.1f +/- %.1f cm, range-rate %.1f +/- %.1f mm/s\n', ...
    1e5*mean(nav.innovation(k, 1)), 1e5*std(nav.innovation(k, 1)), ...
    1e6*mean(nav.innovation(k, 2)), 1e6*std(nav.innovation(k, 2)));
offset = off(nav_epoch);
alarm = find(any(abs(nav_epoch.innovation) > 5*nav_epoch.expected, 2), 1);
say('wrong epoch: first innovation beyond 5 sigma after %g s, at an offset of %.1f m\n', ...
    gnss.t(alarm) - gnss.t(1), offset(alarm));
say('clear view of E11: %d of %d epochs; with the wrong epoch %d\n', ...
    sum(sees_satellite(Yref(:, 1:2)', gnss.t, c)), numel(gnss.t), ...
    sum(sees_satellite(Yref(:, 1:2)', gnss.t, wrong_epoch)));
fclose(fid);

%% Files for the figures and animations
t = (0:30:gnss.t(end))';
Y = propagate(@(t, y) orbit_rates(y, c), 0, t, fit.x);
S = uncertainty_timeline(t, ground, fit, c);
write_csv(fullfile(out, 'orbit.csv'), 't_s,x_km,y_km,sigma_position_km', [t, Y(:, 1:2), S]);
write_csv(fullfile(out, 'ground_residuals.csv'), 't_s,range_km,rate_kms', [ground.t, fit.residuals]);
head = ['t_s,x_km,y_km,vx_kms,vy_kms,rho0,bias_s,drift,s_x,s_y,s_vx,s_vy,s_rho0,s_bias,s_drift,' ...
        'innov_range_km,innov_rate_kms,expected_range_km,expected_rate_kms,ref_x_km,ref_y_km'];
row  = @(r) [r.t, r.x, r.sigma, r.innovation, r.expected, Yref(:, 1:2)];
write_csv(fullfile(out, 'filter.csv'), head, row(nav));
write_csv(fullfile(out, 'filter_wrong_epoch.csv'), head, row(nav_epoch));
write_csv(fullfile(out, 'filter_geometric_range.csv'), head, row(nav_textbook));

%% Plots
h = gnss.t / 3600;
figure('Name', 'Orbit states');
label = {'x [km]', 'y [km]', 'v_x [km/s]', 'v_y [km/s]', '\rho_0 [kg/km^3]', 'clock bias [\mus]'};
scale = [1 1 1 1 1 1e6];
for i = 1:6
    subplot(3, 2, i); plot(h, scale(i)*nav.x(:, i)); grid on
    ylabel(label{i}); if i > 4, xlabel('time [h]'); end
end

figure('Name', 'Innovations');
subplot(2, 1, 1); plot(h, 1e5*nav.innovation(:, 1), '.', h, 3e5*nav.expected(:, 1), 'k', h, -3e5*nav.expected(:, 1), 'k');
ylim([-60 60]); grid on; ylabel('pseudo-range [cm]'); title('Innovations and the 3 \sigma the filter expects')
subplot(2, 1, 2); plot(h, 1e6*nav.innovation(:, 2), '.', h, 3e6*nav.expected(:, 2), 'k', h, -3e6*nav.expected(:, 2), 'k');
ylim([-60 60]); grid on; ylabel('range-rate [mm/s]'); xlabel('time [h]')

figure('Name', 'Uncertainty');
semilogy(t/3600, 1e3*S, h, 1e3*sqrt(sum(nav.sigma(:, 1:2).^2, 2))); grid on
xlabel('time [h]'); ylabel('1 \sigma position [m]'); title('What each stage adds')
legend('ground tracking', 'with Galileo', 'Location', 'northeast')
