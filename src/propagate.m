function Y = propagate(rates, t0, t, y0)
%PROPAGATE  Integrate y' = rates(t, y) from t0 and return one row per time in t.
%
% MATLAB uses ode113. GNU Octave does not have it, so lsode with its Adams
% method is used there: the same family of variable-order integrators.

t    = t(:);
span = unique([t0; t]);
if numel(span) < 3                       % with two times ode113 returns every step
    span = [span(1); mean(span); span(end)];
end

if exist('ode113', 'file')
    opts   = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    [~, Y] = ode113(rates, span, y0, opts);
else
    lsode_options('integration method', 'adams');
    lsode_options('relative tolerance', 1e-13);
    lsode_options('absolute tolerance', 1e-13);
    lsode_options('step limit', 1e6);
    [Y, state, message] = lsode(@(y, t) rates(t, y), y0, span);
    if state ~= 2, error('propagate:failed', '%s', message); end
end
Y = Y(ismember(span, t), :);
end
