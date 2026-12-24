function clear_view = sees_satellite(r, t, c)
%SEES_SATELLITE  True where the Earth does not block the line from r (2-by-n) to Galileo E11.

clear_view = false(1, numel(t));
for i = 1:numel(t)
    d = galileo_state(t(i), c) - r(:, i);
    s = min(max(-(r(:, i)' * d) / (d' * d), 0), 1);      % closest point to the Earth's centre
    clear_view(i) = norm(r(:, i) + s*d) > c.R;
end
end
