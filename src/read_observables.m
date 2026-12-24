function obs = read_observables(file)
%READ_OBSERVABLES  Read time [s], range [km] and range-rate [km/s] from a text file.
%
% Characters outside plain ASCII are dropped first, because a byte-order
% mark at the start of the file would spoil the first number.

fid = fopen(file, 'r');
if fid < 0, error('read_observables:missing', 'Cannot open %s', file); end
bytes = fread(fid, Inf, 'uint8')';
fclose(fid);

values = sscanf(char(bytes(bytes < 128)), '%f');
if isempty(values) || mod(numel(values), 3) ~= 0
    error('read_observables:format', '%s does not hold three columns of numbers', file);
end
values    = reshape(values, 3, [])';
obs.t     = values(:, 1);
obs.range = values(:, 2);
obs.rate  = values(:, 3);
end
