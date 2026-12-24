function write_csv(file, header, data)
%WRITE_CSV  Write a matrix with a header line, twelve significant digits.

fid = fopen(file, 'w');
fprintf(fid, '%s\n', header);
fprintf(fid, [repmat('%.12g,', 1, size(data, 2) - 1), '%.12g\n'], data');
fclose(fid);
end
