function nev = read_nevCodes(filename)
%READ_NEVCODES  Read only the digital codes of a .nev, without loading the spikes.
%   nev = read_nevCodes(filename) gives the same [channel code time] rows as readNEV,
%   but only those with channel 0 (digital codes). The file is read in pieces.

fh = fopen(filename, 'rb', 'l');
if fh < 0, error('read_nevCodes:noFile', 'Could not open %s', filename); end
closer = onCleanup(@() fclose(fh));
fseek(fh, 12, -1);
header_size = double(fread(fh, 1, 'uint32'));
packet_size = double(fread(fh, 1, 'uint32'));
fread(fh, 1, 'uint32');
fs = double(fread(fh, 1, 'uint32'));

fseek(fh, header_size, -1);
piece = floor(100e6 / packet_size); % packets per read, about 100 MB
nev = {};
while true
    [x, n_bytes] = fread(fh, [packet_size, piece], '*uint8');
    n = floor(n_bytes / packet_size); % leaves out a cut-off packet at the end
    if n == 0, break; end
    x = x(:, 1:n);
    x = double(x(1:10, x(5,:) == 0 & x(6,:) == 0)); % bytes 5-6 are the channel
    time = x(1,:) + x(2,:)*2^8 + x(3,:)*2^16 + x(4,:)*2^24;
    code = x(9,:) + x(10,:)*2^8;
    nev{end+1,1} = [zeros(numel(code),1), code(:), time(:)/fs]; %#ok<AGROW>
    if n < piece, break; end
end
nev = vertcat(nev{:});
end
