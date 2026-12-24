function out = read_ns5Channels(filename, labels)
%READ_NS5CHANNELS  Read only some channels of a .ns5, without loading the others.
%   out = read_ns5Channels(filename, labels) gives the same out.data (scaled,
%   [channels x samples]) and out.hdr as read_nsx, but only for the channels in
%   labels, e.g. {'10241','10242','10243','10244'}. Rows are in file order.
%
%   read_nsx's 'chanindx' option still loads every channel first. This reads the
%   file in pieces and keeps only the channels asked for, so memory depends on
%   how many channels you want, not how many were saved.

full = read_nsx(filename, 'readdata', false);
hdr = full.hdr;
keep = find(ismember(hdr.label, labels));
if isempty(keep)
    error('read_ns5Channels:noChannels', 'None of the requested channels (%s) are in %s', strjoin(labels(:)', ', '), filename);
end
n_chans = double(hdr.nChans);
scale = double(hdr.scale(keep));

% Samples in each block (there is more than one block if recording was paused)
n_samples = round(diff(double(hdr.timeStamps), 1, 1) * double(hdr.Fs) / 30000);
data = zeros(numel(keep), sum(n_samples));
piece = max(1, floor(50e6 / n_chans)); % samples per read, about 100 MB

fh = fopen(filename, 'rb', 'n', 'UTF-8');
closer = onCleanup(@() fclose(fh));
fseek(fh, 10, -1);
block_start = double(fread(fh, 1, 'uint32')); % size of the file header
done = 0;
for b = 1:numel(n_samples)
    fseek(fh, block_start + 9, -1); % each block starts with a 9-byte header
    left = n_samples(b);
    while left > 0
        n = min(piece, left);
        x = fread(fh, [n_chans, n], '*int16');
        if isempty(x), break; end
        got = size(x, 2);
        data(:, done + (1:got)) = bsxfun(@times, double(x(keep,:)), scale);
        done = done + got;
        left = left - got;
    end
    block_start = block_start + 9 + 2*n_chans*n_samples(b);
end
if done < size(data, 2)
    warning('read_ns5Channels:short', '%s ended early: %d of %d samples read.', filename, done, size(data, 2));
    data = data(:, 1:done);
end

hdr.nChans = numel(keep);
hdr.label = hdr.label(keep);
hdr.chanunit = hdr.chanunit(keep);
hdr.scale = hdr.scale(keep);
out.data = data;
out.hdr = hdr;
end
