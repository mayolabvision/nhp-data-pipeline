function [spikes_perTrial, sorting, trlAvg_frs] = parse_SortingToTbl(tbl,si_path,varargin)
%%%%%%%%%%%%%%%%%%%%%%%%%%%

p = inputParser;
addRequired(p, 'tbl', @istable);
addRequired(p, 'si_path', @ischar);
addParameter(p, 'NP_ALIGN_PULSES', [], @isnumeric);
addParameter(p, 'Fs', 30000, @isnumeric);

parse(p, tbl, si_path, varargin{:});
tbl = p.Results.tbl;
si_path = p.Results.si_path;
NP_ALIGN_PULSES = p.Results.NP_ALIGN_PULSES;
Fs = p.Results.Fs;

%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load in MATLAB table
tic
sorting = load_sortingOutputs(si_path);

spike_times_sec = double(sorting.spike_times)./Fs;
nClusters = max(sorting.spike_clusters) + 1; % cluster_id is 0-indexed (kilosort/phy); spikes_perTrial{t}{k} = cluster_id (k-1)

% With the spikes in time order, each trial is one run of neighboring spikes. Finding its first
% and last spike is much faster than checking every spike in the recording for every trial.
if ~issorted(spike_times_sec)
    [spike_times_sec, order] = sort(spike_times_sec);
    spike_clusters = sorting.spike_clusters(order);
else
    spike_clusters = sorting.spike_clusters;
end

spikes_perTrial = cell(height(tbl),1);
for t = 1:height(tbl)
    if mod(t, 100) == 0
        disp(['Trial: ', num2str(t), '/', num2str(height(tbl))]);
    end

    if isempty(NP_ALIGN_PULSES)
        rp = tbl.time_sec(t,1);
        et = tbl.time_sec(t,2);

        in_trial = spikes_between(spike_times_sec, rp, et);
        spike_units = spike_clusters(in_trial);
        spike_times = (spike_times_sec(in_trial) - rp)*1000;
    else
        np = NP_ALIGN_PULSES(t);
        rp = tbl.ALIGN_PULSE{t,1}(1);
        et =  tbl.END_TRIAL(t);

        in_trial = spikes_between(spike_times_sec, np-(rp./1000), np+((et-rp)./1000));
        spike_units = spike_clusters(in_trial);
        spike_times = ((spike_times_sec(in_trial) - np)*1000) + rp;
    end

    spikes_perTrial{t} = cellfun(@(u) spike_times(spike_units==u), num2cell((0:nClusters-1)'), 'uni', 0);
end

spike_counts = cellfun(@(w) cellfun(@(q) numel(q), w, 'uni', 1), spikes_perTrial, 'uni', 0);
unit_frs = cellfun(@(w,v) w./v, spike_counts, num2cell((tbl.END_TRIAL - tbl.START_TRIAL)./1000), 'uni', 0);
unit_frs = unit_frs(cellfun(@sum, unit_frs, 'uni', 1)>0);
trlAvg_frs = mean(vertcat(unit_frs{:}),1,'omitnan')';

end

function idx = spikes_between(times, t_start, t_end)
%SPIKES_BETWEEN  Indices of the spikes with t_start <= time <= t_end. times must be sorted.
if isnan(t_start) || isnan(t_end), idx = zeros(1,0); return; end
first = count_before(times, t_start, false) + 1;
last  = count_before(times, t_end, true);
idx = first:last;
end

function n = count_before(times, t, include_equal)
%COUNT_BEFORE  How many times are < t (or <= t), found by repeatedly halving the search range.
n = 0; high = numel(times);
while n < high
    mid = floor((n + high + 1)/2);
    if times(mid) < t || (include_equal && times(mid) == t)
        n = mid;
    else
        high = mid - 1;
    end
end
end
