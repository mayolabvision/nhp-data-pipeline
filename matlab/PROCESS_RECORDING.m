function PROCESS_RECORDING(session_name,varargin)
%PROCESS_RECORDING  Process a single recording session into a unified data table.
%
%   PROCESS_RECORDING(session_name) reads the raw electrophysiology and/or
%   behavioral data for one session, aligns/extracts trials task-by-task,
%   optionally attaches spike-sorted units (nasnet or SpikeInterface), and
%   saves a single struct (S) of unified trial tables to disk.
%
%   Examples:
%       PROCESS_RECORDING('kendra_scrappy_0136a_g0')
%
%       PROCESS_RECORDING('kendra_scrappy_0136a_g0', 'RAW_DATA_PATH',
%       '/path/to/data', 'SORTER_HASH', '149823789-ajdslkj2u')
%
% ------------------------------------------------------------------------
% INPUT
%   session_name : name of a datafolder (e.g. 'kendra_scrappy_0136a_g0'),
%                  containing ripple data (.ns5, .nev, ...) and/or folders
%                  of spikeglx imec probe data + catgt align pulses.
%
% NAME-VALUE PARAMETERS (all optional; see defaults below)
%   RAW_DATA_PATH  : root folder containing raw session data
%   OUT_DATA_PATH  : root folder where processed output gets saved
%   PROC_DATA_PATH : root folder with the neuropixel sorting outputs (default
%                    RAW_DATA_PATH)
%   NEVUTIL_PATH   : path to the nevutils toolbox (ripple nev/ns5 reading)
%   NASNET_PATH    : path to nasnet spike-sorting networks (plexon/FHC only)
%   HELPERS_PATH   : path to shared helper functions (behavior parsing, etc.)
%   SORTER_HASH    : hyphen-delimited hash string identifying a
%                    preprocess/motion/sorter run whose SpikeInterface
%                    outputs should be pulled in (empty/'None' to skip)
%   BEHAVIOR_ONLY  : true to skip all neural processing and only extract
%                    behavior (default false; turned on automatically when
%                    metadata.json has an empty probe list)
%   INCLUDE_ITI    : true to retain inter-trial-interval (ITI) rows in the
%                    output tables (default true)
%
% OUTPUT
%   Nothing is returned; a struct S (one field per task type, containing
%   unified trial tables/metadata) is saved as a .mat file under
%   OUT_DATA_PATH/session_name/tables/.
%   FHC fields start with the unit's letter: S.b_mdir2 is unit 2's second mdir
%   file. Files with no unit (behavior only) have no letter: S.mdir1.
%   To get the spikes of cluster k (FHC):
%       c = S.sorting.clusters(k,:);
%       for f = c.fields{1}, spikes = S.(f{1}).tbl.spiketimes_1(:, c.spike_col); end
%
% WORKFLOW OVERVIEW
%   1. Parse inputs and set up paths.
%   2. Load session metadata (probe type, channel labels, etc.).
%   3. Discover and chronologically order raw .ns5 files, tagging each
%      with a task name.
%   4. Loop over files: extract nev/ns5 data and build a trial table,
%      branching on probe type (neuropixel / plexon / FHC / behavior-only).
%   5. If SORTER_HASH is set, attach SpikeInterface sorting output
%      (spike times + cluster metadata) for each probe.
%   6. Merge per-task results into one struct and save to disk.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Default paths to add to the MATLAB path, setup for H2P cluster
defaultRAW_PATH   =  '/Volumes/lab_NHPdata';
defaultOUT_PATH   =  '/Volumes/lab_NHPdata-processed';
defaultNEV_PATH   =   '/Users/kendranoneman/Packages/nevutils';
defaultHELP_PATH  =  '/Users/kendranoneman/Packages/helperfunctions';

%% Parse required/optional input arguments
p = inputParser;
addRequired(p, 'session_name', @ischar);
addParameter(p, 'RAW_DATA_PATH', defaultRAW_PATH, @ischar); 
addParameter(p, 'OUT_DATA_PATH', defaultOUT_PATH, @ischar); 
addParameter(p, 'PROC_DATA_PATH', '', @ischar); 
addParameter(p, 'NEVUTIL_PATH', defaultNEV_PATH, @ischar);
addParameter(p, 'NASNET_PATH', [], @ischar); % only used for plex or FHC
addParameter(p, 'HELPERS_PATH', defaultHELP_PATH, @ischar);
addParameter(p, 'SORTER_HASH', [], @ischar);
addParameter(p, 'BEHAVIOR_ONLY', false, @islogical);
addParameter(p, 'INCLUDE_ITI', false, @islogical);

% Parse inputs
parse(p, session_name, varargin{:});
RAW_PATH       =  p.Results.RAW_DATA_PATH;
OUT_PATH       =  p.Results.OUT_DATA_PATH;
PROC_PATH      =  p.Results.PROC_DATA_PATH;
if isempty(PROC_PATH), PROC_PATH = RAW_PATH; end
NEV_PATH       =  p.Results.NEVUTIL_PATH;
NET_PATH       =  p.Results.NASNET_PATH;
HELPERS_PATH   =  p.Results.HELPERS_PATH;
SORTER_HASH    =  p.Results.SORTER_HASH;
BEHAV_ONLY     =  p.Results.BEHAVIOR_ONLY;
INCLUDE_ITI    =  p.Results.INCLUDE_ITI;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Setup: add required paths to MATLAB path, create output dir, load metadata
fprintf('\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n');

addpath(genpath(NEV_PATH));
addpath(fullfile(HELPERS_PATH,'behavior'));
addpath(genpath(fileparts(fileparts(mfilename('fullpath'))))); % repo root, one level up from this file

if ~exist(fullfile(OUT_PATH, session_name), 'dir'), mkdir(fullfile(OUT_PATH, session_name)); end

session_path = fullfile(RAW_PATH, session_name);
filePattern = fullfile(RAW_PATH, session_name, '*.ns5');

% Load session-level metadata (probe type/config, eye/diode/pupil channel labels, etc.)
S1 = struct();
[metadata, eye_chan_labels, diode_chan_label, pupil_chan_label] = parse_sessionMetadata(session_path);
S1.sess_name = metadata.sess_name;
S1.metadata = metadata;

% Behavior-only sessions (or sessions with no detected probe) skip all
% spike-sorting/neural-network paths
if BEHAV_ONLY | isempty(metadata.probe_type)
    NET_PATH = [];
    SORTER_HASH = [];
    metadata.probe_type = 'behavior';
    disp('BEHAVIOR ONLY');
end
% Also covers sessions with an empty probe list or no metadata.json
if isequal(metadata.probe_type, 'behavior'), BEHAV_ONLY = true; end

% Normalize the "no sorter" sentinel value to an empty path
if isequal(SORTER_HASH, 'None')
    SORTER_HASH = [];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parsing and ordering tasks in chronological order
[nevnames, nevpaths] = parse_and_order_tasks(filePattern);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Extracting Ripple data from nev/ns5 datafiles
% Main loop: for each chronologically-ordered .ns5 file, extract nev/ns5
% data and build a per-task trial table (tbl). Behavior differs by probe
% type (neuropixel / plexon / FHC single electrode / behavior-only), so
% each branch below handles its own alignment, spike-sorting, and
% channel-metadata logic before converting to a common table format.
tic

rip_time_start = 0; goodFlag = true; taskTypes = cell(1,length(nevnames));
prev_tempdata = struct([]);
for nevnum = 1:length(nevnames) % loop through nev files, in chronological order
    nevpath = nevpaths{nevnum};
    unit_prefix = ''; % FHC only: unit letter that starts the field name, e.g. 'a_' in S.a_mdir1

    fprintf('\n---- generating nev_out for %s ----\n', nevnames{nevnum});

    %------------------------------------- NEUROPIXELS -------------------------------------%
    % Aligns ripple (nev/ns5) trial timestamps to imec/nidq sync pulses so
    % that trials can later be mapped onto neuropixel sample indices.
    if ismember('neuropixel',metadata.probe_type)
        % Load in align/sync pulses
        if nevnum==1
            alignCodes = readmatrix(fullfile(RAW_PATH, session_name, ['catgt_',session_name], [session_name,'_tcat.nidq.bfv_8_0_9.txt']));
            alignTimes = readmatrix(fullfile(RAW_PATH, session_name, ['catgt_',session_name], [session_name,'_tcat.nidq.bft_8_0_9.txt']));
            alignTimes = alignTimes(alignCodes>0);
        end

        % Spikes come from the sorting output, so only load the eye/diode/pupil channels and digital codes
        [nev, out_ns5, ~] = extract_nevout(nevpath, 'alignPulseEnabled', true, 'ONLY_CHANNELS', [eye_chan_labels(:)', {diode_chan_label, pupil_chan_label}]);
        startAcquisition = datetime(out_ns5.hdr.timeOrigin, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss.SSS');

        [dat, dat_iti, ~, ~, ~] = format_datTrials(nev, out_ns5, 'EYE_CHAN_LABELS', eye_chan_labels, 'DIODE_CHAN_LABEL', diode_chan_label, 'PUPIL_CHAN_LABEL', pupil_chan_label);

        firstSyncPulse = startAcquisition + seconds(dat(1).trialcodes(2,3));
        ripple_pulse_timeStamps = cellfun(@(w) (firstSyncPulse + seconds(w)) - seconds(dat(1).trialcodes(2,3)), cellfun(@(q) q(2,3), {dat.trialcodes}.', 'uni', 0), 'uni', 1);     

        if nevnum == 1
            np_pulse_timeStamps = cellfun(@(w) firstSyncPulse + seconds(w), num2cell(alignTimes - alignTimes(1)), 'uni', 1);
        end

        [np_mask, ripple_mask] = match_syncPulses_RipToNP(np_pulse_timeStamps, ripple_pulse_timeStamps);
        % fprintf('\n dat has %d rows\n', numel(dat))
        % fprintf('np_mask = %d/%d, ripple_mask = %d/%d \n', sum(np_mask), length(np_mask), sum(ripple_mask), length(ripple_mask))  

        if contains(session_name, 'kendra_scrappy_0136a') 
            [dat,these_alignTimes,goodFlag] = fix_specificSessions(session_name,np_mask,ripple_mask,alignTimes,dat,goodFlag);
            INCLUDE_ITI = false;
        else
            these_alignTimes = alignTimes(np_mask);
            if sum(np_mask) < length(ripple_mask)
                dat = dat(ripple_mask);
                dat_iti = dat_iti(ripple_mask(1:end-1));
            end
        end 

        % Pulling out continuus stream of data
        [eyedata, eye_times, trial_events] = extract_eyeStream(nev, out_ns5, 'EYE_CHAN_LABELS', eye_chan_labels);
        np_win_sec = [these_alignTimes(1), these_alignTimes(1)+(numel(eye_times)/1000)] - 1;
        eye_times = eye_times + (these_alignTimes(1) - alignTimes(1));

        tbl = convert_smithDat_mayoTbl(dat, dat_iti, 'HELPERS_PATH', HELPERS_PATH, 'INCLUDE_ITI', INCLUDE_ITI);
    
    %------------------------------------- PLEXON -------------------------------------%
    % Handles multi-electrode plexon arrays; runs nasnet spike-sorting
    % (per hardware config / electrode group) when NET_PATH is set and no
    % SORTER_HASH override is given, otherwise extracts unsorted data.
    elseif ismember('plexon',metadata.probe_type)
        % Run nasnet spike-sorting per hardware config (elecA-D map to
        % contiguous 128-channel blocks) and build cluster metadata tables
        if ~isempty(NET_PATH) & isempty(SORTER_HASH)
            addpath(genpath(NET_PATH));

            [nev, out_ns5, ~] = extract_nevout(nevpath, 'SPIKE_SORT', true, 'netFolder', fullfile(NET_PATH,'networks'), 'READ_LFP', false);

            [dat, dat_iti, ~, tempdata, ~] = format_datTrials(nev, out_ns5, 'EYE_CHAN_LABELS', eye_chan_labels, 'DIODE_CHAN_LABEL', diode_chan_label, 'PUPIL_CHAN_LABEL', pupil_chan_label);

            sorting_all = [];
            for probe = 1:numel(metadata.hardware_config)
                sorting.probe_index = probe;
                % Map hardware config label to its 128-channel block
                neural_chans = electrode_group_channels(metadata.hardware_config{probe});

                [dat2, dat_iti, ~, ~, chans] = format_datTrials(nev, out_ns5, 'PREV_TEMPDATA', prev_tempdata, ...
                                'NEURAL_CHANNELS', neural_chans, 'PROBE_INDEX', probe, ...
                                'EYE_CHAN_LABELS', eye_chan_labels, 'DIODE_CHAN_LABEL', diode_chan_label, 'PUPIL_CHAN_LABEL', pupil_chan_label);

                % Build per-cluster metadata table (best channel, sort code, probe geometry, etc.)
                chans_tbl = build_nasnet_clusters_table(chans, metadata, probe);
                sorting.clusters = categoricalize_columns(chans_tbl);
                sorting_all = [sorting_all; sorting];

                fieldsToCopy = {sprintf('spiketimes_%d', probe), sprintf('netlabels_%d', probe)};
                for f = fieldsToCopy
                    [dat.(f{1})] = deal(dat2.(f{1}));
                end
            end

            if nevnum==1
                S1.sorting = sorting_all;
            end
            
            prev_tempdata = tempdata;
            tbl = convert_smithDat_mayoTbl(dat, dat_iti, 'HELPERS_PATH', HELPERS_PATH, 'INCLUDE_ITI', INCLUDE_ITI);
            tbl = removevars(tbl, 'time_sec');
        else
            % No nasnet sorting requested (or a SORTER_HASH override will
            % supply sorting later) - just extract unsorted trial data,
            % accumulating a running time offset across files
            [nev, out_ns5, ~] = extract_nevout(nevpath, 'SPIKE_SORT', false);

            [dat, dat_iti, ~, tempdata, ~] = format_datTrials(nev, out_ns5, 'PREV_TEMPDATA', prev_tempdata, ...
                            'EYE_CHAN_LABELS', eye_chan_labels, 'DIODE_CHAN_LABEL', diode_chan_label, 'PUPIL_CHAN_LABEL', pupil_chan_label);

            prev_tempdata = tempdata;
            tbl = convert_smithDat_mayoTbl(dat, dat_iti, 'HELPERS_PATH', HELPERS_PATH, 'INCLUDE_ITI', INCLUDE_ITI);
            tbl.time_sec = tbl.time_sec+rip_time_start;
            rip_time_start = rip_time_start + double(out_ns5.hdr.nSamples/out_ns5.hdr.Fs);
       end
      
    %------------------------------------- FHC SINGLE ELECTRODE -------------------------------------%
    % Single-electrode FHC recordings; each file corresponds to one unit,
    % so channel/cluster metadata accumulates across files and is
    % finalized once the last file has been processed.
    elseif ismember('fhc',metadata.probe_type)
        addpath(genpath(NET_PATH));

        % Unit recorded in this file, from its name; empty = behavior only (no neuron)
        [~, fname, ~] = fileparts(nevpath);   % e.g. 'kendra_scrappy_0066a_mdir1'
        if nevnum==1, fhc_depths = metadata.probe_depth_mm; end
        [unitNum, unitDepth, fhc_depths] = parse_fhc_unit(fname, fhc_depths);
        if isempty(unitNum)
            fprintf('No unit letter or number in %s: treating it as behavior only\n', fname);
            [nev, out_ns5, ~] = extract_nevout(nevpath);
        else
            fprintf('%s: unit %d, depth %g mm\n', fname, unitNum, unitDepth);
            unit_prefix = fhc_unit_prefix(unitNum);
            [nev, out_ns5, ~] = extract_nevout(nevpath, 'SPIKE_SORT', true, 'KEEP_SORT_CODES', true, 'netFolder', fullfile(NET_PATH,'networks'));
        end

        % Hardware config encodes electrode group + channel (e.g. 'elecA_12');
        % map that to an absolute neural channel index
        hw_config = metadata.hardware_config{1};
        parts = strsplit(hw_config, '_');
        this_hw = parts{1};
        this_chan = str2double(parts{2});
        neural_chan = electrode_group_offset(this_hw) + this_chan;
        if isempty(unitNum), neural_chan = []; end

        [dat, dat_iti, ~, tempdata, chans] = format_datTrials(nev, out_ns5, 'PREV_TEMPDATA', prev_tempdata, ...
                                              'NEURAL_CHANNELS', neural_chan, 'EYE_CHAN_LABELS', eye_chan_labels, ...
                                              'DIODE_CHAN_LABEL', diode_chan_label, 'PUPIL_CHAN_LABEL', pupil_chan_label);
        
        prev_tempdata = tempdata;

        probe = 1;
        if nevnum==1
            sorting.probe_index = probe;
            S1.sorting = sorting;
            chans_tbl_all = [];
        end

        if ~isempty(unitNum)
            chans_tbl = build_fhc_clusters_row(unitNum, unitDepth, chans, metadata, probe);
            chans_tbl_all = [chans_tbl_all; chans_tbl];
        end
 
        % On the last file, deduplicate and finalize the accumulated
        % per-unit cluster metadata table into S1.sorting.clusters
        if nevnum==length(nevnames) && ~isempty(chans_tbl_all)
            S1.sorting.clusters = finalize_fhc_clusters_table(chans_tbl_all);
        end

        tbl = convert_smithDat_mayoTbl(dat, dat_iti, 'HELPERS_PATH', HELPERS_PATH, 'INCLUDE_ITI', INCLUDE_ITI);
        tbl = removevars(tbl, 'time_sec');

    %------------------------------------- BEHAVIOR ONLY -------------------------------------%
    % No probe/neural data available (or BEHAVIOR_ONLY was requested);
    % extract behavior-only trial data with no spike-sorting.
    else
        if BEHAV_ONLY
            % Only load the eye/diode/pupil channels and digital codes, to save memory
            [nev, out_ns5, ~] = extract_nevout(nevpath, 'ONLY_CHANNELS', [eye_chan_labels(:)', {diode_chan_label, pupil_chan_label}]);
        else
            [nev, out_ns5, ~] = extract_nevout(nevpath);
        end
        if ~isempty(nev)
            [dat, dat_iti, ~, ~, ~] = format_datTrials(nev, out_ns5, 'EYE_CHAN_LABELS', eye_chan_labels, 'DIODE_CHAN_LABEL', diode_chan_label, 'PUPIL_CHAN_LABEL', pupil_chan_label);
            tbl = convert_smithDat_mayoTbl(dat, dat_iti, 'HELPERS_PATH', HELPERS_PATH, 'INCLUDE_ITI', INCLUDE_ITI);
            tbl = removevars(tbl, 'time_sec');
        else
            dat = []; tbl = [];
        end
    end

    %------------------------------------- TASK-SPECIFIC ADDITIONS -------------------------------------%
    % Skip files with no trials. Without this, the empty results would be saved over the previous file's field
    if isempty(tbl)
        warning('PROCESS_RECORDING:noTrials', 'No events or trials found in %s: skipping this file.', nevnames{nevnum});
        continue
    end

    % Extras/changes based on xmlName
    if ~isempty(tbl)
        [tbl,this_task] = handle_taskSpecifics(tbl);
        taskTypes{nevnum} = strrep(this_task, '-', '_'); % as in the field name, e.g. 'mdir_fstm'
        this_task = uniqueTaskFieldName(S1, [unit_prefix, this_task]);
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Extracting sorting data from SpikeInterface outputs (e.g., kilosort)
    % When SORTER_HASH is provided, attach externally-computed spike sorting
    % (per probe) to the current task's trial table, converting sorted spike
    % times into per-trial cell arrays and building/loading cluster metadata.
    if SORTER_HASH
        sorting_all = []; 
        spike_times = cell(numel(metadata.probe_type),1);
        for probe = 1:numel(metadata.probe_type)

            % Neuropixel sorting is in PROC_PATH, plexon sorting is next to the raw data
            if isequal(metadata.probe_type{probe},'neuropixel')
                sort_root = PROC_PATH;
            else
                sort_root = RAW_PATH;
            end
            si_path = fullfile(sort_root, session_name, [session_name, '_', metadata.hardware_config{probe}], 'sorting', SORTER_HASH);
            %si_path = fullfile(OUT_PATH, session_name, [session_name, '_', metadata.hardware_config{probe}], 'sorting', SORTER_HASH);

            if isequal(metadata.probe_type{probe},'plexon')
                ripple_info = loadMetadataJSON(fullfile(RAW_PATH, session_name, [session_name, '_', metadata.hardware_config{probe}], 'ripple_info.json'));

                % Pull out SpikeInterface sorting outputs
                [spikes_perTrial, sorting, ~] = parse_SortingToTbl(tbl, fullfile(si_path, 'sorter_output'), 'Fs', ripple_info.Fs);

            elseif isequal(metadata.probe_type{probe},'neuropixel')
                lfp_meta = readMetaFile(fullfile(RAW_PATH, session_name, [session_name, '_', metadata.hardware_config{probe}], [session_name, '_t0.', metadata.hardware_config{probe}, '.lf.meta']));
                ap_meta = readMetaFile(fullfile(RAW_PATH, session_name, [session_name, '_', metadata.hardware_config{probe}], [session_name, '_t0.', metadata.hardware_config{probe}, '.ap.meta']));

                lfp_fs = lfp_meta.imSampRate;

                % Reconstruct per-trial start/end times (in seconds and LFP
                % samples) from the neuropixel sync pulses for this probe
                if INCLUDE_ITI
                    new_alignTimes = repelem(these_alignTimes, 2); new_alignTimes(end) = [];
                else
                    new_alignTimes = these_alignTimes;
                end
                
                trial_starts_sec = cellfun(@(q,v) q-(v(1)./1000), num2cell(new_alignTimes), tbl.ALIGN_PULSE, 'uni', 1);
                trial_ends_sec = trial_starts_sec + (tbl.time_sec(:,2)-tbl.time_sec(:,1));
    
                trial_starts_lfp_samp = floor(trial_starts_sec * lfp_fs);
                trial_ends_lfp_samp = ceil(trial_ends_sec * lfp_fs);
    
                tbl.imec_sec = [trial_starts_sec trial_ends_sec];
                tbl.imecLFP_samp = [trial_starts_lfp_samp trial_ends_lfp_samp];

                % Pull out SpikeInterface sorting outputs
                [spikes_perTrial,sorting,~] = parse_SortingToTbl(tbl, fullfile(si_path,'sorter_output'), 'NP_ALIGN_PULSES', new_alignTimes, 'Fs', ap_meta.imSampRate);

                % Continuous spikes to match eyedata stream
                sptimes = extract_spikesInWindow(fullfile(si_path,'sorter_output'), np_win_sec, 'Fs', 30000);
                spike_times{probe} = cellfun(@(q) q + (these_alignTimes(1) - alignTimes(1)), sptimes, 'uni', 0);
            end

            tbl.(sprintf('spiketimes_%d',probe)) = spikes_perTrial;  

            % Cluster metadata is only assembled once (on the first file),
            % since it is shared across all tasks/files for this probe
            if nevnum==1
                sorting.probe_index = probe;
                if isequal(metadata.probe_type{probe},'neuropixel')
                    sorting.ap_meta = ap_meta;
                    sorting.lfp_meta = lfp_meta; 
                end
                fields = fieldnames(sorting);
                fields(strcmp(fields, 'probe_index')) = [];
                sorting = orderfields(sorting, ['probe_index'; fields]);

                % Prefer precomputed quality metrics if available, else build minimal cluster metadata
                if isfile(fullfile(si_path,'quality_metrics','cluster_metrics.csv'))
                    metrics = parse_clusterMetrics(si_path);
                    sorting.clusters = [metrics removevars(sorting.clusters, 'cluster_id')];
                else
                    sorting.clusters = build_default_probe_clusters(sorting.clusters, metadata, probe);
                end
                sorting.clusters.probe_index = repmat(probe,height(sorting.clusters),1);
                sorting.clusters = movevars(sorting.clusters,{'probe_index'},'After','sess_name');
                sorting.clusters = categoricalize_columns(sorting.clusters);

                % motion_path = fullfile(RAW_PATH, session_name, [session_name, '_', metadata.hardware_config{probe}], 'preprocess', preprocess_hash, pp_hash, motion_hash);

                sorting_all = [sorting_all; sorting];
            end
        end

        if nevnum==1
            jsonStr = fileread(fullfile(si_path,'params.json'));
            protocolStruct = jsondecode(jsonStr);
            S1.protocol = protocolStruct;
            S1.sorting = sorting_all;
        end

    end

    % Store this file's results into S1, keyed by task name: task
    % parameters (merged across trials), the ns5 header, raw dat struct,
    % and the final trial table
    if ~isempty(tbl)
        % merged_struct = merge_taskParams(tbl);
        S1.(this_task).params = dat(1).params.block;
    end
    S1.(this_task).file_name = nevnames{nevnum};
    if ~isempty(unit_prefix)
        S1.(this_task).unit_id = unitNum; % matches unit_id in S.sorting.clusters
        S1.(this_task).unit_depth_mm = unitDepth;
    end
    S1.(this_task).hdr = out_ns5.hdr;

    S1.(this_task).dat = dat;
    S1.(this_task).tbl = tbl;

    if ismember('neuropixel',metadata.probe_type)
        S1.(this_task).eyedata = eyedata;
        S1.(this_task).eye_times = eye_times;
        S1.(this_task).trial_events = trial_events;
        S1.(this_task).spike_times = spike_times;
    end


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Final steps and saving table
% Merge all per-task tables/metadata in S1 into a single unified struct S,
% then save it with a filename that reflects which sorting (if any) was used:
%   <session>-<short_sorter_id>.mat  when SORTER_HASH is set
%   <session>-nasnet.mat             when NET_PATH (nasnet) sorting was used
%   <session>.mat                    otherwise (unsorted / behavior-only)
% When INCLUDE_ITI is true, '-wITIs' is added before .mat in all three.
if any(strcmp(metadata.probe_type, 'fhc')) && isfield(S1.sorting, 'clusters')
    S1 = link_fhc_clusters(S1);
end
taskTypes = taskTypes(~cellfun(@isempty, taskTypes)); % skipped files have no task
S = unify_taskTables(S1,unique(taskTypes));

if ~exist(fullfile(OUT_PATH, session_name, 'tables'), 'dir'), mkdir(fullfile(OUT_PATH, session_name, 'tables')); end

iti_suffix = '';
if INCLUDE_ITI, iti_suffix = '-wITIs'; end

if SORTER_HASH
    short_id = shorten_sorter_path(SORTER_HASH, fullfile(OUT_PATH, session_name, 'tables'));
    save(fullfile(OUT_PATH, session_name, 'tables', sprintf('%s-%s%s.mat', session_name, short_id, iti_suffix)), 'S', '-v7.3');
else
    if NET_PATH
        save(fullfile(OUT_PATH,session_name,'tables',sprintf('%s-nasnet%s.mat',session_name,iti_suffix)), 'S', '-v7.3');
    else
        save(fullfile(OUT_PATH,session_name,'tables',sprintf('%s%s.mat',session_name,iti_suffix)), 'S', '-v7.3');
    end
end

tc = toc;
fprintf('\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n');
fprintf(sprintf('Total elapsed time was %2.2f minutes',tc/60))
fprintf('\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n');

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [nevnames, nevpaths] = parse_and_order_tasks(filePattern)
%PARSE_AND_ORDER_TASKS  Discover .ns5 files, sort chronologically, and tag each with a task name.
%   [nevnames, nevpaths, tasks, taskTypes] = parse_and_order_tasks(filePattern)
%
%   INPUT
%     filePattern : dir()-style glob for the session's .ns5 files
%
%   OUTPUT
%     nevnames  : file names without extension, in chronological order
%     nevpaths  : full paths to each file, same order as nevnames
%     tasks     : per-file task tag (e.g. 'fstm01', 'unit03', or 'unknown')
%     taskTypes : unique task types across all files (e.g. 'fstm', 'unit')

% Create the search pattern to find files that start with 'filename' and end with '.ns5'
raw_files = dir(filePattern);
raw_filenames = {raw_files.name}.';
nevnames = cellfun(@(q) q(1:end-4), raw_filenames, 'uni', 0);
raw_filepaths = arrayfun(@(x) fullfile(x.folder, x.name), raw_files, 'uni', 0);

% Each recording needs both a .ns5 and a .nev: skip any that only has one of them
has_nev = cellfun(@(q) isfile([q(1:end-4), '.nev']), raw_filepaths);
for i = find(~has_nev(:))'
    warning('PROCESS_RECORDING:noNev', 'Skipping %s: it has a .ns5 but no .nev.', nevnames{i});
end
nev_files = dir([filePattern(1:end-4), '.nev']);
for i = 1:numel(nev_files)
    if ~isfile(fullfile(nev_files(i).folder, [nev_files(i).name(1:end-4), '.ns5']))
        warning('PROCESS_RECORDING:noNs5', 'Skipping %s: it has a .nev but no .ns5.', nev_files(i).name(1:end-4));
    end
end
nevnames = nevnames(has_nev);
raw_filepaths = raw_filepaths(has_nev);
if isempty(nevnames)
    error('PROCESS_RECORDING:noFiles', 'No recordings with both a .ns5 and a .nev found in %s', fileparts(filePattern));
end

% Sort files chronologically by their recording start time (not filename)
nsx_hdrs = cellfun(@(q) read_nsx(q,'readdata',false), raw_filepaths, 'uni', 0);
recording_times = cellfun(@(l) l.hdr.timeOrigin, nsx_hdrs, 'uni', 0);
% Compare as dates, not text (as text, '01-Dec' sorts before '30-Nov')
recording_times = datetime(recording_times, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss.SSS');
[~,idx] = sort(recording_times);
nevnames = nevnames(idx);
nevpaths = raw_filepaths(idx);

% Define possible task keywords
% task_keywords = handle_taskSpecifics();
% 
% % Tag each .ns5 file with a task name by matching against known task
% % keywords (e.g. 'fstm01', 'unit03'); files that match nothing are 'unknown'
% tasks = cell(size(nevnames));
% for i = 1:numel(nevnames)
%     tasks{i} = match_task_keyword(nevnames{i}, task_keywords);
% end
% 
% % Reduce tagged task names (e.g. 'fstm01', 'mdir-purs1') down to their task
% % type (e.g. 'fstm', 'mdir-purs') by stripping the trailing digits
% taskTypes = unique(cellfun(@(q) regexprep(q, '\d+$', ''), tasks, 'uni', 0));
% disp(tasks)

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fieldName = uniqueTaskFieldName(S, nickname)
%UNIQUETASKFIELDNAME  Append the next available integer suffix to nickname
%   so it doesn't collide with an existing field of S. The first file for
%   a given nickname (e.g. 'rfmp') always gets '1'; on later files sharing
%   that nickname, this finds whatever numbered fields already exist
%   (rfmp1, rfmp2, ...) and picks max+1.
%   Struct field names must be valid MATLAB identifiers, so any
%   non-identifier characters in nickname (e.g. the '-' in a multi-task
%   nickname like 'mdir-purs') are replaced with '_' first.
nickname = regexprep(nickname, '[^a-zA-Z0-9_]', '_');
existing = fieldnames(S);
pat = ['^' regexptranslate('escape', nickname) '(\d+)$'];
maxNum = 0;
for i = 1:numel(existing)
    tok = regexp(existing{i}, pat, 'tokens', 'once');
    if ~isempty(tok)
        maxNum = max(maxNum, str2double(tok{1}));
    end
end
fieldName = sprintf('%s%d', nickname, maxNum + 1);
end

function task = match_task_keyword(name, task_keywords)
%MATCH_TASK_KEYWORD  Return the task token (keyword + trailing/hyphenated chars)
%   that starts earliest in name, or 'unknown'. Filenames can chain multiple
%   task keywords with a hyphen (e.g. 'mdir-purs1'), so keywords are not
%   checked in list order -- the leftmost match in the name wins, and the
%   match is allowed to span hyphens so the full compound token is kept.
task = 'unknown';
best_start = Inf;
for j = 1:numel(task_keywords)
    pattern = [task_keywords{j}, '[\w-]*'];
    [start_idx, match] = regexp(name, pattern, 'start', 'match', 'once');
    if ~isempty(match) && start_idx < best_start
        best_start = start_idx;
        task = match;
    end
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function neural_chans = electrode_group_channels(hw_label)
%ELECTRODE_GROUP_CHANNELS  Map a plexon hardware-config label ('elecA'-'elecD') to its channel block.
if isequal(hw_label,"elecA")
    neural_chans = 1:128;
elseif isequal(hw_label,"elecB")
    neural_chans = 129:256;
elseif isequal(hw_label,"elecC")
    neural_chans = 257:384;
elseif isequal(hw_label,"elecD")
    neural_chans = 385:513;
end
end

function offset = electrode_group_offset(hw_label)
%ELECTRODE_GROUP_OFFSET  Map an FHC hardware-config group label ('elecA'-'elecD') to its channel offset.
if isequal(hw_label,"elecA")
    offset = 0;
elseif isequal(hw_label,"elecB")
    offset = 128;
elseif isequal(hw_label,"elecC")
    offset = 256;
elseif isequal(hw_label,"elecD")
    offset = 384;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tbl = categoricalize_columns(tbl)
%CATEGORICALIZE_COLUMNS  Convert any char/cellstr columns of tbl to categorical, in place.
vars = tbl.Properties.VariableNames;
for v = vars
    col = tbl.(v{1});
    if ischar(col) || (iscell(col) && all(cellfun(@ischar, col)))
        tbl.(v{1}) = categorical(string(col));
    end
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function chans_tbl = build_nasnet_clusters_table(chans, metadata, probe)
%BUILD_NASNET_CLUSTERS_TABLE  Build per-cluster metadata table for one nasnet-sorted plexon probe.
chans_tbl = table(repmat(metadata.sess_name, size(chans,1), 1), 'VariableNames', {'sess_name'});
chans_tbl.probe_index = repmat(probe, height(chans_tbl), 1);
chans_tbl.cluster_id = (1:height(chans_tbl))'-1;
chans_tbl.best_channel = chans(:,1);
chans_tbl.sort_code = chans(:,2);
chans_tbl.probe_label = repmat(metadata.probe_label{probe}, height(chans_tbl), 1);
chans_tbl.probe_type = repmat(metadata.probe_type{probe}, height(chans_tbl), 1);
chans_tbl.probe_config = repmat(metadata.probe_config{probe}, height(chans_tbl), 1);
chans_tbl.hardware_config = repmat(metadata.hardware_config{probe}, height(chans_tbl), 1);
chans_tbl.probe_depth_mm = repmat(metadata.probe_depth_mm(probe), height(chans_tbl), 1);
chans_tbl.probe_gridHole = repmat(metadata.probe_gridHole(probe), height(chans_tbl), 1);
end

function [unitNum, unitDepth, depths] = parse_fhc_unit(fname, depths)
%PARSE_FHC_UNIT  Get the unit number and depth (mm) of an FHC file from its name.
%   'ani_scrappy_0183b_mdir1'         -> unit 2 (a=1, b=2, ...), 2nd depth in metadata
%   'sv02ofluA7000_unit011265650543'  -> 7 mm (7000 um); the unit is that depth's position
%                                        in metadata (the number after 'unit' is ignored)
%   'blah_unit03'                     -> unit 3, 3rd depth in metadata
%   'ani_scrappy_0183_rfmp1'          -> [] (behavior only, no neuron)
%   depths : depths (mm) in the order listed in metadata.json. A depth that is only in a
%            file name is added to the end, so pass the output back in for the next file.
unitDepth = NaN;
tok = regexpi(fname, 'unit_?(\d+)', 'tokens', 'once');
if ~isempty(tok)
    um = regexpi(fname, '[a-z](\d{3,5})_unit', 'tokens', 'once'); % depth in microns, e.g. 'A7000_unit'
    if ~isempty(um)
        unitDepth = str2double(um{1})/1000;
        [offBy, unitNum] = min(abs(depths(:) - unitDepth));
        if isempty(unitNum) || offBy >= 0.005 % not listed (allowing for rounding): add as a new unit
            warning('PROCESS_RECORDING:depthMismatch', ...
                '%s was recorded at %g mm, which is not in metadata.json. Adding it as a new unit.', fname, unitDepth);
            depths = [depths(:); unitDepth];
            unitNum = numel(depths);
        end
        unitDepth = depths(unitNum);
        return;
    end
    unitNum = str2double(tok{1});
    % A session with one depth has only one place this unit can be from
    if numel(depths) == 1, unitDepth = depths(1); end
else
    tok = regexpi(fname, '_\d+([a-z])_', 'tokens', 'once');
    if isempty(tok), unitNum = []; return; end
    unitNum = double(lower(tok{1})) - double('a') + 1;
end
if unitNum >= 1 && unitNum <= numel(depths)
    unitDepth = depths(unitNum);
end
if isnan(unitDepth)
    warning('PROCESS_RECORDING:noUnitDepth', ...
        '%s is unit %d, but metadata.json has %d depth(s): probe_depth_mm set to NaN.', fname, unitNum, numel(depths));
end
end

function prefix = fhc_unit_prefix(unitNum)
%FHC_UNIT_PREFIX  Unit 1 -> 'a_', 2 -> 'b_', ... 26 -> 'z_', then 'unit27_' and so on.
if unitNum >= 1 && unitNum <= 26
    prefix = [char('a' + unitNum - 1), '_'];
else
    prefix = sprintf('unit%d_', unitNum);
end
end

function chans_tbl = build_fhc_clusters_row(unitNum, unitDepth, chans, metadata, probe)
%BUILD_FHC_CLUSTERS_ROW  Build one file's per-unit cluster metadata row(s) for an FHC probe.
if size(chans,1) == 1
    chans_tbl = table({metadata.sess_name}, 'VariableNames', {'sess_name'});
else
    chans_tbl = table(repmat(metadata.sess_name, size(chans,1), 1), 'VariableNames', {'sess_name'});
end

chans_tbl.sess_name = categorical(string(chans_tbl.sess_name));
chans_tbl.probe_index = repmat(probe, height(chans_tbl), 1);
chans_tbl.unit_id = repmat(unitNum, height(chans_tbl), 1);
chans_tbl.best_channel = chans(:,1);
chans_tbl.sort_code = chans(:,2);
chans_tbl.probe_depth_mm = repmat(unitDepth, height(chans_tbl), 1);
chans_tbl.probe_label = repmat(metadata.probe_label{probe}, height(chans_tbl), 1);
chans_tbl.probe_type = repmat(metadata.probe_type{probe}, height(chans_tbl), 1);
chans_tbl.probe_config = repmat(metadata.probe_config{probe}, height(chans_tbl), 1);
chans_tbl.hardware_config = repmat(metadata.hardware_config{probe}, height(chans_tbl), 1);
grid_hole = strjoin(cellstr(metadata.probe_gridHole{probe}), ','); % several holes -> 'a1,m1'
chans_tbl.probe_gridHole = repmat(grid_hole, height(chans_tbl), 1);
end

function chans_tbl_all = finalize_fhc_clusters_table(chans_tbl_all)
%FINALIZE_FHC_CLUSTERS_TABLE  Deduplicate rows, assign cluster ids, and categoricalize the accumulated FHC cluster table.
% Compare ids only: a NaN depth never equals another NaN, so it would leave duplicates
[~, keep] = unique(chans_tbl_all(:, {'unit_id','best_channel','sort_code'}), 'rows');
chans_tbl_all = chans_tbl_all(keep, :);
chans_tbl_all.cluster_id = (1:height(chans_tbl_all))'-1;
chans_tbl_all = movevars(chans_tbl_all,{'cluster_id'},'After','probe_index');
chans_tbl_all = categoricalize_columns(chans_tbl_all);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function S = link_fhc_clusters(S)
%LINK_FHC_CLUSTERS  Make S.sorting.clusters index the right fields and spike columns.
%   Adds to S.sorting.clusters:
%     fields    : names of the fields of S recorded from this unit, e.g. {'a_mdir1','a_oflu1'}
%     spike_col : column of spiketimes_1 / netlabels_1 with this cluster's spikes
%   A file only has columns for the sort codes found in it, so the same column could be
%   a different code in another file. Here column = sort_code + 1 in every file, and
%   codes a file doesn't have are left empty.
clusters = S.sorting.clusters;
names = fieldnames(S);
names = names(cellfun(@(f) isfield(S.(f), 'unit_id'), names));
n_cols = max(clusters.sort_code) + 1;

for i = 1:numel(names)
    codes = S.(names{i}).dat(1).channels(:,2); % sort code of each column, in this file
    for v = {'spiketimes_1', 'netlabels_1'}
        old = S.(names{i}).tbl.(v{1});
        new = cell(size(old,1), n_cols);
        if ~isempty(codes)
            if all(cellfun(@iscell, old(:))), old = vertcat(old{:}); end
            new(:, codes+1) = old;
        end
        S.(names{i}).tbl.(v{1}) = new;
    end
end

unit_ids = cellfun(@(f) S.(f).unit_id, names);
clusters.fields = arrayfun(@(u) names(unit_ids == u)', clusters.unit_id, 'uni', 0);
clusters.spike_col = clusters.sort_code + 1;
S.sorting.clusters = clusters;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function clusters = build_default_probe_clusters(clusters, metadata, probe)
%BUILD_DEFAULT_PROBE_CLUSTERS  Fill in session/probe metadata columns when no quality-metrics CSV is available.
clusters.sess_name = repmat(metadata.sess_name,height(clusters),1);
clusters.monkey = repmat(metadata.monkey,height(clusters),1);
clusters.experimenter = repmat(metadata.experimenter,height(clusters),1);
clusters.probe_id = repmat(probe-1,height(clusters),1);
clusters.probe_index = repmat(probe,height(clusters),1);
clusters.probe_label = repmat(metadata.probe_label{probe},height(clusters),1);
clusters.probe_type = repmat(metadata.probe_type{probe},height(clusters),1);
clusters.probe_config = repmat(metadata.probe_config{probe},height(clusters),1);
clusters.hardware_config = repmat(metadata.hardware_config{probe},height(clusters),1);
clusters.probe_depth_mm = repmat(metadata.probe_depth_mm(probe),height(clusters),1);
clusters.probe_gridHole = repmat(metadata.probe_gridHole(probe),height(clusters),1);
end
