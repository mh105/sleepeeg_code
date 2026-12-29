function [] = SleepEEG_plotAlphaTopo(subID, fnsuffix, project, EEG, alpha_range, fileID, outputDir)
%
% **ADSLEEPEEG_PREPROCESSING FUNCTION - PLOTALPHATOPO**
%
% - plot alpha activity by summing the median spectrum over the alpha band
% - screen for shared voltage interruptions within the selected data.
%   All electrodes use the same intact five-second windows.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% ##### Inputs:
%
%           - subID:        a string of subject identifier: e.g. "SP001".
%
%           - fnsuffix:     a string of suffix to identify a specific
%                           EEG .cnt file, usually "night1(2)_Sleep".
%
%                           ***the final file name is in the form: subID_fnsuffix.cnt***
%
%           - project:      an optional string to specify project name for
%                           path configuration.
%
%           - EEG:          data structure containing the EEG data and
%                           impedance values.
%
%           - alpha_range:  frequency range over which to plot the topoplot of
%                           alpha activity. The second entry can be used to exclude
%                           artifact electrodes.
%                           default: {[8, 12], []}
%
%           - fileID:       name of the .cnt file (no .cnt suffix).
%
%           - outputDir:    directory path to folder for dumping all
%                           analyses outputs.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
% ###### Outputs:
%
%           - no output for this function.
%
% - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

if nargin < 3
    project = '';
end

%% Command window display settings
% Beginning of command window messages.
mHead = 'SleepEEG: ';

%%
disp('----------------------------------')
disp([mHead 'SleepEEG_plotAlphaTopo()']);
disp('----------------------------------')

%% Load Data if the EEG structure is not an input
if nargin < 4
    [ dataDir, ~, fileID, outputDir ] = SleepEEG_configDir(subID, fnsuffix, false, project);
    assert(isfile(fullfile(dataDir, subID, 'set', [subID, '_', fnsuffix, '_ds500_Z3.set'])),...
        [mHead, 'Downsampled data set .set file is not available for ' fileID])
    EEG = SleepEEG_loadset(subID, fnsuffix, project);
end

assert(isa(EEG.data, 'double'), ...
    'SleepEEG_plotAlphaTopo() requires EEG.data in double precision.');

if ~exist('alpha_range', 'var') || isempty(alpha_range)
    alpha_range = {[8, 12], []};
end

exclude_channels = alpha_range{2};
alpha_range = alpha_range{1};

if ~exist('fileID', 'var')
    [ ~, ~, fileID ] = SleepEEG_configDir(subID, fnsuffix, false, project);
end

if ~exist('outputDir', 'var')
    [ ~, ~, ~, outputDir ] = SleepEEG_configDir(subID, fnsuffix, false, project);
end

%% Check if the current recording is resting state
events = EEG.event;
task_start_code_idx = find(strcmp({events.type}, '100'));
if ~isempty(task_start_code_idx)
    task_code = events(task_start_code_idx(end) + 1).type;
else
    task_code = nan; % if no task_start_code used in this recording
end

if strcmp(task_code, '101')
    % take out the resting state eyes closed data
    % find the '2' trigger index
    trigger_2_idx = find(cellfun(@(x) strcmp(x, '2'), {EEG.event.type}), 1, 'last');
    index_2 = EEG.event(trigger_2_idx).latency;
    % '3' trigger index
    trigger_3_idx = find(cellfun(@(x) strcmp(x, '3'), {EEG.event.type}), 1, 'last');
    index_3 = EEG.event(trigger_3_idx).latency;
else
    index_2 = 1;
    index_3 = size(EEG.data, 2);
end

%% Exclude shared signal interruptions on the original time grid
window_params = [5, 1]; % duration and step in seconds
[keep, interruptions] = alpha_topo_windows(EEG, index_2, index_3, exclude_channels, window_params);
fprintf('%sAlpha topography retained %d of %d windows.\n', mHead, nnz(keep), numel(keep))
for k = 1:size(interruptions, 1)
    fprintf('%sShared interruption [%.3f, %.3f) seconds from recording start.\n', ...
        mHead, interruptions(k, 1), interruptions(k, 2))
end
if ~any(keep)
    warning('SleepEEG_plotAlphaTopo:NoUsableWindows', ...
        'No intact five-second windows for %s. Alpha topoplot was not written.', fileID)
    return
end

%% MTM spectral analysis
alpha_power = nan(1, size(EEG.data, 1));
included = true(size(alpha_power));
included(exclude_channels) = false;
for ii = find(included)
    alpha_power(ii) = alpha_topo_channel_power(EEG.data(ii, index_2:index_3), ...
        EEG.srate, alpha_range, window_params, keep);
end

%% Topoplot of alpha distribution across the scalp
f = figure;
set(f, 'Units', 'inches');
set(f, 'Position', [1 1 16 10]);

subplot(1,2,1)
topoplot(alpha_power,EEG.chanlocs,'style','both','electrodes','ptsnumbers','emarker', {'.', 'k', 15, 1});
cb = colorbar;
cb.Label.String = '\muV^2/Hz';
cb.Label.FontSize = 16;
title({fileID, 'Median Alpha PSD Topoplot (Linear Scale)'}, 'Interpreter', 'none')
set(gca, 'FontSize', 16)
subplot(1,2,2)
topoplot(pow2db(alpha_power),EEG.chanlocs,'style','both','electrodes','ptsnumbers','emarker', {'.', 'k', 15, 1});
cb = colorbar;
cb.Label.String = 'dB';
cb.Label.FontSize = 16;
title({fileID, 'Median Alpha PSD Topoplot (Log Scale)'}, 'Interpreter', 'none')
set(gca, 'FontSize', 16)

saveas(gcf, fullfile(outputDir, [fileID '_Alpha_topoplot.png']))
close(f)

end
