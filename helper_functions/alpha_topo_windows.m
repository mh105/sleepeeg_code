function [keep, interruptions] = alpha_topo_windows(EEG, first, last, exclude_channels, window_params)
%ALPHA_TOPO_WINDOWS Select intact spectra using shared scalp voltage changes.
% FIRST and LAST are inclusive sample indices. INTERRUPTIONS contains
% [start, stop) intervals in seconds elapsed from the start of the recording.

Fs = EEG.srate;
labels = {EEG.chanlocs.labels};
voters = ~strcmpi(labels, 'EOG') & ~strcmpi(labels, 'VEOGL');
if isfield(EEG, 'refscheme')
    voters(strcmpi(labels, EEG.refscheme)) = false;
    if strcmpi(EEG.refscheme, 'left mastoid')
        voters(strcmpi(labels, 'Lm')) = false;
    end
end
% ANT supplies coordinates for the montage but leaves auxiliary rows empty.
% Accept both Cartesian and polar EEGLAB locations.
located = false(size(labels));
if isfield(EEG.chanlocs, 'X')
    located = ~cellfun(@isempty, {EEG.chanlocs.X});
end
if isfield(EEG.chanlocs, 'theta')
    located = located | ~cellfun(@isempty, {EEG.chanlocs.theta});
end
if any(located)
    voters = voters & located;
end
voters(exclude_channels) = false;
assert(any(voters), 'alpha_topo_windows:NoScalpChannels', ...
    'No scalp electrodes available to screen for shared interruptions.')
threshold = ceil(0.10 * nnz(voters));

% Use the same sample rounding and complete windows as the multitaper code.
nSamples = last - first + 1;
width = round(window_params(1) * Fs);
step = round(window_params(2) * Fs);
starts = 0:step:nSamples-width; % zero-based offsets within the selection
keep = true(size(starts));
interruptions = zeros(0, 2);
if isempty(starts)
    return
end

% Work one second at a time to bound memory on overnight recordings.
% Include a jump across a second boundary in the later second only.
edges = round((0:ceil((starts(end) + width) / Fs)) * Fs);
edges(end) = min(edges(end), nSamples);
bad = false(1, numel(edges)-1);
previous = EEG.data(voters, first);
for k = 1:numel(bad)
    x = EEG.data(voters, first+edges(k):first+edges(k+1)-1);
    excursion = max(x, [], 2) - min(x, [], 2);
    jump = max(abs(diff([previous, x], 1, 2)), [], 2);
    previous = x(:, end);
    % Count each electrode once. Voltage units are microvolts.
    bad(k) = nnz(std(x, 0, 2) < 1 | excursion > 10000 | jump > 10000) >= threshold;
end

% Reject every spectrum overlapping a bad run, including both transitions.
changes = diff([false, bad, false]);
onsets = edges(changes == 1);
offsets = edges(changes == -1);
interruptions = ([onsets(:), offsets(:)] + first - 1) / Fs;
for k = 1:numel(onsets)
    keep(starts < offsets(k) & starts + width > onsets(k)) = false;
end
end
