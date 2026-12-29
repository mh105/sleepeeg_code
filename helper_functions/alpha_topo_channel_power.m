function power = alpha_topo_channel_power(signal, Fs, band, window_params, keep)
%ALPHA_TOPO_CHANNEL_POWER Sum the time-median PSD in the selected band.
[spectrogram, ~, sfreqs] = multitaper_spectrogram_mex(signal, Fs, [0, Fs/2], ...
    [5, 9], window_params, 0, 'linear', 'unity', false, false);
assert(size(spectrogram, 2) == numel(keep), 'alpha_topo_channel_power:WindowMismatch', ...
    'The multitaper spectrum and voltage screen have different window counts.')
in_band = sfreqs >= band(1) & sfreqs <= band(2);
% Take the median over time separately at each frequency before summing.
median_spectrum = median(spectrogram(in_band, keep), 2);
power = sum(median_spectrum);
end
