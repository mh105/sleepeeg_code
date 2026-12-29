function power = alpha_topo_channel_power(signal, Fs, band, window_params, keep)
%ALPHA_TOPO_CHANNEL_POWER Sum the alpha bins on the shared time grid.
[spectrogram, ~, sfreqs] = multitaper_spectrogram_mex(signal, Fs, [0, Fs/2], ...
    [5, 9], window_params, 0, 'linear', 'unity', false, false);
assert(size(spectrogram, 2) == numel(keep), 'alpha_topo_channel_power:WindowMismatch', ...
    'The multitaper spectrum and voltage screen have different window counts.')
in_band = sfreqs >= band(1) & sfreqs <= band(2);
mean_spectrum = mean(spectrogram(in_band, keep), 2);
power = sum(mean_spectrum);
end
