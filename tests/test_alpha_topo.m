function tests = test_alpha_topo
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'helper_functions')));
end

function EEG = exampleEEG(n)
EEG.srate = 100;
EEG.data = repmat([-5 5], n, 750); % 15 seconds at 100 Hz
EEG.chanlocs = struct('labels', cellstr(compose('E%d', 1:n)), 'X', 1);
EEG.refscheme = 'AR';
end

function testThresholdAndOverlap(testCase)
EEG = exampleEEG(127);
EEG.data(1:12, 601:700) = 83886; % flat, with two extreme steps
[keep, runs] = alpha_topo_windows(EEG, 1, 1500, [], [5 1]);
verifyTrue(testCase, all(keep));
verifyEmpty(testCase, runs);
EEG.data(13, 650) = 20000;
[keep, runs] = alpha_topo_windows(EEG, 1, 1500, [], [5 1]);
verifyEqual(testCase, runs, [6 7]);
verifyEqual(testCase, find(~keep), 3:7);
end

function testVoltageRulesAndBoundaryJump(testCase)
EEG = exampleEEG(10);
EEG.data(1, 201:300) = 0;                 % flat
EEG.data(2, 301:400) = linspace(-6000, 6000, 100); % range only
EEG.data(3, 901:end) = EEG.data(3, 901:end) + 20000; % jump only
[keep, runs] = alpha_topo_windows(EEG, 1, 1500, [], [5 1]);
verifyEqual(testCase, runs, [2 4; 9 10]);
verifyEqual(testCase, find(keep), [5 11]);
end

function testVotersAndManualExclusion(testCase)
EEG = exampleEEG(15);
EEG.chanlocs(1).labels = 'Z7'; % recorded on this montage
EEG.chanlocs(11).labels = 'VEOGL';
EEG.chanlocs(12).labels = 'EOG';
EEG.chanlocs(13).labels = 'Z3';
EEG.refscheme = 'Z3';
EEG.chanlocs(14).X = []; % auxiliary
EEG.data(11:15, :) = 0;
verifyTrue(testCase, all(alpha_topo_windows(EEG, 1, 1500, 15, [5 1])));
EEG.data(1, 801:900) = 0;
[~, runs] = alpha_topo_windows(EEG, 1, 1500, 15, [5 1]);
verifyEqual(testCase, runs, [8 9]); % one of ten eligible leads
end

function testSelectionAndPartialTail(testCase)
EEG = exampleEEG(10);
EEG.data(:, 1:150) = 83886; % outside the selected interval
EEG.data(1, 151:250) = 0;
EEG.data(2, 1051:1150) = 0;
EEG.data(:, 1151:end) = 0;
[keep, runs] = alpha_topo_windows(EEG, 151, 1190, [], [5 1]);
verifyEqual(testCase, runs, [1.5 2.5; 10.5 11.5]);
verifyEqual(testCase, keep, logical([0 1 1 1 1 0]));
end

function testPolarLocationsAndExactVoltageThreshold(testCase)
EEG = exampleEEG(11);
[EEG.chanlocs.X] = deal([]);
[EEG.chanlocs.theta] = deal(0);
EEG.chanlocs(11).theta = [];
EEG.data(11, :) = 0;
EEG.data(1, 601:700) = repmat([-5000 5000], 1, 50);
verifyTrue(testCase, all(alpha_topo_windows(EEG, 1, 1500, [], [5 1])));
EEG.data(1, 650) = 5001;
[~, runs] = alpha_topo_windows(EEG, 1, 1500, [], [5 1]);
verifyEqual(testCase, runs, [6 7]);
end

function testNoCompleteWindows(testCase)
EEG = exampleEEG(10);
verifyEmpty(testCase, alpha_topo_windows(EEG, 1, 499, [], [5 1]));
EEG.data(:) = 0;
EEG.event = struct('type', {});
verifyWarning(testCase, @() SleepEEG_plotAlphaTopo('test', 'sleep', '', EEG, ...
    [], 'test_sleep', tempdir), 'SleepEEG_plotAlphaTopo:NoUsableWindows');
verifyError(testCase, @() alpha_topo_windows(EEG, 1, 1500, 1:10, [5 1]), ...
    'alpha_topo_windows:NoScalpChannels');
end

function testMedianSpectrumOnSharedWindows(testCase)
% Opposing amplitude trends distinguish per-frequency medians from the
% median of total band power. The burst overlaps only rejected windows.
Fs = 100;
t = (0:1499) / Fs;
x = (1 + t) .* sin(2*pi*8.5*t) + (15 - t) .* sin(2*pi*11.5*t);
x(601:700) = 20000;
keep = true(1, 11);
keep(3:7) = false;
[S, ~, f] = multitaper_spectrogram_mex(x, Fs, [0 Fs/2], ...
    [5 9], [5 1], 0, 'linear', 'unity', false, false);
band = S(f >= 8 & f <= 12, keep);
actual = alpha_topo_channel_power(x, Fs, [8 12], [5 1], keep);
verifyEqual(testCase, actual, sum(median(band, 2)), 'RelTol', 1e-5);
verifyGreaterThan(testCase, abs(actual - median(sum(band, 1))), 1e-3);
verifyGreaterThan(testCase, abs(actual - sum(mean(band, 2))), 1e-3);
verifyError(testCase, @() alpha_topo_channel_power(x, Fs, [8 12], [5 1], keep(2:end)), ...
    'alpha_topo_channel_power:WindowMismatch');
end
