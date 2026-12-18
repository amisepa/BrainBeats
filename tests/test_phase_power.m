function PP = test_phase_power
% TEST_PHASE_POWER - Phase reset or added evoked response (bb_phase_power) on
% simulated contacts with a known mechanism, and the heart channels that
% iEEGLAB keeps aside (bb_add_heart).
%
% Simulated data (not recordings): heartbeats every 800 +/- 50 ms for 400 s at
% 256 Hz, and 6 contacts of noise (AR(1), SD 1) with an ongoing 6-Hz rhythm
% (amplitude 1.5) whose phase drifts at random:
%   R1, R2  phase reset: at each heartbeat the rhythm restarts at the same
%           phase (its amplitude does not change)
%   A1      additive: a 6-Hz wave (Gaussian envelope at 200 ms, SD 80 ms,
%           amplitude 2.5) added at each heartbeat, the rhythm untouched
%   N1-N3   nothing locked to the heartbeat
% Checks:
%   1. R1, R2 and A1 are phase-locked (family-wise), N1-N3 are not;
%   2. R1 and R2 are 'phase reset' (total power unchanged, non-locked power
%      down), reset index near 1;
%   3. A1 is 'additive evoked' (total power up by about the evoked gain),
%      reset index near 0;
%   4. the report and the figure data are filled;
%   5. bb_add_heart: an ECG kept aside at 1024 Hz comes back at the data's
%      256 Hz with its type, once; cut data are refused.
% Errors on the first failed check. Compute only (no figure); returns the
% result, which make_readme_figures draws (labelled as simulated).
%
% Copyright (C) - Cedric Cannard, 2026

bb = fileparts(fileparts(mfilename('fullpath')));
if ~exist('pop_loadset','file'), eeglab; close; end
addpath(bb, fullfile(bb,'functions'));

fs = 256; dur = 400; n = dur*fs; f0 = 6;
rs = RandStream('twister','Seed',11);
ibi = round((0.8 + 0.05*randn(rs, ceil(dur/0.6), 1)) * fs);
beats = cumsum([fs; ibi]); beats = beats(beats < n - fs);
t = (0:n-1)/fs;

% ongoing rhythm with a random phase drift; reset version restarts at each beat
drift = @() cumsum(2*pi*f0/fs + 0.02*randn(rs, 1, n));
onReset = false(1, n); onReset(beats) = true;
X = zeros(6, n);
for c = 1:6
    ph = drift();
    if c <= 2                                   % phase reset at each heartbeat
        seg = cumsum(onReset);                  % beat index of each sample
        first = zeros(1, n); first(beats) = ph(beats);
        ph0 = first(beats(max(seg,1)));         % drift value at the last beat
        ph = ph - ph0 .* (seg > 0);             % phase 0 at each beat, drift after it
    end
    X(c,:) = 1.5*cos(ph) + filter(1, [1 -0.9], randn(rs, 1, n)) * sqrt(1 - 0.81);
end
for b = beats(:)'                               % A1: added 6-Hz wave
    k = b + (0:round(0.6*fs));
    tt = (k - b)/fs;
    X(3,k) = X(3,k) + 2.5*exp(-(tt - 0.2).^2/(2*0.08^2)) .* cos(2*pi*f0*(tt - 0.2));
end
labels = {'R1' 'R2' 'A1' 'N1' 'N2' 'N3'};

% 1-4. measures, surrogates and the test
opts = struct('freqs', 4:8, 'nSurr', 100, 'band', [4 8], 'tstep', 10);
[tf, surr] = compute_hep_tf(X, fs, beats, [-300 600], opts);
tf.channels = labels;
assert(isfield(surr,'band') && isequal(size(surr.band.power), [6 numel(tf.times) 100]), 'surr.band missing or wrong size')
PP = bb_phase_power(tf, surr, struct('window', [100 300]));
assert(isequal(PP.locked(:)', [true true true false false false]), 'Phase locking: expected R1, R2, A1 only, got %s', ...
    strjoin(labels(PP.locked), ' '))
assert(all(strcmp(PP.class(1:2), 'phase reset')), 'R1/R2 classed %s, %s', PP.class{1:2})
assert(all(PP.reset_index(1:2) > 0.6), 'R1/R2 reset index %.2f %.2f', PP.reset_index(1:2))
assert(strcmp(PP.class{3}, 'additive evoked'), 'A1 classed %s', PP.class{3})
assert(abs(PP.reset_index(3)) < 0.4, 'A1 reset index %.2f', PP.reset_index(3))
assert(all(ismember(PP.class(4:6), {'none' 'power only'})), 'Noise contacts classed %s', strjoin(PP.class(4:6), ', '))
assert(iscellstr(PP.report) && numel(PP.report) > 5 && any(contains(PP.report, '3 of 6 contacts')), 'Report')
assert(numel(PP.example.ppc) == numel(tf.times) && isequal(size(PP.example.ppc_null), [2 numel(tf.times)]), 'Example time courses')
fprintf('test_phase_power: classes %s; reset index %s.\n', strjoin(PP.class', ', '), mat2str(PP.reset_index', 2));

% 5. heart channels kept aside by iEEGLAB
E = eeg_emptyset(); E.data = single(X); E.nbchan = 6; E.pnts = n; E.trials = 1; E.srate = fs; E.xmin = 0;
E.chanlocs = struct('labels', labels, 'type', repmat({'SEEG'}, 1, 6));
E = eeg_checkset(E);
ecg = sin(2*pi*1.2*(0:4*n-1)/(4*fs));            % 1024 Hz
E.ieeglab = struct('heart', struct('labels', {{'EKG1'}}, 'types', {{'ECG'}}, 'data', single(ecg), 'srate', 4*fs, 'pnts', 4*n));
A = bb_add_heart(E);
assert(A.nbchan == 7 && strcmp(A.chanlocs(7).labels, 'EKG1') && strcmp(A.chanlocs(7).type, 'ECG'), 'bb_add_heart channel')
assert(~isfield(A.ieeglab, 'heart'), 'bb_add_heart: heart left in EEG.ieeglab')
r = corrcoef(double(A.data(7, fs:end-fs)), sin(2*pi*1.2*t(fs:end-fs)));
assert(r(1,2) > 0.999, 'bb_add_heart: resampled ECG r = %.4f', r(1,2))
assert(isequal(bb_add_heart(A), A), 'bb_add_heart twice')
C = E; C.data = C.data(:, 1:end-fs); C.pnts = size(C.data, 2);
try
    bb_add_heart(C); error('BrainBeats:test', 'cut data accepted')
catch ME
    assert(strcmp(ME.identifier, 'BrainBeats:heart'), 'bb_add_heart on cut data: %s', ME.message)
end
disp('test_phase_power: all checks passed.')
