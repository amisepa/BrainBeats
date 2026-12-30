function test_add_heart
% TEST_ADD_HEART - The heart channels that iEEGLAB keeps aside go back on the
% contacts to the sample, or are refused (bb_add_heart).
%
% Simulated data (not recordings): 60 s at 2048 Hz, one contact that carries
% the signal of the ECG, so that any shift shows, and one of noise.
% Checks:
%   1. data that were not cut: same samples as the contact, at 2048, 512, 500
%      and 256 Hz, without and with breaks of the recording (EEG.ieeglab.heart.breaks);
%   2. a stretch cut out (1 sample to 1 s; start, middle, end) is refused, also
%      after resampling, and with its boundary event deleted;
%   3. breaks deleted, or data with breaks resampled in two steps, are refused;
%   4. cuts that the rounding of the resampler hides are refused by their
%      boundary event, also over a pause, or after resampling down and back up;
%   5. accepted: two steps without breaks, breaks of the recording that have a
%      duration, rows of events.tsv; without the breaks of the import, only data
%      that have none or were not resampled;
%   6. several heart channels, and a heart channel that is already a channel.
% Errors on the first failed check. Compute only.
%
% Copyright (C) - Cedric Cannard, 2026

bb = fileparts(fileparts(mfilename('fullpath')));
if ~exist('pop_loadset','file'), eeglab; close; end
addpath(bb, fullfile(bb,'functions'));

fs = 2048; n = 60*fs + 5;
rs = RandStream('twister','Seed',5);
ecg = filter(1, [1 -0.95], 20*randn(rs, 1, n));      % slow enough to be resampled to 256 Hz
E = eeg_emptyset(); E.data = single([ecg; 50*randn(rs, 1, n)]); E.nbchan = 2; E.pnts = n; E.trials = 1;
E.srate = fs; E.xmin = 0; E.chanlocs = struct('labels', {'G1','G2'}, 'type', 'SEEG');
E = eeg_checkset(E);
E.ieeglab.heart = struct('labels', {{'EKG1'}}, 'types', {{'ECG'}}, 'data', single(ecg), 'srate', fs, 'pnts', n, ...
    'breaks', zeros(0,2));
P = E;                                               % with pauses, as a BrainVision recording has them
at = [9001 30002 51003 80006 101001]';
P.event = struct('type', 'boundary', 'latency', num2cell(at - 0.5), 'duration', NaN);
P = eeg_checkset(P, 'eventconsistency');
P.ieeglab.heart.breaks = [[P.event.latency]', nan(numel(at),1)];

for D = {E, P}
    aligned(D{1}, 'not resampled');
    for rate = [512 500 256]
        [~, R] = evalc('pop_resample(D{1}, rate)');
        aligned(R, sprintf('%g Hz', rate));
    end
    for r = {[40001 40001], [40001 40100], [1 100], [n-99 n], [40001 42048]}
        [~, C] = evalc('eeg_eegrej(D{1}, r{1})');
        refused(C, sprintf('cut %s', mat2str(r{1})));
        C.event = []; refused(C, sprintf('cut %s, events deleted', mat2str(r{1})));
    end
    [~, C] = evalc('eeg_eegrej(D{1}, [40001 40100])');
    [~, R] = evalc('pop_resample(C, 256)'); refused(R, 'cut, then 256 Hz');
    C.event = []; [~, R] = evalc('pop_resample(C, 256)'); refused(R, 'cut, events deleted, then 256 Hz');
end
[~, R] = evalc('pop_resample(P, 256)'); R.event = [];
refused(R, 'pauses deleted after the resampling');
[~, R] = evalc('pop_resample(pop_resample(P, 1000), 256)');
refused(R, 'pauses, resampled in two steps');

% Hidden by the rounding of the resampler: as many samples as without the cut
S = E; S.event = struct('type', 'stim', 'latency', 1000, 'duration', 0);
S = eeg_checkset(S, 'eventconsistency');
[~, C] = evalc('pop_resample(eeg_eegrej(S, [40002 40004]), 512)');
assert(C.pnts == ceil(n/4), 'not hidden'); refused(C, '3 samples cut, 512 Hz')
for len = [16 31]                                    % over a pause: the event takes its unknown duration
    [~, C] = evalc('pop_resample(eeg_eegrej(P, at(3) + [-5, len-6]), 256)');
    refused(C, sprintf('%d samples cut over a pause, 256 Hz', len))
end
% down and back up, 60 s sharp: the samples added at the pauses can make up for the cut
W = P; W.data = P.data(:,1:60*fs); W.pnts = 60*fs; W = eeg_checkset(W); hidden = [0 0];
W.ieeglab.heart.data = P.ieeglab.heart.data(:,1:60*fs); W.ieeglab.heart.pnts = W.pnts;
aligned(W, 'down and up: before')
for len = 9:8:33
    cuts = {[40001 40000+len], at(3) + [-5, len-6]};  % between two pauses, over one
    for k = 1:2
        [~, C] = evalc('pop_resample(pop_resample(eeg_eegrej(W, cuts{k}), 256), fs)');
        hidden(k) = hidden(k) + (C.pnts == W.pnts);
        refused(C, sprintf('%d samples cut at %d, 256 Hz then %g Hz', len, cuts{k}(1), fs))
    end
end
assert(all(hidden > 0), 'down and up: cuts hidden %s', mat2str(hidden))

% Not cuts
[~, R] = evalc('pop_resample(pop_resample(E, 500), 256)');
[~, A] = evalc('bb_add_heart(R)');
assert(A.pnts > ceil(n/8), 'two steps: no sample added')
r = xcorr(double(A.data(3,:)), double(A.data(1,:)), 5, 'coeff'); [m, k] = max(r);
assert(k == 6 && m > 0.99, 'two steps: lag %d, r = %.3f', k-6, m)
D = S; D.event(2) = struct('type', 'boundary', 'latency', 20000.5, 'duration', 3); D.event(2).urevent = [];
D = eeg_checkset(D, 'eventconsistency');
for listed = [false true]                            % a break of 3 samples: an EDF+ annotation, a row of events.tsv
    H = D; H.ieeglab.heart.breaks = [20000.5 3];
    if listed, [H.event.tsv_row] = deal(1, 2); H.ieeglab.heart.breaks(2) = 0; end
    [~, R] = evalc('pop_resample(H, 512)');
    aligned(R, sprintf('break of 3 samples, 512 Hz, listed %d', listed))
end
H = D; H.ieeglab.heart.breaks = [20000.5 3];          % but a cut beside it only makes its event longer
[~, C] = evalc('pop_resample(eeg_eegrej(H, [19998 20000]), 512)');
assert(C.pnts == R.pnts, 'not hidden'); refused(C, '3 samples cut before a break, 512 Hz')
for D = {E, P}                                       % imported before the breaks were noted
    H = D{1}; H.ieeglab.heart = rmfield(H.ieeglab.heart, 'breaks');
    aligned(H, 'breaks not noted')
    [~, R] = evalc('pop_resample(H, 256)');
    if isempty(D{1}.event), aligned(R, 'breaks not noted, 256 Hz')
    else, refused(R, 'pauses not noted, 256 Hz'), end
end
H = P; H.event = P.event(2); H.ieeglab.heart = rmfield(H.ieeglab.heart, 'breaks');
[~, R] = evalc('pop_resample(H, 256)'); R.event = [];
assert(R.pnts == ceil(n/8) + 1, 'no sample added at the pause'), refused(R, 'one pause, not noted and deleted, 256 Hz')

% Several heart channels, and one that is already a channel
H = E; H.ieeglab.heart.labels = {'PPG1','EKG1'}; H.ieeglab.heart.types = {'PPG','ECG'};
H.ieeglab.heart.data = single([-2*ecg; ecg]);
[~, R] = evalc('pop_resample(H, 256)'); [~, A] = evalc('bb_add_heart(R)');
assert(isequal({A.chanlocs(3:4).labels}, {'PPG1','EKG1'}) && isequal({A.chanlocs(3:4).type}, {'PPG','ECG'}), 'two heart channels')
assert(max(abs(double(A.data(4,1:end-2)) - double(A.data(1,1:end-2)))) < 1e-3, 'two heart channels: ECG')
assert(max(abs(double(A.data(3,1:end-2)) + 2*double(A.data(1,1:end-2)))) < 1e-3, 'two heart channels: PPG')
[~, A] = evalc('bb_add_heart(E)'); A.ieeglab = E.ieeglab;
[~, A] = evalc('eeg_eegrej(A, [40001 40002])'); [~, R] = evalc('bb_add_heart(A)');
assert(isequal(R.data, A.data) && ~isfield(R.ieeglab, 'heart'), 'heart channel already a channel')
disp('test_add_heart: all checks passed.')
end

function aligned(EEG, what)
[~, A] = evalc('bb_add_heart(EEG)');
assert(A.nbchan == 3 && strcmp(A.chanlocs(3).type, 'ECG'), '%s: ECG not added', what)
m = A.pnts - 2;                                      % the last samples may be held values
d = max(abs(double(A.data(3,1:m)) - double(A.data(1,1:m))));
assert(d < 1e-3, '%s: ECG not on its contact (difference %g)', what, d)
end

function refused(EEG, what)
try
    evalc('bb_add_heart(EEG)');
catch ME
    assert(strcmp(ME.identifier, 'BrainBeats:heart'), '%s: %s', what, ME.message)
    return
end
error('BrainBeats:test', '%s: accepted', what)
end
