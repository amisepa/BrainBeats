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
%   3. breaks deleted, or data with breaks resampled in two steps, are refused.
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
