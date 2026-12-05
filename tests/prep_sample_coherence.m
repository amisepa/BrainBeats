function EEG = prep_sample_coherence(bidsRoot)
% PREP_SAMPLE_COHERENCE - Build sample_data/sub-022_ses-2_meditation.set, the
% heart rhythm coherence example of the README, from OpenNeuro ds008836.
%
% ds008836 (Cannard et al.; CC0): experienced Vipassana meditators, 64-ch
% EEG with ECG and respiration (bio-impedance) at 500 Hz. Session 2 of
% sub-022 was chosen on tests/validate_coherence_breathing.m: its resting
% baseline has fast, irregular breathing and little coherence, and its
% pre-meditation block slow, deep breathing (~0.09 Hz) and the highest
% coherence of the dataset's 5-min blocks (ECG signal quality 0.99). Kept:
% the ECG and RESP channels from 5 s before the baseline to 5 s after the
% pre-meditation block (~11.5 min), single precision, with the four block
% events ('baseline-begin', 'baseline-end', 'pre-meditation-begin',
% 'pre-meditation-end'). The EEG is not included.
%
% Usage:
%   EEG = prep_sample_coherence(bidsRoot)
%
% Input:
%   bidsRoot - folder of ds008836 (sub-022/ses-2/eeg/...), e.g. downloaded
%              from https://openneuro.org/datasets/ds008836
%
% Output:
%   EEG - the dataset, also saved in sample_data (overwritten)
%
% Copyright (C) - Cedric Cannard, 2026

if ~exist('pop_loadset', 'file'), eeglab; close; end
outpath = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'sample_data');
f = fullfile(bidsRoot, 'sub-022', 'ses-2', 'eeg', 'sub-022_ses-2_task-meditation_eeg.set');
EEG = pop_loadset(f);
EEG = pop_select(EEG, 'channel', {'ECG' 'RESP'});

blocks = {'baseline-begin' 'baseline-end' 'pre-meditation-begin' 'pre-meditation-end'};
lat = zeros(1, 4);
for k = 1:4
    lat(k) = EEG.event(strcmp({EEG.event.type}, blocks{k})).latency;
end
EEG = pop_select(EEG, 'point', [lat(1) - 5*EEG.srate, lat(4) + 5*EEG.srate]);

% only the block events, with their type, latency and duration
ev = EEG.event(ismember({EEG.event.type}, blocks));
EEG.event = struct('type', {ev.type}, 'latency', {ev.latency}, 'duration', {ev.duration});
EEG.urevent = [];
EEG = eeg_checkset(EEG, 'eventconsistency');
assert(numel(EEG.event) == 4, 'expected the four block events')

EEG.data = single(EEG.data);
EEG.setname = 'ds008836 sub-022 ses-2: baseline and pre-meditation (ECG, RESP)';
EEG.subject = 'sub-022';
EEG.session = 2;
EEG.comments = ['OpenNeuro ds008836 (doi:10.18112/openneuro.ds008836.v1.0.3), CC0. ' ...
    'sub-022 ses-2, resting baseline and pre-meditation blocks, ECG and respiration ' ...
    '(bio-impedance, device units) at 500 Hz. Made by tests/prep_sample_coherence.m.'];
EEG.history = '';
EEG.etc = struct();
EEG = pop_saveset(EEG, 'filename', 'sub-022_ses-2_meditation.set', 'filepath', outpath, ...
    'savemode', 'onefile');
d = dir(fullfile(outpath, 'sub-022_ses-2_meditation.set'));
fprintf('Saved %s (%.1f MB, %.1f min, %d events)\n', fullfile(outpath, d.name), d.bytes/1e6, EEG.xmax/60, numel(EEG.event));
