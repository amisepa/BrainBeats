function R = validate_hrv_coherence(dataPath)
% VALIDATE_HRV_COHERENCE - Heart rhythm coherence (GET_HRV_COHERENCE) on the
% resting recordings of OpenNeuro ds003838, from the ECG and from the PPG of
% the same recordings (numbers quoted in docs/methods.md).
%
% Each heart signal goes through get_RR and clean_rr (defaults, as in
% brainbeats_process), then get_hrv_coherence with clean_rr's synthetic
% intervals (as brainbeats_process passes them). Printed: the coherence
% scores from the ECG (median, IQR, range), the agreement of the ECG and PPG
% scores of each recording, and the recordings where they differ most,
% with the number of beats and the SQI of each signal.
%
% Usage:
%   R = validate_hrv_coherence(dataPath)
%
% Input:
%   dataPath - folder of ds003838 (sub-XXX/ecg/sub-XXX_task-rest_ecg.set,
%              with ECG and PPG channels at 1000 Hz)
%
% Output:
%   R - table, one row per recording: subject, ECG and PPG coherence score,
%       ratio, frequency, number of beats and mean SQI
%
% Values on 2026-12-04 with the 0.0625-Hz peak integral (64 recordings):
% ECG scores median 1.24 (IQR 0.77-2.01, range 0.25-4.35), coherence
% frequency median 0.108 Hz; ECG vs PPG (63 recordings) r = 0.99, median
% absolute difference 0.05, at most 0.34 apart except one PPG with 18 beats
% detected (1.26 vs 0.27); one PPG of poor quality (SQI 0.60) had every
% window left out (synthetic beats). With the 0.030-Hz integral: median
% 0.64 (IQR 0.41-1.02), ECG vs PPG r = 0.99.
%
% Copyright (C) - Cedric Cannard, 2026

if ~exist('pop_loadset', 'file'), eeglab; close; end
bbroot = fileparts(fileparts(mfilename('fullpath')));
p = strsplit(path, pathsep);
old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bbroot));
if ~isempty(old), rmpath(old{:}); end
addpath(bbroot, fullfile(bbroot,'functions'));

d = dir(fullfile(dataPath, 'sub-*'));
kinds = {'ecg' 'ppg'};
rows = {};
for k = 1:numel(d)
    f = fullfile(d(k).folder, d(k).name, 'ecg', [d(k).name '_task-rest_ecg.set']);
    if ~exist(f, 'file'), continue; end
    [~, E] = evalc('pop_loadset(f)');
    v = nan(1, 10);
    for iK = 1:2
        c = find(strcmpi({E.chanlocs.labels}, kinds{iK}), 1);
        if isempty(c), continue; end
        x = double(E.data(c,:));
        x = x(isfinite(x));
        times = (0:numel(x)-1) / E.srate * 1000;
        params = struct('heart_signal', kinds{iK}, 'fs', E.srate);
        try
            [~, RR, RR_t, pk, sig, sig_t] = evalc('get_RR(x, times, params)');
            [~, nn, nn_t, ~, ~, syn] = evalc('clean_rr(RR_t, RR, sig(pk), pk, ''ecg_signal'', sig(:)'', ''sig_t'', sig_t(:)'', ''fs'', E.srate)');
            if strcmp(kinds{iK}, 'ecg')
                [~, sqi] = evalc('get_sqi_ecg(pk, x, E.srate)');
            else
                [~, sqi] = evalc('get_sqi_ppg(pk, sig(:), E.srate)');
            end
            w = warning('off', 'all');
            coh = get_hrv_coherence(nn, nn_t, syn);
            warning(w);
            v((iK-1)*5 + (1:5)) = [coh.score coh.ratio coh.freq numel(pk) mean(sqi, 'omitnan')];
        catch ME
            fprintf('%s %s: %s\n', d(k).name, kinds{iK}, ME.message);
        end
    end
    rows(end+1,:) = [{d(k).name} num2cell(v)]; %#ok<AGROW>
    fprintf('%s: ECG %.2f, PPG %.2f\n', d(k).name, v(1), v(6));
end
R = cell2table(rows, 'VariableNames', {'subject' 'ecg_score' 'ecg_ratio' 'ecg_freq' 'ecg_beats' 'ecg_sqi' ...
    'ppg_score' 'ppg_ratio' 'ppg_freq' 'ppg_beats' 'ppg_sqi'});

s = R.ecg_score(~isnan(R.ecg_score));
fprintf('\nECG coherence score (%d recordings): median %.2f (IQR %.2f-%.2f, range %.2f-%.2f); coherence frequency median %.3f Hz\n', ...
    numel(s), median(s), prctile(s,25), prctile(s,75), min(s), max(s), median(R.ecg_freq, 'omitnan'));
both = ~isnan(R.ecg_score) & ~isnan(R.ppg_score);
dd = abs(R.ppg_score(both) - R.ecg_score(both));
fprintf('ECG vs PPG (%d recordings): r = %.3f, median absolute difference %.3f\n', sum(both), ...
    corr(R.ecg_score(both), R.ppg_score(both)), median(dd));
[~, o] = sort(abs(R.ppg_score - R.ecg_score), 'descend', 'MissingPlacement', 'last');
disp('Largest differences:')
disp(R(o(1:min(4, end)), {'subject' 'ecg_score' 'ppg_score' 'ecg_beats' 'ppg_beats' 'ecg_sqi' 'ppg_sqi'}))
