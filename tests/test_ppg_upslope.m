% TEST_PPG_UPSLOPE - PPG beat times at the steepest point of the upstroke
% ('ppg_detect_mode','upslope') against the ECG R-peaks of the sample
% recording (sub-047: ECG and finger PPG), and through the pipeline.
%
% Checks:
%   1. Same pulses as 'valleys' (one upslope per onset, after it).
%   2. Pulse intervals closer to the RR intervals than with 'valleys'
%      (correlation, median absolute difference, beat-to-beat jitter of the
%      pulse arrival time).
%   3. The pulse arrival time of 'upslope' is near its default (252 ms).
%   4. HRV features from the PPG with 'upslope' run; RMSSD within 10% of the
%      ECG's; the history keeps the option.
%
% On 62 resting recordings of ds003838 (validation, 2026-12-22): pulse
% intervals vs RR, median r .996 ('valleys' .989), 10th percentile .984
% (.964), median absolute difference 2.6 ms (5.1), RMSSD 1.8% off (4.0%);
% 'upslope' closer in 61 of 62, never worse by more than .01 in r.
%
% Usage: run from this folder with EEGLAB on the path (eeglab; close).
%
% Copyright (C) - Cedric Cannard, 2026

bb = fileparts(fileparts(mfilename('fullpath')));
addpath(bb, fullfile(bb, 'functions'));
EEG = pop_loadset('filename', 'sub-047_rest.set', 'filepath', fullfile(bb, 'sample_data'));
fs = EEG.srate; lab = {EEG.chanlocs.labels};
ecg = double(EEG.data(strcmp(lab, 'ECG'), :)); ppg = double(EEG.data(strcmp(lab, 'PPG'), :));

[~, ~, rp] = get_RR(ecg, EEG.times, struct('fs', fs, 'heart_signal', 'ecg'));
rt = (rp(:) - 1) / fs;
P = struct();
for m = {'valleys' 'upslope'}
    [RR, RR_t, pk] = get_RR(ppg, EEG.times, struct('fs', fs, 'heart_signal', 'ppg', 'ppg_detect_mode', m{1}));
    tp = RR_t(:);
    k = interp1(tp, (1:numel(tp))', rt + 0.03, 'next', NaN);   % the pulse after each R-peak
    ok = isfinite(k); ok(ok) = tp(k(ok)) - rt(ok) < 0.7;
    g = find(ok(1:end-1) & ok(2:end) & diff(rt) < 2);
    g = g(k(g+1) - k(g) == 1);                                 % consecutive beats and pulses
    rr = rt(g+1) - rt(g); pp = tp(k(g+1)) - tp(k(g)); pat = tp(k(ok)) - rt(ok);
    P.(m{1}) = struct('pk', pk(:), 'r', corr(rr, pp), 'mad', 1000*median(abs(rr - pp)), ...
        'jit', 1000*median(abs(diff(pat))), 'pat', 1000*median(pat), 'n', numel(g));
    fprintf('%-8s %d pulses, %d interval pairs: r %.4f, median |PP - RR| %.2f ms, PAT %.0f ms (median beat-to-beat change %.1f ms)\n', ...
        m{1}, numel(pk), numel(g), P.(m{1}).r, P.(m{1}).mad, P.(m{1}).pat, P.(m{1}).jit);
end
v = P.valleys; u = P.upslope;

% 1. one upslope per onset, 30-300 ms after it
assert(numel(u.pk) == numel(v.pk), 'upslope and valleys must give the same pulses')
d = (u.pk - v.pk) / fs;
assert(all(d >= 0) && median(d) > 0.03 && median(d) < 0.3, 'the upslope must follow its onset by 30-300 ms')

% 2. closer to the ECG
assert(u.r > v.r && u.mad < v.mad && u.jit < v.jit, 'upslope intervals must be closer to the RR intervals')
assert(u.n >= 0.95 * v.n, 'upslope must pair as many pulses with R-peaks as valleys')

% 3. pulse arrival time near the default
patDef = default_pat('upslope');
assert(patDef == 252 && abs(u.pat - patDef) < 60, 'upslope pulse arrival time far from its default')

% 4. through the pipeline: HRV from the PPG
w = warning('off', 'all');
E2 = pop_select(EEG, 'channel', {'PPG' 'Fz' 'Cz' 'Pz'});
[O, comP] = brainbeats_process(E2, 'analysis','features', 'heart_signal','ppg', 'heart_channels',{'PPG'}, ...
    'ppg_detect_mode','upslope', 'hrv_features',{'time'}, 'eeg_features',{'time'}, 'clean_eeg',false, ...
    'vis_cleaning',false, 'vis_outputs',false, 'save',false, 'gong',false);
E3 = pop_select(EEG, 'channel', {'ECG' 'Fz' 'Cz' 'Pz'});
Oe = brainbeats_process(E3, 'analysis','features', 'heart_signal','ecg', 'heart_channels',{'ECG'}, ...
    'hrv_features',{'time'}, 'eeg_features',{'time'}, 'clean_eeg',false, ...
    'vis_cleaning',false, 'vis_outputs',false, 'save',false, 'gong',false);
warning(w);
rP = O.brainbeats.features.HRV.time.RMSSD; rE = Oe.brainbeats.features.HRV.time.RMSSD;
fprintf('RMSSD: PPG upslope %.1f ms, ECG %.1f ms\n', rP, rE);
assert(abs(rP - rE) / rE < 0.10, 'RMSSD from the PPG (upslope) more than 10%% off the ECG''s')
assert(contains(comP, '''ppg_detect_mode'',''upslope'''), 'the history must keep ''ppg_detect_mode''')

disp('test_ppg_upslope: all checks passed')
