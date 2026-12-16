% HMD_COUPLING_CACHE - Brain-heart coupling series of the Heartbeam
% meditative-depth recordings (OpenNeuro ds008836, preprocessed for the HMD
% paper), for HMD_COUPLING_DEPTH.
%
% For each recording, each of the two 35-min meditation blocks: heartbeats
% from the ECG (GET_RR, CLEAN_RR; synthetic intervals and the one after
% them set to NaN), the EEG set to NaN within 2 s of every join (removed
% data and task events: gong, each report's response period, presses), and
% GET_COUPLING_SERIES on the beat grid (cardiac field removed, 'evoked';
% delta, theta, alpha, beta power in four regions; the respiration channel,
% chest bioimpedance, as input). Two more respiration inputs per beat, for
% the confound analysis: breath amplitude (peak to trough) and breathing
% rate, from breaths detected on the 0.05-0.5 Hz band-passed signal
% (prominence 0.6 IQR, as tests/validate_coherence_breathing.m on main).
% Blocks are joined with one NaN sample. Each beat gets the depth report
% whose 60-s window (ending 3 s before the report) it falls in: the
% primary window of the HMD paper; a beat in two windows goes to the
% nearer report.
%
% Usage (8 shards in parallel, one thread each):
%   hmd_coupling_cache(shard, nshard)
%
% Inputs: hmd_bids_preprocessed (ECG and RESP are variables of each .set)
% and the report times, depths and joins exported by
% BrainBeats-validation/hmd_coupling/export_meta.py. Output:
% BrainBeats-validation/hmd_coupling/series/<sub>_ses<k>.mat
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function hmd_coupling_cache(shard, nshard)

if nargin < 1, shard = 1; nshard = 1; end
[root, valDir] = hmd_paths();
metaDir = fullfile(valDir, 'meta');
outDir  = fullfile(valDir, 'series');
if ~exist(outDir, 'dir'), mkdir(outDir); end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'functions'));                       % coupling (branch)
fprintf('get_RR: %s\nget_coupling_series: %s\n', which('get_RR'), which('get_coupling_series'));

regions = {
    'frontal',   {'Fp1' 'Fpz' 'Fp2' 'AF7' 'AF3' 'AF4' 'AF8' 'F7' 'F5' 'F3' 'F1' 'Fz' 'F2' 'F4' 'F6' 'F8'}
    'central',   {'FC5' 'FC3' 'FC1' 'FC2' 'FC4' 'FC6' 'C5' 'C3' 'C1' 'Cz' 'C2' 'C4' 'C6' 'CP5' 'CP3' 'CP1' 'CPz' 'CP2' 'CP4' 'CP6'}
    'temporal',  {'FT7' 'FT9' 'FT8' 'FT10' 'T7' 'T8' 'TP7' 'TP9' 'TP8' 'TP10'}
    'posterior', {'P7' 'P5' 'P3' 'P1' 'Pz' 'P2' 'P4' 'P6' 'P8' 'PO7' 'PO3' 'POz' 'PO4' 'PO8' 'O1' 'Oz' 'O2' 'Iz'}};
sopt = struct('grid', 'beat', 'regions', {regions}, 'cfa', 'evoked', 'cfa_window', [-0.3 0.7]);

files = dir(fullfile(metaDir, 'sub-*_ses*.mat'));
for i = shard:nshard:numel(files)
    [~, nm] = fileparts(files(i).name);
    outF = fullfile(outDir, [nm '.mat']);
    if exist(outF, 'file'), continue; end
    t0 = tic;
    try
        R = one_recording(root, metaDir, nm, sopt);
    catch err
        fprintf('%s FAILED: %s\n', nm, err.message);
        R = struct('name', nm, 'error', err.message);
    end
    save(outF, '-struct', 'R');
    fprintf('%s done in %.0f s\n', nm, toc(t0));
end
fprintf('shard %d done\n', shard);


function R = one_recording(root, metaDir, nm, sopt)
M = load(fullfile(metaDir, [nm '.mat']));
tok = regexp(nm, '(sub-\d+)_ses(\d)', 'tokens', 'once');
D = load(fullfile(root, tok{1}, tok{2}, [nm '.set']), '-mat');
if isfield(D, 'EEG'), EEG = D.EEG; else, EEG = D; end
if ~isfield(D, 'ECG') || ~isfield(D, 'RESP'), error('no ECG or RESP'); end
ecgAll = double(D.ECG.data(:))'; respAll = double(D.RESP.data(:))';
fs = EEG.srate; guard = round(2*fs);
joins = M.boundaries(:)' + 1;                       % 1-based
repS = M.seg_span(:,2)' + 1 + M.pre_end*fs;         % report sample, 1-based
blocks = M.block_spans + 1;

R = struct('name', nm, 'sub', tok{1}, 'ses', str2double(tok{2}));
parts = {};
for bk = 1:size(blocks,1)
    idx = blocks(bk,1):blocks(bk,2);
    L = numel(idx);
    mask = false(1, L);
    for j = joins(joins >= idx(1) - guard & joins <= idx(end) + guard) - idx(1) + 1
        mask(max(1, j-guard):min(L, j+guard)) = true;
    end
    X = double(EEG.data(:, idx)); X(:, mask) = NaN;
    ecg = ecgAll(idx); resp = respAll(idx);

    % heartbeats
    [RR, RR_t, pk, sig, sig_t] = get_RR(ecg, (0:L-1)/fs*1000, struct('fs', fs, 'heart_signal', 'ecg'));
    [nn, nn_t, nPk, ~, interp] = clean_rr(RR_t, RR, sig(pk), pk, 'interpolate_missing', true, ...
        'ecg_signal', sig, 'sig_t', sig_t, 'fs', fs);
    nn = nn(:)'; nn_t = nn_t(:)'; interp = logical(interp(:)');
    syn = interp | [false interp(1:end-1)];          % inserted intervals and the one after
    beats = nPk(~interp); beats = beats(isfinite(beats));
    nnc = nn; nnc(syn) = NaN;
    cm = [0 cumsum(mask)];                            % heart NaN for intervals touching a guard zone
    e = min(max(round(nn_t*fs) + 1, 1), L); s = min(max(e - round(nn*fs), 1), L);
    nnc(cm(e+1) - cm(s) > 0) = NaN;

    % breaths: amplitude and rate per beat
    [bAmp, bRate, nBreath] = breaths(resp, fs, nn_t);

    rs = struct('source', 'channel', 'signal', resp, 't', [], 'amp', []);
    S = get_coupling_series(X, fs, EEG.chanlocs, beats, nn_t, nnc, rs, sopt);
    if ~strcmp(S.resp_source, 'channel'), error('respiration channel dropped (coverage)'); end
    S.resp = [S.resp; bAmp; bRate];

    % report of each beat: nearest report whose window [r-63, r-3] s holds the interval
    rep = zeros(1, numel(nn)); dep = nan(1, numel(nn)); cnd = nan(1, numel(nn));
    rk = find(repS >= idx(1) & repS <= idx(end) + 5*fs);
    [~, o] = sort(repS(rk), 'descend'); rk = rk(o);   % later reports first: nearer report wins
    for k = rk
        rt = (repS(k) - idx(1))/fs;
        in = nn_t <= rt - 3 & nn_t - nn >= rt - 63;
        rep(in) = k; dep(in) = M.seg_depth(k); cnd(in) = M.seg_cond(k);
    end
    P = struct('S', S, 'rep', rep, 'depth', dep, 'cond', cnd, 'block', bk*ones(1, numel(nn)), ...
        't_rec', (idx(1) - 1)/fs + nn_t, 'n_beats', numel(nn), 'n_syn', sum(interp), ...
        'n_breaths', nBreath, 'masked', mean(mask));
    parts{end+1} = P; %#ok<AGROW>
end

% join the blocks with one NaN sample
S = parts{1}.S; f = {'rep' 'depth' 'cond' 'block' 't_rec'};
for k = 1:numel(f), R.(f{k}) = parts{1}.(f{k}); end
for p = 2:numel(parts)
    Sp = parts{p}.S;
    S.t = [S.t NaN Sp.t];
    S.eeg = cat(3, S.eeg, nan(size(S.eeg,1), size(S.eeg,2)), Sp.eeg);
    S.heart = [S.heart NaN Sp.heart];
    S.resp = [S.resp nan(size(S.resp,1),1) Sp.resp];
    for k = 1:numel(f)
        pad = NaN; if strcmp(f{k}, 'rep'), pad = 0; end
        R.(f{k}) = [R.(f{k}) pad parts{p}.(f{k})];
    end
end
nnAll = cellfun(@(q) mean(q.S.heart(isfinite(q.S.heart))), parts);
S.fs_out = 1000/mean(nnAll);
S.resp_source = 'channel+resp_amp+resp_rate';
S.cfa = cellfun(@(q) q.S.cfa, parts);
R.S = S;
R.n_beats = cellfun(@(q) q.n_beats, parts);
R.n_syn = cellfun(@(q) q.n_syn, parts);
R.n_breaths = cellfun(@(q) q.n_breaths, parts);
R.masked = cellfun(@(q) q.masked, parts);
R.seg_depth = M.seg_depth(:)'; R.seg_cond = M.seg_cond(:)';


function [ampB, rateB, nb] = breaths(resp, fs, tq)
% Breaths on the 0.05-0.5 Hz band-passed respiration (peaks, prominence
% 0.6 IQR, >= 1.5 s apart); per breath (peak to next peak) its period and
% depth (peak minus the trough before the next peak); per beat, linear
% interpolation of the per-breath values at the beat times
x = resp - mean(resp);
[b, a] = butter(2, [0.05 0.5]/(fs/2));
y = filtfilt(b, a, x);
[~, lp] = findpeaks(y, 'MinPeakProminence', 0.6*iqr(y), 'MinPeakDistance', round(1.5*fs));
nb = numel(lp);
ampB = nan(size(tq)); rateB = nan(size(tq));
if nb < 3, return; end
amp = zeros(1, nb-1); per = diff(lp)/fs;
for k = 1:nb-1, amp(k) = y(lp(k)) - min(y(lp(k):lp(k+1))); end
tm = (lp(1:end-1) + lp(2:end))/2/fs - 1/fs;           % middle of each breath (s, sample 1 = t 0)
ampB = interp1(tm, amp, tq, 'linear', NaN);
rateB = interp1(tm, 60./per, tq, 'linear', NaN);
