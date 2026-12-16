% HMD_COMOD_CHECK - Confound checks for the brain-heart comodulation
% coherence (HMD_COMOD), on the same recordings:
%   timing  - heart period placed at the end of each interval (as
%             HMD_COMOD; lags the interval by half a beat) or at its middle
%   ecg     - partial coherence also given the ECG-channel envelope at the
%             same carrier (residual cardiac field / pulse leaking into the
%             EEG envelopes)
%   fake    - the ECG-channel envelope itself as an "EEG" channel (positive
%             control for cardiac leakage)
%   nocfa   - envelopes without the heartbeat-locked average removed
% Lag: phase slope of the LF partial coherency (s, > 0 = EEG first).
%
% Usage: hmd_comod_check(shard, nshard) -> .../hmd_coupling/comod_check/<name>.mat
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function hmd_comod_check(shard, nshard)

if nargin < 1, shard = 1; nshard = 1; end
maxNumCompThreads(1);
[root, valDir] = hmd_paths();
metaDir = fullfile(valDir, 'meta'); outDir = fullfile(valDir, 'comod_check');
if ~exist(outDir, 'dir'), mkdir(outDir); end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'functions'));

P.carriers = logspace(log10(2), log10(28), 14);
P.fs_g = 5; P.seglen = 60; P.fmax = 0.5; P.bands = [0.04 0.15; 0.15 0.4]; P.nnull = 30;
files = dir(fullfile(metaDir, 'sub-*_ses*.mat'));
for i = shard:nshard:numel(files)
    [~, nm] = fileparts(files(i).name);
    outF = fullfile(outDir, [nm '.mat']);
    if exist(outF, 'file'), continue; end
    t0 = tic;
    try
        Q = one_recording(root, metaDir, nm, P);
    catch err
        fprintf('%s FAILED: %s (%s line %d)\n', nm, err.message, err.stack(1).name, err.stack(1).line);
        Q = struct('name', nm, 'error', err.message);
    end
    save(outF, '-struct', 'Q');
    fprintf('%s done in %.0f s\n', nm, toc(t0));
end
fprintf('shard %d done\n', shard);


function Q = one_recording(root, metaDir, nm, P)
M = load(fullfile(metaDir, [nm '.mat']));
tok = regexp(nm, '(sub-\d+)_ses(\d)', 'tokens', 'once');
D = load(fullfile(root, tok{1}, tok{2}, [nm '.set']), '-mat');
if isfield(D, 'EEG'), EEG = D.EEG; else, EEG = D; end
ecgAll = double(D.ECG.data(:))'; respAll = double(D.RESP.data(:))';
fs = EEG.srate; guard = round(2*fs); step = fs/P.fs_g;
joins = M.boundaries(:)' + 1;
blocks = M.block_spans + 1;
nc = numel(P.carriers); nCh = EEG.nbchan;

[Ea, En, Ya, blk] = deal([], [], [], []);
for bk = 1:size(blocks,1)
    idx = blocks(bk,1):blocks(bk,2);
    L = numel(idx);
    mask = false(1, L);
    for j = joins(joins >= idx(1) - guard & joins <= idx(end) + guard) - idx(1) + 1
        mask(max(1, j-guard):min(L, j+guard)) = true;
    end
    X = double(EEG.data(:, idx)); X(:, mask) = NaN;
    ecg = ecgAll(idx); resp = respAll(idx);
    [RR, RR_t, pk, sig, sig_t] = get_RR(ecg, (0:L-1)/fs*1000, struct('fs', fs, 'heart_signal', 'ecg'));
    [nn, nn_t, nPk, ~, interp] = clean_rr(RR_t, RR, sig(pk), pk, 'interpolate_missing', true, ...
        'ecg_signal', sig, 'sig_t', sig_t, 'fs', fs);
    nn = nn(:)'; nn_t = nn_t(:)'; interp = logical(interp(:)');
    syn = interp | [false interp(1:end-1)];
    beats = nPk(~interp); beats = beats(isfinite(beats));
    nnc = nn; nnc(syn) = NaN;
    cm = [0 cumsum(mask)];
    e = min(max(round(nn_t*fs) + 1, 1), L); s = min(max(e - round(nn*fs), 1), L);
    nnc(cm(e+1) - cm(s) > 0) = NaN;
    [Enc, tg] = comod_envelopes(X, fs, P.carriers, P.fs_g);      % no cardiac-field removal
    Xc = remove_cfa(X, beats, fs, [-0.3 0.7]);
    E = comod_envelopes(Xc, fs, P.carriers, P.fs_g);
    ec = ecg; ec(mask) = NaN;
    Eecg = reshape(comod_envelopes(ec, fs, P.carriers, P.fs_g), nc, []);
    E = reshape(E, nCh*nc, []); Enc = reshape(Enc, nCh*nc, []);
    okb = isfinite(nnc);
    kk = interp1(nn_t, 1:numel(nn_t), tg, 'next', NaN);
    bad = isnan(kk); bad(~bad) = isnan(nnc(kk(~bad)));
    hEnd = interp1(nn_t(okb), nnc(okb), tg, 'pchip', NaN); hEnd(bad) = NaN;
    tMid = nn_t - nn/2;                                         % middle of each interval
    hMid = interp1(tMid(okb), nnc(okb), tg, 'pchip', NaN); hMid(bad) = NaN;
    nb = numel(tg);
    r1 = mean(reshape(resp(1:nb*step), step, []), 1);
    [r2, r3] = breaths(resp, fs, tg);
    Y = [hMid; r1; r2; r3; Eecg; hEnd];                          % rows: 1 hMid, 2-4 resp, 5-18 ECG env, 19 hEnd
    if bk > 1
        Ea = [Ea nan(size(E,1), 1, 'single')]; En = [En nan(size(E,1), 1, 'single')]; %#ok<AGROW>
        Ya = [Ya nan(size(Y,1), 1)]; blk = [blk 0]; %#ok<AGROW>
    end
    Ea = [Ea E]; En = [En Enc]; Ya = [Ya Y]; blk = [blk bk*ones(1, nb)]; %#ok<AGROW>
end

seg  = comod_segments(Ea, Ya, P.fs_g, P.seglen, P.fmax);
segN = comod_segments(En, Ya, P.fs_g, P.seglen, P.fmax);
% the fake channel: ECG envelopes as rows of Fe
segF = seg; segF.Fe = seg.Fy(5:18,:,:);
segBlock = blk(seg.start);
Q = struct('name', nm, 'sub', tok{1}, 'ses', str2double(tok{2}), 'P', P, 'f', seg.f, 'K', numel(seg.start), ...
    'chans', {{EEG.chanlocs.labels}});
rng(1);
pairs = cell(1, P.nnull);
for k = 1:P.nnull
    pr = zeros(1, numel(segBlock));
    for b = 1:2
        src = find(segBlock == b); oth = find(segBlock == 3 - b);
        if isempty(oth), oth = src; end
        pr(src) = oth(randi(numel(oth), 1, numel(src)));
    end
    pairs{k} = pr;
end
% variants: name, segments, Fy rows (heart first), per-carrier ECG conditioning
V = {'endt',  seg,  [19 2 3 4], false;
     'mid',   seg,  [1 2 3 4],  false;
     'mid_ecg', seg, [1 2 3 4], true;
     'nocfa', segN, [1 2 3 4],  false;
     'fake',  segF, [1 2 3 4],  false;
     'fake_end', segF, [19 2 3 4], false};
for v = 1:size(V,1)
    R = run_variant(V{v,2}, V{v,3}, V{v,4}, P, nc, pairs);
    Q.(V{v,1}) = R;
end


function R = run_variant(sg0, rows, ecgCond, P, nc, pairs)
nE = size(sg0.Fe, 1);
if nE == nc, nCh = 1; else, nCh = nE/nc; end
R = struct('cohb', nan(nE,2), 'pcohb', nan(nE,2), 'psi', nan(nE,2), 'null_pcohb', nan(nE,2), ...
    'null_cohb', nan(nE,2), 'null_psi', nan(nE,2), 'Cp', complex(nan(nE, numel(sg0.f), 'single')));
for c = 1:nc
    if ecgCond, ix = (1:nCh) + (c-1)*nCh; yr = [rows 4+c]; else, ix = 1:nE; yr = rows; end
    sg = sg0; sg.Fe = sg0.Fe(ix,:,:); sg.Fy = sg0.Fy(yr,:,:);
    st = comod_stats(sg, P.bands);
    R.cohb(ix,:) = st.cohb; R.pcohb(ix,:) = st.pcohb; R.psi(ix,:) = st.psi; R.Cp(ix,:) = single(st.Cp);
    a = 0; b = 0; p = 0;
    for k = 1:numel(pairs)
        sn = comod_stats(sg, P.bands, pairs{k});
        a = a + sn.pcohb/numel(pairs); b = b + sn.cohb/numel(pairs); p = p + sn.psi/numel(pairs);
    end
    R.null_pcohb(ix,:) = a; R.null_cohb(ix,:) = b; R.null_psi(ix,:) = p;
    if ~ecgCond, break; end
end


function X = remove_cfa(X, beats, fs, win)
% Heartbeat-locked average of each channel (least-squares deconvolution
% over the valid samples, overlapping windows handled) subtracted
nPts = size(X, 2);
lag = round(win(1)*fs):round(win(2)*fs); L = numel(lag);
r = beats(:) + lag; c = repmat(1:L, numel(beats), 1);
keep = r >= 1 & r <= nPts;
Dm = sparse(r(keep), c(keep), 1, nPts, L);
valid = all(isfinite(X), 1)';
Dv = Dm(valid, :);
G = full(Dv'*Dv); G = G + 1e-10*trace(G)/L*eye(L);
T = G \ full(Dv'*X(:, valid)');                % L x nChan template
X = X - (Dm*T)';


function [ampB, rateB] = breaths(resp, fs, tq)
% Breath amplitude and rate per breath (peaks of the 0.05-0.5 Hz band-passed
% signal, prominence 0.6 IQR), interpolated at the times tq (s)
x = resp - mean(resp);
[b, a] = butter(2, [0.05 0.5]/(fs/2));
y = filtfilt(b, a, x);
[~, lp] = findpeaks(y, 'MinPeakProminence', 0.6*iqr(y), 'MinPeakDistance', round(1.5*fs));
nb = numel(lp);
ampB = nan(size(tq)); rateB = nan(size(tq));
if nb < 3, return; end
amp = zeros(1, nb-1); per = diff(lp)/fs;
for k = 1:nb-1, amp(k) = y(lp(k)) - min(y(lp(k):lp(k+1))); end
tm = (lp(1:end-1) + lp(2:end))/2/fs - 1/fs;
ampB = interp1(tm, amp, tq, 'linear', NaN);
rateB = interp1(tm, 60./per, tq, 'linear', NaN);
