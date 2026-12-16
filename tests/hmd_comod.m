% HMD_COMOD - Brain-heart comodulation coherence in the Heartbeam
% meditative-depth recordings (ds008836, preprocessed for the HMD paper).
%
% The heart period fluctuates below 0.5 Hz, EEG rhythms are 2-30 Hz: they
% share no frequency, so their coherence is measured on the axis they
% share, the modulation frequency. For every channel and carrier frequency
% (14, 2-28 Hz), the log power envelope of the EEG on a 5-Hz grid
% (COMOD_ENVELOPES); its coherence with the heart period per modulation
% frequency (0.017-0.5 Hz, Welch, 60-s segments), total and partial given
% respiration (the respiration signal; and with breath amplitude and
% breathing rate too), and the phase-slope index (who leads), per
% modulation band (LF 0.04-0.15 Hz, HF 0.15-0.4 Hz) (COMOD_STATS).
% Validated on SIM_COMOD.
%
% Per recording: both 35-min meditation blocks; EEG set to NaN within 2 s
% of every join (removed data, task events), the cardiac field removed
% (heartbeat-locked average, least-squares deconvolution, as
% GET_COUPLING_SERIES 'evoked'). Null: 100 shuffles pairing each EEG
% segment with the heart and respiration of a segment of the other block.
% Depth: the 60-s windows ending 3 s before each report, split at the
% recording's median depth, equal numbers of windows (20 draws).
%
% Usage: hmd_comod(shard, nshard) -> BrainBeats-validation/hmd_coupling/comod/<name>.mat
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function hmd_comod(shard, nshard)

if nargin < 1, shard = 1; nshard = 1; end
[root, valDir] = hmd_paths();
metaDir = fullfile(valDir, 'meta'); outDir = fullfile(valDir, 'comod');
if ~exist(outDir, 'dir'), mkdir(outDir); end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'functions'));

P.carriers = logspace(log10(2), log10(28), 14);
P.fs_g = 5; P.seglen = 60; P.fmax = 0.5; P.bands = [0.04 0.15; 0.15 0.4];
P.nnull = 100; P.ndraw = 20;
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
repS = M.seg_span(:,2)' + 1 + M.pre_end*fs;
blocks = M.block_spans + 1;
nc = numel(P.carriers); nCh = EEG.nbchan;

[Eall, Yall, blk, win, wdep] = deal([], [], [], [], []);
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
    syn = interp | [false interp(1:end-1)];
    beats = nPk(~interp); beats = beats(isfinite(beats));
    nnc = nn; nnc(syn) = NaN;
    cm = [0 cumsum(mask)];
    e = min(max(round(nn_t*fs) + 1, 1), L); s = min(max(e - round(nn*fs), 1), L);
    nnc(cm(e+1) - cm(s) > 0) = NaN;
    % cardiac field: heartbeat-locked average removed
    X = remove_cfa(X, beats, fs, [-0.3 0.7]);
    % envelopes, heart period, respiration on the grid
    [E, tg] = comod_envelopes(X, fs, P.carriers, P.fs_g);
    E = reshape(E, nCh*nc, []);
    okb = isfinite(nnc);
    h = interp1(nn_t(okb), nnc(okb), tg, 'pchip', NaN);
    kk = interp1(nn_t, 1:numel(nn_t), tg, 'next', NaN);       % interval holding each grid point
    bad = isnan(kk); bad(~bad) = isnan(nnc(kk(~bad)));
    h(bad) = NaN;
    nb = numel(tg);
    r1 = mean(reshape(resp(1:nb*step), step, []), 1);
    [r2, r3] = breaths(resp, fs, tg);
    Y = [h; r1; r2; r3];
    % report windows (grid indices of [r-63, r-3] s)
    rk = find(repS >= idx(1) & repS <= idx(end) + 5*fs);
    off = size(Eall, 2) + (bk > 1);                            % grid offset in the joined series
    for k = rk
        rt = (repS(k) - idx(1))/fs;
        g = [ceil((rt - 63)*P.fs_g) floor((rt - 3)*P.fs_g)] + off;
        win = [win; g]; wdep = [wdep M.seg_depth(k)]; %#ok<AGROW>
    end
    if bk > 1
        Eall = [Eall nan(size(E,1), 1, 'single')]; Yall = [Yall nan(4,1)]; blk = [blk 0]; %#ok<AGROW>
    end
    Eall = [Eall E]; Yall = [Yall Y]; blk = [blk bk*ones(1, nb)]; %#ok<AGROW>
end

% Welch segments; coherence total, partial | belt, partial | belt + breath amplitude and rate
seg = comod_segments(Eall, Yall, P.fs_g, P.seglen, P.fmax);
segBlock = blk(seg.start);
Q = struct('name', nm, 'sub', tok{1}, 'ses', str2double(tok{2}), 'P', P, 'chans', {{EEG.chanlocs.labels}}, ...
    'f', seg.f, 'K', numel(seg.start), 'K_block', [sum(segBlock == 1) sum(segBlock == 2)], ...
    'valid', mean(all(isfinite(Eall),1) & all(isfinite(Yall),1)));
conds = {'belt', 1:2; 'all', 1:4};
for c = 1:size(conds,1)
    sg = seg; sg.Fy = seg.Fy(conds{c,2},:,:);
    st = comod_stats(sg, P.bands);
    Q.(conds{c,1}) = struct('coh', single(st.coh), 'pcoh', single(st.pcoh), 'cohb', st.cohb, 'pcohb', st.pcohb, 'psi', st.psi);
    % null: segments of one block paired with segments of the other
    nl = struct('cohb', zeros([size(st.cohb) P.nnull]), 'pcohb', zeros([size(st.cohb) P.nnull]), ...
        'psi', zeros([size(st.cohb) P.nnull]), 'pcoh', zeros(size(st.pcoh)), 'coh', zeros(size(st.coh)));
    rng(1);
    for k = 1:P.nnull
        pr = zeros(1, numel(segBlock));
        for b = 1:2
            src = find(segBlock == b); oth = find(segBlock == 3 - b);
            if isempty(oth), oth = src; end
            pr(src) = oth(randi(numel(oth), 1, numel(src)));
        end
        sn = comod_stats(sg, P.bands, pr);
        nl.cohb(:,:,k) = sn.cohb; nl.pcohb(:,:,k) = sn.pcohb; nl.psi(:,:,k) = sn.psi;
        nl.pcoh = nl.pcoh + sn.pcoh/P.nnull; nl.coh = nl.coh + sn.coh/P.nnull;
    end
    Q.(conds{c,1}).null = struct('cohb_mean', mean(nl.cohb,3), 'cohb_sd', std(nl.cohb,0,3), ...
        'pcohb_mean', mean(nl.pcohb,3), 'pcohb_sd', std(nl.pcohb,0,3), 'psi_mean', mean(nl.psi,3), ...
        'psi_sd', std(nl.psi,0,3), 'pcoh_mean', single(nl.pcoh), 'coh_mean', single(nl.coh), ...
        'p_pcohb', (1 + sum(nl.pcohb >= st.pcohb, 3))/(P.nnull + 1), ...
        'p_cohb', (1 + sum(nl.cohb >= st.cohb, 3))/(P.nnull + 1));
end

% depth: windows before the reports, split at the median depth
Q.depth_windows = win; Q.depth = wdep;
segW = comod_segments(Eall, Yall, P.fs_g, P.seglen, P.fmax, win);
okW = squeeze(all(all(isfinite(segW.Fe),1),2))' & isfinite(wdep);
Q.n_windows = sum(okW);
md = median(wdep(okW));
hi = find(okW & wdep > md); lo = find(okW & wdep < md);
if numel(hi) < 4 || numel(lo) < 4                           % ties at the median: move them to the smaller side
    if numel(hi) <= numel(lo), hi = find(okW & wdep >= md); else, lo = find(okW & wdep <= md); end
end
Q.n_hi = numel(hi); Q.n_lo = numel(lo);
if min(numel(hi), numel(lo)) >= 4
    m = min(numel(hi), numel(lo));
    rng(2);
    for c = 1:size(conds,1)
        sg = segW; sg.Fy = segW.Fy(conds{c,2},:,:);
        acc = struct('hi', 0, 'lo', 0, 'psi_hi', 0, 'psi_lo', 0, 'coh_hi', 0, 'coh_lo', 0);
        for d = 1:P.ndraw
            u = false(1, numel(wdep)); u(hi(randperm(numel(hi), m))) = true;
            sh = comod_stats(sg, P.bands, [], u);
            u = false(1, numel(wdep)); u(lo(randperm(numel(lo), m))) = true;
            sl = comod_stats(sg, P.bands, [], u);
            acc.hi = acc.hi + sh.pcohb/P.ndraw; acc.lo = acc.lo + sl.pcohb/P.ndraw;
            acc.coh_hi = acc.coh_hi + sh.cohb/P.ndraw; acc.coh_lo = acc.coh_lo + sl.cohb/P.ndraw;
            acc.psi_hi = acc.psi_hi + sh.psi/P.ndraw; acc.psi_lo = acc.psi_lo + sl.psi/P.ndraw;
        end
        acc.m = m; acc.depth_hi = mean(wdep(hi)); acc.depth_lo = mean(wdep(lo));
        Q.(conds{c,1}).depth = acc;
    end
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
