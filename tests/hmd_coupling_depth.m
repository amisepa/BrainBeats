% HMD_COUPLING_DEPTH - Brain-heart coupling during meditation and its
% relation to self-reported meditative depth, with respiration as a
% confound, on the series of HMD_COUPLING_CACHE.
%
% Per recording (both 35-min meditation blocks):
%   A. Coupling: COMPUTE_COUPLING (conditional GC EEG band <-> heart period,
%      four regions x four bands, HC3 F-tests, FDR), with respiration as an
%      exogenous input in two models: 'belt' (the respiration signal,
%      linear lags 0..q: respiratory sinus arrhythmia and any linear
%      respiratory drive) and 'belt+' (also breath amplitude and breathing
%      rate per beat: slow changes of breathing pattern, which move both
%      heart period and EEG power). Null: each block's EEG paired with the
%      other block's heart and respiration (block swap, both ways).
%   B. Depth: the same VARX equations fitted once on all the data, then
%      local GC in each report window (60 s ending 3 s before the report):
%      log of the window's residual sum of squares without and with the
%      source's lags (a windowed local transfer entropy, Lizier et al.,
%      2008, times 2 ln 2). Per recording, the slope of local GC on depth
%      (with the block as covariate), and again with the window's breathing
%      rate, breath amplitude and mean heart period as covariates. Also a
%      moderation test: the source's lags interacted with depth in the
%      target equation (own lags and respiration x depth also in, so that a
%      change of the respiratory drive or of the target's own dynamics with
%      depth is not read as a change of coupling); signed by the direction
%      of the coupling (positive = stronger coupling when deeper).
%
% Usage:
%   hmd_coupling_depth(shard, nshard)    % per recording -> results/<name>.mat
%
% Group statistics: HMD_COUPLING_SUMMARY.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function hmd_coupling_depth(shard, nshard)

if nargin < 1, shard = 1; nshard = 1; end
[~, valDir] = hmd_paths(false);
inDir = fullfile(valDir, 'series'); outDir = fullfile(valDir, 'results');
if ~exist(outDir, 'dir'), mkdir(outDir); end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'functions'));
warning('off', 'BrainBeats:coupling');

copt = struct('window', Inf, 'maxlag', 5, 'maxlag_own', 8, 'maxlag_white', 10, 'nboot', 0, 'seed', 0);
files = dir(fullfile(inDir, 'sub-*_ses*.mat'));
for i = shard:nshard:numel(files)
    [~, nm] = fileparts(files(i).name);
    outF = fullfile(outDir, [nm '.mat']);
    if exist(outF, 'file'), continue; end
    R = load(fullfile(inDir, files(i).name));
    if isfield(R, 'error'), fprintf('%s skipped: %s\n', nm, R.error); continue; end
    t0 = tic;
    Q = struct('name', nm, 'sub', R.sub, 'ses', R.ses);
    S = R.S;
    variants = {'belt', 1; 'beltplus', 1:3};
    for v = 1:size(variants,1)
        Sv = S; Sv.resp = S.resp(variants{v,2}, :);
        names = strsplit(S.resp_source, '+'); Sv.resp_source = strjoin(names(variants{v,2}), '+');
        % A. coupling, real and block-swapped
        try
            out = compute_coupling(Sv, copt);
            Q.(variants{v,1}).table = out.table;
            Q.(variants{v,1}).models = out.models;
            Q.(variants{v,1}).resp_heart_coh = out.resp_heart_coh;
            Q.(variants{v,1}).warnings = out.warnings;
        catch err
            Q.(variants{v,1}).error = err.message;
        end
        for sw = 1:2
            try
                outN = compute_coupling(block_swap(Sv, sw), copt);
                Q.(variants{v,1}).null(sw).table = outN.table;
            catch err
                Q.(variants{v,1}).null(sw).error = err.message;
            end
        end
        % B. depth
        mdl = [];
        if isfield(Q.(variants{v,1}), 'models'), mdl = Q.(variants{v,1}).models; end
        Q.(variants{v,1}).depth = depth_analysis(Sv, R, copt, mdl);
    end
    save(outF, '-struct', 'Q');
    fprintf('%s done in %.0f s\n', nm, toc(t0));
end
fprintf('shard %d done\n', shard);


function Sn = block_swap(S, dir)
% EEG of one block with the heart period and respiration of the other,
% both cut to the shorter block
sep = find(isnan(S.t), 1);
b1 = 1:sep-1; b2 = sep+1:numel(S.t);
n = min(numel(b1), numel(b2));
if dir == 1, ie = b1(1:n); ih = b2(1:n); else, ie = b2(1:n); ih = b1(1:n); end
Sn = S;
Sn.t = S.t(ie); Sn.eeg = S.eeg(:,:,ie); Sn.heart = S.heart(ih); Sn.resp = S.resp(:, ih);


function D = depth_analysis(S, R, opt, mdl)
% Local GC per report window and moderation by depth (see the header)
fso = S.fs_out; nb = size(S.bands,1); nr = numel(S.regions);
pmax = round(opt.maxlag*fso); pown = round(opt.maxlag_own*fso);
U = S.resp; nu = size(U,1);
rep = R.rep; depth = R.depth; cond = R.cond;
rk = unique(rep(rep > 0));
% window covariates (raw series): breathing rate, breath amplitude, mean heart period
cov = nan(numel(rk), 3);
for k = 1:numel(rk)
    in = rep == rk(k);
    cov(k,:) = [mean(R.S.resp(3,in), 'omitnan') mean(R.S.resp(2,in), 'omitnan') mean(S.heart(in), 'omitnan')];
end
wd = arrayfun(@(k) depth(find(rep == k, 1)), rk);
wc = arrayfun(@(k) cond(find(rep == k, 1)), rk);
D = struct('reports', rk, 'depth', wd, 'cond', wc, 'cov', cov, ...
    'lgc', nan(nr, nb, 2, numel(rk)), 'nrows', zeros(1, numel(rk)), ...
    'slope', nan(nr, nb, 2), 'slope_cov', nan(nr, nb, 2), 'mod_t', nan(nr, nb, 2), 'mod_b', nan(nr, nb, 2), ...
    'rsa_lgc', nan(nr, numel(rk)), 'rsa_slope', nan(1, nr), 'rsa_slope_cov', nan(1, nr));
for r = 1:nr
    X = [reshape(S.eeg(r,:,:), nb, []); S.heart];
    nv = nb + 1; ih = nv;
    W = detrend_std([X; U]);
    Xw = W(1:nv,:); Uw = W(nv+1:end,:);
    maxcoef = floor(sum(all(isfinite(W),1))/10);
    if numel(mdl) >= r && ~isempty(mdl(r).P)          % orders of COMPUTE_COUPLING's model
        crit = struct('P', mdl(r).P, 'qx', mdl(r).order_resp(:));
    else
        [~, ~, crit] = var_order(Xw, pmax, Uw, pown, maxcoef);
    end
    [~, ~, info] = var_fit(Xw, crit.P, [], Uw, crit.qx);
    rows = info.rows;
    [Z, cols] = var_design(Xw, Uw, rows, crit.P, crit.qx);
    pm = max(crit.P(:));
    wrow = rep(rows);                                   % report window of each fitted time point
    D.nrows = arrayfun(@(k) sum(wrow == k), rk);
    use = D.nrows >= 20;
    dc = nan(1, numel(rows));                           % depth, centered over the windows
    inW = wrow > 0;
    dc(inW) = depth(rows(inW)) - mean(wd(use));
    for b = 1:nb
        for dir = 1:2
            if dir == 1, src = b; tgt = ih; else, src = ih; tgt = b; end
            m = cols(tgt,:);
            isSrc = false(1, size(Z,1)); for k = 1:pm, isSrc((k-1)*nv + src) = true; end
            isSrc = isSrc & m;
            y = Xw(tgt, rows)';
            eu = y - Z(m,:)' * (Z(m,:)' \ y);
            er = y - Z(m & ~isSrc,:)' * (Z(m & ~isSrc,:)' \ y);
            lg = arrayfun(@(k) log(sum(er(wrow == k).^2) / sum(eu(wrow == k).^2)), rk);
            lg(~use) = NaN;
            D.lgc(r, b, dir, :) = lg;
            [D.slope(r,b,dir), D.slope_cov(r,b,dir)] = slopes(lg, wd, wc, cov);
            % moderation: source, own and respiration lags x depth
            isOwn = false(1, size(Z,1)); for k = 1:pm, isOwn((k-1)*nv + tgt) = true; end
            isU = false(1, size(Z,1)); isU(nv*pm+1:end) = true;
            isOwn = isOwn & m; isU = isU & m;
            sel = inW & ismember(wrow, rk(use));
            if numel(unique(dc(sel))) < 2, continue; end
            Zm = Z(m, sel)';
            Zi = [Z(isSrc, sel)' Z(isOwn, sel)' Z(isU, sel)'] .* dc(sel)';
            ns = sum(isSrc); srcCols = find(isSrc(m));
            [bhat, C] = hc3([Zm Zi], y(sel));
            bsrc = bhat(srcCols); cvec = zeros(numel(bhat), 1); cvec(size(Zm,2) + (1:ns)) = sign(sum(bsrc));
            D.mod_b(r,b,dir) = cvec' * bhat;
            D.mod_t(r,b,dir) = D.mod_b(r,b,dir) / sqrt(cvec' * C * cvec);
        end
    end
    % respiration -> heart, local (RSA strength) per window
    m = cols(ih,:); isU = false(1, size(Z,1)); isU(nv*pm+1:end) = true; isU = isU & m;
    y = Xw(ih, rows)';
    eu = y - Z(m,:)' * (Z(m,:)' \ y);
    er = y - Z(m & ~isU,:)' * (Z(m & ~isU,:)' \ y);
    lg = arrayfun(@(k) log(sum(er(wrow == k).^2) / sum(eu(wrow == k).^2)), rk); lg(~use) = NaN;
    D.rsa_lgc(r,:) = lg;
    [D.rsa_slope(r), D.rsa_slope_cov(r)] = slopes(lg, wd, wc, cov);
end


function [s0, s1] = slopes(lg, d, c, cov)
% Slope of local GC on depth: with the block as covariate (s0), and also
% with breathing rate, breath amplitude and mean heart period (s1)
ok = isfinite(lg(:)) & isfinite(d(:));
[s0, s1] = deal(NaN);
if sum(ok) < 6 || numel(unique(d(ok))) < 2, return; end
y = lg(ok)'; dd = d(ok)'; cc = c(ok)';
B = [ones(sum(ok),1) dd];
if numel(unique(cc)) > 1, B = [B cc - mean(cc)]; end
b = B \ y; s0 = b(2);
cv = cov(ok,:); okc = all(isfinite(cv), 2);
if sum(okc) < 8, return; end
cv = (cv(okc,:) - mean(cv(okc,:))) ./ max(std(cv(okc,:)), eps);
B1 = [B(okc,:) cv];
if rank(B1) < size(B1,2), return; end
b = B1 \ y(okc); s1 = b(2);


function [b, C] = hc3(Z, y)
% Least squares by QR and its HC3 covariance (MacKinnon & White, 1985)
[Q, R] = qr(Z, 0);
b = R \ (Q'*y);
e = y - Z*b;
h = sum(Q.^2, 2);
G = R \ (Q' .* (e ./ max(1 - h, eps))');
C = G*G';


function Y = detrend_std(X)
% As in COMPUTE_COUPLING: mean and slope removed per run of complete
% samples, then each row scaled to unit variance
Y = nan(size(X));
ok = all(isfinite(X), 1);
d = diff([false ok false]);
runs = [find(d == 1); find(d == -1) - 1]';
for k = 1:size(runs,1)
    idx = runs(k,1):runs(k,2);
    if numel(idx) < 10, continue; end
    t = (1:numel(idx))';
    Dm = [ones(numel(idx),1) t - mean(t)];
    Y(:, idx) = X(:, idx) - (Dm*(Dm \ X(:, idx)'))';
end
Y = Y ./ std(Y, 0, 2, 'omitnan');
