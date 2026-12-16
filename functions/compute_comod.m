% COMPUTE_COMOD - Brain-heart comodulation coherence: how strongly the
% power of each EEG rhythm and the heart period fluctuate together, at each
% speed of fluctuation (modulation frequency), with and without the part
% that respiration explains.
%
% EEG rhythms (2-30 Hz) and the heart period (fluctuating below 0.5 Hz)
% share no frequency, so the coherence of the raw EEG with a heart signal
% only measures the cardiac field. They do share the modulation frequency:
% the slow fluctuations of EEG power and of the heart period. For each
% channel and carrier frequency, the log power envelope of the EEG (on a
% 4-5 Hz grid) is set against the heart period (each NN interval placed at
% its middle):
%   - coherence (total) and partial coherence given respiration (the
%     respiration signal, breath amplitude and breathing rate when a
%     respiration channel is given; the ECG- or PPG-derived respiration
%     otherwise), per modulation frequency (Welch: segments of 'seglen' s,
%     50% overlap, linear trend removed, Hann taper) and per modulation band
%     (LF 0.04-0.15 Hz, HF 0.15-0.4 Hz: mean over its frequencies, so that
%     a delay between the two does not lower it);
%   - lag (s): the slope of the phase of the partial coherency over each
%     band, > 0 when the EEG envelope changes first, with its 95%
%     confidence interval (jackknife over the segments). A lag is temporal
%     precedence, not causation: a common driver reaching the cortex and the
%     heart at different delays gives one too. Direction is tested by the
%     Granger model (COMPUTE_COUPLING);
%   - with an ECG channel, a reference: the same measures for the ECG
%     channel's own envelopes, i.e. what a cardiac signal leaking into the
%     EEG gives (high coherence, lag near 0 s: an EEG coupling at a clearly
%     different lag is not leakage). The ECG envelope is not used as a
%     conditioning series: it follows the heart rate itself, so that
%     conditioning on it would remove the coupling to be measured.
% The partial coherence removes respiration as well as the respiration
% series measures it: with a noisy proxy (ECG- or PPG-derived), part of a
% common respiratory drive remains.
% Null: the heart and respiration series circularly shifted against the EEG
% over the joined runs of complete data, by a random offset (>= one segment;
% 'nnull' shifts). It keeps every series' own dynamics, the overlap between
% segments and the number of segments, so the bias of coherence (about
% 1/K) is the same. Values are reported as the excess over the null mean,
% p = share of shifts at least as large.
%
% Usage:
%   out = compute_comod(X, fs, NN_t, NN, resp, opt)
%
% INPUTS:
%   X     - nChan x nPts EEG (cardiac field removed: GET_COUPLING_SERIES),
%           NaN where samples are missing. Gaps of up to 1 s are bridged
%           (the envelope is interpolated over them); a channel with no signal
%           is left out (NaN in the outputs)
%   fs    - sampling rate (Hz)
%   NN_t  - times (s, sample 1 = 0) of the beat closing each NN interval
%   NN    - NN intervals (s)
%   resp  - struct (fields optional): .signal (1 x nPts respiration
%           channel), .series (nR x Ts other respiration proxies) at .t
%           (1 x Ts, s) with .names
%   opt   - struct (all optional):
%     .synthetic - logical per NN interval: synthetic beats (CLEAN_RR); the
%                  intervals ending or starting with one are left out
%     .ecg       - 1 x nPts ECG channel, for the control
%     .regions   - struct array (name, chans) for the summaries (default:
%                  one region with all channels)
%     .bands, .band_names - EEG bands of the summaries (default [1 4; 4 8;
%                  8 13; 13 30], delta theta alpha beta)
%     .carriers  - carrier frequencies (Hz; default 14 log-spaced from
%                  max(2, lowest band edge) to min(28, highest band edge),
%                  plus the center of each band left without any)
%     .seglen    - segment length (s), or 'auto' (default: 60 s, 30 s when
%                  the data give fewer than 20 segments of 60 s)
%     .mod_bands - modulation bands (Hz; default [0.04 0.15; 0.15 0.4])
%     .fmax      - highest modulation frequency kept (Hz; default 0.5)
%     .nnull     - circular shifts (default 500)
%     .nnull_ecg - circular shifts of the ECG reference (default 50)
%     .nn_stamp  - 'middle' (default) or 'end': where each NN interval is
%                  placed in time; at its closing beat it lags by half a beat
%                  (a spurious lead of the EEG of ~0.4 s)
%     .seed      - random seed (default 0)
%
% OUTPUT (out fields):
%   carriers, f (modulation frequencies, Hz), mod_bands, mod_names, bands,
%   band_names,
%   seglen, fs_g (grid rate), K (segments), cond_names (conditioning series)
%   coh, pcoh           - nChan x nCarriers x nF coherence and partial
%                         coherence (single); coh_null, pcoh_null: null means
%   chan                - per channel x carrier x modulation band: coh,
%                         pcoh, coh_null, pcoh_null (null means), p_coh,
%                         p_pcoh, lag (s), psi (phase-slope index of the
%                         partial coherency, Nolte et al., 2008)
%   band                - per channel x EEG band x modulation band (mean over
%                         the band's carriers): coh, pcoh (excess over the
%                         null mean), p (pcoh), p_corr (corrected over
%                         channels, bands and modulation bands),
%                         lag, lag_lo, lag_hi (s, 95% confidence interval);
%                         coh_p, coh_p_corr, coh_lag, coh_lag_lo, coh_lag_hi:
%                         the same for coh
%   ecg_ref             - with an ECG: per carrier x modulation band, coh,
%                         pcoh, their null means, p_pcoh and lag of the ECG
%                         channel's envelopes
%   table               - per region, band and modulation band: measure
%                         COH, PCOH (given respiration) and LAG (s), and
%                         the same for region 'ECG channel'; value (excess
%                         over the null mean, mean over the region's
%                         channels and the band's carriers), p (circular
%                         shifts), null_mean, lo and hi (95% confidence
%                         interval of LAG), p_corr (corrected over the PCOH rows
%                         of the regions; COH rows among themselves)
%   p_corr holds the share of recordings with any false positive at 5%:
%   largest z-score over the tests, for the real pairing and for each
%   shift, each standardized with the shifts at least one segment away
%   from it. p alone is for description: neighboring shifts are alike, so
%   it is too small in the extreme, above all below ~6 min of clean data
%   breath_rate         - median breathing rate (breaths/min; respiration
%                         channel only)
%   warnings            - cell array of text warnings
%
% REFERENCES:
%   Bendat, J.S. & Piersol, A.G. (2010). Random Data, 4th ed. Wiley.
%   Nolte, G. et al. (2008). Phys Rev Lett 100, 234101.
%   Piper, D. et al. (2014). New J Phys 16, 115012.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function out = compute_comod(X, fs, NN_t, NN, resp, opt)

if nargin < 6, opt = struct; end
if nargin < 5 || isempty(resp), resp = struct; end
[nChan, nPts] = size(X);
opt = set_default(opt, 'bands', [1 4; 4 8; 8 13; 13 30]);
opt = set_default(opt, 'band_names', {'delta' 'theta' 'alpha' 'beta'});
if ~isfield(opt, 'carriers') || isempty(opt.carriers)
    lo = max(2, min(opt.bands(:,1))); hi = min(28, max(opt.bands(:,2)));
    opt.carriers = [];
    if hi > lo, opt.carriers = logspace(log10(lo), log10(hi), 14); end
    for b = 1:size(opt.bands, 1)                  % a band above 28 Hz, or too narrow
        if ~any(opt.carriers >= opt.bands(b,1) & opt.carriers < opt.bands(b,2))
            opt.carriers = [opt.carriers sqrt(prod(opt.bands(b,:)))];
        end
    end
    opt.carriers = sort(opt.carriers(opt.carriers < fs/2));
end
opt = set_default(opt, 'seglen', 'auto');
opt = set_default(opt, 'mod_bands', [0.04 0.15; 0.15 0.4]);
opt = set_default(opt, 'mod_names', {'LF' 'HF'});
opt = set_default(opt, 'fmax', 0.5);
opt = set_default(opt, 'nnull', 500);
opt = set_default(opt, 'nnull_ecg', 50);
opt = set_default(opt, 'seed', 0);
opt = set_default(opt, 'synthetic', false(size(NN)));
opt = set_default(opt, 'nn_stamp', 'middle');
opt = set_default(opt, 'ecg', []);
opt = set_default(opt, 'regions', struct('name', 'all', 'chans', 1:nChan));
out.warnings = {};
car = opt.carriers(:)'; nc = numel(car); nmb = size(opt.mod_bands, 1);
step = floor(fs/4); fs_g = fs/step;                % grid of >= 4 Hz, a whole number of samples per bin

% EEG envelopes (nChan*nc x nB, row = channel + (carrier-1)*nChan)
dead = ~(max(X, [], 2) > min(X, [], 2));            % flat (e.g. the recording reference) or all NaN
if all(dead), error('compute_comod: no channel with a signal.'), end
if any(dead)
    out.warnings{end+1} = sprintf('%d channel(s) without signal left out of the comodulation coherence.', sum(dead));
end
[Xb, gap] = bridge_gaps(X(~dead,:), round(fs));
[Eg, tg] = comod_envelopes(Xb, fs, car, fs_g);
nB = numel(tg);
Eg = reshape(Eg, [], nB);
Eg(:, any(reshape(movmax(gap(1:nB*step), 2*round(fs/2) + 1), step, []), 1)) = NaN;   % the filters' reach
Eg = bridge_gaps(Eg, ceil(3*fs_g));
E = zeros(nChan*nc, nB, 'single');                  % channels without signal: 0 (coherence NaN)
E(repmat(~dead, nc, 1), :) = Eg;
clear Xb Eg

% Heart period at the middle of each interval; intervals with a synthetic
% beat, or outside 0.25-2 s, left out
NN_t = NN_t(:)'; NN = NN(:)'; syn = logical(opt.synthetic(:)');
bad = syn | [false syn(1:end-1)] | ~(NN >= 0.25 & NN <= 2);
okb = ~bad;
tStamp = NN_t - strcmpi(opt.nn_stamp, 'middle')*NN/2;
h = interp1(tStamp(okb), 1000*NN(okb), tg, 'pchip', NaN);
kk = interp1(NN_t, 1:numel(NN_t), tg, 'next', NaN);   % interval holding each grid point
kk(tg < NN_t(1) - NN(1)) = NaN;
inval = isnan(kk); inval(~inval) = bad(kk(~inval));
in = find(~inval);                                    % between two beats with no interval (missing beats)
inval(in) = tg(in) < NN_t(kk(in)) - NN(kk(in)) - 0.5;
h(inval) = NaN;

% Conditioning series
Y = h; names = {};
out.breath_rate = NaN;
if isfield(resp, 'signal') && ~isempty(resp.signal)
    r = double(resp.signal(:)');
    if max(r) > min(r)
        r = fillmissing(r, 'linear', 'EndValues', 'nearest');
        r1 = mean(reshape(r(1:nB*step), step, []), 1);
        [r2, r3] = breaths(r, fs, tg);
        Y = [Y; r1; r2; r3]; names = [names {'resp' 'breath_amp' 'breath_rate'}];
        out.breath_rate = median(r3, 'omitnan');
    end
    if out.breath_rate < 60*opt.mod_bands(1,2)
        out.warnings{end+1} = sprintf(['Breathing at %.1f per min falls in the LF band (below %.0f per min): ' ...
            'LF coupling depends on how well respiration is conditioned.'], out.breath_rate, 60*opt.mod_bands(1,2));
    end
end
if isfield(resp, 'series') && ~isempty(resp.series)
    for j = 1:size(resp.series, 1)
        z = double(resp.series(j,:)); ts = resp.t(:)';
        in = isfinite(z) & isfinite(ts);
        if sum(in) < 10, continue; end
        ts = ts(in);
        z = interp1(ts, z(in), tg, 'linear', NaN);
        z(interp1(ts, ts, tg, 'next', NaN) - interp1(ts, ts, tg, 'previous', NaN) > 5) = NaN;   % no sample for > 5 s
        Y = [Y; z]; names = [names resp.names(j)]; %#ok<AGROW>
    end
end
% A series with no variance, or that leaves less than half of the segments
Ls = round(30*fs_g); base = all(isfinite(E), 1) & isfinite(h);
for j = numel(names):-1:1
    z = Y(1+j,:); in = base & isfinite(z);
    if ~any(in) || max(z(in)) == min(z(in)) || count_segments(in, Ls) < 0.5*count_segments(base, Ls)
        out.warnings{end+1} = sprintf('Respiration series ''%s'' left out of the partial coherence: flat, or too many gaps.', names{j});
        Y(1+j,:) = []; names(j) = [];
    end
end
nR = numel(names);
if nR == 0
    out.warnings{end+1} = ['No respiration: the partial coherence equals the coherence, and HF coupling may be ' ...
        'the respiratory drive of both the heart and the EEG.'];
end
hasEcg = ~isempty(opt.ecg);
if hasEcg
    ec = double(opt.ecg(:)');
    ec = double(reshape(comod_envelopes(ec, fs, car, fs_g), nc, []));   % single envelopes would turn Y to single
    if count_segments(base & all(isfinite(ec), 1), Ls) < 0.9*count_segments(base, Ls)
        hasEcg = false;                                % flat or interrupted: it would cost EEG segments
        out.warnings{end+1} = 'No ECG reference: the ECG channel is flat or interrupted.';
    else
        Y = [Y; ec];
    end
end

% Segments
valid = all(isfinite(E), 1) & all(isfinite(Y), 1);
if strcmpi(opt.seglen, 'auto')
    opt.seglen = 60;
    if count_segments(valid, round(60*fs_g)) < 20, opt.seglen = 30; end
end
Ls = round(opt.seglen*fs_g);
seg = comod_segments(E, Y, fs_g, opt.seglen, opt.fmax);
K = numel(seg.start);
if K < 4 + nR
    error('compute_comod: %d segments of %g s, too few for the coherence (at least %d).', K, opt.seglen, 4 + nR)
end
if K < 20
    out.warnings{end+1} = sprintf(['%d segments of %g s: coherence is biased upward (about 1/K) and the partial ' ...
        'coherence more so; the null shares the bias, but single values are noisy.'], K, opt.seglen);
end
iy = 1:1+nR;                                       % heart, respiration
sg = seg; sg.Fy = seg.Fy(iy,:,:);
st = comod_stats(sg, opt.mod_bands);

% Null: the heart and respiration series circularly shifted against the
% EEG over the joined runs of complete data (the same segments, so the same K
% and bias; each series keeps its dynamics, and the segments their overlap)
d0 = diff([false valid false]);
runs = [find(d0 == 1); find(d0 == -1) - 1]';
runs = runs(runs(:,2) - runs(:,1) + 1 >= Ls, :);
win = [seg.start(:) seg.start(:) + Ls - 1];
% the runs joined end to end, each one level with the end of the previous
% one, and the wrap levelled by a linear ramp: a shifted segment across a
% join or the wrap has no step (a step dominates the low-frequency spectra
% of its segment); inside a run the offsets and the ramp are removed by the
% per-segment detrending. A shift within each run instead gives a run
% shorter than 2 segments a single possible shift, hence a null with no
% spread and p-values near 0 or 1 (HMD, EEG and heart of different
% participants: 24% of the cells at p < .05).
ne = max(1, round(2*fs_g));
Yc = []; pos = [];
for j = 1:size(runs, 1)
    Z = Y(:, runs(j,1):runs(j,2));
    if j > 1, Z = Z + mean(Yc(:, end-ne+1:end), 2) - mean(Z(:, 1:ne), 2); end
    Yc = [Yc Z]; pos = [pos runs(j,1):runs(j,2)]; %#ok<AGROW>
end
L = size(Yc, 2);
jump = mean(Yc(:, end-ne+1:end), 2) - mean(Yc(:, 1:ne), 2);
Yc = Yc - jump .* ((0:L-1) - (ne-1)/2)/(L - ne);
rs0 = rng; rng(opt.seed);                          % the caller's random stream is restored
off = randi([Ls L - Ls], 1, opt.nnull);
rng(rs0);
nE = size(E, 1); nF = numel(seg.f); nn = opt.nnull;
[Ncoh, Npc] = deal(zeros(nE, nmb, nn));
[mc, mp] = deal(zeros(nE, nF));
keepY = cell(1, min(nn, opt.nnull_ecg)); keepU = keepY;
E0 = zeros(0, size(E, 2));
for k = 1:nn
    Ysh = Y;
    Ysh(:, pos) = circshift(Yc, off(k), 2);
    if k > numel(keepY), Ysh = Ysh(iy,:); end          % the ECG rows serve the first shifts only
    sy = comod_segments(E0, Ysh, fs_g, opt.seglen, opt.fmax, win);
    use = sy.n == Ls;
    sn = sg; sn.Fy = sy.Fy(iy,:,:);
    s = comod_stats(sn, opt.mod_bands, [], use);
    Ncoh(:,:,k) = s.cohb; Npc(:,:,k) = s.pcohb;
    mc = mc + s.coh/nn; mp = mp + s.pcoh/nn;
    if k <= numel(keepY), keepY{k} = sy.Fy; keepU{k} = use; end
end
dst = abs(off - off'); far = double(min(dst, L - dst) >= Ls);   % shifts at least one segment apart

% Per channel x carrier
rs = @(A) reshape(A, nChan, nc, []);
pnull = @(real, N) (1 + sum(N >= real, 3)) ./ (1 + sum(isfinite(N), 3)) + 0*real;   % NaN without a statistic
out.carriers = car; out.f = seg.f(:)'; out.mod_bands = opt.mod_bands; out.mod_names = opt.mod_names;
out.seglen = opt.seglen; out.fs_g = fs_g; out.K = K; out.cond_names = names;
out.bands = opt.bands; out.band_names = opt.band_names;
out.coh = single(rs(st.coh)); out.pcoh = single(rs(st.pcoh));
out.coh_null = single(rs(mc)); out.pcoh_null = single(rs(mp));
lag = nan(nE, nmb);
for b = 1:nmb
    in = seg.f >= opt.mod_bands(b,1) & seg.f < opt.mod_bands(b,2);
    lag(:,b) = phase_lag(st.Cp(:, in), seg.f(in));
end
C = struct('coh', rs(st.cohb), 'pcoh', rs(st.pcohb), 'coh_null', rs(mean(Ncoh, 3, 'omitnan')), ...
    'pcoh_null', rs(mean(Npc, 3, 'omitnan')), 'p_coh', rs(pnull(st.cohb, Ncoh)), 'p_pcoh', rs(pnull(st.pcohb, Npc)), ...
    'lag', rs(lag), 'psi', rs(st.psi));

% ECG reference: the ECG channel's own envelopes set against the heart
% period, as the EEG envelopes (what a cardiac signal leaking into the EEG
% would give: high coherence at a lag near 0 s)
if hasEcg
    sF = sg; sF.Fe = seg.Fy(1+nR+(1:nc),:,:);
    sE = comod_stats(sF, opt.mod_bands);
    [NeC, NeP] = deal(nan(nc, nmb, numel(keepY)));
    for k = 1:numel(keepY)
        sF.Fy = keepY{k}(iy,:,:);
        s = comod_stats(sF, opt.mod_bands, [], keepU{k});
        NeC(:,:,k) = s.cohb; NeP(:,:,k) = s.pcohb;
    end
    lagE = nan(nc, nmb);
    for b = 1:nmb
        in = seg.f >= opt.mod_bands(b,1) & seg.f < opt.mod_bands(b,2);
        lagE(:,b) = phase_lag(sE.Cp(:, in), seg.f(in));
    end
    out.ecg_ref = struct('coh', sE.cohb, 'pcoh', sE.pcohb, 'coh_null', mean(NeC, 3, 'omitnan'), ...
        'pcoh_null', mean(NeP, 3, 'omitnan'), 'p_pcoh', pnull(sE.pcohb, NeP), 'lag', lagE);
end
out.chan = C;

% Jackknife of the lags: the statistics without 2 neighboring (overlapping)
% segments at a time
nJ = K - 1;
[Jc, Jt, JcE] = deal(cell(1, nJ));
for k = 1:nJ
    use = true(1, K); use(k:k+1) = false;
    sj = comod_stats(sg, opt.mod_bands, [], use);
    Jc{k} = single(sj.Cp); Jt{k} = single(sj.Ct);
    if hasEcg, sF.Fy = seg.Fy(iy,:,:); JcE{k} = single(comod_stats(sF, opt.mod_bands, [], use).Cp); end
end

% Summaries per region x band x modulation band (channels and carriers averaged)
rows = {}; Rv = []; Rn = []; Tv = []; Tn = [];      % regions, PCOH then COH: value, shifts
nbd = size(opt.bands, 1);
for r = 1:numel(opt.regions)
    ch = opt.regions(r).chans(:)';
    for b = 1:nbd
        cc = find(car >= opt.bands(b,1) & car < opt.bands(b,2));
        if isempty(cc), continue; end
        R = reshape(ch(:) + (cc - 1)*nChan, 1, []);   % rows of E
        for m = 1:nmb
            nmN = opt.mod_names{m};
            add('COH', st.cohb(R,m), Ncoh(R,m,:));
            add('PCOH', st.pcohb(R,m), Npc(R,m,:));
            in = seg.f >= opt.mod_bands(m,1) & seg.f < opt.mod_bands(m,2);
            rows(end+1,:) = [{opt.regions(r).name, opt.band_names{b}, 'LAG', nmN}, lag_ci(st.Cp, Jc, R, in, seg.f)]; %#ok<AGROW>
        end
    end
end
if hasEcg
    for b = 1:nbd
        cc = find(car >= opt.bands(b,1) & car < opt.bands(b,2));
        if isempty(cc), continue; end
        for m = 1:nmb
            nmN = opt.mod_names{m};
            nmu = squeeze(mean(NeP(cc,m,:), 1, 'omitnan')); val = mean(sE.pcohb(cc,m));
            rows(end+1,:) = {'ECG channel', opt.band_names{b}, 'PCOH', nmN, val - mean(nmu, 'omitnan'), ...
                pval(nmu, val), mean(nmu, 'omitnan'), NaN, NaN}; %#ok<AGROW>
            in = seg.f >= opt.mod_bands(m,1) & seg.f < opt.mod_bands(m,2);
            rows(end+1,:) = [{'ECG channel', opt.band_names{b}, 'LAG', nmN}, lag_ci(sE.Cp, JcE, cc, in, seg.f)]; %#ok<AGROW>
        end
    end
end
% The same per channel
sz = [nChan nbd nmb];
B = struct('coh', nan(sz), 'pcoh', nan(sz), 'p', nan(sz), 'p_corr', nan(sz), ...
    'lag', nan(sz), 'lag_lo', nan(sz), 'lag_hi', nan(sz), 'coh_p', nan(sz), 'coh_p_corr', nan(sz), ...
    'coh_lag', nan(sz), 'coh_lag_lo', nan(sz), 'coh_lag_hi', nan(sz));
Nb = nan([sz nn]); vb = nan(sz); Nt = Nb; vt = vb;          % partial, total
for b = 1:nbd
    cc = find(car >= opt.bands(b,1) & car < opt.bands(b,2));
    if isempty(cc), continue; end
    for m = 1:nmb
        in = seg.f >= opt.mod_bands(m,1) & seg.f < opt.mod_bands(m,2);
        pick = @(A) reshape(mean(reshape(A((1:nChan)' + (cc(:)' - 1)*nChan, m, :), nChan, numel(cc), []), 2), nChan, []);
        N = pick(Npc); v = pick(st.pcohb); Nb(:,b,m,:) = N; vb(:,b,m) = v;
        B.pcoh(:,b,m) = v - mean(N, 2);
        B.p(:,b,m) = (1 + sum(N >= v, 2))/(1 + nn) + 0*v;
        N = pick(Ncoh); w = pick(st.cohb); Nt(:,b,m,:) = N; vt(:,b,m) = w;
        B.coh(:,b,m) = w - mean(N, 2);
        B.coh_p(:,b,m) = (1 + sum(N >= w, 2))/(1 + nn) + 0*w;
        for c = find(isfinite(v))'
            l = lag_ci(st.Cp, Jc, c + (cc(:)' - 1)*nChan, in, seg.f);
            [B.lag(c,b,m), B.lag_lo(c,b,m), B.lag_hi(c,b,m)] = l{[1 4 5]};
            l = lag_ci(st.Ct, Jt, c + (cc(:)' - 1)*nChan, in, seg.f);
            [B.coh_lag(c,b,m), B.coh_lag_lo(c,b,m), B.coh_lag_hi(c,b,m)] = l{[1 4 5]};
        end
    end
end
B.p_corr = reshape(p_max(vb(:), reshape(Nb, [], nn), far), sz);
B.coh_p_corr = reshape(p_max(vt(:), reshape(Nt, [], nn), far), sz);
out.band = B;

out.table = cell2table(rows, 'VariableNames', {'region','band','measure','freq','value','p','null_mean','lo','hi'});
out.table.p_corr = nan(height(out.table), 1);
ip = strcmp(out.table.measure, 'PCOH') & ~strcmp(out.table.region, 'ECG channel');
out.table.p_corr(ip) = p_max(Rv, Rn, far);
out.table.p_corr(strcmp(out.table.measure, 'COH')) = p_max(Tv, Tn, far);
if all(isnan(B.p_corr(:))) && any(isfinite(B.p(:)))
    out.warnings{end+1} = sprintf(['%d segments: too few circular shifts far enough apart for the corrected ' ...
        'p-values (p_corr is NaN); record longer, or shorten ''coupling_comod_seglen''.'], K);
end
durMin = L/fs_g/60;
if durMin < 6
    out.warnings{end+1} = sprintf(['%.1f min of clean data: the uncorrected p-values are too small below about 6 min ' ...
        '(9-11%% of them under .05 without any coupling at 3-4 min); use p_corr.'], durMin);
end

    function add(meas, v, N)
        nmu = squeeze(mean(N, 1, 'omitnan'));             % null of the mean
        val = mean(v, 'omitnan');
        rows(end+1,:) = {opt.regions(r).name, opt.band_names{b}, meas, nmN, ...
            val - mean(nmu, 'omitnan'), pval(nmu, val), mean(nmu, 'omitnan'), NaN, NaN};
        if strcmp(meas, 'PCOH'), Rv(end+1,1) = val; Rn(end+1,:) = nmu; else, Tv(end+1,1) = val; Tn(end+1,:) = nmu; end
    end
end


function p = pval(N, val)
p = (1 + sum(N >= val))/(1 + sum(isfinite(N))) + 0*val;
end


function c = lag_ci(Cp, J, R, in, f)
% Lag of the mean coherency of the rows R, with a 95% confidence interval
% (delete-2 moving-block jackknife): {value, p, null_mean, lo, hi}
l = phase_lag(mean(Cp(R, in), 1, 'omitnan'), f(in));
m = 2; n = numel(J);                                  % n = K - m + 1 blocks
lj = cellfun(@(C) phase_lag(double(mean(C(R, in), 1, 'omitnan')), f(in)), J);
se = sqrt((n - 1)/m/n * sum((lj - mean(lj)).^2));
c = {l, NaN, NaN, l - 1.96*se, l + 1.96*se};
end


function [X, gap] = bridge_gaps(X, n)
% Linear interpolation over the gaps (samples missing in any row) of up to
% n samples inside the data; gap: the samples filled
miss = ~all(isfinite(X), 1); gap = false(size(miss)); T = numel(miss);
d = diff([false miss false]);
a = find(d == 1); b = find(d == -1) - 1;
for k = find(b - a + 1 <= n & a > 1 & b < T)
    L = b(k) - a(k) + 2;
    X(:, a(k):b(k)) = X(:, a(k)-1) + (X(:, b(k)+1) - X(:, a(k)-1)) .* cast((1:L-1)/L, 'like', X);
    gap(a(k):b(k)) = true;
end
end


function n = count_segments(valid, Ls)
d = diff([false valid false]);
len = find(d == -1) - find(d == 1);
n = sum(max(0, floor((len - Ls)/round(Ls/2)) + 1));
end


function lag = phase_lag(C, f)
% Lag (s) from the weighted phase slope of the coherency over f (rows of
% C): > 0 when the first series (the EEG envelope) changes first
lag = nan(size(C,1), 1);
f = f(:)';
for k = 1:size(C,1)
    ph = unwrap(angle(C(k,:))); w = abs(C(k,:)).^2;
    if numel(f) < 2 || ~all(isfinite(ph)) || sum(w) == 0, continue; end
    fw = f - sum(w.*f)/sum(w); pw = ph - sum(w.*ph)/sum(w);
    lag(k) = sum(w.*fw.*pw)/sum(w.*fw.^2)/(2*pi);
end
end


function [ampB, rateB] = breaths(resp, fs, tq)
% Breath amplitude and rate per breath (peaks of the 0.05-0.5 Hz band-passed
% signal, prominence 0.6 IQR, >= 1.5 s apart), interpolated at tq (s)
x = resp - mean(resp);
[z, p, k] = butter(2, [0.05 0.5]/(fs/2));
[sos, g] = zp2sos(z, p, k);                 % second-order sections: the transfer function is ill-conditioned at high rates
y = filtfilt(sos, g, x);
ys = sort(y); n = numel(ys);
[~, lp] = findpeaks(y, 'MinPeakProminence', 0.6*(ys(ceil(0.75*n)) - ys(ceil(0.25*n))), 'MinPeakDistance', round(1.5*fs));
nb = numel(lp);
ampB = nan(size(tq)); rateB = nan(size(tq));
if nb < 3, return; end
amp = zeros(1, nb-1); per = diff(lp)/fs;
for k = 1:nb-1, amp(k) = y(lp(k)) - min(y(lp(k):lp(k+1))); end
tm = (lp(1:end-1) + lp(2:end))/2/fs - 1/fs;
ampB = interp1(tm, amp, tq, 'linear', NaN);
rateB = interp1(tm, 60./per, tq, 'linear', NaN);
end


function p = p_max(v, N, far)
% p of each row of v corrected over the rows: share of the shifts (columns
% of N) whose largest z-score over the rows reaches that of v. The real
% pairing is standardized with shifts that are all at least one segment
% away, so each shift must be too (far): standardized with its own
% neighbors, which hold nearly its value, its extremes shrink, and a row
% passed in 24-64% of the recordings without coupling.
n = sum(far, 1); ok = n >= 0.2*size(far, 1);          % shifts with enough others far from them
p = nan(size(v)); g = isfinite(v) & all(isfinite(N), 2);
if ~any(g) || sum(ok) < 20, return; end
N = N(g,:); mu0 = mean(N, 2); Z = N - mu0;             % centered first: no cancellation in the variance
mu = Z*far./n; sd = sqrt(max((Z.^2)*far./n - mu.^2, 0).*n./max(n - 1, 1));
mx = max((Z - mu)./sd, [], 1); mx = mx(ok);
z = (v(g) - mu0)./std(N, 0, 2);
p(g) = (1 + sum(mx >= z, 2))/(1 + numel(mx));
end


function s = set_default(s, f, v)
if ~isfield(s, f) || isempty(s.(f)), s.(f) = v; end
end
