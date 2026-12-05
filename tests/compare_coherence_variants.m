function compare_coherence_variants(dataPath)
% COMPARE_COHERENCE_VARIANTS - Heart rhythm coherence: GET_HRV_COHERENCE
% against other choices, one at a time and together:
%   A  as GET_HRV_COHERENCE: NN resampled at 2 Hz, detrend, Hann, FFT; peak
%      integral +/- 0.03125 Hz (the Hann main lobe of a 64-s window), not
%      below 0.04 Hz; 64-s windows; peak compared with 0.0033-0.4 Hz
%   B  Lomb-Scargle on the NN of each window (no resampling, no taper; peak
%      +/- 0.015 Hz, the main lobe without a taper)
%   C  peak bounds individualized: from the peak down to 20% of its power
%      (else the second derivative), instead of fixed ones
%   D  52-s windows
%   E  peak compared with 0.04-0.4 Hz only
%   F  B + C + D + E together (an earlier implementation by the author)
%   G  HeartMath's peak integral, +/- 0.015 Hz (BrainBeats until 2026-12-04)
%   H  A with the peak integral allowed below 0.04 Hz
% for the coherence score (HeartMath 2025) and the classic ratio. Their
% scales differ, so the measures are rank-based:
%   - pure rhythms at 0.05-0.25 Hz: spread of the score across frequencies
%     (range / median; it should not depend on the frequency);
%   - a 0.1-Hz rhythm of 0-40 ms over 20 ms of beat-to-beat noise: Spearman
%     rho with the amplitude, and AUC of 10 ms vs none;
%   - a band process around 0.1 Hz, 0 (sinusoid) to 0.08 Hz wide, same
%     power: rho with the width (a sine-like rhythm should score highest),
%     and AUC of a sinusoid vs a 0.04-Hz band;
%   - 1/f noise: the rhythm amplitude that scores the same (NaN: below the
%     noise-only score);
%   - with dataPath, the ds003838 recordings: ECG vs PPG Spearman rho,
%     median |ECG - PPG| / IQR, and split-half reliability (windows of the
%     first vs the second half of each recording, no data shared; Spearman
%     across recordings).
% 20 series of 300 s at 70 bpm per condition. In every variant the peak is
% the highest local maximum between 0.04 and 0.26 Hz.
%
% Usage:
%   compare_coherence_variants              % synthetic only (~5 min)
%   compare_coherence_variants(dataPath)    % + ds003838 (sub-XXX/ecg/sub-XXX_task-rest_ecg.set)
%
% Results on 2026-12-04 before the wider peak integral (A then +/- 0.015 Hz, as G now;
% score; classic ratio):
%   spread over frequency: A 1%; 3%, B 3%; 5%, C 35%; 123%, D 3%; 7%,
%   E 587%; 146%, F 586%; 82%. 10-ms rhythm AUC: A 0.87; 0.97, B 0.93;
%   0.98, C 0.84; 0.86, D 0.86; 0.95, E 0.17; 0.98, F 0.16; 0.96. Sinusoid
%   vs 0.04-Hz band AUC: A, B, D, E 1.00; 1.00, C 0.99; 0.93, F 0.98; 0.81.
%   ds003838 (63 recordings with both signals) ECG vs PPG rho: A 0.99; 0.99,
%   B, C, D 0.98-0.99, E 0.87; 0.98, F 0.79; 0.97; split-half: A 0.65;
%   0.62, B 0.65; 0.67, C 0.63; 0.65, D 0.68; 0.60, E 0.32; 0.61, F 0.09;
%   0.63.
% So: Lomb-Scargle and 52-s windows change little. Individualized bounds
% make the score depend on the rhythm's frequency and tell a sinusoid from a
% broad band less well (they adapt to the width of the peak, which the
% fixed integral is there to measure). Without the power below 0.04 Hz, a
% window of noise whose highest point falls near 0.04 Hz has almost
% nothing below its peak, and the 2025 score explodes: it then falls as
% the rhythm grows.
% Results on 2026-12-04 with the wider peak integral of A, D, E, H (score;
% classic ratio): spread over frequency A 40%; 180%, D 39%; 173%, E 182%;
% 147%, G 1%; 3%, H 15%; 151%. 10-ms rhythm AUC: A 0.90; 0.95, D 0.90;
% 0.95, E 0.18; 0.96, G 0.87; 0.97, H 0.66; 0.92. Sinusoid vs 0.04-Hz band
% AUC: A 0.95; 0.88, D 1.00; 0.96, E 0.92; 0.90, G 1.00; 1.00, H 0.95;
% 0.88. 1/f noise scores below beat noise alone with A, D, G (score), as a
% 0.7-ms rhythm with H. ds003838 ECG vs PPG rho: A 0.99; 0.97, G 0.99;
% 0.99, H 0.99; 0.97; split-half: A 0.70; 0.65, D 0.67; 0.63, G 0.65;
% 0.62, H 0.65; 0.63.
% So the wider integral detects a weak rhythm better than HeartMath's
% 0.030 Hz (AUC 0.90 vs 0.87) and is more reliable across the two halves of
% a recording (0.70 vs 0.65); it tells a sinusoid from a 0.04-Hz-wide band
% less well (0.95 vs 1.00: a narrow band counts as a peak), and a rhythm
% without any noise scores higher at higher frequencies (the score is then
% set by the little power left outside the integral). Allowed below
% 0.04 Hz (H), it detects a weak rhythm much less well (0.66).
%
% Copyright (C) - Cedric Cannard, 2026

bbroot = fileparts(fileparts(mfilename('fullpath')));
p = strsplit(path, pathsep);
old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bbroot));
if ~isempty(old), rmpath(old{:}); end
addpath(bbroot, fullfile(bbroot,'functions'));
w = warning('off', 'all');
cleanup = onCleanup(@() warning(w));

V = struct('name', {'A get_hrv_coherence', 'B Lomb-Scargle', 'C individualized bounds', ...
                    'D 52-s windows', 'E total 0.04-0.4', 'F B+C+D+E', 'G HeartMath 0.030 Hz', 'H A, below 0.04 Hz'}, ...
    'spec', {'hann','ls','hann','hann','hann','ls','hann','hann'}, ...
    'bounds', {'fixed','fixed','indiv','fixed','fixed','indiv','fixed','fixed'}, ...
    'width', {.0625,.030,NaN,.0625,.0625,NaN,.030,.0625}, 'floor', {.04,0,NaN,.04,.04,NaN,0,0}, ...
    'win', {64,64,64,52,64,52,64,64}, 'total', {[.0033 .4],[.0033 .4],[.0033 .4],[.0033 .4],[.04 .4],[.04 .4],[.0033 .4],[.0033 .4]});
nV = numel(V); nRep = 20;
sess = @(x) mean(x, 'omitnan');

% variant A is get_hrv_coherence
rng(1); [NN, t] = gen(70, 300, @(tt) 0.03*sin(2*pi*0.1*tt), 0.02);
c = get_hrv_coherence(NN, t);
assert(max(abs(coh_variant(NN, t, V(1)) - c.scores)) < 1e-12, 'variant A differs from get_hrv_coherence')

% pure rhythms
f0 = [.05 .07 .1 .13 .17 .2 .25];
S1 = zeros(nV, numel(f0), 2);
for iF = 1:numel(f0)
    [NN, t] = gen(70, 300, @(tt) 0.05*sin(2*pi*f0(iF)*tt), 0);
    for v = 1:nV
        [cs, cr] = coh_variant(NN, t, V(v));
        S1(v,iF,:) = [sess(cs) sess(cr)];
    end
end

% rhythm amplitude, band width, 1/f noise
amps = [0 .005 .01 .02 .04];
bws = [0 .01 .02 .04 .08];
S2 = zeros(nV, numel(amps), nRep, 2); S3 = zeros(nV, numel(bws), nRep, 2); S4 = zeros(nV, nRep, 2);
for iR = 1:nRep
    for iA = 1:numel(amps)
        rng(1000*iR + iA); ph = 2*pi*rand;
        [NN, t] = gen(70, 300, @(tt) amps(iA)*sin(2*pi*0.1*tt + ph), 0.02);
        for v = 1:nV, [cs, cr] = coh_variant(NN, t, V(v)); S2(v,iA,iR,:) = [sess(cs) sess(cr)]; end
    end
    for iB = 1:numel(bws)
        rng(2000*iR + iB);
        [NN, t] = gen(70, 300, band(0.1, bws(iB), 0.04/sqrt(2)), 0.01);
        for v = 1:nV, [cs, cr] = coh_variant(NN, t, V(v)); S3(v,iB,iR,:) = [sess(cs) sess(cr)]; end
    end
    rng(3000*iR);
    [NN, t] = gen(70, 300, pink(0.03), 0.01);
    for v = 1:nV, [cs, cr] = coh_variant(NN, t, V(v)); S4(v,iR,:) = [sess(cs) sess(cr)]; end
end

% ds003838: ECG and PPG of each recording, beats and cleaning as brainbeats_process
haveReal = nargin > 0 && ~isempty(dataPath);
if haveReal
    if ~exist('pop_loadset', 'file'), eeglab; close; end
    d = dir(fullfile(dataPath, 'sub-*'));
    RE = nan(nV, numel(d), 2); RP = RE; H1 = RE; H2 = RE;
    for s = 1:numel(d)
        f = fullfile(d(s).folder, d(s).name, 'ecg', [d(s).name '_task-rest_ecg.set']);
        if ~exist(f, 'file'), continue; end
        [~, E] = evalc('pop_loadset(f)');
        for kind = {'ecg' 'ppg'}
            ch = find(strcmpi({E.chanlocs.labels}, kind{1}), 1);
            if isempty(ch), continue; end
            x = double(E.data(ch,:)); x = x(isfinite(x));
            prm = struct('heart_signal', kind{1}, 'fs', E.srate);
            try
                [~, RR, RR_t, pk, sig, sig_t] = evalc('get_RR(x, (0:numel(x)-1)/E.srate*1000, prm)');
                [~, nn, nn_t] = evalc('clean_rr(RR_t, RR, sig(pk), pk, ''ecg_signal'', sig(:)'', ''sig_t'', sig_t(:)'', ''fs'', E.srate)');
            catch
                continue
            end
            if numel(nn) < 100, continue; end     % no usable PPG
            for v = 1:nV
                [cs, cr, ws] = coh_variant(nn, nn_t, V(v));
                if strcmp(kind{1}, 'ecg')
                    RE(v,s,:) = [sess(cs) sess(cr)];
                    tMid = (nn_t(1) + nn_t(end))/2;
                    h1 = ws + V(v).win <= tMid; h2 = ws >= tMid;
                    H1(v,s,:) = [sess(cs(h1)) sess(cr(h1))];
                    H2(v,s,:) = [sess(cs(h2)) sess(cr(h2))];
                else
                    RP(v,s,:) = [sess(cs) sess(cr)];
                end
            end
        end
        fprintf('%s done\n', d(s).name);
    end
end

% report
names = {'coherence score (2025)', 'classic coherence ratio'};
for k = 1:2
    fprintf('\n===== %s =====\n', names{k});
    fprintf('%-26s %8s %8s %8s %8s %8s %8s\n', 'variant', 'spread', 'rhoAmp', 'AUC10ms', 'rhoBW', 'AUCbw04', 'pink~ms');
    for v = 1:nV
        s1 = S1(v,:,k);
        a = squeeze(S2(v,:,:,k)); x = repmat(amps(:), 1, nRep);
        b = squeeze(S3(v,:,:,k)); y = repmat(bws(:), 1, nRep);
        med = median(a, 2); pk = median(S4(v,:,k));
        eq = interp1(med, 1000*amps, pk, 'linear', NaN);
        if isnan(eq) && pk > med(end), eq = Inf; end
        fprintf('%-26s %7.0f%% %8.3f %8.3f %8.3f %8.3f %8.1f\n', V(v).name, 100*(max(s1) - min(s1))/median(s1), ...
            corr(x(:), a(:), 'type', 'Spearman'), auc(a(3,:), a(1,:)), ...
            corr(y(:), b(:), 'type', 'Spearman'), auc(b(1,:), b(4,:)), eq);
    end
    if haveReal
        fprintf('%-26s %8s %8s %8s %8s\n', 'ds003838', 'rhoEP', 'mad/IQR', 'rhoHalf', 'n');
        for v = 1:nV
            ok = ~isnan(RP(v,:,k)) & ~isnan(RE(v,:,k));
            fprintf('%-26s %8.3f %8.3f %8.3f %8d\n', V(v).name, corr(RE(v,ok,k)', RP(v,ok,k)', 'type', 'Spearman'), ...
                median(abs(RE(v,ok,k) - RP(v,ok,k))) / iqr(RE(v,ok,k)), ...
                corr(H1(v,:,k)', H2(v,:,k)', 'type', 'Spearman', 'rows', 'complete'), sum(ok));
        end
    end
end
end


function [cs, cr, ws] = coh_variant(NN, t, o)
% Coherence score, classic ratio and start time of each window for one set
% of choices
NN = NN(:); t = t(:); step = 5; W = o.win;
if strcmp(o.spec, 'hann')
    fs = 2; tg = (t(1):1/fs:t(end))'; x = interp1(t, NN, tg);
    nS = W*fs; starts = 1:step*fs:numel(tg)-nS+1; ws = tg(starts);
    seg = reshape(x(starts(:) + (0:nS-1)), numel(starts), nS);
    seg = detrend(seg')' .* hann(nS,'periodic')';
    P = abs(fft(seg, 1024, 2)).^2; P = P(:,1:513); f = (0:512)*fs/1024;
else
    f = 0:1/512:0.5;
    nW = floor((t(end) - t(1) - W)/step) + 1;
    P = zeros(nW, numel(f)); ws = t(1) + (0:nW-1)'*step;
    for i = 1:nW
        e = t(1) + (i-1)*step + W; in = t >= e - W & t <= e;
        P(i,:) = plomb(NN(in), t(in), f, 'psd')';
    end
end
nW = size(P,1); cs = nan(nW,1); cr = cs; tol = 1e-9;
inTot = f >= o.total(1) - tol & f <= o.total(2) + tol;
r = find(f >= .04 - tol & f <= .26 + tol);
for i = 1:nW
    p = P(i,:);
    loc = r(p(r) > p(r-1) & p(r) >= p(r+1));     % local maxima in the range
    if isempty(loc), cs(i) = 0; cr(i) = 0; continue; end
    [~, j] = max(p(loc)); ip = loc(j); k = find(r == ip);
    if strcmp(o.bounds, 'fixed')
        lo = max(f(ip) - o.width/2, o.floor); hi = f(ip) + o.width/2;
    else
        [lo, hi] = bounds_indiv(f(r), p(r), k);
    end
    pk = sum(p(f >= lo - tol & f <= hi + tol));
    below = sum(p(inTot & f < lo - tol)); above = sum(p(inTot & f > hi + tol));
    cr(i) = pk / (below + above);
    cs(i) = log((pk/max(below,eps*pk)) * (pk/max(above,eps*pk)) + 1);
end
end

function [fl, fu] = bounds_indiv(f, p, k)
% from the peak down to 20% of its power, else the second derivative
f = f(:); p = p(:); d2p = diff(diff(p));
fl = f(1);
if k > 2
    m = find(p(1:k) < 0.2*p(k), 1, 'last');
    if isempty(m), m = find(d2p(1:k-2) > 0, 1, 'last'); end
    if ~isempty(m), fl = f(m); end
end
fu = f(end);
if k < numel(p) - 2
    m = find(p(k:end) < 0.2*p(k), 1, 'first');
    if isempty(m), m = find(d2p(k:end-2) > 0, 1, 'first'); end
    if ~isempty(m), fu = f(k + m - 1); end
end
end

function [NN, t] = gen(bpm, dur, m, noiseSD)
% NN(k) = 60/bpm + m(time of the beat starting it) + noise
tb = 0; NN = zeros(ceil(dur*bpm/60*1.5), 1); n = 0;
while tb < dur
    n = n + 1; NN(n) = 60/bpm + m(tb) + noiseSD*randn; tb = tb + NN(n);
end
NN = NN(1:n); t = cumsum(NN);
end

function m = band(fc, bw, sd)
% Gaussian band process: 60 sinusoids uniform in fc +/- bw/2, random phases, SD sd
if bw == 0, ph = 2*pi*rand; m = @(tt) sqrt(2)*sd*sin(2*pi*fc*tt + ph); return; end
K = 60; f = fc - bw/2 + bw*rand(K,1); ph = 2*pi*rand(K,1);
m = @(tt) sqrt(2/K)*sd*sum(sin(2*pi*f*tt + ph), 1);
end

function m = pink(sd)
% 1/f process, 0.003-0.5 Hz (log-spaced sinusoids of equal amplitude), SD sd
K = 200; f = logspace(log10(0.003), log10(0.5), K)'; ph = 2*pi*rand(K,1);
a = ones(K,1) / sqrt(K/2) * sd;
m = @(tt) sum(a .* sin(2*pi*f*tt + ph), 1);
end

function A = auc(pos, neg)
% probability that a draw from pos exceeds one from neg
[P, N] = meshgrid(pos, neg); A = mean(P(:) > N(:)) + 0.5*mean(P(:) == N(:));
end
