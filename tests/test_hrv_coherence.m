function test_hrv_coherence
% TEST_HRV_COHERENCE - Heart rhythm coherence (GET_HRV_COHERENCE) on
% synthetic NN series with known rhythms.
%
% 1. The spectrum of one window against a direct DFT (no FFT, no padding
%    trick), and the score and ratio computed from it by hand.
% 2. A pure sinusoidal heart rhythm (60-90 bpm) at 0.05-0.25 Hz: the peak
%    frequency, a score that does not depend on the heart rate, and is high
%    at every frequency (above 8: with almost all of its power in the
%    0.0625-Hz integral, it is set by the little left outside). With 5 ms
%    of beat-to-beat noise, a 50-ms rhythm scores the same from 0.08 to
%    0.25 Hz, and less at 0.05 Hz, whose integral stops at 0.04 Hz.
% 3. Invariance to the amplitude of the rhythm (exact). With noise added to
%    each beat, 90 bpm scores ~0.7 higher than 60 bpm: the same noise per
%    beat spreads over 0-0.75 Hz instead of 0-0.5 Hz, less of it below
%    0.4 Hz.
% 4. The score rises with the share of the rhythm in the HRV (sinusoid plus
%    beat-to-beat noise), and the peak frequency is found once the rhythm
%    stands out.
% 5. Two rhythms of equal amplitude (0.1 and 0.25 Hz) score lower than one;
%    a rhythm just outside 0.04-0.26 Hz (0.02-0.035, 0.265-0.3 Hz) is not a
%    coherence peak (scores below beat-to-beat noise alone), one just inside
%    (0.045, 0.26 Hz) is.
% 6. Recordings shorter than 64 s give NaN; a gap in the NN series leaves
%    out the windows it covers (more than 15%), whether left as it is or
%    filled by clean_rr (with its synthetic flags); a non-finite interval is
%    bridged; constant NN gives NaN; times not increasing stop with an
%    error.
%
% No EEGLAB needed; ~10 s.
%
% Copyright (C) - Cedric Cannard, 2026

bbroot = fileparts(fileparts(mfilename('fullpath')));
p = strsplit(path, pathsep);
old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bbroot));
if ~isempty(old), rmpath(old{:}); end
addpath(bbroot, fullfile(bbroot,'functions'));

%% 1. One window against a direct DFT
rng(1)
[NN, t] = nn_series(70, 300, [0.1 0.04], 0.02);
coh = get_hrv_coherence(NN, t);
fs = 2; tg = (t(1):1/fs:t(end))';
x = interp1(t, NN, tg);
iWin = 7;                                         % window starting 30 s in
seg = x((iWin-1)*5*fs + (1:64*fs));
n = (0:numel(seg)-1)';
seg = seg - [ones(size(n)) n] * ([ones(size(n)) n] \ seg);    % linear detrend
seg = seg .* (0.5 - 0.5*cos(2*pi*n/numel(seg)));               % periodic Hann
f = (0:512) * fs/1024;
P = abs(exp(-2i*pi*f'*n'/fs) * seg).^2;           % direct DFT on the 1024-point grid
r = f >= .04 & f <= .26 + 1e-9;
isMax = [false; P(2:end-1) > P(1:end-2) & P(2:end-1) >= P(3:end); false];   % local maxima
[~, k] = max(P .* (r' & isMax));
fPk = f(k);
isPk = abs(f - fPk) <= .03125 + 1e-9 & f >= .04 - 1e-9;   % 0.0625 Hz, not below 0.04 Hz
pk = sum(P(isPk));
lo = sum(P(f >= .0033 & f < fPk & ~isPk));
hi = sum(P(f > fPk & ~isPk & f <= .4 + 1e-9));
cs = log(pk/lo * pk/hi + 1);
assert(abs(coh.scores(iWin) - cs) < 1e-9 && abs(coh.ratios(iWin) - pk/(lo+hi)) < 1e-9 ...
    && coh.freqs(iWin) == fPk, 'window %d differs from the direct computation', iWin)
assert(numel(coh.times) == floor((tg(end) - tg(1) - 64)/5 + 1e-9) + 1, 'number of windows')
fprintf('Coherence OK: window %d as the direct DFT (score %.4f, ratio %.4f, %.4f Hz); %d windows\n', ...
    iWin, cs, pk/(lo+hi), fPk, numel(coh.times))

%% 2. Pure sinusoidal rhythm
f0 = [0.05 0.08 0.1 0.12 0.15 0.2 0.25];
S = zeros(numel(f0), 2); F = S;
bpm = [60 90];
for iF = 1:numel(f0)
    for iH = 1:2
        [NN, t] = nn_series(bpm(iH), 300, [f0(iF) 0.05], 0);
        coh = get_hrv_coherence(NN, t);
        S(iF,iH) = coh.score;
        F(iF,iH) = max(abs(coh.freqs - f0(iF)));
    end
end
assert(all(S(:) > 8), 'pure sinusoid: scores %s', mat2str(S,3))
assert(max(abs(S(:,1) - S(:,2))) < 0.4, 'pure sinusoid: 60 vs 90 bpm %s', mat2str(S,3))
assert(all(F(:) < 0.002), 'pure sinusoid: peak frequency off by up to %.4f Hz', max(F(:)))
fprintf('Coherence OK: pure sinusoid 0.05-0.25 Hz at 60 and 90 bpm scores %.2f-%.2f (60 vs 90 bpm within %.2f), peak frequency within %.4f Hz\n', ...
    min(S(:)), max(S(:)), max(abs(S(:,1) - S(:,2))), max(F(:)))
% 50 ms over 5 ms of beat-to-beat noise
f1 = [0.05 0.08 0.1 0.15 0.2 0.25];
S1 = zeros(size(f1));
for iF = 1:numel(f1)
    s = zeros(20,1);
    for iRep = 1:20
        rng(500 + iRep)
        [NN, t] = nn_series(70, 300, [f1(iF) 0.05], 0.005);
        coh = get_hrv_coherence(NN, t); s(iRep) = coh.score;
    end
    S1(iF) = mean(s);
end
assert(max(S1(2:end)) - min(S1(2:end)) < 0.5 && S1(1) < min(S1(2:end)) - 2, '50 ms over 5 ms of noise: %s', mat2str(S1,3))
fprintf('Coherence OK: 50 ms over 5 ms of noise scores %.2f-%.2f from 0.08 to 0.25 Hz, %.2f at 0.05 Hz\n', min(S1(2:end)), max(S1(2:end)), S1(1))

%% 3. Invariance to the amplitude and the heart rate
rng(2)
[NN, t] = nn_series(70, 300, [0.1 0.03], 0.02);
c1 = get_hrv_coherence(NN, t);
c2 = get_hrv_coherence(mean(NN) + 3*(NN - mean(NN)), t);
assert(max(abs(c1.scores - c2.scores)) < 1e-10, 'amplitude changes the score')
d = zeros(20,1);
for iRep = 1:20
    rng(100 + iRep)
    [NN, t] = nn_series(60, 300, [0.1 0.03], 0.02); a = get_hrv_coherence(NN, t);
    rng(100 + iRep)
    [NN, t] = nn_series(90, 300, [0.1 0.03], 0.02); b = get_hrv_coherence(NN, t);
    d(iRep) = b.score - a.score;
end
fprintf('Coherence OK: amplitude x3 gives the same scores; 90 vs 60 bpm: score difference %.2f (SD %.2f, 20 series)\n', mean(d), std(d))

%% 4. Score rises with the share of the rhythm
amp = [0 0.005 0.01 0.02 0.04 0.08];          % s, sinusoid at 0.1 Hz; noise SD 0.02 s per beat
m = zeros(size(amp)); fe = m;
for iA = 1:numel(amp)
    s = zeros(20,1); e = s;
    for iRep = 1:20
        rng(200 + iRep)
        [NN, t] = nn_series(70, 300, [0.1 amp(iA)], 0.02);
        coh = get_hrv_coherence(NN, t);
        s(iRep) = coh.score; e(iRep) = abs(coh.freq - 0.1);
    end
    m(iA) = mean(s); fe(iA) = median(e);
end
assert(all(diff(m) > 0), 'score does not rise with the rhythm: %s', mat2str(m,3))
assert(all(fe(amp >= 0.02) < 0.004), 'peak frequency off: %s', mat2str(fe,3))
fprintf('Coherence OK: score %s for a 0.1-Hz rhythm of %s ms over 20 ms of beat-to-beat noise; peak frequency within %.4f Hz from 20 ms\n', ...
    mat2str(m,2), mat2str(1000*amp), max(fe(amp >= 0.02)))

%% 5. Two rhythms; rhythms just outside and just inside 0.04-0.26 Hz
rng(3)
[NN, t] = nn_series(70, 300, [0.1 0.04; 0.25 0.04], 0.005); two = get_hrv_coherence(NN, t);
rng(3)
[NN, t] = nn_series(70, 300, [0.1 0.04], 0.005); one = get_hrv_coherence(NN, t);
assert(two.score < one.score - 1, 'two rhythms %.2f, one %.2f', two.score, one.score)
fOut = [0.02 0.03 0.035 0.265 0.27 0.28 0.3];
fIn = [0.045 0.26];
sOut = zeros(size(fOut)); sIn = zeros(size(fIn));
for iF = 1:numel(fOut)
    rng(3); [NN, t] = nn_series(70, 300, [fOut(iF) 0.04], 0.005); c = get_hrv_coherence(NN, t); sOut(iF) = c.score;
end
for iF = 1:numel(fIn)
    rng(3); [NN, t] = nn_series(70, 300, [fIn(iF) 0.04], 0.005); c = get_hrv_coherence(NN, t); sIn(iF) = c.score;
end
rng(3); [NN, t] = nn_series(70, 300, [0.1 0], 0.02); noise = get_hrv_coherence(NN, t);
assert(all(sOut < noise.score), 'rhythms outside the range: %s (noise alone %.2f)', mat2str(sOut,3), noise.score)
assert(sIn(1) > 4 && sIn(2) > one.score - 0.5, 'rhythms inside the range: %s', mat2str(sIn,3))
fprintf('Coherence OK: one rhythm %.2f, two rhythms %.2f; outside 0.04-0.26 Hz at most %.2f (noise alone %.2f), at 0.045 and 0.26 Hz %.2f and %.2f\n', ...
    one.score, two.score, max(sOut), noise.score, sIn(1), sIn(2))

%% 6. Short recordings and gaps
[NN, t] = nn_series(70, 60, [0.1 0.04], 0);
lastwarn('');
w = warning('off', 'all'); coh = get_hrv_coherence(NN, t); warning(w);
assert(isnan(coh.score) && isempty(coh.scores), '60 s: score %g', coh.score)
rng(4)
[NN, t] = nn_series(70, 300, [0.1 0.04], 0.01);
gap = t > 150 & t <= 165;                     % 15 s of beats removed
w = warning('off', 'all'); coh = get_hrv_coherence(NN(~gap), t(~gap)); warning(w);
tStart = coh.times - 31.75;                   % window (tStart, tStart + 64]
ov = max(0, min(tStart + 64, 165) - max(tStart, 150));   % overlap with the gap (s)
out = ov > 11; in = ov < 8;                   % left out above 9.6 s (15%), with margin
bad = isnan(coh.scores);
assert(all(bad(out)) && ~any(bad(in)) && all(isnan(coh.freqs(bad))), 'gap windows: %s', mat2str(coh.times(bad)'))
% the same gap filled by clean_rr: left out with its synthetic flags only
k = find(gap); rr = NN; rr(k(end) + 1) = t(k(end) + 1) - t(k(1) - 1);
rr(gap) = []; rr_t = t(~gap);
[~, nn, nn_t, ~, ~, syn] = evalc('clean_rr(rr_t, rr, ones(size(rr)), round(rr_t*250) + 1)');
w = warning('off', 'all');
c1 = get_hrv_coherence(nn, nn_t, syn); c2 = get_hrv_coherence(nn, nn_t);
warning(w);
assert(sum(syn) >= 15 && numel(c1.scores) == numel(coh.scores), 'clean_rr did not fill the gap')
bad1 = isnan(c1.scores);
assert(all(bad1(out)) && ~any(bad1(in)) && ~any(isnan(c2.scores)), 'filled gap: left out %s, without flags %d', ...
    mat2str(c1.times(bad1)'), sum(isnan(c2.scores)))
fprintf('Coherence OK: 60 s gives NaN; a 15-s gap leaves out %d of %d windows, %d when filled by clean_rr (%d synthetic beats; none without its flags)\n', ...
    sum(bad), numel(bad), sum(bad1), sum(syn))
% a non-finite interval is bridged; constant NN; times not increasing
NN2 = NN; NN2(100) = NaN;
a = get_hrv_coherence(NN, t); b = get_hrv_coherence(NN2, t);
assert(abs(a.score - b.score) < 0.05 && ~any(isnan(b.scores)), 'NaN interval: %.3f vs %.3f', b.score, a.score)
w = warning('off', 'all'); c = get_hrv_coherence(0.8*ones(400,1), 0.8*(1:400)'); warning(w);
assert(isnan(c.score) && all(isnan(c.scores)), 'constant NN: score %g', c.score)
t2 = t; t2(11) = t2(10);
try
    get_hrv_coherence(NN, t2); ok = false;
catch ME
    ok = contains(ME.message, 'increasing');
end
assert(ok, 'repeated time: no error')
fprintf('Coherence OK: a NaN interval bridged (%.2f vs %.2f), constant NN gives NaN, repeated times an error\n', b.score, a.score)


function [NN, t] = nn_series(bpm, dur, rhythms, noiseSD)
% Beat-by-beat NN series: NN(k) = 60/bpm + sum of A*sin(2*pi*f*t(k)) +
% noise, where t(k) is the time of the beat that starts the interval; rows
% of rhythms: [f A] (Hz, s). Returns each interval with the time of the beat
% that ends it.
tb = 0; NN = zeros(ceil(dur*bpm/60*1.5), 1); n = 0;
while tb < dur
    n = n + 1;
    NN(n) = 60/bpm + sum(rhythms(:,2) .* sin(2*pi*rhythms(:,1)*tb)) + noiseSD*randn;
    tb = tb + NN(n);
end
NN = NN(1:n);
t = cumsum(NN);
