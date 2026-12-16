% TEST_COMOD - Ground truth for COMPUTE_COMOD (brain-heart comodulation
% coherence).
%
% 20 min, 250 Hz, 8 channels of 1/f noise (regions A = ch 1-4, B = 5-8),
% a respiration channel, an ECG-like channel, and four planted links:
%   alpha (10 Hz, A): envelope driven by an LF rhythm that reaches the heart
%       period 3 s later                     -> PCOH LF significant, lag ~ +3 s
%   delta (3 Hz, A):  envelope and heart period share an LF rhythm at lag 0
%                                            -> PCOH LF significant, lag ~ 0
%       (the heart period is placed at the middle of each interval; at its
%       closing beat ('nn_stamp','end') the lag grows by about half a beat)
%   theta (6 Hz, B):  envelope driven by respiration 1.5 s later, which also
%       drives the heart period 1 s later (common driver, no brain-heart
%       link; breathing at 0.25 Hz, SD 0.04)  -> COH HF significant, and little of it left in PCOH HF
%       (a rate above 5% remains: ~8% of simulated recordings at p < .05)
%   beta (20 Hz, B):  envelope leads the heart period's HF part by 3 s
%                                            -> PCOH HF significant, lag ~ +3 s
%       (spectra summed over the band before the coherence would cancel it)
%   beta (20 Hz, A): envelope follows the heart period's LF part 2 s
%       later                                -> PCOH LF significant, lag ~ -2 s
% ECG reference (the ECG channel's envelope): coherent with the heart
% period at a lag near 0 s. Then the same without any planted link: nothing
% after correction, per region or per channel (the rate at p < .05 is
% measured over many recordings by TEST_COMOD_NULL). Last, one link alone among
% 32 tests passes the correction, and degraded inputs (flat
% channel, short gaps, missing proxy samples, flat respiration, one band
% above 28 Hz) give results instead of errors.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'functions'));
rng(21);
fs = 250; T = 20*60; n = T*fs; t = (0:n-1)/fs;
opt = struct('regions', struct('name', {'A' 'B'}, 'chans', {1:4, 5:8}), ...
    'bands', [2 4; 4.5 8; 8.5 12.5; 15 25], 'band_names', {{'delta' 'theta' 'alpha' 'beta'}}, 'nnull', 200);
sh = @(x, d) [x(1)*ones(1, round(d*fs)) x(1:end-round(d*fs))];        % delay by d s
nFail = 0;
for planted = [true false]
    fr = min(max(0.25 + 0.04*bandnoise(n, fs, [0.002 0.03]), 0.16), 0.38);
    resp = sin(2*pi*cumsum(fr)/fs) .* (1 + 0.2*bandnoise(n, fs, [0.002 0.03]));
    hf = bandnoise(n, fs, [0.15 0.4]);
    lf = bandnoise(n, fs, [0.04 0.15]); lf0 = bandnoise(n, fs, [0.04 0.15]);
    per = 0.85 + 0.03*sh(resp, 1) + planted*(0.03*sh(lf, 3) + 0.03*lf0 + 0.02*sh(hf, 3)) + 0.015*bandnoise(n, fs, [0.01 0.4]);
    ph = cumsum(1./per)/fs; bt = interp1(ph, t, ceil(ph(1)):floor(ph(end)));
    nn = diff(bt); nn_t = bt(2:end);
    hz = zscore(sh(per - 0.03*sh(resp, 1), 2));
    X = pinknoise(8, n);
    X(1:4,:) = X(1:4,:) + 2*exp(0.5*planted*lf) .* bandnoise(n, fs, [9 11]) ...
                        + 2*exp(0.5*planted*lf0) .* bandnoise(n, fs, [2.5 3.5]);
    X(5:8,:) = X(5:8,:) + 2*exp(0.5*sh(resp, 1.5)) .* bandnoise(n, fs, [5 7]);
    X(1:4,:) = X(1:4,:) + exp(0.5*planted*hz) .* bandnoise(n, fs, [19 21]);
    X(5:8,:) = X(5:8,:) + exp(0.5*planted*hf) .* bandnoise(n, fs, [19 21]);
    ecg = 0.05*randn(1, n);
    bi = round(bt*fs) + 1; bi = bi(bi > 10 & bi < n - 10);
    for k = -5:5, ecg(bi + k) = ecg(bi + k) + exp(-k^2/4); end        % QRS-like spikes
    o = opt; o.ecg = ecg;
    out = compute_comod(X, fs, nn_t, nn, struct('signal', resp), o);
    tb = out.table;
    if planted                                  % the same at the closing beat: lags half a beat
        o2 = opt; o2.nn_stamp = 'end'; o2.nnull = 10;
        t2 = compute_comod(X, fs, nn_t, nn, struct('signal', resp), o2).table;
        lagEnd = t2.value(strcmp(t2.region,'A') & strcmp(t2.band,'delta') & strcmp(t2.measure,'LAG') & strcmp(t2.freq,'LF'));
    end
    g = @(reg, band, meas, fr) tb(strcmp(tb.region, reg) & strcmp(tb.band, band) & strcmp(tb.measure, meas) & strcmp(tb.freq, fr), :);
    if planted
        chk = {
            'alpha A PCOH LF p < .01',   g('A','alpha','PCOH','LF').p < .01
            'alpha A lag LF +1.5..4.5 s', abs(g('A','alpha','LAG','LF').value - 3) < 1.5
            'delta A PCOH LF p < .01',   g('A','delta','PCOH','LF').p < .01
            'delta A lag LF |.| < 0.4 s', abs(g('A','delta','LAG','LF').value) < 0.4
            'theta B COH HF p < .01',    g('B','theta','COH','HF').p < .01
            'theta B PCOH HF < 20% of COH HF', g('B','theta','PCOH','HF').value < 0.2*g('B','theta','COH','HF').value
            'beta A PCOH LF p < .01',    g('A','beta','PCOH','LF').p < .01
            'beta A lag LF -3.5..-0.5 s', abs(g('A','beta','LAG','LF').value + 2) < 1.5
            'beta B PCOH HF p < .01, excess > 0.1', g('B','beta','PCOH','HF').p < .01 && g('B','beta','PCOH','HF').value > .1
            'beta B lag HF +2..4 s',     abs(g('B','beta','LAG','HF').value - 3) < 1
            'lag CIs: alpha A > 0 > beta A', g('A','alpha','LAG','LF').lo > 0 && g('A','beta','LAG','LF').hi < 0
            'alpha LF per channel: A yes, B no', all(out.band.p_corr(1:4,3,1) < .05) && ~any(out.band.p_corr(5:8,3,1) < .05)
            'beta LF per channel, A: heart first', all(out.band.lag_hi(1:4,4,1) < 0)
            'ECG reference PCOH LF p < .05', g('ECG channel','alpha','PCOH','LF').p < .05
            'ECG reference lag LF |.| < 0.3 s', abs(g('ECG channel','alpha','LAG','LF').value) < 0.3
            'end - middle stamp lag 0.25..0.6 s', abs(lagEnd - g('A','delta','LAG','LF').value - 0.425) < 0.175};
        fprintf('Planted (K = %d, seglen %g s): lags alpha %+.2f, delta %+.2f, beta %+.2f s\n', out.K, out.seglen, ...
            g('A','alpha','LAG','LF').value, g('A','delta','LAG','LF').value, g('A','beta','LAG','LF').value);
    else
        pc = tb(strcmp(tb.measure, 'PCOH') & ~strcmp(tb.region, 'ECG channel'), :);
        sg = pc(pc.p < .05, :);
        fprintf('No link, PCOH p < .05: %s\n', strjoin(strcat(sg.region, {' '}, sg.band, {' '}, sg.freq), ', '));
        chk = {sprintf('no link: %d of %d PCOH rows p_corr < .05 (0)', sum(pc.p_corr < .05), height(pc)), ~any(pc.p_corr < .05)
            'no link: no channel after correction', ~any(out.band.p_corr < .05, 'all')};
    end
    for k = 1:size(chk,1)
        fprintf('  %-45s %s\n', chk{k,1}, ifelse(chk{k,2}, 'ok', 'FAIL'));
        nFail = nFail + ~chk{k,2};
    end
end

% One link alone among 32 tests, default shifts
n = 10*60*fs; t = (0:n-1)/fs; lf = bandnoise(n, fs, [0.04 0.15]);
per = 0.85 + 0.03*lf + 0.02*bandnoise(n, fs, [0.01 0.4]);
ph = cumsum(1./per)/fs; bt = interp1(ph, t, ceil(ph(1)):floor(ph(end))); nn = diff(bt); nn_t = bt(2:end);
X = pinknoise(4, n); X(2,:) = X(2,:) + 2*exp(0.6*lf) .* bandnoise(n, fs, [9 12]);
resp = bandnoise(n, fs, [0.2 0.3]);
o = struct('regions', struct('name', {'r1' 'r2' 'r3' 'r4'}, 'chans', {1 2 3 4}));
tb = compute_comod(X, fs, nn_t, nn, struct('signal', resp), o).table;
i = strcmp(tb.region,'r2') & strcmp(tb.band,'alpha') & strcmp(tb.measure,'PCOH') & strcmp(tb.freq,'LF');
chk = {sprintf('one link among 32 tests: p_corr = %.3f < .05', tb.p_corr(i)), tb.p_corr(i) < .05};

% Degraded inputs
X2 = X; X2(3,:) = 0;                                         % flat channel
for k = 25*fs:25*fs:n-fs, X2(:, k:k+round(fs/2)) = NaN; end    % 0.5-s gaps every 25 s
tp = nn_t; zp = interp1(t, resp, nn_t); zp(25:25:end) = NaN; tp(50) = NaN;     % beat proxy with holes
o.nnull = 50;
for c = 1:3
    r = struct('series', zp, 't', tp, 'names', {{'ecg'}}); ob = o;
    if c == 2, r = struct('signal', zeros(1, n)); end           % flat respiration
    if c == 3, ob.bands = [30 45]; ob.band_names = {'gamma'}; end
    try
        d = compute_comod(X2, fs, nn_t, nn, r, ob);
        a = d.table(i(1:min(end, height(d.table))), :);
        good = all(isnan(d.chan.pcoh(3,:))) && all(isfinite(d.chan.pcoh(2,:))) && d.K >= 15 && numel(d.cond_names) == (c ~= 2);
        if c < 3, good = good && a.value > .1; end
    catch err, good = false; disp(err.message)
    end
    nm = {'flat channel, gaps, proxy with holes' 'flat respiration' 'one band above 28 Hz'};
    chk(end+1,:) = {nm{c}, good}; %#ok<SAGROW>
end
for k = 1:size(chk,1)
    fprintf('  %-45s %s\n', chk{k,1}, ifelse(chk{k,2}, 'ok', 'FAIL')); nFail = nFail + ~chk{k,2};
end
if nFail > 0, error('test_comod: %d check(s) failed.', nFail); end
fprintf('test_comod passed\n');


function x = bandnoise(n, fs, band)
F = fft(randn(1, n)); f = (0:n-1)*fs/n; f = min(f, fs - f);
F(f < band(1) | f > band(2)) = 0;
x = real(ifft(F)); x = x / std(x);
end

function X = pinknoise(m, n)
F = fft(randn(n, m)); f = (0:n-1)'/n; f = max(min(f, 1 - f), 1/n);
X = real(ifft(F ./ sqrt(f)))'; X = X ./ std(X, 0, 2);
end

function o = ifelse(c, a, b)
if c, o = a; else, o = b; end
end
