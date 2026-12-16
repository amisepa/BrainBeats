% SIM_COMOD - Ground truth for brain-heart comodulation coherence
% (COMOD_ENVELOPES, COMOD_SEGMENTS, COMOD_STATS).
%
% 20 min, 250 Hz, 8 channels of 1/f noise with three planted links:
%   alpha (10 Hz, ch 1-4): envelope driven by a slow LF rhythm (0.04-0.15 Hz)
%       that reaches the heart period 3 s later (brain leads)
%   theta (6 Hz, ch 5-8): envelope driven by respiration (0.25 Hz), which
%       also drives the heart period (RSA): a common driver, no brain-heart
%       link (total coherence in HF, partial coherence given respiration ~0)
%   beta (20 Hz, ch 1-8): envelope follows the heart period's LF part 2 s
%       later (heart leads)
% Heartbeats from an integrate-and-fire of the heart period. Checks: the
% planted cells stand out of a segment-shuffle null, the respiratory cell
% disappears in the partial coherence, the phase-slope index has the
% planted sign; no planted link: null level everywhere.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'functions'));
rng(11);
fs = 250; T = 20*60; n = T*fs; t = (0:n-1)/fs;
fs_g = 5; carriers = [3 4.5 6 8 10 12 15 20 25];
bands = [0.04 0.15; 0.15 0.4];
nsim = 3; nnull = 50;

for planted = [true false]
    for s = 1:nsim
        % drivers
        resp = sin(2*pi*cumsum(0.25 + 0.02*smoothn(randn(1,n), 10*fs))/fs);
        lf = bandnoise(n, fs, [0.04 0.15]);
        sh = @(x, d) [x(1)*ones(1, round(d*fs)) x(1:end-round(d*fs))];   % delay by d s
        per = 0.85 + 0.03*resp + 0.03*planted*sh(lf, 3) + 0.01*bandnoise(n, fs, [0.01 0.04]);
        ph = cumsum(1./per)/fs; bt = interp1(ph, t, ceil(ph(1)):floor(ph(end)));   % beat times
        nn = diff(bt); nn_t = bt(2:end);
        lfh = bandnoise(n, fs, [0.04 0.15]);                   % heart's LF in the null
        if planted, hz = zscore(sh(per - 0.03*resp, 2)); else, hz = zscore(lfh); end
        % EEG
        X = pinknoise(8, n);
        a = narrowband(n, fs, 10); th = narrowband(n, fs, 6); be = narrowband(n, fs, 20);
        X(1:4,:) = X(1:4,:) + 2*exp(0.5*planted*lf) .* a;
        X(5:8,:) = X(5:8,:) + 2*exp(0.5*sh(resp, 0.5)) .* th;
        X = X + exp(0.5*planted*hz) .* be;
        % series on the 5-Hz grid
        [E, tg] = comod_envelopes(X, fs, carriers, fs_g);
        h = interp1(nn_t, nn, tg, 'pchip', NaN);
        r = mean(reshape(resp(1:numel(tg)*fs/fs_g), fs/fs_g, []), 1);
        seg = comod_segments(reshape(E, [], numel(tg)), [h; r], fs_g, 60, 0.5);
        st = comod_stats(seg, bands);
        K = st.K; nul = zeros([size(st.pcohb) nnull]); nulc = nul;
        for k = 1:nnull
            p = randperm(K); while any(abs(p - (1:K)) < 3), p = randperm(K); end
            sn = comod_stats(seg, bands, p);
            nul(:,:,k) = sn.pcohb; nulc(:,:,k) = sn.cohb;
        end
        z = @(x, nl) (x - mean(nl,3)) ./ std(nl, 0, 3);
        zc = reshape(z(st.cohb, nulc), 8, numel(carriers), 2);
        zp = reshape(z(st.pcohb, nul), 8, numel(carriers), 2);
        psi = reshape(st.psi, 8, numel(carriers), 2);
        ic = @(f) find(carriers == f);
        fprintf(['planted %d sim %d (K = %d): alpha x LF ch1-4 z coh %.1f pcoh %.1f psi %+.2f | theta x HF ch5-8 z coh %.1f pcoh %.1f | ' ...
            'beta x LF z coh %.1f pcoh %.1f psi %+.2f | max |z| other cells %.1f\n'], planted, s, K, ...
            mean(zc(1:4,ic(10),1)), mean(zp(1:4,ic(10),1)), mean(psi(1:4,ic(10),1)), ...
            mean(zc(5:8,ic(6),2)), mean(zp(5:8,ic(6),2)), ...
            mean(zc(:,ic(20),1)), mean(zp(:,ic(20),1)), mean(psi(:,ic(20),1)), ...
            max(abs(zp(:, ~ismember(carriers, [6 8 10 12 15 20 25]), :)), [], 'all'));
        fprintf('   pcoh z by carrier, LF, ch 1-4 mean: %s\n', mat2str(mean(zp(1:4,:,1),1), 2));
    end
end


function x = bandnoise(n, fs, band)
F = fft(randn(1, n)); f = (0:n-1)*fs/n; f = min(f, fs - f);
F(f < band(1) | f > band(2)) = 0;
x = real(ifft(F)); x = x / std(x);
end

function x = narrowband(n, fs, fc)
x = bandnoise(n, fs, [fc - 1 fc + 1]);
end

function X = pinknoise(m, n)
F = fft(randn(n, m)); f = (0:n-1)'/n; f = max(min(f, 1 - f), 1/n);
X = real(ifft(F ./ sqrt(f)))'; X = X ./ std(X, 0, 2);
end

function y = smoothn(x, w)
y = movmean(x, w);
end
