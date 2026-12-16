% TEST_COMOD_NULL - Calibration of COMPUTE_COMOD's circular-shift null
% without any brain-heart coupling.
%
% 40 simulated 10-min recordings (250 Hz, 6 channels of 1/f noise whose
% alpha and beta envelopes follow slow red noise of their own; heart period
% with respiratory and slow red fluctuations; respiration channel), each
% cut into runs of about 70 s by 4-s gaps, as in cleaned data. Checks: the partial coherence minus its null is centred
% on 0 (|group t| < 3.05 for every carrier and band: p = .05 over the 12) and the per-cell
% p-values are uniform (share p < .05 between .02 and .09).
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'functions'));
rng(5);
fs = 250; T = 10*60; n = T*fs; t = (0:n-1)/fs; nsim = 40;
car = [4 6 10 14 20 25];
opt = struct('carriers', car, 'bands', [3 30], 'band_names', {{'all'}}, 'nnull', 100);
ex = nan(nsim, numel(car), 2); pv = [];
for s = 1:nsim
    resp = sin(2*pi*cumsum(0.25 + 0.03*movmean(randn(1,n), 10*fs))/fs);
    per = 0.85 + 0.03*resp + 0.04*rednoise(n, fs) + 0.01*bandnoise(n, fs, [0.04 0.15]);
    ph = cumsum(1./per)/fs; bt = interp1(ph, t, ceil(ph(1)):floor(ph(end)));
    X = pinknoise(6, n) + exp(0.5*rednoise(n, fs)) .* bandnoise(n, fs, [9 11]) ...
        + exp(0.5*rednoise(n, fs)) .* bandnoise(n, fs, [18 22]);
    for c = 60 + (0:75:525) + 10*rand, X(:, round(c*fs) + (1:4*fs)) = NaN; end   % runs of ~70 s, as in cleaned data
    out = compute_comod(X, fs, bt(2:end), diff(bt), struct('signal', resp), opt);
    ex(s,:,:) = mean(out.chan.pcoh - out.chan.pcoh_null, 1);
    pv = [pv; reshape(out.chan.p_pcoh, [], 1)]; %#ok<AGROW>
end
tt = squeeze(mean(ex, 1) ./ (std(ex, 0, 1)/sqrt(nsim)));
fprintf('K = %d x %g s; mean excess LF %s, HF %s\n group t LF %s\n group t HF %s\n share p < .05: %.3f\n', ...
    out.K, out.seglen, mat2str(mean(ex(:,:,1)), 2), mat2str(mean(ex(:,:,2)), 2), mat2str(tt(:,1)', 2), ...
    mat2str(tt(:,2)', 2), mean(pv < .05));
ok = all(abs(tt(:)) < 3.05) && mean(pv < .05) > .02 && mean(pv < .05) < .09;
if ~ok, error('test_comod_null: the null is not calibrated.'); end
fprintf('test_comod_null passed\n');


function x = rednoise(n, fs)
x = bandnoise(n, fs, [0.003 0.2]);
end

function x = bandnoise(n, fs, band)
F = fft(randn(1, n)); f = (0:n-1)*fs/n; f = min(f, fs - f);
F(f < band(1) | f > band(2)) = 0;
x = real(ifft(F)); x = x / std(x);
end

function X = pinknoise(m, n)
F = fft(randn(n, m)); f = (0:n-1)'/n; f = max(min(f, 1 - f), 1/n);
X = real(ifft(F ./ sqrt(f)))'; X = X ./ std(X, 0, 2);
end
