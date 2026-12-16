% COMOD_ENVELOPES - Log power envelopes of the EEG at a set of carrier
% frequencies, on a slow grid, for brain-heart comodulation coherence.
%
% Each channel is filtered by complex Gaussian filters (analytic signal,
% one FFT per run of valid data, reused for every carrier), the power
% |analytic|^2 is averaged in bins of 1/fs_g s and log-transformed.
%
% Usage:
%   [E, tg] = comod_envelopes(X, fs, carriers, fs_g, opt)
%
% INPUTS:
%   X        - nChan x nPts EEG, NaN where data are missing; each run of
%              valid samples is processed on its own
%   fs       - sampling rate (Hz); fs/fs_g must be an integer
%   carriers - carrier frequencies (Hz)
%   fs_g     - grid rate (Hz; e.g. 5)
%   opt      - struct (optional): .fwhm_ratio (filter FWHM / carrier,
%              default 0.3), .fwhm_min (Hz, default 1), .edge (s lost at
%              each run edge, default 2), .min_run (s, default 30)
%
% OUTPUTS:
%   E  - nChan x nCarriers x nBins log10 power (single), NaN outside runs
%   tg - bin centers (s; sample 1 = t 0)
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function [E, tg] = comod_envelopes(X, fs, carriers, fs_g, opt)

if nargin < 5, opt = struct; end
if ~isfield(opt, 'fwhm_ratio'), opt.fwhm_ratio = 0.3; end
if ~isfield(opt, 'fwhm_min'), opt.fwhm_min = 1; end
if ~isfield(opt, 'edge'), opt.edge = 2; end
if ~isfield(opt, 'min_run'), opt.min_run = 30; end
step = fs/fs_g;
if abs(step - round(step)) > 1e-9, error('fs/fs_g must be an integer.'); end
step = round(step);
[nChan, nPts] = size(X);
nB = floor(nPts/step);
tg = ((0:nB-1) + 0.5)*step/fs - 0.5/fs;
nc = numel(carriers);
E = nan(nChan, nc, nB, 'single');

ok = all(isfinite(X), 1);
d = diff([false ok false]);
runs = [find(d == 1); find(d == -1) - 1]';
sig = max(opt.fwhm_ratio*carriers(:)', opt.fwhm_min) / (2*sqrt(2*log(2)));   % Gaussian SD (Hz)
for k = 1:size(runs,1)
    % whole bins inside the run, away from the edges
    b0 = ceil((runs(k,1) - 1)/step) + 1; b1 = floor(runs(k,2)/step);
    if (b1 - b0 + 1)/fs_g < opt.min_run, continue; end
    idx = (b0-1)*step + 1 : b1*step;
    L = numel(idx);
    nfft = L + mod(L, 2);
    F = fft(double(X(:, idx))', nfft);           % nfft x nChan, once per run
    f = (0:nfft-1)'*fs/nfft;
    pos = f > 0 & f < fs/2;
    ne = round(opt.edge*fs_g);
    for c = 1:nc
        H = 2*exp(-(f - carriers(c)).^2/(2*sig(c)^2)) .* pos;   % analytic Gaussian filter
        a = ifft(F .* H);
        p = abs(a(1:L, :)).^2;                                % L x nChan
        pb = squeeze(mean(reshape(p, step, [], nChan), 1));   % bins x nChan
        if nChan == 1, pb = pb(:); end
        lp = log10(pb)';
        lp(:, [1:ne end-ne+1:end]) = NaN;
        E(:, c, b0:b1) = reshape(single(lp), nChan, 1, []);
    end
end
