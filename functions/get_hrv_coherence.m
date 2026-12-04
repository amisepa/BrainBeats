% GET_HRV_COHERENCE - Heart rhythm coherence (HeartMath coherence score and
% coherence ratio) from an NN interval series.
%
% Heart rhythm coherence is a smooth, sine-wave-like heart rhythm: most of the
% HRV power in one narrow peak between 0.04 and 0.26 Hz, as with slow, regular
% breathing (resonance breathing) or positive emotional states.
%
% As specified by HeartMath (McCraty et al., 2009; Balaji et al., 2025):
%   - 64-s windows updated every 5 s;
%   - the coherence peak is the highest peak between 0.04 and 0.26 Hz; its
%     power is the integral over the 0.030 Hz centered on it;
%   - coherence score CS = ln(CR + 1), with CR = (peak power / power below
%     the peak) * (peak power / power above it) (Balaji et al., 2025);
%   - coherence ratio = peak power / (total power - peak power) (McCraty et
%     al., 2009, after Childre & Martin, 1999).
% Not specified, chosen here:
%   - spectrum: the NN series resampled at 2 Hz (linear interpolation), each
%     window linearly detrended and Hann-tapered (as in Balaji et al.'s
%     offline analysis), zero-padded to 1024 points (steps of 0.00195 Hz).
%     Without the padding, one 1/64-Hz bin falls in the 0.030-Hz integral and
%     a pure rhythm scores 2.8-3.2 depending on its frequency;
%   - a peak is a local maximum of the spectrum: a window without one between
%     0.04 and 0.26 Hz scores 0 (a rhythm just outside the range would
%     otherwise score high from its flank);
%   - total power over 0.0033-0.4 Hz (VLF to HF); below and above the peak
%     within it, the peak's 0.030 Hz excluded;
%   - session values: mean score and ratio over the windows (HeartMath's
%     session average); coherence frequency: median of the windows' peak
%     frequencies (Balaji et al. reported the mode).
%
% Usage:
%   coh = get_hrv_coherence(NN, NN_times)
%   coh = get_hrv_coherence(NN, NN_times, synthetic)
%
% Inputs:
%   NN        - NN intervals (s), e.g. from clean_rr
%   NN_times  - time of each NN interval (s): the beat that ends it; finite
%               and increasing
%   synthetic - optional, true for the intervals clean_rr inserted in gaps
%               (its idx_interp output); default: none
%
% Output: struct with fields
%   score  - coherence score, mean over the windows; NaN if the recording is
%            shorter than 64 s or every window is left out
%   ratio  - coherence ratio, mean over the windows
%   freq   - coherence frequency (Hz): median of the windows' peak frequencies
%   times  - center of each window (s)
%   scores, ratios, freqs - each window's score, ratio and peak frequency
%            (NaN for windows left out, see Notes)
%   method - the settings above
%
% Notes:
%   HeartMath's devices (emWave, Inner Balance) may compute the spectrum
%   differently, so the scores are not identical to theirs: compare scores
%   within BrainBeats. Here (tests/test_hrv_coherence.m, 70 bpm), a pure
%   sinusoidal rhythm between 0.05 and 0.25 Hz scores 5.6-5.7 whatever its
%   amplitude and the heart rate (a rhythm at exactly 0.04 Hz peaks at
%   0.039 Hz, outside the range); beat-to-beat white noise of 20 ms about
%   0.4; a 0.1-Hz rhythm of 20 ms over that noise about 1.8, of 40 ms about
%   3.5. HeartMath reports scores from 0 to about 8.
%   Windows are left out (NaN) when real NN intervals cover less than 85% of
%   them: a gap the RR cleaning filled with synthetic beats (an interval is
%   synthetic when inserted, and so is the last part of the gap it split),
%   or non-finite intervals. They would otherwise be scored on a straight
%   line. Windows without variability (constant NN) are NaN as well.
%
% References:
%   McCraty, Atkinson, Tomasino & Bradley (2009). The coherent heart:
%   heart-brain interactions, psychophysiological coherence, and the
%   emergence of system-wide order. Integral Review, 5(2), 10-115.
%   Balaji, ..., McCraty (2025). Heart rhythm coherence feedback: a global
%   study of 1.8 million sessions. Scientific Reports, 15, 3241.
%   Childre & Martin (1999). The HeartMath Solution. HarperSanFrancisco.
%
% Copyright (C) - Cedric Cannard, 2026

function coh = get_hrv_coherence(NN, NN_times, synthetic)

% Settings (HeartMath's, and ours where they are not published)
fs = 2;                 % resampling rate (Hz)
winLen = 64;            % window length (s)
step = 5;               % window step (s)
peakRange = [.04 .26];  % range of the coherence peak (Hz)
peakWidth = .030;       % width of the peak integral (Hz)
totalRange = [.0033 .4];% spectrum the peak is compared with (Hz)
nfft = 1024;            % zero-padded FFT length (steps of 0.00195 Hz at 2 Hz)
minCover = .85;         % least fraction of a window covered by real NN intervals
minSD = 1e-6;           % windows with less variability (s) are constant

coh.method = struct('resampling_Hz', fs, 'window_s', winLen, 'step_s', step, ...
    'peak_range_Hz', peakRange, 'peak_width_Hz', peakWidth, ...
    'total_range_Hz', totalRange, 'taper', 'hann', 'detrend', 'linear', 'nfft', nfft, ...
    'min_coverage', minCover);
[coh.score, coh.ratio, coh.freq] = deal(NaN);
[coh.times, coh.scores, coh.ratios, coh.freqs] = deal(zeros(0,1));

NN = double(NN(:)); NN_times = double(NN_times(:));
if nargin < 3 || isempty(synthetic), synthetic = false(size(NN)); end
synthetic = logical(synthetic(:));
if numel(NN_times) ~= numel(NN) || numel(synthetic) ~= numel(NN)
    error('get_hrv_coherence: NN, NN_times and synthetic must have the same length.')
end
if any(~isfinite(NN_times)) || any(diff(NN_times) <= 0)
    error('get_hrv_coherence: NN_times must be finite and increasing.')
end
isReal = isfinite(NN) & ~synthetic & ~[false; synthetic(1:end-1)];
if sum(isfinite(NN)) < 2 || NN_times(end) - NN_times(1) < winLen
    warning('get_hrv_coherence: recording too short for the coherence score (at least %g s of NN intervals are needed). Set to NaN.', winLen)
    return
end

% NN series resampled at 2 Hz (linear interpolation between beats)
tGrid = (NN_times(1):1/fs:NN_times(end))';
ok = isfinite(NN);
x = interp1(NN_times(ok), NN(ok), tGrid, 'linear');

% Windows of 64 s every 5 s
nSamp = winLen*fs;
starts = 1:step*fs:numel(tGrid)-nSamp+1;
nWin = numel(starts);
seg = reshape(x(starts(:) + (0:nSamp-1)), nWin, nSamp);   % (nWin x nSamp)
coh.times = tGrid(starts) + winLen/2 - 1/(2*fs);

% Left out: real NN intervals ending in the window cover less than 85% of it
tStart = tGrid(starts);
covered = zeros(nWin,1);
for iWin = 1:nWin
    in = isReal & NN_times > tStart(iWin) & NN_times <= tStart(iWin) + winLen;
    covered(iWin) = sum(NN(in)) / winLen;
end
gap = covered < minCover | any(~isfinite(seg), 2);
seg(gap, :) = 0;

% Power spectrum of each window: linear detrend, Hann taper, zero-padded FFT
seg = detrend(seg')';
flat = ~gap & std(seg, 0, 2) < minSD;
seg = seg .* hann(nSamp, 'periodic')';
P = abs(fft(seg, nfft, 2)).^2;
P = P(:, 1:nfft/2+1);
f = (0:nfft/2) * fs/nfft;

% Coherence peak: the highest local maximum between 0.04 and 0.26 Hz (its
% neighbors may lie outside the range)
tol = 1e-9;
inRange = f >= peakRange(1) - tol & f <= peakRange(2) + tol;
isMax = false(size(P));
isMax(:, 2:end-1) = P(:, 2:end-1) > P(:, 1:end-2) & P(:, 2:end-1) >= P(:, 3:end);
Pm = P;
Pm(~(isMax & inRange)) = -Inf;
[pkMax, iPk] = max(Pm, [], 2);
noPeak = isinf(pkMax);
fPk = f(iPk)';

% Its integral, and the power below and above it
inTotal = f >= totalRange(1) - tol & f <= totalRange(2) + tol;
isPeak = abs(f - fPk) <= peakWidth/2 + tol;
isBelow = inTotal & f < fPk - peakWidth/2 - tol;
isAbove = inTotal & f > fPk + peakWidth/2 + tol;
pk = sum(P .* isPeak, 2);
below = sum(P .* isBelow, 2);
above = sum(P .* isAbove, 2);

coh.scores = log((pk ./ below) .* (pk ./ above) + 1);
coh.ratios = pk ./ (below + above);
coh.freqs = fPk;
[coh.scores(noPeak), coh.ratios(noPeak)] = deal(0);
coh.freqs(noPeak) = NaN;
out = gap | flat;
[coh.scores(out), coh.ratios(out), coh.freqs(out)] = deal(NaN);
if any(gap)
    warning('get_hrv_coherence: %d of %d windows left out (real NN intervals covering less than %g%% of the window).', sum(gap), nWin, 100*minCover)
end
if any(flat)
    warning('get_hrv_coherence: %d of %d windows without variability (constant NN), set to NaN.', sum(flat), nWin)
end

% Session values
coh.score = round(mean(coh.scores, 'omitnan'), 2);
coh.ratio = round(mean(coh.ratios, 'omitnan'), 3);
coh.freq = round(median(coh.freqs, 'omitnan'), 4);
