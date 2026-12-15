% COMOD_SEGMENTS - Tapered Fourier transforms of segments of slow series
% (EEG envelopes, heart period, respiration), for COMOD_STATS.
%
% Usage:
%   seg = comod_segments(E, Y, fs_g, seglen, fmax)              % Welch
%   seg = comod_segments(E, Y, fs_g, seglen, fmax, windows)     % given windows
%
% INPUTS:
%   E       - nE x T series (e.g. reshape of COMOD_ENVELOPES' output)
%   Y       - nY x T: heart period (row 1), then the conditioning series
%             (respiration, ...)
%   fs_g    - grid rate (Hz)
%   seglen  - segment length (s)
%   fmax    - highest frequency kept (Hz)
%   windows - optional nW x 2 grid indices [first last]: one transform per
%             window, from its longest complete stretch (>= seglen/2 s),
%             tapered over that stretch and zero-padded to seglen
%             (windows without one get NaN)
%
% Without windows: segments of seglen s with 50% overlap inside every run
% of complete samples. Each segment: linear trend removed, Hann taper.
%
% OUTPUT seg: Fe (nE x nF x K), Fy (nY x nF x K), f (Hz), start (grid
% index of each segment), n (complete samples used)
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function seg = comod_segments(E, Y, fs_g, seglen, fmax, windows)

Ls = round(seglen*fs_g);
f = (0:floor(Ls/2))'*fs_g/Ls;
keepF = f > 0 & f <= fmax;
seg.f = f(keepF);
ok = all(isfinite(E), 1) & all(isfinite(Y), 1);
if nargin < 6 || isempty(windows)
    d = diff([false ok false]);
    runs = [find(d == 1); find(d == -1) - 1]';
    st = [];
    for k = 1:size(runs,1)
        s = runs(k,1):round(Ls/2):runs(k,2) - Ls + 1;
        st = [st s]; %#ok<AGROW>
    end
    stretches = [st(:) st(:) + Ls - 1];
else
    stretches = nan(size(windows,1), 2);
    for w = 1:size(windows,1)
        a = max(windows(w,1), 1); b = min(windows(w,2), numel(ok));
        o = ok(a:b);
        dd = diff([false o false]);
        r = [find(dd == 1); find(dd == -1) - 1]';
        if isempty(r), continue; end
        [len, i] = max(r(:,2) - r(:,1) + 1);
        if len >= Ls/2, stretches(w,:) = a - 1 + r(i,:); end
    end
end
K = size(stretches, 1);
nE = size(E,1); nY = size(Y,1); nF = numel(seg.f);
seg.Fe = nan(nE, nF, K, 'like', complex(single(0)));
seg.Fy = nan(nY, nF, K, 'like', complex(0));
seg.start = stretches(:,1)'; seg.n = zeros(1, K);
for k = 1:K
    if any(isnan(stretches(k,:))), continue; end
    idx = stretches(k,1):stretches(k,2);
    L = numel(idx);
    t = (1:L)' - (L+1)/2;
    D = [ones(L,1) t];
    w = hann(L, 'periodic'); w = w / sqrt(sum(w.^2));      % unit-energy taper
    Ze = double(E(:, idx))'; Zy = Y(:, idx)';
    Ze = (Ze - D*(D \ Ze)) .* w; Zy = (Zy - D*(D \ Zy)) .* w;
    Fe = fft(Ze, Ls); Fy = fft(Zy, Ls);                    % zero-pad to Ls
    seg.Fe(:,:,k) = single(Fe(keepF, :).');
    seg.Fy(:,:,k) = Fy(keepF, :).';
    seg.n(k) = L;
end
