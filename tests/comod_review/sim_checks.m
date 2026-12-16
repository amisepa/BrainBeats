% Review checks: PSI sign with a pure delay; null bias with independent series
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', '..', 'functions'), fullfile(here, '..'));
fs_g = 5; seglen = 60; fmax = 0.5; bands = [0.04 0.15; 0.15 0.4];
rng(5);
%% 1. PSI sign: h(t) = e(t - d) (heart lags EEG by d) plus noise
T = 40*60*fs_g;
for d = [3 0.45 -0.45]
    x = filter(1, [1 -0.95], randn(1, T + 100));
    sh = round(d*fs_g*10)/10;                    % fractional delay via FFT
    X = fft(x); f = (0:numel(x)-1)/numel(x)*fs_g; f(f > fs_g/2) = f(f > fs_g/2) - fs_g;
    xd = real(ifft(X .* exp(-1i*2*pi*f*d)));    % xd(t) = x(t - d)
    e = x(51:end-50) + 0*randn(1,T); h = xd(51:end-50) + 3*std(xd)*randn(1, T);
    seg = comod_segments(e, h, fs_g, seglen, fmax);
    st = comod_stats(seg, bands);
    fprintf('delay heart behind EEG d = %+.2f s: cohb LF %.3f, PSI LF %+.4f HF %+.4f\n', d, st.cohb(1), st.psi(1), st.psi(2));
end

%% 2. Null bias: independent e and h, same pipeline as hmd_comod (2 unequal blocks)
nrep = 40; nE = 50;
res = zeros(nrep, 4);
for scen = 1:2
for r = 1:nrep
    Lb = [7.5 16]*60*fs_g;                       % block lengths (K_block ~ [14 31])
    Eall = []; Yall = []; blk = [];
    for b = 1:2
        n = Lb(b);
        e = filter(1, [1 -0.97], randn(nE, n), [], 2);           % red envelopes
        hh = filter(1, [1 -0.97], randn(1, n));
        nb10 = bandpass_fft(randn(1, n), fs_g, [0.08 0.12]);    % narrowband 0.1 Hz (slow breathing RSA)
        h = hh/std(hh) + 2*nb10/std(nb10);
        rr = bandpass_fft(randn(1, n), fs_g, [0.08 0.12]) + 0.3*randn(1,n); % resp-like
        if scen == 2                                             % shared slow variance state, independent phases
            s = exp(0.6*bandpass_fft(randn(1,n), fs_g, [0.001 0.008]));
            e = e .* s; h = h .* s;
        end
        if b > 1, Eall = [Eall nan(nE,1)]; Yall = [Yall nan(2,1)]; blk = [blk 0]; end %#ok<AGROW>
        Eall = [Eall e]; Yall = [Yall [h; rr]]; blk = [blk b*ones(1, n)]; %#ok<AGROW>
    end
    seg = comod_segments(Eall, Yall, fs_g, seglen, fmax);
    segBlock = blk(seg.start);
    st = comod_stats(seg, bands);
    nn = 100; nc = zeros(nE, 2); np = nc;
    for k = 1:nn
        pr = zeros(1, numel(segBlock));
        for b = 1:2
            src = find(segBlock == b); oth = find(segBlock == 3 - b);
            pr(src) = oth(randi(numel(oth), 1, numel(src)));
        end
        sn = comod_stats(seg, bands, pr);
        nc = nc + sn.cohb/nn; np = np + sn.pcohb/nn;
    end
    res(r,:) = [mean(st.cohb(:,1) - nc(:,1)) mean(st.pcohb(:,1) - np(:,1)) mean(st.cohb(:,1)) st.K];
end
fprintf('scenario %d (independent; %s): LF cohb - null %.5f (sd over reps %.5f, t %.1f), pcohb - null %.5f (t %.1f); cohb %.4f, K %.0f\n', ...
    scen, char(string(scen == 2) + " shared variance state"), mean(res(:,1)), std(res(:,1)), mean(res(:,1))/std(res(:,1))*sqrt(nrep), ...
    mean(res(:,2)), mean(res(:,2))/std(res(:,2))*sqrt(nrep), mean(res(:,3)), mean(res(:,4)));
end

function y = bandpass_fft(x, fs, band)
n = numel(x); F = fft(x); f = (0:n-1)*fs/n; f = min(f, fs - f);
F(f < band(1) | f > band(2)) = 0; y = real(ifft(F));
end
