% HMD_COMOD_CHECK_SUMMARY - Group summary of HMD_COMOD_CHECK: does the
% comodulation coherence survive the heart-period timing convention, the
% ECG-envelope conditioning and the cardiac-field removal, and what lag does
% the LF phase slope give?
%
% Per participant (sessions averaged, recordings with < 20 segments left
% out): LF coherence above the null (channel mean) per carrier, PSI, and
% the lag from the phase slope of the channel-mean partial coherency over
% 0.04-0.15 Hz (s; > 0 = EEG envelope first). Group t, sign-flip p
% (10,000), max-|t| FWE over the 14 carriers.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

[~, valDir] = hmd_paths(false);
F = dir(fullfile(valDir, 'comod_check', 'sub-*.mat'));
Q = {};
for i = 1:numel(F)
    q = load(fullfile(F(i).folder, F(i).name));
    if isfield(q, 'error') || q.K < 20, continue; end
    if isfield(q, 'end_'), q.endt = q.end_; q = rmfield(q, 'end_'); end
    Q{end+1} = q; %#ok<SAGROW>
end
Q = [Q{:}];
car = Q(1).P.carriers; nc = numel(car); f = Q(1).f;
lf = f >= 0.04 & f < 0.15;
[usub, ~, sid] = unique({Q.sub}); ns = numel(usub);
fprintf('%d recordings, %d participants\n', numel(Q), ns);
rng(3); S = sign(randn(10000, ns)); S(1,:) = 1;

V = {'endt', 'heart period at interval end (as hmd_comod)';
     'mid', 'heart period at interval middle';
     'mid_ecg', 'middle, + ECG envelope at the same carrier conditioned';
     'nocfa', 'middle, no cardiac-field removal';
     'fake', 'ECG-channel envelope as the "EEG" (positive control)'};
res = struct;
for v = 1:size(V,1)
    nm = V{v,1};
    [X, Pp, Lg, Xt] = deal(nan(ns, nc));
    for s = 1:ns
        [a, p, l, t] = deal(zeros(1, nc)); n = 0;
        for i = find(sid == s)'
            R = Q(i).(nm);
            nE = size(R.pcohb, 1); nCh = nE/nc;
            a = a + mean(reshape(R.pcohb(:,1) - R.null_pcohb(:,1), nCh, nc), 1);
            t = t + mean(reshape(R.cohb(:,1) - R.null_cohb(:,1), nCh, nc), 1);
            p = p + mean(reshape(R.psi(:,1), nCh, nc), 1);
            C = squeeze(mean(reshape(double(R.Cp(:, lf)), nCh, nc, []), 1));   % nc x nLF
            if nc == 1, C = C(:)'; end
            l = l + phase_lag(C, f(lf));
            n = n + 1;
        end
        X(s,:) = a/n; Pp(s,:) = p/n; Lg(s,:) = l/n; Xt(s,:) = t/n;
    end
    res.(nm) = struct('pc', X, 'psi', Pp, 'lag', Lg, 'coh', Xt);
    [tp, pp, fp] = signflip(X, S); [tq, ~, fq] = signflip(Pp, S); [tl, ~, fl] = signflip(Lg, S);
    fprintf('\n== %s\ncarrier  pcoh-null   t  pFWE |  PSI t  pFWE |  lag (s, median [IQR])  t  pFWE\n', V{v,2});
    for c = 1:nc
        fprintf('%6.1f   %8.4f %5.2f %5.2f | %5.2f %5.2f | %5.2f [%5.2f %5.2f] %5.2f %5.2f\n', car(c), mean(X(:,c)), ...
            tp(c), fp(c), tq(c), fq(c), median(Lg(:,c)), prctile(Lg(:,c), 25), prctile(Lg(:,c), 75), tl(c), fl(c));
    end
end
% paired: how much of the coupling does the ECG envelope take away?
d = res.mid.pc - res.mid_ecg.pc;
[td, ~, fd] = signflip(d, S);
fprintf('\nmid - mid_ecg (LF partial coherence above null): mean %s\n t %s\n pFWE %s\n', ...
    mat2str(mean(d), 2), mat2str(td, 2), mat2str(fd, 2));
fprintf('fraction of the coupling left after ECG conditioning: %s\n', mat2str(mean(res.mid_ecg.pc)./mean(res.mid.pc), 2));
d = res.endt.psi - res.mid.psi; [td, ~, fd] = signflip(d, S);
fprintf('PSI end - mid: t %s (pFWE min %.2f)\n', mat2str(td, 2), min(fd));
save(fullfile(valDir, 'summary_comod_check.mat'), 'res', 'car', 'usub', 'V');
fprintf('done\n');


function lag = phase_lag(C, f)
% Lag (s) from the weighted phase slope of the coherency over f (rows of C);
% > 0 when the first series leads (phase rising with frequency)
lag = nan(1, size(C,1));
for k = 1:size(C,1)
    ph = unwrap(angle(C(k,:))); w = abs(C(k,:)).^2;
    if ~all(isfinite(ph)) || sum(w) == 0, continue; end
    fw = f(:)' - sum(w.*f(:)')/sum(w); pw = ph - sum(w.*ph)/sum(w);
    lag(k) = sum(w.*fw.*pw)/sum(w.*fw.^2)/(2*pi);
end
end

function [t, p, pfwe] = signflip(X, S)
% One-sample t per column; sign-flip p and max-|t| family-wise p
X = X(all(isfinite(X), 2), :); S = S(:, 1:size(X,1));
n = size(X,1);
tt = @(M) (M*X/n) ./ sqrt(max((S.^2*X.^2 - (M*X).^2/n)/(n-1), eps)/n);
T = tt(S);
t = T(1,:);
p = mean(abs(T) >= abs(t), 1);
pfwe = mean(max(abs(T), [], 2) >= abs(t), 1);
end
