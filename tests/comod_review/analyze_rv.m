d = dir(fullfile(fileparts(mfilename('fullpath')), 'rv_*.mat'));
n = numel(d); nc = 14;
[coh0, coh2, psi0, psi1, lag0, lag1, re0, pc0, pc2] = deal(nan(n, nc));
[psiH0, psiH1] = deal(nan(n, nc));
for i = 1:n
    R = load(fullfile(d(i).folder, d(i).name));
    f = R.f; in = f >= 0.04 & f < 0.15; ii = find(in); df = f(2) - f(1);
    nCh = R.nCh;
    mc = @(x) mean(reshape(x, nCh, nc), 1);
    coh0(i,:) = mc(R.v(1).cohb(:,1)); coh2(i,:) = mc(R.v(3).cohb(:,1));
    pc0(i,:) = mc(R.v(1).pcohb(:,1)); pc2(i,:) = mc(R.v(3).pcohb(:,1));
    psi0(i,:) = mc(R.v(1).psi(:,1)); psi1(i,:) = mc(R.v(2).psi(:,1));
    psiH0(i,:) = mc(R.v(1).psi(:,2)); psiH1(i,:) = mc(R.v(2).psi(:,2));
    for v = 1:2
        C = double(R.v(v).C);                                   % nE x nF
        z = conj(C(:, ii(1:end-1))) .* C(:, ii(2:end));
        z = squeeze(sum(reshape(sum(z, 2), nCh, nc), 1));      % pooled over channels and bin pairs
        lg = angle(z)/(2*pi*df);
        if v == 1, lag0(i,:) = lg; else, lag1(i,:) = lg; end
    end
    re0(i,:) = mc(mean(real(double(R.v(1).C(:, in))), 2));
    fprintf('%s NN median %s K %d\n', R.name, mat2str(R.nn_median, 3), R.v(1).K);
end
car = logspace(log10(2), log10(28), 14);
fprintf('\ncarrier: %s\n', mat2str(car, 3));
pr = @(lab, x) fprintf('%-38s %s\n', lab, mat2str(mean(x, 1), 3));
pr('cohb LF, CFA removed (V0)', coh0);
pr('cohb LF, no CFA removal (V2)', coh2);
pr('pcohb|belt LF V0', pc0);
pr('pcohb|belt LF V2', pc2);
pr('PSI LF V0 (end-beat stamp)', psi0);
pr('PSI LF V1 (midpoint stamp)', psi1);
pr('PSI HF V0', psiH0);
pr('PSI HF V1', psiH1);
pr('phase-slope lag LF V0 (s, + = heart lags)', lag0);
pr('phase-slope lag LF V1 (s)', lag1);
pr('Re(coherency) LF mean V0', re0);
fprintf('PSI LF V0 - V1 per recording, beta mean (carriers >= 15): %s\n', mat2str(mean(psi0(:, car >= 15) - psi1(:, car >= 15), 2)', 3));
fprintf('PSI LF V0 per recording, beta mean: %s\nPSI LF V1: %s\n', mat2str(mean(psi0(:, car >= 15), 2)', 3), mat2str(mean(psi1(:, car >= 15), 2)', 3));
fprintf('lag LF V0 per recording, beta: %s\n', mat2str(mean(lag0(:, car >= 15), 2)', 3));
