% HMD_COUPLING_SUMMARY - Group statistics of HMD_COUPLING_DEPTH.
%
% A. Coupling during meditation: share of conditional GC tests EEG band <->
%    heart period with p < .05 (HC3 F-test), real recordings vs the block
%    swap null, per direction, with 95% CIs from a bootstrap over
%    participants; recordings with any q < .05 (FDR over the 32 tests);
%    respiration -> heart; how many decisions change when breath amplitude
%    and rate are added as inputs.
% B. Depth: participant slopes (recordings of a participant averaged) of
%    local GC on depth, without and with the window covariates (breathing
%    rate, breath amplitude, mean heart period), and the moderation
%    estimate; sign-flip permutation (10,000), t per cell and the maximum
%    |t| over the 16 region x band cells of a direction (family-wise).
%
% Writes BrainBeats-validation/hmd_coupling/summary.mat and prints the
% tables.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

[~, valDir] = hmd_paths(false);
files = dir(fullfile(valDir, 'results', 'sub-*_ses*.mat'));
Q = arrayfun(@(f) load(fullfile(f.folder, f.name)), files);
subs = {Q.sub}; [us, ~, sid] = unique(subs);
fprintf('%d recordings, %d participants\n', numel(Q), numel(us));
variants = {'belt', 'beltplus'};
rng(1);
nperm = 10000;

%% A. coupling
for v = variants
    vn = v{1};
    [pr, pn, dr, dn, srr, sidr, sidn] = deal([]);
    anyq = nan(numel(Q),1); rsa = nan(numel(Q),1); coh = nan(numel(Q),1);
    for i = 1:numel(Q)
        if ~isfield(Q(i).(vn), 'table'), continue; end
        [p, d, cell] = gc_tests(Q(i).(vn).table);
        pr = [pr; p]; dr = [dr; d]; srr = [srr; cell]; sidr = [sidr; sid(i)*ones(numel(p),1)]; %#ok<AGROW>
        t = Q(i).(vn).table;
        anyq(i) = any(t.q(isfinite(t.q)) < .05);
        e = strcmp(t.model,'exogenous') & strcmp(t.target,'heart');
        rsa(i) = mean(t.p_F(e) < .05);
        coh(i) = max(Q(i).(vn).resp_heart_coh);
        for k = 1:numel(Q(i).(vn).null)
            if ~isfield(Q(i).(vn).null(k), 'table') || isempty(Q(i).(vn).null(k).table), continue; end
            [p, d] = gc_tests(Q(i).(vn).null(k).table);
            pn = [pn; p]; dn = [dn; d]; sidn = [sidn; sid(i)*ones(numel(p),1)]; %#ok<AGROW>
        end
    end
    fprintf('\n== A. %s: respiration -> heart p < .05 in %.0f%% of region models; resp-heart HF coherence median %.2f\n', ...
        vn, 100*mean(rsa, 'omitnan'), median(coh, 'omitnan'));
    fprintf('any q < .05: %d / %d recordings\n', sum(anyq == 1), sum(isfinite(anyq)));
    for dd = 1:2
        lab = {'EEG -> heart', 'heart -> EEG'};
        [m1, c1] = boot_rate(pr(dr == dd) < .05, sidr(dr == dd));
        [m0, c0] = boot_rate(pn(dn == dd) < .05, sidn(dn == dd));
        fprintf('%-13s real %.1f%% [%.1f-%.1f] (%d tests) | block swap %.1f%% [%.1f-%.1f] (%d)\n', ...
            lab{dd}, 100*m1, 100*c1, sum(dr == dd), 100*m0, 100*c0, sum(dn == dd));
    end
    A.(vn) = struct('p', pr, 'dir', dr, 'cell', {srr}, 'sid', sidr, 'p_null', pn, 'dir_null', dn, ...
        'anyq', anyq, 'rsa', rsa, 'coh', coh);
end
% per region x band x direction (belt+)
B0 = A.beltplus; cells = unique(B0.cell);
fprintf('\nPer cell, belt+ (real %% p < .05):\n');
for k = 1:numel(cells)
    s = strcmp(B0.cell, cells{k});
    fprintf('  %-28s %5.1f%%\n', cells{k}, 100*mean(B0.p(s) < .05));
end
% decisions that change with the breathing-pattern inputs
if numel(A.belt.p) == numel(A.beltplus.p)
    ch = (A.belt.p < .05) ~= (A.beltplus.p < .05);
    fprintf('\nDecisions changed by adding breath amplitude and rate: %.1f%% (%d of %d; %d lost, %d gained)\n', ...
        100*mean(ch), sum(ch), numel(ch), sum(A.belt.p < .05 & A.beltplus.p >= .05), sum(A.belt.p >= .05 & A.beltplus.p < .05));
end

%% B. depth
regs = {'frontal' 'central' 'temporal' 'posterior'}; bands = {'delta' 'theta' 'alpha' 'beta'};
meas = {'slope', 'slope_cov', 'mod_b'};
for v = variants
    vn = v{1};
    for mi = 1:numel(meas)
        X = nan(numel(us), 4, 4, 2);
        for s = 1:numel(us)
            vals = [];
            for i = find(sid == s)'
                if ~isfield(Q(i).(vn), 'depth'), continue; end
                vals = cat(4, vals, Q(i).(vn).depth.(meas{mi}));
            end
            if ~isempty(vals), X(s,:,:,:) = mean(vals, 4, 'omitnan'); end
        end
        fprintf('\n== B. %s, %s (participant means; t, p uncorrected, p max-|t| per direction)\n', vn, meas{mi});
        for dd = 1:2
            Y = reshape(X(:,:,:,dd), numel(us), []);
            [t, p, pfw, n] = signflip(Y, nperm);
            lab = {'EEG -> heart', 'heart -> EEG'};
            fprintf('%s (n = %d-%d):\n', lab{dd}, min(n), max(n));
            T = reshape(t, 4, 4); P = reshape(p, 4, 4); PF = reshape(pfw, 4, 4);
            for r = 1:4
                fprintf('  %-9s', regs{r});
                for b = 1:4, fprintf('  %s %+5.2f (%.3f, %.2f)', bands{b}(1:2), T(r,b), P(r,b), PF(r,b)); end
                fprintf('\n');
            end
            Bres.(vn).(meas{mi})(dd) = struct('t', T, 'p', P, 'p_fwe', PF, 'X', X(:,:,:,dd));
        end
    end
    % respiration -> heart (local RSA) vs depth
    for mm = {'rsa_slope', 'rsa_slope_cov'}
        Y = nan(numel(us), 4);
        for s = 1:numel(us)
            vals = [];
            for i = find(sid == s)'
                if isfield(Q(i).(vn), 'depth'), vals = [vals; Q(i).(vn).depth.(mm{1})]; end %#ok<AGROW>
            end
            if ~isempty(vals), Y(s,:) = mean(vals, 1, 'omitnan'); end
        end
        [t, p] = signflip(Y, nperm);
        fprintf('%s %s: resp -> heart local GC vs depth, t by region %s, p %s\n', vn, mm{1}, mat2str(t, 2), mat2str(p, 2));
    end
end
save(fullfile(valDir, 'summary.mat'), 'A', 'Bres', 'us');


function [p, d, cell] = gc_tests(t)
s = strcmp(t.measure,'GC') & strcmp(t.model,'conditional') & strcmp(t.freq,'all') & isfinite(t.q);
p = t.p_F(s); d = 1 + strcmp(t.source(s), 'heart');
cell = strcat(t.region(s), {' '}, t.band(s), {' '}, t.source(s), {'->'}, t.target(s));

end

function [m, ci] = boot_rate(x, sid)
% Rate and 95% CI, bootstrap over participants (clusters)
u = unique(sid); m = mean(x);
nb = 2000; bs = zeros(nb,1);
grp = arrayfun(@(k) x(sid == k), u, 'UniformOutput', false);
for k = 1:nb
    g = grp(randi(numel(u), numel(u), 1));
    v = vertcat(g{:}); bs(k) = mean(v);
end
ci = prctile(bs, [2.5 97.5]);

end

function [t, p, pfw, n] = signflip(Y, nperm)
% One-sample t per column (NaN rows skipped per column), sign-flip
% permutation p (two-sided) and the family-wise p from the maximum |t|
% over columns. Signs are drawn per participant, shared across columns.
[ns, nc] = size(Y);
S = [ones(1, ns); sign(rand(nperm, ns) - 0.5)];
ok = isfinite(Y); Y0 = Y; Y0(~ok) = 0;
n = sum(ok, 1);
M = (S*Y0) ./ n;                                   % (nperm+1) x nc means
SS = sum(Y0.^2, 1);
V = (SS - n.*M.^2) ./ (n - 1);
T = M ./ sqrt(V ./ n);
t = T(1,:);
p = mean(abs(T) >= abs(t), 1);
mx = max(abs(T), [], 2);
pfw = arrayfun(@(c) mean(mx >= abs(t(c))), 1:nc);
end
