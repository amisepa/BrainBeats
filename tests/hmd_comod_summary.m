% HMD_COMOD_SUMMARY - Group results of HMD_COMOD: the brain-heart
% comodulogram (EEG carrier x modulation frequency), total and partial on
% respiration; per carrier and band, the coherence above the block-shuffle
% null, the phase-slope index, and the depth contrast (high - low depth
% windows); topographies of the strongest cell. Recordings of a participant
% are averaged; recordings with < 20 segments are left out; sign-flip permutations (10,000) across participants, with
% the maximum |t| over the map or the carrier x band cells (family-wise).
%
% Writes figures and summary_comod.mat into
% BrainBeats-validation/hmd_coupling/ and prints the tables.
% Run after 'eeglab nogui' (topoplot).
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

[~, valDir] = hmd_paths(false);
files = dir(fullfile(valDir, 'comod', 'sub-*_ses*.mat'));
Q = {};
for k = 1:numel(files)
    q = load(fullfile(files(k).folder, files(k).name));
    if isfield(q, 'error'), fprintf('%s skipped: %s\n', q.name, q.error); continue; end
    Q{end+1} = q; %#ok<SAVE>
end
Q = [Q{:}];
minK = 20;                                 % segments: per-frequency partial coherence with 3 conditioning series needs K >> 4
fprintf('%d recordings with < %d segments left out: %s\n', sum([Q.K] < minK), minK, strjoin({Q([Q.K] < minK).name}, ' '));
Q = Q([Q.K] >= minK);
P = Q(1).P; car = P.carriers; nc = numel(car); f = Q(1).f; nch = numel(Q(1).chans);
[us, ~, sid] = unique({Q.sub}); ns = numel(us);
fprintf('%d recordings, %d participants; segments per recording median %d; usable grid %.0f%%\n', ...
    numel(Q), ns, median([Q.K]), 100*median([Q.valid]));
rng(3); nperm = 10000;
S = sign(rand(nperm, ns) - 0.5);
regions = {'frontal', {'Fp1' 'Fpz' 'Fp2' 'AF7' 'AF3' 'AF4' 'AF8' 'F7' 'F5' 'F3' 'F1' 'Fz' 'F2' 'F4' 'F6' 'F8'};
    'central', {'FC5' 'FC3' 'FC1' 'FC2' 'FC4' 'FC6' 'C5' 'C3' 'C1' 'Cz' 'C2' 'C4' 'C6' 'CP5' 'CP3' 'CP1' 'CPz' 'CP2' 'CP4' 'CP6'};
    'temporal', {'FT7' 'FT9' 'FT8' 'FT10' 'T7' 'T8' 'TP7' 'TP9' 'TP8' 'TP10'};
    'posterior', {'P7' 'P5' 'P3' 'P1' 'Pz' 'P2' 'P4' 'P6' 'P8' 'PO7' 'PO3' 'POz' 'PO4' 'PO8' 'O1' 'Oz' 'O2' 'Iz'}};
bandN = {'LF', 'HF'};
conds = {'coh', 'belt', 'total coherence'; 'pcoh', 'belt', 'partial | respiration'; 'pcoh', 'all', 'partial | resp, breath amp + rate'};

%% comodulograms (channel mean, minus the null mean)
Mg = cell(1, 3); Tg = Mg; Pfw = Mg;
for c = 1:3
    X = nan(ns, nc, numel(f));
    for s = 1:ns
        acc = 0; n = 0;
        for i = find(sid == s)'
            B = Q(i).(conds{c,2});
            d = double(B.(conds{c,1})) - double(B.null.([conds{c,1} '_mean']));     % nE x nF
            acc = acc + squeeze(mean(reshape(d, nch, nc, []), 1)); n = n + 1;
        end
        X(s,:,:) = acc/n;
    end
    X(~isfinite(X)) = NaN;                       % bins where a partial spectrum was not positive
    [t, ~, pfw] = signflip(reshape(X, ns, []), S);
    Mg{c} = squeeze(mean(X, 1, 'omitnan')); Tg{c} = reshape(t, nc, []); Pfw{c} = reshape(pfw, nc, []);
    fprintf('%s: map cells p_FWE < .05: %d of %d; max t %.1f at %.1f Hz x %.3f Hz\n', conds{c,3}, ...
        sum(pfw < .05), numel(pfw), max(t), car(mod(find(t == max(t),1)-1, nc)+1), f(ceil(find(t == max(t),1)/nc)));
end

fig = figure('Color', 'w', 'Position', [50 50 1500 760], 'Visible', 'off');
mlim = max(cellfun(@(m) prctile(abs(m(:)), 99), Mg));
for c = 1:3
    for row = 1:2
        ax = subplot(2, 3, c + 3*(row-1));
        if row == 1, imagesc(f, 1:nc, Mg{c}); clim([-mlim mlim]); lab = 'coherence - null';
        else, imagesc(f, 1:nc, Tg{c}); clim([-6 6]); lab = sprintf('t (%d participants)', ns); end
        axis xy; hold on
        contour(f, 1:nc, double(Pfw{c} < .05), [0.5 0.5], 'k', 'LineWidth', 1.2);
        set(ax, 'YTick', 1:2:nc, 'YTickLabel', arrayfun(@(x) sprintf('%.1f', x), car(1:2:nc), 'UniformOutput', false));
        xline([0.04 0.15 0.4], ':', 'Color', [.4 .4 .4]);
        colormap(ax, redblue());
        xlabel('Modulation frequency (Hz)'); if c == 1, ylabel('EEG carrier (Hz)'); end
        if row == 1, title(conds{c,3}, 'FontWeight', 'normal'); end
        cb = colorbar; cb.Label.String = lab;
    end
end
sgtitle(sprintf('Brain-heart comodulation coherence: heart period vs EEG power envelope, %d participants (outline: p_{FWE} < .05)', ns));
exportgraphics(fig, fullfile(valDir, 'comod_map.png'), 'Resolution', 150);

%% per carrier x band: coherence above null, PSI, depth
fprintf('\nPer carrier x band (channel mean), group t (p uncorrected, p FWE over %d cells)\n', 2*nc);
R = struct();
for c = 1:3
    vn = conds{c,2}; fld = [conds{c,1} 'b'];
    [X, Ps, Dp] = deal(nan(ns, nc, 2));
    Xr = nan(ns, size(regions,1), nc, 2);
    for s = 1:ns
        [a, b, d, ar] = deal(0); n = 0; nd = 0;
        for i = find(sid == s)'
            B = Q(i).(vn);
            dd = B.(fld) - B.null.([fld '_mean']);                                   % nE x 2
            a = a + squeeze(mean(reshape(dd, nch, nc, 2), 1));
            ar = ar + region_mean(dd, Q(i).chans, regions, nch, nc);
            b = b + squeeze(mean(reshape((B.psi - B.null.psi_mean)./B.null.psi_sd, nch, nc, 2), 1));
            n = n + 1;
            if isfield(B, 'depth')
                if strcmp(conds{c,1}, 'coh'), dz = B.depth.coh_hi - B.depth.coh_lo; else, dz = B.depth.hi - B.depth.lo; end
                d = d + squeeze(mean(reshape(dz, nch, nc, 2), 1)); nd = nd + 1;
            end
        end
        X(s,:,:) = a/n; Ps(s,:,:) = b/n; Xr(s,:,:,:) = ar/n;
        if nd > 0, Dp(s,:,:) = d/nd; end
    end
    [t, p, pfw] = signflip(reshape(X, ns, []), S);
    [tp, pp, pfwp] = signflip(reshape(Ps, ns, []), S);
    [td, pd, pfwd] = signflip(reshape(Dp, ns, []), S);
    fprintf('\n== %s\n%-7s %-3s %8s %18s %18s %18s\n', conds{c,3}, 'carrier', 'bnd', 'coh-null', 't (p, pFWE)', 'PSI t (p, pFWE)', 'depth t (p, pFWE)');
    for b = 1:2
        for k = 1:nc
            j = k + (b-1)*nc;
            fprintf('%6.1f  %-3s %8.4f %6.2f (%.3f, %.2f) %6.2f (%.3f, %.2f) %6.2f (%.3f, %.2f)\n', car(k), bandN{b}, ...
                mean(X(:,k,b)), t(j), p(j), pfw(j), tp(j), pp(j), pfwp(j), td(j), pd(j), pfwd(j));
        end
    end
    R.(sprintf('c%d', c)) = struct('name', conds{c,3}, 'X', X, 't', reshape(t, nc, 2), 'pfw', reshape(pfw, nc, 2), ...
        'psi_t', reshape(tp, nc, 2), 'psi_pfw', reshape(pfwp, nc, 2), 'depth_t', reshape(td, nc, 2), ...
        'depth_pfw', reshape(pfwd, nc, 2), 'Xr', Xr, 'n_depth', sum(all(isfinite(Dp(:,:,1)), 2)));
end

%% topographies of the strongest partial cell (resp + breath pattern)
Rc = R.c3; tb = Rc.t; tb(car < 13, :) = -Inf; [~, j] = max(tb(:)); [k, b] = ind2sub(size(Rc.t), j);
topo = zeros(ns, nch);
for s = 1:ns
    a = 0; n = 0;
    for i = find(sid == s)'
        B = Q(i).all; dd = reshape(B.pcohb - B.null.pcohb_mean, nch, nc, 2);
        a = a + dd(:, k, b)'; n = n + 1;
    end
    topo(s,:) = a/n;
end
[tt, ~, tfw] = signflip(topo, S);
D = load(fullfile(hmd_paths(), 'sub-001', '1', 'sub-001_ses1.set'), '-mat', 'chanlocs');
fig2 = figure('Color', 'w', 'Position', [50 50 900 380], 'Visible', 'off');
subplot(1,2,1); topoplot(mean(topo,1), D.chanlocs, 'electrodes', 'on'); colorbar;
title(sprintf('partial coherence - null, %.1f Hz x %s', car(k), bandN{b}), 'FontWeight', 'normal');
subplot(1,2,2); topoplot(tt, D.chanlocs, 'electrodes', 'on', 'emarker2', {find(tfw < .05), 'o', 'k', 6, 1}); colorbar;
title(sprintf('t (o: p_{FWE} < .05 over %d channels)', nch), 'FontWeight', 'normal');
colormap(redblue());
exportgraphics(fig2, fullfile(valDir, 'comod_topo.png'), 'Resolution', 150);
% depth contrast topography (partial | belt) at the same cell
dtopo = nan(ns, nch);
for s = 1:ns
    a = 0; n = 0;
    for i = find(sid == s)'
        if ~isfield(Q(i).belt, 'depth'), continue; end
        dd = reshape(Q(i).belt.depth.hi - Q(i).belt.depth.lo, nch, nc, 2);
        a = a + dd(:, k, b)'; n = n + 1;
    end
    if n > 0, dtopo(s,:) = a/n; end
end
dtopo = dtopo(all(isfinite(dtopo), 2), :);
[td2, ~, tdfw] = signflip(dtopo, S(:, 1:size(dtopo,1)));
fig3 = figure('Color', 'w', 'Position', [50 50 450 380], 'Visible', 'off');
topoplot(td2, D.chanlocs, 'electrodes', 'on', 'emarker2', {find(tdfw < .05), 'o', 'k', 6, 1}); colorbar; clim([-4 4]); colormap(redblue());
title(sprintf('depth: deeper - shallower, partial | resp, %.1f Hz x %s (t, n = %d)', car(k), bandN{b}, size(dtopo,1)), 'FontWeight', 'normal');
exportgraphics(fig3, fullfile(valDir, 'comod_depth_topo.png'), 'Resolution', 150);
fprintf('Depth topography: %d channels p_FWE < .05, max t %.1f\n', sum(tdfw < .05), max(td2));
fprintf('\nTopography at %.1f Hz x %s: %d channels p_FWE < .05; max t %.1f (%s)\n', car(k), bandN{b}, sum(tfw < .05), max(tt), Q(1).chans{tt == max(tt)});

% regions at that cell, every condition
for c = 1:3
    Rc = R.(sprintf('c%d', c));
    v = squeeze(Rc.Xr(:,:,k,b));
    [t4, p4] = signflip(v, S);
    fprintf('%-35s regions %s: t %s p %s\n', Rc.name, strjoin(regions(:,1)', '/'), mat2str(t4, 2), mat2str(p4, 2));
end
save(fullfile(valDir, 'summary_comod.mat'), 'R', 'Mg', 'Tg', 'Pfw', 'car', 'f', 'us', 'topo');
fprintf('done\n');


function v = region_mean(dd, chans, regions, nch, nc)
d3 = reshape(dd, nch, nc, 2);
v = zeros(size(regions,1), nc, 2);
for r = 1:size(regions,1)
    v(r,:,:) = mean(d3(ismember(chans, regions{r,2}),:,:), 1);
end
end

function [t, p, pfw] = signflip(Y, S)
% One-sample t per column (rows with NaN skipped per column), sign-flip p
% (two-sided) and family-wise p from the maximum |t| over columns
ns = size(Y, 1);
S = [ones(1, ns); S];
ok = isfinite(Y); Y0 = Y; Y0(~ok) = 0;
n = sum(ok, 1);
M = (S*Y0) ./ n;
V = (sum(Y0.^2, 1) - n.*M.^2) ./ (n - 1);
T = M ./ sqrt(V ./ n);
t = T(1,:);
p = mean(abs(T) >= abs(t), 1);
mx = max(abs(T), [], 2);
pfw = arrayfun(@(c) mean(mx >= abs(t(c))), 1:numel(t));
end

function c = redblue()
x = linspace(0, 1, 128)';
c = [[x; ones(128,1)] [x; flipud(x)] [ones(128,1); flipud(x)]];
end
