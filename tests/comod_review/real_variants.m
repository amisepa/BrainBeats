function real_variants(names)
% Review: re-run hmd_comod's per-recording path (block 1 and 2, belt partial)
% with variants: V0 as in hmd_comod (NN stamped at closing beat), V1 NN
% stamped at the interval midpoint, V2 no cardiac-field removal.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', '..', 'functions'), fullfile(here, '..'));
[root, valDir] = hmd_paths();
metaDir = fullfile(valDir, 'meta');
outDir = fileparts(mfilename('fullpath'));
carriers = logspace(log10(2), log10(28), 14); fs_g = 5; bands = [0.04 0.15; 0.15 0.4];
for i = 1:numel(names)
    nm = names{i}; t0 = tic;
    M = load(fullfile(metaDir, [nm '.mat']));
    tok = regexp(nm, '(sub-\d+)_ses(\d)', 'tokens', 'once');
    D = load(fullfile(root, tok{1}, tok{2}, [nm '.set']), '-mat');
    if isfield(D, 'EEG'), EEG = D.EEG; else, EEG = D; end
    ecgAll = double(D.ECG.data(:))'; respAll = double(D.RESP.data(:))';
    fs = EEG.srate; guard = round(2*fs); step = fs/fs_g;
    joins = M.boundaries(:)' + 1; blocks = M.block_spans + 1;
    nc = numel(carriers); nCh = EEG.nbchan;
    V = cell(1, 3); for v = 1:3, V{v} = struct('E', [], 'Y', []); end
    blk = []; nnmean = [];
    for bk = 1:size(blocks,1)
        idx = blocks(bk,1):blocks(bk,2); L = numel(idx);
        mask = false(1, L);
        for j = joins(joins >= idx(1) - guard & joins <= idx(end) + guard) - idx(1) + 1
            mask(max(1, j-guard):min(L, j+guard)) = true;
        end
        X = double(EEG.data(:, idx)); X(:, mask) = NaN;
        ecg = ecgAll(idx); resp = respAll(idx);
        [RR, RR_t, pk, sig, sig_t] = get_RR(ecg, (0:L-1)/fs*1000, struct('fs', fs, 'heart_signal', 'ecg'));
        [nn, nn_t, nPk, ~, interp] = clean_rr(RR_t, RR, sig(pk), pk, 'interpolate_missing', true, ...
            'ecg_signal', sig, 'sig_t', sig_t, 'fs', fs);
        nn = nn(:)'; nn_t = nn_t(:)'; interp = logical(interp(:)');
        syn = interp | [false interp(1:end-1)];
        beats = nPk(~interp); beats = beats(isfinite(beats));
        nnc = nn; nnc(syn) = NaN;
        cm = [0 cumsum(mask)];
        e = min(max(round(nn_t*fs) + 1, 1), L); s = min(max(e - round(nn*fs), 1), L);
        nnc(cm(e+1) - cm(s) > 0) = NaN;
        nnmean(end+1) = median(nn); %#ok<AGROW>
        Xc = remove_cfa(X, beats, fs, [-0.3 0.7]);
        [Ec, tg] = comod_envelopes(Xc, fs, carriers, fs_g); Ec = reshape(Ec, nCh*nc, []);
        Er = comod_envelopes(X, fs, carriers, fs_g); Er = reshape(Er, nCh*nc, []);
        nb = numel(tg);
        r1 = mean(reshape(resp(1:nb*step), step, []), 1);
        for v = 1:2
            if v == 1, tt = nn_t; else, tt = nn_t - nn/2; end
            okb = isfinite(nnc);
            h = interp1(tt(okb), nnc(okb), tg, 'pchip', NaN);
            kk = interp1(nn_t, 1:numel(nn_t), tg, 'next', NaN);
            bad = isnan(kk); bad(~bad) = isnan(nnc(kk(~bad)));
            h(bad) = NaN; H{v} = h; %#ok<AGROW>
        end
        Ys = {[H{1}; r1], [H{2}; r1], [H{1}; r1]}; Es = {Ec, Ec, Er};
        for v = 1:3
            if bk > 1, V{v}.E = [V{v}.E nan(nCh*nc,1,'single')]; V{v}.Y = [V{v}.Y nan(2,1)]; end
            V{v}.E = [V{v}.E Es{v}]; V{v}.Y = [V{v}.Y Ys{v}];
        end
        if bk > 1, blk = [blk 0]; end %#ok<AGROW>
        blk = [blk bk*ones(1, nb)]; %#ok<AGROW>
    end
    R = struct('name', nm, 'nn_median', nnmean);
    for v = 1:3
        % same segment set for all variants: complete in V0 and V2 (Er has its own edges)
        ok = all(isfinite(V{1}.E),1) & all(isfinite(V{3}.E),1) & all(isfinite(V{1}.Y),1) & all(isfinite(V{2}.Y),1);
        E = V{v}.E; E(:, ~ok) = NaN;
        seg = comod_segments(E, V{v}.Y, fs_g, 60, 0.5);
        st = comod_stats(seg, bands);
        Fe = double(seg.Fe); h = seg.Fy(1,:,:);
        C = mean(Fe .* conj(h), 3) ./ sqrt(mean(abs(Fe).^2,3) .* mean(abs(h).^2,3));   % total coherency
        R.v(v) = struct('cohb', st.cohb, 'pcohb', st.pcohb, 'psi', st.psi, 'C', single(C), 'K', st.K);
    end
    R.f = seg.f; R.carriers = carriers; R.nCh = nCh;
    save(fullfile(outDir, ['rv_' nm '.mat']), '-struct', 'R');
    fprintf('%s done %.0f s, K %d, NN median %s\n', nm, toc(t0), R.v(1).K, mat2str(nnmean, 3));
end
end

function X = remove_cfa(X, beats, fs, win)
nPts = size(X, 2);
lag = round(win(1)*fs):round(win(2)*fs); L = numel(lag);
r = beats(:) + lag; c = repmat(1:L, numel(beats), 1);
keep = r >= 1 & r <= nPts;
Dm = sparse(r(keep), c(keep), 1, nPts, L);
valid = all(isfinite(X), 1)';
Dv = Dm(valid, :);
G = full(Dv'*Dv); G = G + 1e-10*trace(G)/L*eye(L);
T = G \ full(Dv'*X(:, valid)');
X = X - (Dm*T)';
end
