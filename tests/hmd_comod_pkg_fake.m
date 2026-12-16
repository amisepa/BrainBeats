% HMD_COMOD_PKG_FAKE - Real-data null of COMPUTE_COMOD: the EEG of each HMD
% recording with the heart period, respiration and ECG of a recording of
% another participant (the next one in the list), cut to the shorter of the
% two. No coupling is left, every series keeps its own structure: the share
% of cells at p < .05 should be about 5%.
%
% Usage: hmd_comod_pkg_fake(shard, nshard) -> .../hmd_coupling/comod_fake3/<name>.mat
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function hmd_comod_pkg_fake(shard, nshard)

if nargin < 1, shard = 1; nshard = 1; end
maxNumCompThreads(1);
[root, valDir] = hmd_paths();
metaDir = fullfile(valDir, 'meta'); outDir = fullfile(valDir, 'comod_fake3');
if ~exist(outDir, 'dir'), mkdir(outDir); end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'functions'));
files = dir(fullfile(metaDir, 'sub-*_ses*.mat'));
for i = shard:nshard:numel(files)
    [~, nm] = fileparts(files(i).name);
    outF = fullfile(outDir, [nm '.mat']);
    if exist(outF, 'file'), continue; end
    t0 = tic;
    try
        subs = regexp({files.name}, 'sub-\d+', 'match', 'once');
        j = mod(i + find(~strcmp(subs([i+1:end 1:i]), subs{i}), 1) - 1, numel(files)) + 1;
        [~, nm2] = fileparts(files(j).name);
        A = one_recording(root, metaDir, nm);  B = one_recording(root, metaDir, nm2);
        n = min(size(A.X, 2), size(B.X, 2)); keep = B.NNt <= n/A.fs;
        C = compute_comod(A.X(:, 1:n), A.fs, B.NNt(keep), B.NNv(keep), struct('signal', B.resp(1:n)), ...
            struct('synthetic', B.SY(keep), 'ecg', B.ecg(1:n), 'nnull', 200));
        Q = struct('name', nm, 'heart_from', nm2, 'sub', subs{i}, 'K', C.K, 'seglen', C.seglen, ...
            'carriers', C.carriers, 'f', C.f, 'chan', C.chan, 'ecg_ref', C.ecg_ref, 'table', C.table, 'band', C.band, ...
            'warnings', {C.warnings});
    catch err
        fprintf('%s FAILED: %s (%s line %d)\n', nm, err.message, err.stack(1).name, err.stack(1).line);
        Q = struct('name', nm, 'error', err.message);
    end
    save(outF, '-struct', 'Q');
    fprintf('%s done in %.0f s\n', nm, toc(t0));
end
fprintf('shard %d done\n', shard);


function Q = one_recording(root, metaDir, nm)
M = load(fullfile(metaDir, [nm '.mat']));
tok = regexp(nm, '(sub-\d+)_ses(\d)', 'tokens', 'once');
D = load(fullfile(root, tok{1}, tok{2}, [nm '.set']), '-mat');
if isfield(D, 'EEG'), EEG = D.EEG; else, EEG = D; end
ecgAll = double(D.ECG.data(:))'; respAll = double(D.RESP.data(:))';
fs = EEG.srate; guard = round(2*fs); nPts = size(EEG.data, 2);
joins = M.boundaries(:)' + 1;
blocks = M.block_spans + 1;
X = nan(EEG.nbchan, nPts);
[NNt, NNv, SY] = deal([]);
for bk = 1:size(blocks,1)
    idx = blocks(bk,1):blocks(bk,2);
    L = numel(idx);
    mask = false(1, L);
    for j = joins(joins >= idx(1) - guard & joins <= idx(end) + guard) - idx(1) + 1
        mask(max(1, j-guard):min(L, j+guard)) = true;
    end
    Xb = double(EEG.data(:, idx)); Xb(:, mask) = NaN;
    ecg = ecgAll(idx);
    [RR, RR_t, pk, sig, sig_t] = get_RR(ecg, (0:L-1)/fs*1000, struct('fs', fs, 'heart_signal', 'ecg'));
    [nn, nn_t, nPk, ~, interp] = clean_rr(RR_t, RR, sig(pk), pk, 'interpolate_missing', true, ...
        'ecg_signal', sig, 'sig_t', sig_t, 'fs', fs);
    nn = nn(:)'; nn_t = nn_t(:)'; interp = logical(interp(:)');
    cm = [0 cumsum(mask)];
    e = min(max(round(nn_t*fs) + 1, 1), L); s = min(max(e - round(nn*fs), 1), L);
    syn = interp | (cm(e+1) - cm(s) > 0);           % synthetic, or touching a removed stretch
    beats = nPk(~interp); beats = beats(isfinite(beats));
    X(:, idx) = remove_cfa(Xb, beats, fs, [-0.3 0.7]);
    off = (idx(1) - 1)/fs;
    NNt = [NNt nn_t + off]; NNv = [NNv nn]; SY = [SY syn]; %#ok<AGROW>
end
[NNt, o] = sort(NNt); NNv = NNv(o); SY = logical(SY(o));
Q = struct('X', X, 'fs', fs, 'NNt', NNt, 'NNv', NNv, 'SY', SY, 'resp', respAll, 'ecg', ecgAll);


function X = remove_cfa(X, beats, fs, win)
% Heartbeat-locked average of each channel (least-squares deconvolution
% over the valid samples, overlapping windows handled) subtracted
nPts = size(X, 2);
lag = round(win(1)*fs):round(win(2)*fs); L = numel(lag);
r = beats(:) + lag; c = repmat(1:L, numel(beats), 1);
keep = r >= 1 & r <= nPts;
Dm = sparse(r(keep), c(keep), 1, nPts, L);
valid = all(isfinite(X), 1)';
Dv = Dm(valid, :);
G = full(Dv'*Dv); G = G + 1e-10*trace(G)/L*eye(L);
T = G \ full(Dv'*X(:, valid)');                % L x nChan template
X = X - (Dm*T)';


