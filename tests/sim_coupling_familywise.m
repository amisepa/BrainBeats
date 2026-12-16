function R = sim_coupling_familywise(scenario, seeds, outdir, nboot)
% SIM_COUPLING_FAMILYWISE - Family-wise rate of the direct brain-heart links
% (conditional Granger causality, transfer entropy, pairwise GC) on
% simulated recordings (SIM_BRAINHEART), with the default analysis: 'auto'
% regions, 200 bootstrap samples, the cardiac field's evoked part removed.
%
% Usage:
%   R = sim_coupling_familywise(scenario, seeds, outdir, nboot)
%
%   scenario - 'null' (respiration drives alpha power and the heart rate, no
%              direct link), 'b2h' (alpha -> heart, 2 s), 'h2b' (heart ->
%              alpha, 1 s)
%   seeds    - simulation seeds, one recording each (e.g. 1:1000)
%   outdir   - folder for one .mat per recording: a run can be stopped and
%              restarted, and several MATLAB sessions can share the folder
%              with different seeds
%   nboot    - bootstrap samples (default 200, the analysis default; it
%              also sets the transfer entropy to 1000 shifts)
%
% Each file holds, for every EEG <-> heart link (region x band x
% direction): the F-test and bootstrap p of the direct (conditional) GC,
% the transfer entropy p, the pairwise GC p, and their FDR q-values as the
% analysis reports them. R (from every file in outdir for this scenario)
% gives the share of recordings with any link at q < .05 per measure, and
% the per-test rate (p < .05).
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

if nargin < 4 || isempty(nboot), nboot = 200; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'functions'), fullfile(root, 'tests'));
if ~exist(outdir, 'dir'), mkdir(outdir); end
cfgs = struct('null', struct('c_ah',0,'c_ha',0), 'b2h', struct('c_ah',0.5,'c_ha',0), ...
    'h2b', struct('c_ah',0,'c_ha',0.3));
for seed = seeds(:)'
    f = fullfile(outdir, sprintf('%s_%05d.mat', scenario, seed));
    if exist(f, 'file'), continue; end
    c = cfgs.(scenario); c.seed = seed;
    sim = sim_brainheart(c);
    w = warning('off', 'all');
    S = get_coupling_series(sim.data, sim.fs, sim.chanlocs, sim.beats, sim.NN_t, sim.NN, ...
        struct('source','channel','signal',sim.resp), struct('cfa','evoked'));
    out = compute_coupling(S, struct('nboot', nboot, 'seed', seed));
    warning(w);
    L = coupling_links(out, S);
    lab = strcat({L.region}, {'_'}, {L.band}, {'_'}, arrayfun(@num2str, [L.dir], 'uni', 0)); %#ok<NASGU>
    q = [L.q]; q_te = [L.q_te]; q_pair = [L.q_pair];  %#ok<NASGU>
    p = [L.p]; p_te = [L.p_te]; p_pair = [L.p_pair];  %#ok<NASGU>
    t = out.table;
    sel = strcmp(t.measure,'GC') & strcmp(t.model,'conditional') & strcmp(t.freq,'all') & ...
        (strcmp(t.source,'heart') | strcmp(t.target,'heart'));
    p_boot = t.p(sel); p_F = t.p_F(sel); src = t.source(sel); tgt = t.target(sel);  %#ok<NASGU>
    save(f, 'lab', 'q', 'q_te', 'q_pair', 'p', 'p_te', 'p_pair', 'p_boot', 'p_F', 'src', 'tgt', 'seed', 'nboot');
end
R = summarize(scenario, outdir);
end

function R = summarize(scenario, outdir)
f = dir(fullfile(outdir, [scenario '_*.mat']));
n = numel(f); A = zeros(n, 3); P = cell(n, 1);
for i = 1:n
    s = load(fullfile(outdir, f(i).name));
    A(i,:) = [any(s.q < .05) any(s.q_te < .05) any(s.q_pair < .05)];
    P{i} = [s.p(:) s.p_te(:) s.p_pair(:)];
end
P = cat(1, P{:});
R = struct('n', n, 'any_GC', mean(A(:,1)), 'any_TE', mean(A(:,2)), 'any_pair', mean(A(:,3)), ...
    'test_GC', mean(P(:,1) < .05), 'test_TE', mean(P(:,2) < .05), 'test_pair', mean(P(:,3) < .05));
se = @(x) sqrt(x*(1-x)/max(n,1));
fprintf('%s, %d recordings: any link q < .05: GC %.3f (SE %.3f), TE %.3f (%.3f), pairwise GC %.3f; per test p < .05: GC %.3f, TE %.3f, pairwise %.3f\n', ...
    scenario, n, R.any_GC, se(R.any_GC), R.any_TE, se(R.any_TE), R.any_pair, R.test_GC, R.test_TE, R.test_pair);
end
