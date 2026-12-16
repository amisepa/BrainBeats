% Null bias per modulation frequency for very red independent series (slow drifts)
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', '..', 'functions'), fullfile(here, '..'));
fs_g = 5; bands = [0.04 0.15; 0.15 0.4]; rng(7);
nrep = 30; nE = 40; D = [];
for r = 1:nrep
    Lb = [15 17]*60*fs_g; Eall = []; Yall = []; blk = [];
    for b = 1:2
        n = Lb(b);
        e = filter(1, [1 -0.999], randn(nE, n), [], 2) + 20*filter(1, [1 -0.9], randn(nE, n), [], 2);
        h = filter(1, [1 -0.999], randn(1, n)) + 20*filter(1, [1 -0.9], randn(1, n));
        rr = randn(1, n);
        if b > 1, Eall = [Eall nan(nE,1)]; Yall = [Yall nan(2,1)]; blk = [blk 0]; end %#ok<AGROW>
        Eall = [Eall e]; Yall = [Yall [h; rr]]; blk = [blk b*ones(1, n)]; %#ok<AGROW>
    end
    seg = comod_segments(Eall, Yall, fs_g, 60, 0.5); segBlock = blk(seg.start);
    st = comod_stats(seg, bands); nl = 0;
    for k = 1:50
        pr = zeros(1, numel(segBlock));
        for b = 1:2
            src = find(segBlock == b); oth = find(segBlock == 3 - b);
            pr(src) = oth(randi(numel(oth), 1, numel(src)));
        end
        sn = comod_stats(seg, bands, pr); nl = nl + sn.coh/50;
    end
    D(r,:) = mean(st.coh - nl, 1); %#ok<SAGROW>
end
f = seg.f;
fprintf('independent red series, K %d: coh - null per freq (mean, t over reps)\n', st.K);
for j = 1:6, fprintf('  %.3f Hz: %+.5f (t %.1f)  null %.4f\n', f(j), mean(D(:,j)), mean(D(:,j))/std(D(:,j))*sqrt(nrep), mean(nl(:,j))); end
