function W = validate_coherence_breathing(bidsRoot)
% VALIDATE_COHERENCE_BREATHING - Positive control for heart rhythm coherence
% (GET_HRV_COHERENCE): the coherence peak should be the breathing rhythm.
%
% A coherent heart rhythm is respiratory sinus arrhythmia at a slow, regular
% breathing rate. On OpenNeuro ds008836 (experienced Vipassana meditators,
% two sessions of ~105 min each: rest, meditation blocks and an oddball
% task, with ECG and respiration by bio-impedance at 500 Hz), each 64-s
% coherence window is scored from the ECG (get_RR, clean_rr,
% get_hrv_coherence, as brainbeats_process) and compared with the
% breathing frequency of the same window (peak of the respiration spectrum,
% 0.04-0.5 Hz) and with how regular the breathing is (coefficient of
% variation of the breath-to-breath period: peaks of the respiration
% band-passed at 0.05-0.5 Hz, prominence 0.6 IQR of the window, at least
% 1.5 s apart). Printed: by coherence score, how far the coherence frequency
% is from the breathing frequency; the correlation of the score with the
% breathing rate over the task blocks; the scores of each block, paired
% against the resting baseline; and the score's peak integral compared on
% the same windows: get_hrv_coherence (0.0625 Hz, not below 0.04 Hz),
% HeartMath's 0.030 Hz, and 0.0625 Hz allowed below 0.04 Hz.
%
% Usage:
%   W = validate_coherence_breathing(bidsRoot)
%
% Input:
%   bidsRoot - folder of ds008836 (sub-XXX/ses-X/eeg/*_task-meditation_eeg.set)
%
% Output:
%   W - table, one row per window: subject, session, block, center time
%       (s), coherence score and frequency, breathing frequency (Hz),
%       breath-period CV, and the score and frequency with the other two
%       peak integrals
%
% Values on 2026-12-04 (78 recordings, 98,341 windows; peak integral
% 0.0625 Hz, not below 0.04 Hz): the coherence frequency is within 0.01 Hz
% of the breathing frequency in 17% of the windows scoring below 1, 41% at
% 1-2, 70% at 2-4 and 92% at 4 or more (median distance 0.078, 0.029,
% 0.002, 0.002 Hz; breathing median 0.170, 0.146, 0.125, 0.098 Hz). Over
% 450 blocks the mean score falls with the breathing rate (Spearman -0.54):
% median 2.76 below 0.12 Hz, 1.23 at 0.2 Hz or more. Against the resting
% baseline (median 1.25, breathing 0.186 Hz), the 5-min pre-meditation
% block (breathing 0.143 Hz) scored +0.81 (58 of 77 recordings higher).
% The baseline always comes first.
% Peak integrals compared on the 81,491 windows with breathing at
% 0.04-0.26 Hz (0.0625 Hz used; HeartMath's 0.030 Hz; 0.0625 Hz allowed
% below 0.04 Hz): Spearman of the score with the breath-period CV -0.39,
% -0.39, -0.34 (within blocks -0.24, -0.29, -0.20); the 20% highest-scoring
% windows at the breathing frequency in 86%, 84%, 76%, with their peak
% below 0.06 Hz in 4%, 14%, 23%; baseline 1.25, 0.75, 1.53 and
% pre-meditation 2.20, 1.36, 2.41 (paired effect size 0.77, 0.75, 0.74).
%
% Copyright (C) - Cedric Cannard, 2026

bbroot = fileparts(fileparts(mfilename('fullpath')));
addpath(bbroot, fullfile(bbroot,'functions'));
blocks = {'baseline' 'pre_meditation' 'silent_emerge' 'sapo_probe' 'sapo_emerge' ...
    'silent_probe' 'active_oddball' 'post_meditation'};
rows = {};
files = dir(fullfile(bidsRoot, 'sub-*', 'ses-*', 'eeg', '*_task-meditation_eeg.set'));
for k = 1:numel(files)
    f = fullfile(files(k).folder, files(k).name);
    base = erase(f, '_eeg.set');
    [~, name] = fileparts(base);
    sub = extractBefore(name, '_ses-');
    ses = str2double(extractBetween(name, '_ses-', '_task'));

    % ECG and respiration, read from the .fdt without the EEG
    S = load(f, '-mat', 'nbchan', 'pnts', 'srate', 'chanlocs', 'data');
    fs = S.srate;
    X = zeros(2, S.pnts);
    want = {'ECG' 'RESP'};
    for iC = 1:2
        c = find(strcmpi({S.chanlocs.labels}, want{iC}), 1);
        fid = fopen(fullfile(files(k).folder, S.data), 'r', 'ieee-le');
        fseek(fid, (c-1)*4, 'bof');
        X(iC,:) = fread(fid, S.pnts, 'float32', (S.nbchan-1)*4)';
        fclose(fid);
    end
    ev = readtable([base '_events.tsv'], 'FileType', 'text', 'Delimiter', '\t');

    % coherence from the ECG, as brainbeats_process
    x = X(1,:);
    times = (0:numel(x)-1) / fs * 1000;
    try
        [~, RR, RR_t, pk, sig, sig_t] = evalc('get_RR(x, times, struct(''heart_signal'',''ecg'',''fs'',fs))');
        [~, nn, nn_t, ~, ~, syn] = evalc('clean_rr(RR_t, RR, sig(pk), pk, ''ecg_signal'', sig(:)'', ''sig_t'', sig_t(:)'', ''fs'', fs)');
    catch ME
        fprintf('%s: %s\n', name, ME.message); continue
    end
    w = warning('off', 'all');
    coh = get_hrv_coherence(nn, nn_t, syn);
    warning(w);

    % the same windows with the other peak integrals (0.030 Hz; 0.0625 Hz
    % below 0.04 Hz too)
    [s030, f030] = coh_integral(nn, nn_t, .030, 0);
    [sAll, fAll] = coh_integral(nn, nn_t, .0625, 0);
    s0625 = coh_integral(nn, nn_t, .0625, .04);
    out = isnan(coh.scores);
    assert(max(abs(s0625(~out) - coh.scores(~out))) < 1e-9, 'coh_integral differs from get_hrv_coherence')
    [s030(out), f030(out), sAll(out), fAll(out)] = deal(NaN);

    % breathing frequency in the same 64-s windows (respiration at 2 Hz),
    % and the breath-to-breath regularity (respiration at 10 Hz)
    r = X(2,:);
    bad = ~isfinite(r);
    if any(bad), r(bad) = interp1(find(~bad), r(~bad), find(bad), 'nearest', 'extrap'); end
    r2 = resample(r - mean(r), 1, fs/2);
    [bb, ab] = butter(4, [.05 .5]/5);
    r10 = filtfilt(bb, ab, resample(r - mean(r), 1, fs/10));
    cvResp = nan(numel(coh.times), 1);
    nfft = 1024;
    fr = (0:nfft/2) * 2/nfft;
    band = fr >= .04 & fr <= .5;
    fb = fr(band);
    fResp = nan(numel(coh.times), 1);
    for iW = 1:numel(coh.times)
        i0 = round((coh.times(iW) - 32) * 2) + 1;
        s0 = max(1, round((coh.times(iW) - 32) * fs));
        s1 = min(numel(bad), round((coh.times(iW) + 32) * fs));
        if i0 < 1 || i0 + 127 > numel(r2) || any(bad(s0:s1)), continue; end
        P = abs(fft(detrend(r2(i0:i0+127)') .* hann(128, 'periodic'), nfft)).^2;
        P = P(1:nfft/2+1)';
        [~, im] = max(P(band));
        fResp(iW) = fb(im);
        w10 = r10(max(1, round((coh.times(iW) - 32) * 10) + 1) : min(numel(r10), round((coh.times(iW) + 32) * 10) + 1));
        [~, locs] = findpeaks(w10, 'MinPeakDistance', 15, 'MinPeakProminence', .6*iqr(w10));
        if numel(locs) >= 4, d = diff(locs); cvResp(iW) = std(d) / mean(d); end
    end

    % block of each window (whole window inside the block)
    blk = repmat({''}, numel(coh.times), 1);
    for b = 1:numel(blocks)
        t0 = ev.onset(strcmp(ev.trial_type, [blocks{b} '_begin']));
        t1 = ev.onset(strcmp(ev.trial_type, [blocks{b} '_end']));
        if isempty(t0) || isempty(t1), continue; end
        blk(coh.times >= t0(1) + 32 & coh.times <= t1(1) - 32) = blocks(b);
    end
    n = numel(coh.times);
    rows = [rows; repmat({sub}, n, 1), num2cell(repmat(ses, n, 1)), blk, num2cell(coh.times), ...
        num2cell(coh.scores), num2cell(coh.freqs), num2cell(fResp), num2cell(cvResp), ...
        num2cell(s030), num2cell(f030), num2cell(sAll), num2cell(fAll)]; %#ok<AGROW>
    fprintf('%s: %d windows\n', name, n);
end
W = cell2table(rows, 'VariableNames', {'subject' 'session' 'block' 'time' 'score' 'freq' 'breathing' ...
    'breath_cv' 'score_030' 'freq_030' 'score_below04' 'freq_below04'});

% coherence frequency vs breathing frequency, by score
ok = ~isnan(W.score) & ~isnan(W.breathing) & ~isnan(W.freq);
d = abs(W.freq - W.breathing);
fprintf('\n%d recordings, %d windows\n', numel(files), height(W));
edges = [0 1 2 4 Inf];
for i = 1:numel(edges)-1
    s = ok & W.score >= edges(i) & W.score < edges(i+1);
    fprintf('score %g-%g: %6d windows, coherence frequency within 0.01 Hz of breathing in %.0f%% (median distance %.3f Hz), breathing median %.3f Hz\n', ...
        edges(i), edges(i+1), sum(s), 100*mean(d(s) <= .01), median(d(s)), median(W.breathing(s)));
end

% per recording and block: score vs breathing rate
[g, ~, ~, blk] = findgroups(W.subject, W.session, W.block);
ms = splitapply(@(x) mean(x, 'omitnan'), W.score, g);
mf = splitapply(@(x) median(x, 'omitnan'), W.breathing, g);
use = ~strcmp(blk, '') & ~isnan(ms) & ~isnan(mf);
fprintf('%d blocks: Spearman(score, breathing rate) = %.2f; score median %.2f below 0.12 Hz, %.2f at 0.2 Hz or more\n', ...
    sum(use), corr(ms(use), mf(use), 'type', 'Spearman'), median(ms(use & mf < .12)), median(ms(use & mf >= .2)));

% each block against the resting baseline of the same recording
[gr, rec] = findgroups(strcat(W.subject, '_', string(W.session)));
B = nan(numel(rec), numel(blocks));
F = B;
for b = 1:numel(blocks)
    s = strcmp(W.block, blocks{b});
    for i = 1:numel(rec)
        B(i,b) = mean(W.score(s & gr == i), 'omitnan');
        F(i,b) = median(W.breathing(s & gr == i), 'omitnan');
    end
end
for b = 1:numel(blocks)
    v = B(:,b) - B(:,1);
    v = v(~isnan(v));
    fprintf('%-16s score median %.2f, breathing %.3f Hz', blocks{b}, median(B(:,b), 'omitnan'), median(F(:,b), 'omitnan'));
    if b > 1, fprintf(', minus baseline %+.2f (%d of %d higher)', median(v), sum(v > 0), numel(v)); end
    fprintf('\n');
end

% peak integrals compared on the same windows (breathing 0.04-0.26 Hz)
V = {'0.0625 Hz, not below 0.04 (used)' 'score' 'freq'; 'HeartMath 0.030 Hz' 'score_030' 'freq_030'; ...
    '0.0625 Hz, below 0.04 too' 'score_below04' 'freq_below04'};
ok = ~isnan(W.score) & ~isnan(W.score_030) & ~isnan(W.breath_cv) & W.breathing >= .04 & W.breathing <= .26;
fprintf('\n%d windows with breathing at 0.04-0.26 Hz and its regularity\n', sum(ok));
fprintf('%-34s %8s %8s %8s %9s %7s %7s %10s\n', 'peak integral', 'rho(CV)', 'within', 'top20 f', 'top<0.06', 'rest', 'pre', 'pre-rest');
[gb, ~, ~, gBlk] = findgroups(W.subject, W.session, W.block);
cvOk = W.breath_cv; cvOk(~ok) = NaN;
for v = 1:size(V,1)
    s = W.(V{v,2}); fq = W.(V{v,3});
    top = ok & s >= prctile(s(ok), 80);
    rw = splitapply(@corr_or_nan, cvOk, s, gb);       % within each block of each recording
    rw = rw(~strcmp(gBlk, ''));
    Bv = nan(numel(rec), 2);
    for i = 1:numel(rec)
        Bv(i,:) = [mean(s(strcmp(W.block, 'baseline') & gr == i), 'omitnan') mean(s(strcmp(W.block, 'pre_meditation') & gr == i), 'omitnan')];
    end
    dv = Bv(:,2) - Bv(:,1);
    fprintf('%-34s %8.3f %8.3f %7.0f%% %8.0f%% %7.2f %7.2f %4.2f (%d/%d)\n', V{v,1}, corr(s(ok), W.breath_cv(ok), 'type', 'Spearman'), ...
        median(rw, 'omitnan'), 100*mean(abs(fq(top) - W.breathing(top)) <= .01), 100*mean(fq(top) < .06), ...
        median(Bv(:,1), 'omitnan'), median(Bv(:,2), 'omitnan'), mean(dv, 'omitnan')/std(dv, 'omitnan'), sum(dv > 0), sum(~isnan(dv)));
end
fprintf(['rho(CV): Spearman of the score with the breath-period CV; within: its median within each recording''s blocks (20 windows or more);\n' ...
    'top20 f: share of the 20%% highest-scoring windows with the coherence frequency within 0.01 Hz of the breathing frequency;\n' ...
    'top<0.06: share of them with the coherence peak below 0.06 Hz; rest, pre: block medians; pre-rest: paired effect size (dz), recordings higher\n']);
end


function r = corr_or_nan(a, c)
ok = ~isnan(a) & ~isnan(c);
if sum(ok) < 20, r = NaN; else, r = corr(a(ok), c(ok), 'type', 'Spearman'); end
end


function [sc, fq] = coh_integral(NN, NN_times, width, fMin)
% Coherence score of each window as get_hrv_coherence, with another peak
% integral (width in Hz, not below fMin); windows left out are not marked
fs = 2;
tGrid = (NN_times(1):1/fs:NN_times(end))';
ok = isfinite(NN);
x = interp1(NN_times(ok), NN(ok), tGrid, 'linear');
starts = 1:5*fs:numel(tGrid)-128+1;
seg = x(starts(:) + (0:127));
seg(any(~isfinite(seg), 2), :) = 0;
seg = detrend(seg')' .* hann(128, 'periodic')';
P = abs(fft(seg, 1024, 2)).^2; P = P(:, 1:513); f = (0:512) * fs/1024;
tol = 1e-9;
inRange = f >= .04 - tol & f <= .26 + tol;
isMax = false(size(P)); isMax(:, 2:end-1) = P(:, 2:end-1) > P(:, 1:end-2) & P(:, 2:end-1) >= P(:, 3:end);
Pm = P; Pm(~(isMax & inRange)) = -Inf;
[pkMax, iPk] = max(Pm, [], 2);
fq = f(iPk)';
inTotal = f >= .0033 - tol & f <= .4 + tol;
isPeak = abs(f - fq) <= width/2 + tol & f >= fMin - tol;
pk = sum(P .* isPeak, 2);
below = sum(P .* (inTotal & ~isPeak & f < fq), 2);
above = sum(P .* (inTotal & ~isPeak & f > fq), 2);
sc = log((pk ./ below) .* (pk ./ above) + 1);
sc(isinf(pkMax)) = 0; fq(isinf(pkMax)) = NaN;
end
