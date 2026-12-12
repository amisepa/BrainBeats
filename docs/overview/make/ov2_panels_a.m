% Panels not tied to the HEP recording: inputs (EEG, ECG, PPG), HRV
% spectrum, heart rhythm coherence, 3D alpha asymmetry
[sp, pnl] = ov_dirs();
out = pnl;
[~, ~, bbroot] = ov_dirs();
eeglab; close
p = strsplit(path, pathsep); old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bbroot));
if ~isempty(old), rmpath(old{:}); end
addpath(bbroot, fullfile(bbroot,'functions'), fileparts(sp));
set(groot,'DefaultFigureVisible','off'); cd(tempdir)
S = ov_style();
D = load(fullfile(sp,'ov_data.mat'));

% ---- EEG input: sub-065 (ds003838), 63 channels front to back, blinks + alpha
[~, ~, ~, d3838] = ov_dirs();
EEG = pop_loadset('filename','sub-065_rest.set','filepath',d3838,'verbose','off');
lab = upper({EEG.chanlocs.labels}); fs = EEG.srate; ie = find(~ismember(lab,{'ECG' 'PPG'}));
[~, ord] = sort([EEG.chanlocs(ie).X],'descend'); ie = ie(ord);
X = double(EEG.data(ie,:)); X = X - mean(X,1);   % recorded against FCz: average reference
[b,a] = butter(2,[0.5 30]/(fs/2)); X = filtfilt(b,a,X')';
t0 = 196.5; idx = round(t0*fs) + (1:round(8*fs)); Y = X(:,idx); t = (0:numel(idx)-1)/fs;
[fig, ax] = ov_fig(560, 250, S);
gap = 22; off = (0:size(Y,1)-1)'*gap;
plot(ax, t, Y - off, 'Color', S.navy, 'LineWidth', .4); hold(ax,'on')
xlim(ax, t([1 end])); ylim(ax, [-off(end)-3*gap 4*gap]); axis(ax,'off');
set(ax,'Position',[.07 .02 .92 .96]);
show = {'FP1' 'FZ' 'CZ' 'PZ' 'OZ'}; nice = {'Fp1' 'Fz' 'Cz' 'Pz' 'Oz'}; labs = upper({EEG.chanlocs(ie).labels});
for k = 1:numel(show)
    i = find(strcmp(labs, show{k}), 1); if isempty(i), continue, end
    text(ax, -.08, -off(i), nice{k}, 'HorizontalAlignment','right','FontName',S.font,'FontSize',S.fs-1,'Color',S.text);
end
ov_save(fig, fullfile(out,'in_eeg.png'));
fprintf('EEG input: sub-065, %d channels, %.1f-%.1f s\n', size(Y,1), t0, t0+8);

% ---- ECG and PPG inputs: sub-047, same 4 s
fs = D.ecg047.srate; t0 = 70; idx = round(t0*fs) + (1:round(4*fs)); t = (0:numel(idx)-1)/fs;
[b,a] = butter(2,[0.5 40]/(fs/2)); e = filtfilt(b,a,D.ecg047.data); e = -e(idx);   % lead recorded inverted
[b,a] = butter(2,[0.5 8]/(fs/2));  g = filtfilt(b,a,D.ppg047.data); g = -g(idx);   % light intensity: inverted
for k = 1:2
    if k == 1, y = e; col = S.red; f = 'in_ecg.png'; else, y = g; col = S.ppg; f = 'in_ppg.png'; end
    [fig, ax] = ov_fig(420, 90, S);
    plot(ax, t, y, 'Color', col, 'LineWidth', 2.2); axis(ax,'off'); xlim(ax, t([1 end]));
    ylim(ax, [min(y) max(y)] + [-.08 .08]*range(y)); set(ax,'Position',[.01 .04 .98 .92]);
    ov_save(fig, fullfile(out,f));
end

% ---- HRV spectrum: sub-047 NN, Welch
pre = D.hep.preprocessings;
fsr = 4; tt = pre.NN_times(1):1/fsr:pre.NN_times(end);
x = detrend(interp1(pre.NN_times, pre.NN, tt, 'pchip')); n = 100*fsr;
[P, f] = pwelch(x, hann(n), n/2, 2^nextpow2(4*n), fsr); P = P*1e6; keep = f <= .4; f = f(keep); P = P(keep);
[fig, ax] = ov_fig(340, 190, S); hold(ax,'on'); ov_axes(ax, S);
top = max(P)*1.1;
patch(ax, [.04 .15 .15 .04], [0 0 top top], S.lf, 'EdgeColor','none','FaceAlpha',S.alpha);
patch(ax, [.15 .40 .40 .15], [0 0 top top], S.hf, 'EdgeColor','none','FaceAlpha',S.alpha);
plot(ax, f, P, 'Color', S.navy, 'LineWidth', 2);
xlim(ax,[0 .4]); ylim(ax,[0 top]); set(ax,'XTick',0:.1:.4,'YTick',[],'Layer','top','YColor','none');
text(ax,.095,top,'LF','HorizontalAlignment','center','VerticalAlignment','bottom','FontName',S.font,'FontSize',S.fs+1,'FontWeight','bold','Color',S.text);
text(ax,.275,top,'HF','HorizontalAlignment','center','VerticalAlignment','bottom','FontName',S.font,'FontSize',S.fs+1,'FontWeight','bold','Color',S.text);
xlabel(ax,'Frequency (Hz)'); set(ax,'Position',ov_px(340,190,10,48,12,26));
ov_save(fig, fullfile(out,'hrv_psd.png'));

% ---- heart rhythm coherence over the session (sample data sub-022): score of each
% 64-s window every 5 s, rest then slow breathing; NN intervals on top
C = pop_loadset('filename','sub-022_ses-2_meditation.set','filepath',fullfile(bbroot,'sample_data'),'verbose','off');
tev = @(type) (C.event(strcmp({C.event.type}, type)).latency - 1) / C.srate;
blk = [tev('baseline-begin') tev('baseline-end'); tev('pre-meditation-begin') tev('pre-meditation-end')];
C = pop_select(C, 'channel', {'ECG'});
C = brainbeats_process(C, 'analysis','features', 'heart_signal','ecg', 'heart_channels',{'ECG'}, ...
    'eeg_features','off', 'save',false, 'vis_outputs',false, 'gong',false);
coh = C.brainbeats.features.HRV.frequency.coherence; pr = C.brainbeats.preprocessings;
tc = coh.times(:)'/60; sc = coh.scores(:)'; tn = pr.NN_times(:)'/60; nn = 1000*pr.NN(:)'; bm = blk/60;
inB = @(k) coh.times(:)' - 32 >= blk(k,1) & coh.times(:)' + 32 <= blk(k,2);   % whole window in the block
mB = [mean(sc(inB(1)),'omitnan') mean(sc(inB(2)),'omitnan')];
W = 640; H = 240; [fig, ax0] = ov_fig(W, H, S); axis(ax0,'off');
xl = [0 tn(end)];
a1 = axes(fig,'Units','normalized','Position',ov_px(W,H,70,154,14,24)); hold(a1,'on'); ov_axes(a1,S);
a2 = axes(fig,'Units','normalized','Position',ov_px(W,H,70,50,14,88)); hold(a2,'on'); ov_axes(a2,S);
bcol = [S.hf; S.lf]; names = {'rest' 'slow breathing'};
for ax = [a1 a2]
    yl = ylim(ax);
    for k = 1:2, patch(ax, bm(k,[1 2 2 1]), [-1e4 -1e4 1e4 1e4], bcol(k,:), 'EdgeColor','none','FaceAlpha',S.alpha); end
end
plot(a1, tn, nn, 'Color', S.navy, 'LineWidth', .8);
ylim(a1, prctile(nn,[.5 99.5]) + [-30 30]); xlim(a1, xl);
set(a1,'XTick',[],'XColor','none'); ylabel(a1,'NN (ms)');
for k = 1:2, text(a1, mean(bm(k,:)), max(ylim(a1)), sprintf('%s: mean score %.1f', names{k}, mB(k)), 'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom','FontName',S.font,'FontSize',S.fs,'FontWeight','bold','Color',S.text); end
plot(a2, tc, sc, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', S.red, 'MarkerEdgeColor', 'none');
for k = 1:2
    plot(a2, bm(k,:), mB(k)*[1 1], 'Color', S.text, 'LineWidth', 1.6);
end
xlim(a2, xl); ylim(a2, [0 max(sc)*1.12]); set(a2,'XTick',0:2:12);
xlabel(a2,'Time (min)'); ylabel(a2,'coherence score');
ov_save(fig, fullfile(out,'coherence.png'));
fprintf('coherence session: %d windows; rest %.2f, slow breathing %.2f (windows inside each block)\n', numel(sc), mB);

% ---- 3D alpha asymmetry (dataset.set), as plot_features
F = D.feat.features.EEG.frequency; asy = F.asymmetry; pairNums = F.asymmetry_pairs_num;
[fig, ax] = ov_fig(300, 270, S); axes(ax); %#ok<LAXES>
hp = {'meshfile','mheadnew.mat','transform',[0.664455 -3.39403 -14.2521 -0.00241453 0.015519 -1.55584 11 10.1455 12], ...
    'colormap',S.divh,'maplimits','absmax','cbar',0,'electrodes','off','material','metal','verbose','off'};
spl = fullfile(tempdir,'ov_asy.spl');
brainbeats_headplot('setup', D.feat_chanlocs(pairNums(:,1)), spl, hp{:});
brainbeats_headplot(asy, spl, 'view', [-85 20], hp{:});
delete(spl)
set(ax,'Position',[0 .02 .80 .96]);
lim = max(abs(asy));
a2 = axes(fig,'Units','normalized','Position',ov_px(300,270,262,60,26,60));
imagesc(a2,[0 1],[-lim lim],linspace(-lim,lim,256)'); axis(a2,'xy'); colormap(a2,S.divh);
set(a2,'XTick',[],'YAxisLocation','right','FontName',S.font,'FontSize',S.fs-2,'YColor',S.text,'XColor',S.text,'TickDir','out','Box','on','LineWidth',.5);
a2.YTick = [-lim 0 lim]; a2.YTickLabel = {sprintf('%.1f',-lim) '0' sprintf('%.1f',lim)};
ov_save(fig, fullfile(out,'asymmetry3d.png'));
fprintf('alpha asymmetry: %d pairs, max |asy| %.2f\n', numel(asy), lim);
disp('PANELS A DONE')
