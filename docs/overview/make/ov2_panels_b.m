function ov2_panels_b(tag)
% Panels from the chosen recording's HEP outputs (cache/final_<tag>.mat; tag is
% the subject, e.g. 'sub-073', or subject and reference, e.g. 'sub-073_infinity')
sub = extractBefore([tag '_'], '_');
[sp, pnl] = ov_dirs();
out = pnl;
[~, ~, bbroot] = ov_dirs();
if ~exist('pop_loadset','file'), eeglab; close; end
addpath(bbroot, fullfile(bbroot,'functions'), fileparts(sp));
set(groot,'DefaultFigureVisible','off');
S = ov_style();
O = load(fullfile(sp,['final_' tag '.mat']));
roi = O.roi; Sg = roi.surrogate; pf = ['p_' Sg.stat];
th = roi.hep_times/1000; hep = roi.hep(1,:);
fsE = 1000/mean(diff(roi.hep_times));
lp = @(x, fc) filtfilt_lp(x, fc, fsE);
late = [.2 .5];
info = struct();

% ---------- concept 1: mark heartbeats in the EEG
fs = O.raw.fs; lab = upper(O.raw.labels);
chans = {'FZ' 'CZ' 'CPZ' 'PZ' 'OZ'};
[~, ~, ~, d3838] = ov_dirs();
D0 = pop_loadset('filename',[sub '_rest.set'],'filepath',d3838,'verbose','off');
% recorded against FCz: average reference first, or Fz, Cz and CPz look flat and jagged
lab0 = upper({D0.chanlocs.labels}); ie = find(~ismember(lab0, {'ECG' 'PPG'}));
A = double(D0.data(ie,:)); A = A - mean(A,1);
[~, ic] = ismember(chans, lab0(ie)); chans = chans(ic > 0); X = A(ic(ic > 0),:); clear A
[b,a] = butter(2,[1 25]/(fs/2)); X = filtfilt(b,a,X')';
[b,a] = butter(2,[0.5 25]/(fs/2)); e = filtfilt(b,a,O.raw.ecg);
beats = O.pre.NN_times(:);                       % s
t0 = beats(find(beats > 60, 1)) - 0.9; T = 4.2;
idx = round(t0*fs) + (0:round(T*fs)); t = (idx-1)/fs - t0;
e = e(idx); if mean(e(max(1,round((beats(beats>=t0&beats<=t0+T)-t0)*fs)))) < median(e), e = -e; end
bk = beats(beats >= t0 & beats <= t0+T) - t0;
[fig, ax] = ov_fig(640, 250, S); hold(ax,'on'); axis(ax,'off');
n = size(X,1); gap = 6*median(1.4826*mad(X,1,2));
yl = [-(n+1.3)*gap 1.2*gap];
cols = [S.lf; S.hf];
for k = 1:numel(bk)
    w = bk(k) + [-.3 .6];
    patch(ax, [w(1) w(2) w(2) w(1)], [yl(1) yl(1) yl(2) yl(2)], cols(mod(k,2)+1,:), 'EdgeColor','none','FaceAlpha',S.alpha);
end
for i = 1:n, plot(ax, t, X(i,idx) - (i-1)*gap, 'Color', S.navy, 'LineWidth', .8); end
en = (e - median(e)) / (max(e)-median(e)) * gap*.95;
plot(ax, t, en - n*gap - .2*gap, 'Color', S.red, 'LineWidth', 1.4);
for k = 1:numel(bk)
    plot(ax, [bk(k) bk(k)], yl, '--', 'Color', S.red, 'LineWidth', .9);
    plot(ax, bk(k), max(en(abs(t-bk(k)) < .03)) - n*gap - .2*gap, 'v', 'MarkerFaceColor', S.red, 'MarkerEdgeColor','none','MarkerSize',6);
end
names = {'Fz' 'Cz' 'CPz' 'Pz' 'Oz'}; names = names(ismember({'FZ' 'CZ' 'CPZ' 'PZ' 'OZ'}, chans));
for i = 1:n, text(ax, -.05, -(i-1)*gap, names{i}, 'HorizontalAlignment','right','FontName',S.font,'FontSize',S.fs-1,'Color',S.text); end
text(ax, -.05, -n*gap, 'ECG', 'HorizontalAlignment','right','FontName',S.font,'FontSize',S.fs-1,'Color',S.red,'FontWeight','bold');
xlim(ax, [-.45 T]); ylim(ax, yl); set(ax,'Position',[.01 .01 .98 .98]);
plot(ax, [T-1.05 T-.05], yl(1)+[.3 .3]*gap, 'Color', S.text, 'LineWidth', 1.5);
text(ax, T-.55, yl(1)+.35*gap, '1 s', 'HorizontalAlignment','center','VerticalAlignment','bottom','FontName',S.font,'FontSize',S.fs-1,'Color',S.text);
ov_save(fig, fullfile(out,'concept_mark.png'));

% ---------- concept 2: epochs (ROI), stacked
Tr = O.trials; tt = O.times/1000;               % ROI single heartbeats
nShow = 14; ks = round(linspace(1, size(Tr,2), nShow));
[fig, ax] = ov_fig(300, 250, S); hold(ax,'on'); axis(ax,'off');
gap = 14;
patch(ax, [late fliplr(late)], [-(nShow+.2)*gap -(nShow+.2)*gap gap gap], S.lf, 'EdgeColor','none','FaceAlpha',S.alpha);
plot(ax, [0 0], [-(nShow+.2)*gap gap], '--', 'Color', S.red, 'LineWidth', .9);
for k = 1:nShow
    plot(ax, tt, lp(Tr(:,ks(k))', 30) - (k-1)*gap, 'Color', S.navy, 'LineWidth', .7);
end
text(ax, .15, -(nShow+.1)*gap, sprintf('%d of %d heartbeats', nShow, size(Tr,2)), 'HorizontalAlignment','center', ...
    'VerticalAlignment','top','FontName',S.font,'FontSize',S.fs-1,'Color',S.muted);
xlim(ax, [tt(1) .6]); ylim(ax, [-(nShow+1.6)*gap 1.5*gap]); set(ax,'Position',ov_px(300,250,8,8,8,8));
ov_save(fig, fullfile(out,'concept_epochs.png'));

% ---------- concept 3: average = HEP
[fig, ax] = ov_fig(300, 250, S); hold(ax,'on'); ov_axes(ax,S);
y = lp(hep, 20); yl = [min(y) max(y)] + [-.25 .45]*range(y);
patch(ax, [late fliplr(late)], [yl(1) yl(1) yl(2) yl(2)], S.lf, 'EdgeColor','none','FaceAlpha',S.alpha);
plot(ax, [0 0], yl, '--', 'Color', S.red, 'LineWidth', .9); plot(ax, th([1 end]), [0 0], ':', 'Color', S.grid);
plot(ax, th, y, 'Color', S.navy, 'LineWidth', 2.4);
[pk, ip] = max(y(th >= late(1) & th <= late(2))); tl = th(th >= late(1) & th <= late(2)); tp = tl(ip);
text(ax, tp, pk + .12*range(yl), 'HEP', 'HorizontalAlignment','center','FontName',S.font,'FontSize',S.fs+2,'FontWeight','bold','Color',S.navy);
xlim(ax,[-.3 .6]); ylim(ax,yl); set(ax,'XTick',[-.3 0 .3 .6],'XTickLabel',{'-0.3' '0' '0.3' '0.6'});
xlabel(ax,'Time from R-peak (s)'); ylabel(ax,'\muV'); set(ax,'Position',ov_px(300,250,50,46,12,10)); yt = ylim(ax); set(ax,'YTick',ceil(yt(1)):floor(yt(2)));
ov_save(fig, fullfile(out,'concept_average.png'));
info.nbeats = size(Tr,2);

% ---------- HEP with significance
sig = Sg.hep.(pf)(1,:) < .05;
[fig, ax] = ov_fig(290, 190, S); hold(ax,'on'); ov_axes(ax,S);
yl = [min([hep Sg.hep.null_lo(1,:)]) max([hep Sg.hep.null_hi(1,:)])] + [-.15 .15]*range(hep);
patch(ax, [late fliplr(late)], [yl(1) yl(1) yl(2) yl(2)], S.lf, 'EdgeColor','none','FaceAlpha',S.alpha);
plot(ax, [0 0], yl, '--', 'Color', S.red, 'LineWidth', .8);
plot(ax, th, hep, 'Color', S.navy, 'LineWidth', 2);
sigbars(ax, th, sig, yl(1) + .03*range(yl), S);
xlim(ax,[-.3 .6]); ylim(ax,yl); set(ax,'XTick',[-.3 0 .3 .6],'XTickLabel',{'-0.3' '0' '0.3' '0.6'});
xlabel(ax,'Time (s)'); ylabel(ax,'\muV'); set(ax,'Position',ov_px(290,190,48,44,10,6)); yt = ylim(ax); set(ax,'YTick',ceil(yt(1)):floor(yt(2)));
ov_save(fig, fullfile(out,'hep.png'));
info.hep_sig = spans(th*1000, sig);

% ---------- HRSP and HRPC
tf = roi.tf; tms = tf.times/1000;
maps = {squeeze(tf.hrsp_induced(1,:,:)), squeeze(tf.hrpc(1,:,:))};
sigs = {squeeze(Sg.hrsp_induced.(pf)(1,:,:)) < .05, squeeze(Sg.hrpc.(pf)(1,:,:)) < .05};
files = {'hrsp.png' 'hrpc.png'}; units = {'dB' 'PPC'};
for k = 1:2
    [fig, ax] = ov_fig(290, 190, S); hold(ax,'on'); ov_axes(ax,S);
    M = maps{k};
    im = imagesc(ax, tms, tf.freqs, M); axis(ax,'xy');
    im.AlphaData = .28 + .72*double(sigs{k});                % faded outside significance
    if k == 1, lim = max(abs(M(:))); clim(ax,[-lim lim]); colormap(ax, S.div);
    else, lim = max(abs(M(:))); clim(ax,[-lim lim]); colormap(ax, S.div); end
    if any(sigs{k}(:)), contour(ax, tms, tf.freqs, double(sigs{k}), [.5 .5], 'LineColor', S.text, 'LineWidth', 1.4);
    else, text(ax, mean(tms([1 end])), tf.freqs(end)*.93, 'nothing passes the surrogates', 'HorizontalAlignment','center', ...
        'VerticalAlignment','top','FontName',S.font,'FontSize',S.fs-1,'Color',S.text,'BackgroundColor',S.bg,'Margin',1); end
    plot(ax, [0 0], tf.freqs([1 end]), '--', 'Color', S.muted, 'LineWidth', .8);
    xlim(ax, tms([1 end])); ylim(ax, tf.freqs([1 end]));
    set(ax,'XTick',[-.3 0 .3],'XTickLabel',{'-0.3' '0' '0.3'},'YTick',[5 10 20 30],'Layer','top');
    xlabel(ax,'Time (s)'); ylabel(ax,'Hz'); set(ax,'Position',ov_px(290,190,44,44,66,6));
    c = colorbar(ax); c.Units = 'normalized'; c.Position = [1-58/290 44/190 8/290 (190-50)/190];
    set(c,'FontName',S.font,'FontSize',S.fs-2,'Color',S.text,'TickDirection','out','Box','off');
    c.Label.String = units{k}; c.Label.FontSize = S.fs-1;
    ov_save(fig, fullfile(out,files{k}));
    info.(['n_' erase(files{k},'.png')]) = nnz(sigs{k});
    info.(['late_' erase(files{k},'.png')]) = nnz(sigs{k}(:, tms >= late(1) & tms <= late(2)));
    info.(['R_' erase(files{k},'.png')]) = nnz(sigs{k}(:, tms >= -.05 & tms <= .1));
end

% ---------- ICs: three brain ICs with the most late points outside the surrogates
if isfield(O,'ics')
    I = O.ics; [~, cls] = max(I.iclabel, [], 2); ti = I.hep_times/1000;
    lateI = ti >= late(1) & ti <= late(2);
    nsig = sum(I.surrogate.hep.(pf)(:, lateI) < .05, 2); zl = max(abs(I.surrogate.hep.z(:, lateI)), [], 2);
    earlyI = ti >= -.05 & ti <= .15; nR = sum(I.surrogate.hep.(pf)(:, earlyI) < .05, 2);
    cand = find(cls == 1 & nsig > 0); [~, o] = sort(nsig(cand) - 2*nR(cand), "descend"); pick = cand(o(1:3));
    info.ics_nR = nR(pick)';
    [fig, ax0] = ov_fig(420, 190, S); axis(ax0,'off');
    for k = 1:3
        i = pick(k); x0 = (k-1)*136;
        a1 = axes(fig,'Units','normalized','Position',ov_px(420,190,x0+22,106,420-x0-136+50,2));
        axes(a1); topoplot(I.maps(:,i), I.chanlocs, 'electrodes','off','style','map','shading','interp', ...
            'numcontour',0,'colormap',S.div,'whitebk','on','plotrad',.5,'intrad',.5,'hcolor',S.text);
        rg = findobj(a1,'Type','patch'); rg = rg(arrayfun(@(o) isnumeric(o.FaceColor) && numel(o.FaceColor)==3 && all(o.FaceColor > .9), rg)); set(rg,'FaceColor',S.bg);
        text(a1, .56, .2, sprintf('IC %d', I.ic(i)), 'FontName',S.font,'FontSize',S.fs-1,'FontWeight','bold','Color',S.text);
        text(a1, .56, -.1, sprintf('brain %.0f%%', 100*I.iclabel(i,1)), 'FontName',S.font,'FontSize',S.fs-2,'Color',S.muted);
        a2 = axes(fig,'Units','normalized','Position',ov_px(420,190,x0+10,46,420-x0-136+12,88)); hold(a2,'on'); ov_axes(a2,S);
        lo = I.surrogate.hep.null_lo(i,:); hi = I.surrogate.hep.null_hi(i,:); y = I.hep(i,:);
        fill(a2, [ti fliplr(ti)], [lo fliplr(hi)], S.band, 'EdgeColor','none');
        plot(a2, ti, y, 'Color', S.navy, 'LineWidth', 1.6);
        yl = [min([lo y]) max([hi y])]; yl = yl + [-.15 .08]*range(yl);
        sigbars(a2, ti, I.surrogate.hep.(pf)(i,:) < .05, yl(1) + .04*range(yl), S);
        plot(a2, [0 0], yl, '--', 'Color', S.red, 'LineWidth', .7);
        xlim(a2,[-.3 .6]); ylim(a2, yl); set(a2,'XTick',[0 .3 .6],'XTickLabel',{'0' '0.3' '0.6'},'YColor','none');
        if k == 2, xlabel(a2,'Time (s)'); end
    end
    ov_save(fig, fullfile(out,'ics.png'));
    info.ics = I.ic(pick); info.ics_nsig = nsig(pick)'; info.n_ics = numel(I.ic);
end

% ---------- baseline as a regressor
base = O.prestim.baseline;                         % channels x beats, or ROI
if size(base,1) > 1
    roiIdx = ismember({O.chanlocs.labels}, roi.channels); base = mean(base(roiIdx,:),1);
end
lw = tt >= .25 & tt <= .45; amp = mean(Tr(lw,:),1);
okb = isfinite(base) & isfinite(amp);
bfit = [ones(nnz(okb),1) base(okb)'] \ amp(okb)';
r = corr(base(okb)', amp(okb)');
x = base(okb); y = amp(okb);
sdN = std(y); sdS = std(y - x); sdR = std(y - bfit(2)*x);       % none, subtraction, regression
[fig, ax] = ov_fig(366, 220, S); hold(ax,'on'); ov_axes(ax,S);
lim = prctile(abs([x y]), 99.5);
scatter(ax, x, y, 9, S.navy, 'filled', 'MarkerFaceAlpha', .3);
xr = [-lim lim];
plot(ax, xr, mean(y) + (xr - mean(x)), '--', 'Color', S.muted, 'LineWidth', 1.4);
plot(ax, xr, bfit(1) + bfit(2)*xr, 'Color', S.red, 'LineWidth', 2);
text(ax, lim*.95, -lim*.9, 'dashed: subtraction (slope 1)', 'HorizontalAlignment','right', ...
    'VerticalAlignment','bottom','FontName',S.font,'FontSize',S.fs-2,'Color',S.muted);
text(ax, -lim*.95, lim*.88, sprintf('estimated: slope %.2f', bfit(2)), 'FontName',S.font,'FontSize',S.fs-1,'Color',S.red,'FontWeight','bold');
xlabel(ax,'Baseline, -150 to -50 ms (\muV)'); ylabel(ax,'250-450 ms (\muV)');
xlim(ax,[-lim lim]); ylim(ax,[-lim lim]);
set(ax,'Position',ov_px(366,220,52,46,124,8));
a2 = axes(fig,'Units','normalized','Position',ov_px(366,220,262,46,6,40)); hold(a2,'on'); ov_axes(a2,S);
v = 100*[sdS sdN sdR]/sdN; cb = [S.muted; S.grid; S.red];
for k = 1:3, bar(a2, k, v(k), .62, 'FaceColor', cb(k,:), 'EdgeColor','none'); end
for k = 1:3, text(a2, k, v(k) + 3, pctlab(v(k) - 100), 'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName',S.font,'FontSize',S.fs-2,'Color',S.text); end
set(a2,'XTick',1:3,'XTickLabel',{'subtract' 'none' 'regress'},'XTickLabelRotation',35,'YTick',[],'YColor','none','FontSize',S.fs-2);
xlim(a2,[.4 3.6]); ylim(a2,[0 max(v)*1.18]);
title(a2,'noise added','FontName',S.font,'FontSize',S.fs-1,'FontWeight','normal','Color',S.text);
ov_save(fig, fullfile(out,'baseline.png'));
info.base_sd = [sdS sdN sdR]; info.base_pct = v;
info.base_r = r; info.base_slope = bfit(2); info.base_n = nnz(okb);

% ---------- surrogate control, explained
[fig, ax0] = ov_fig(430, 220, S); axis(ax0,'off');
a1 = axes(fig,'Units','normalized','Position',ov_px(430,220,14,150,10,6)); hold(a1,'on'); axis(a1,'off');
bt = beats(beats > 100 & beats < 106) - 100;
rng(7); sb = bt(1:end-1) + rand(numel(bt)-1,1).*diff(bt);      % one surrogate beat per interval
plot(a1, [0 6], [0 0], 'Color', S.grid, 'LineWidth', .8);
for k = 1:numel(bt), plot(a1, [bt(k) bt(k)], [0 1], 'Color', S.red, 'LineWidth', 2.2); end
for k = 1:numel(sb), plot(a1, [sb(k) sb(k)], [-1 0], 'Color', S.muted, 'LineWidth', 2.2); end
text(a1, 6.05, .5, 'heartbeats', 'FontName',S.font,'FontSize',S.fs-1,'Color',S.red,'FontWeight','bold');
text(a1, 6.05, -.5, 'one surrogate train', 'FontName',S.font,'FontSize',S.fs-1,'Color',S.muted);
xlim(a1,[0 8.3]); ylim(a1,[-1.2 1.2]);
a2 = axes(fig,'Units','normalized','Position',ov_px(430,220,40,46,10,84)); hold(a2,'on'); ov_axes(a2,S);
lo = Sg.hep.null_lo(1,:); hi = Sg.hep.null_hi(1,:);
fill(a2, [th fliplr(th)], [lo fliplr(hi)], S.band, 'EdgeColor','none');
plot(a2, th, hep, 'Color', S.navy, 'LineWidth', 2);
yl = [min([lo hep]) max([hi hep])] + [-.12 .12]*range(hep);
sigbars(a2, th, sig, yl(1) + .03*range(yl), S);
xlim(a2,[-.3 .6]); ylim(a2,yl); set(a2,'XTick',[-.3 0 .3 .6],'XTickLabel',{'-0.3' '0' '0.3' '0.6'});
xlabel(a2,'Time (s)'); ylabel(a2,'\muV');
ov_save(fig, fullfile(out,'surrogate.png'));
info.nsurr = Sg.nSurrHep;

% ---------- heart artifact: with and without removal
[fig, ax] = ov_fig(270, 220, S); hold(ax,'on'); ov_axes(ax,S);
hn = O.none.roi_hep(1,:);
plot(ax, th, hn, 'Color', S.muted, 'LineWidth', 1.8);
plot(ax, th, hep, 'Color', S.navy, 'LineWidth', 2);
plot(ax, [0 0], ylim(ax), '--', 'Color', S.red, 'LineWidth', .8);
xlim(ax,[-.3 .6]); set(ax,'XTick',[-.3 0 .3 .6],'XTickLabel',{'-0.3' '0' '0.3' '0.6'});
legend(ax, {'no removal','ECG regressed out'}, 'Location','northoutside','Orientation','horizontal','Box','off','FontSize',S.fs-1,'TextColor',S.text);
xlabel(ax,'Time (s)'); ylabel(ax,'\muV'); set(ax,'Position',ov_px(270,220,42,44,10,48));
ov_save(fig, fullfile(out,'heart_removal.png'));
nr = th >= -.05 & th <= .1; lw2 = th >= late(1) & th <= late(2);
info.qrs_none = rms(hn(nr)); info.qrs_reg = rms(hep(nr)); info.late_r = corr(hn(lw2)', hep(lw2)');

% ---------- ECG vs PPG
if isfield(O,'ppg')
    [fig, ax] = ov_fig(270, 220, S); hold(ax,'on'); ov_axes(ax,S);
    hp = O.ppg.roi_hep(1,:); tp = O.ppg.hep_times/1000;
    plot(ax, th, hn, 'Color', S.red, 'LineWidth', 2);
    plot(ax, tp, hp, '--', 'Color', S.ppg, 'LineWidth', 2);
    plot(ax, [0 0], ylim(ax), ':', 'Color', S.grid);
    xlim(ax,[-.3 .6]); set(ax,'XTick',[-.3 0 .3 .6],'XTickLabel',{'-0.3' '0' '0.3' '0.6'});
    annotation(fig,'textbox',[44/270 1-24/220 .8 20/220],'String','\bf\color[rgb]{0.75 0.19 0.16}ECG R-peaks','EdgeColor','none','FontName',S.font,'FontSize',S.fs-1,'Margin',0,'Interpreter','tex');
    annotation(fig,'textbox',[44/270 1-44/220 .8 20/220],'String','\bf\color[rgb]{0.83 0.47 0.08}PPG pulses, shifted by the pulse arrival time','EdgeColor','none','FontName',S.font,'FontSize',S.fs-1,'Margin',0,'Interpreter','tex');
    xlabel(ax,'Time (s)'); ylabel(ax,'\muV'); set(ax,'Position',ov_px(270,220,42,44,10,54));
    ov_save(fig, fullfile(out,'ppg_ecg.png'));
    info.ppg_r = corr(hn(:), interp1(tp, hp, th, 'linear', 'extrap')');
    if isstruct(O.ppg.pat) && isfield(O.ppg.pat,'median'), info.pat = O.ppg.pat.median; end
end
save(fullfile(sp,['info_' tag '.mat']),'info');
disp(info)
disp('PANELS B DONE')


function y = filtfilt_lp(x, fc, fs)
[b,a] = butter(4, fc/(fs/2)); y = filtfilt(b,a,double(x));

function sigbars(ax, t, sig, y, S)
d = diff([false sig false]); on = find(d==1); off = find(d==-1)-1;
for k = 1:numel(on)
    plot(ax, [t(on(k)) t(off(k))] + [-1 1]*.002, [y y], 'Color', S.red, 'LineWidth', 4);
end

function s = spans(t, sig)
d = diff([false sig(:)' false]); on = find(d == 1); off = find(d == -1) - 1;
s = strjoin(arrayfun(@(a,b) sprintf('%g-%g', t(a), t(b)), on, off, 'UniformOutput', false), ', ');

function s = pctlab(d)
% '+45%', '0%'
d = round(d); if d == 0, s = '0%'; else, s = sprintf('%+d%%', d); end
