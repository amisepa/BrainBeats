% PLOT_COMOD - Figure of the brain-heart comodulation coherence
% (COMPUTE_COMOD).
%
% Usage:
%   plot_comod(C)
%
% INPUT:
%   C - output of COMPUTE_COMOD (EEG.brainbeats.coupling.comod)
%
% Top: comodulograms, channel mean of the partial coherence (given
% respiration) and of the coherence, minus their circular-shift null,
% EEG carrier frequency x modulation frequency (dotted: LF 0.04-0.15 Hz and
% HF 0.15-0.4 Hz). Bottom: per EEG band, the topography of the LF partial
% coherence minus its null, averaged over the band's carriers (o: channels
% with p < .05 at one of them), when the channels have locations; else the
% carrier profile in LF and HF.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function plot_comod(C)

car = C.carriers; f = C.f; nc = numel(car);
Mp = squeeze(mean(C.pcoh - C.pcoh_null, 1, 'omitnan'));      % nc x nF
Mc = squeeze(mean(C.coh - C.coh_null, 1, 'omitnan'));
if nc == 1, Mp = Mp(:)'; Mc = Mc(:)'; end
lim = max(abs([Mp(:); Mc(:); eps]));
fig = figure('Color','w','Name','Brain-heart comodulation coherence','NumberTitle','off','Position',[80 60 1100 720]);
ttl = {'partial coherence given respiration - null', 'coherence - null'};
if isempty(C.cond_names), ttl{1} = 'partial coherence (no respiration: the coherence) - null'; end
M = {Mp, Mc};
yt = unique(round(linspace(1, nc, min(nc, 7))));
for k = 1:2
    ax = subplot(2, 2, k);
    imagesc(ax, f, 1:nc, M{k}, [-lim lim]); axis(ax, 'xy');
    colormap(ax, bwr()); cb = colorbar(ax); cb.Label.String = 'channel mean';
    xline(ax, [C.mod_bands(:)'], ':', 'Color', [.3 .3 .3]);
    set(ax, 'YTick', yt, 'YTickLabel', compose('%.1f', car(yt)));
    xlabel(ax, 'Modulation frequency (Hz)'); ylabel(ax, 'EEG carrier (Hz)');
    title(ax, ttl{k}, 'FontWeight', 'normal');
end

% LF partial coherence above the null per channel and band
hasLoc = isfield(C, 'chanlocs') && ~isempty(C.chanlocs) && isfield(C.chanlocs, 'theta') && exist('topoplot', 'file') && ...
    numel([C.chanlocs.theta]) == size(C.pcoh, 1);
D = C.chan.pcoh(:,:,1) - C.chan.pcoh_null(:,:,1);            % nChan x nc, LF
P = C.chan.p_pcoh(:,:,1);
bands = unique(C.table.band(~strcmp(C.table.region, 'ECG channel')), 'stable');
if hasLoc
    nb = numel(bands);
    lims = max(abs(D(:)));
    for b = 1:nb
        cc = band_carriers(C, bands{b});
        ax = subplot(2, nb, nb + b);
        v = mean(D(:, cc), 2);
        sig = find(any(P(:, cc) < 0.05, 2) & v > 0);
        axes(ax); %#ok<LAXES>
        topoplot(v, C.chanlocs, 'electrodes', 'on', 'emarker2', {sig, 'o', 'k', 5, 1}, 'maplimits', [-lims lims]);
        colormap(ax, bwr());
        title(ax, sprintf('%s, LF', bands{b}), 'FontWeight', 'normal');
    end
    sgtitle(fig, {'Brain-heart comodulation coherence', ...
        'bottom: LF partial coherence - null per channel (o: p < .05 at one of the band''s carriers)'}, 'FontSize', 10);
else
    ax = subplot(2, 1, 2); hold(ax, 'on');
    plot(ax, car, mean(D, 1, 'omitnan'), '-o', 'LineWidth', 1.5);
    plot(ax, car, mean(C.chan.pcoh(:,:,2) - C.chan.pcoh_null(:,:,2), 1, 'omitnan'), '-s', 'LineWidth', 1.5);
    yline(ax, 0, ':'); set(ax, 'XScale', 'log'); box(ax, 'on');
    xlabel(ax, 'EEG carrier (Hz)'); ylabel(ax, 'partial coherence - null (channel mean)');
    legend(ax, C.mod_names, 'Location', 'best');
    sgtitle(fig, 'Brain-heart comodulation coherence', 'FontSize', 10);
end
set(findall(fig, 'Type', 'axes'), 'Colormap', bwr());     % topoplot resets the colormaps it finds
finish_figure(fig)


function cc = band_carriers(C, band)
% Carriers inside a band, from the band limits stored with the results
i = find(strcmp(C.band_names, band), 1);
cc = find(C.carriers >= C.bands(i,1) & C.carriers < C.bands(i,2));


function m = bwr()
% Blue-white-red colormap
n = 128; x = linspace(0, 1, n)';
m = [min(1, 2*x) 1 - abs(2*x - 1) min(1, 2*(1 - x))];
m(:,2) = min(m(:,1), m(:,3));
