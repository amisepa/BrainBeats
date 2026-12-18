% BB_PLOT_PHASE_POWER - Main figure of the phase-versus-power test
% (bb_phase_power): is the heartbeat-locked activity a phase reset or an added
% evoked response?
%
%   A  all contacts: phase locking to the heartbeat (HRPC, z against the
%      surrogates) against the total power change (z); the dashed line is the
%      family-wise threshold of phase locking
%   B  phase-locked contacts: total power change against the evoked power
%      gain (window minus pre-R-peak baseline, % of the baseline power). On the diagonal, the power rose by the
%      power of the locked wave (additive evoked); on the zero line, it did
%      not rise at all (phase reset)
%   C  contact with the strongest phase locking: HRPC across latencies, with
%      the 95% range of the surrogates
%   D  the same contact: total, evoked and non-locked (induced) power change.
%      A phase reset shows the evoked power rising while the non-locked power
%      falls and the total stays within the surrogates
%
% Usage:
%   fig = bb_plot_phase_power(PP)
%   fig = bb_plot_phase_power(PP, 'Simulated contacts. ')   % text before the title
%
% Copyright (C) - Cedric Cannard, 2026

function fig = bb_plot_phase_power(PP, prefix)

if nargin < 2, prefix = ''; end

col.reset = [37 125 224]/255;      % categorical slots 1-3
col.add   = [244 114 48]/255;
col.other = [0 184 148]/255;
col.gray  = [.62 .62 .62];
col.ink   = [25 25 25]/255;
col.ink2  = [102 102 102]/255;
col.band  = [.88 .88 .88];

fig = figure('Color','w', 'Name','Heartbeat-locked activity: phase reset or added power?', ...
    'NumberTitle','off', 'Position',[80 80 1250 520]);
T = tiledlayout(fig, 2, 3, 'TileSpacing','compact', 'Padding','compact');
cn = PP.counts;
title(T, sprintf([prefix '%d of %d contacts phase-locked to the heartbeat (%g-%g Hz, %g-%g ms): %d phase reset, ' ...
    '%d additive evoked, %d mixed, %d unclear'], sum(PP.locked), numel(PP.channels), PP.band, PP.window, cn(1:4)), ...
    'FontSize',12, 'FontWeight','bold', 'Color',col.ink);

% A: all contacts
ax = nexttile(T, 1, [2 1]); hold(ax,'on')
cls = PP.class;
h = gobjects(0); lab = {};
sel = strcmp(cls,'none');
if any(sel), h(end+1) = scatter(ax, PP.ppc_z(sel), PP.total_z(sel), 22, col.gray, 'o'); lab{end+1} = 'not locked'; end
sel = strcmp(cls,'power only');
if any(sel), h(end+1) = scatter(ax, PP.ppc_z(sel), PP.total_z(sel), 36, col.gray, '^', 'filled'); lab{end+1} = 'power only'; end
[h, lab] = class_marks(ax, PP.ppc_z, PP.total_z, cls, col, h, lab);
xline(ax, PP.ppc_z_thresh, '--', 'Color', col.ink2, 'LineWidth', 1, 'HandleVisibility','off');
yline(ax, 0, '-', 'Color', col.band, 'HandleVisibility','off');
xlabel(ax, 'Phase locking to the heartbeat (HRPC, z)'); ylabel(ax, 'Total power change (z)');
title(ax, 'A. All contacts', 'FontWeight','bold');
if ~isnan(PP.r_phase_power)
    text(ax, .97, .03, sprintf('r = %.2f, p = %.2g', PP.r_phase_power, PP.p_phase_power), 'Units','normalized', ...
        'VerticalAlignment','bottom', 'HorizontalAlignment','right', 'Color', col.ink2);
end
if ~isempty(h), legend(ax, h, lab, 'Location','northeast', 'Box','off'); end
style(ax, col)

% B: phase-locked contacts, total change against evoked gain
ax = nexttile(T, 2, [2 1]); hold(ax,'on')
L = PP.locked;
if any(L)
    ev = PP.evoked_change(L); to = PP.total_change(L);
    m = max([abs(ev); abs(to); 1]) * 1.15;
    plot(ax, [-m m], [-m m], '--', 'Color', col.add, 'LineWidth', 1.5);
    plot(ax, [-m m], [0 0], '-', 'Color', col.reset, 'LineWidth', 1.5);
    class_marks(ax, PP.evoked_change, PP.total_change, cls, col, gobjects(0), {}, L);
    text(ax, .9*m, .9*m, 'additive: power adds up  ', 'HorizontalAlignment','right', 'VerticalAlignment','middle', ...
        'Color', col.ink2);
    text(ax, .3*m, 0, 'phase reset: no extra power', 'HorizontalAlignment','left', 'VerticalAlignment','top', ...
        'Color', col.ink2);
    [~, k] = max(PP.ppc_z .* L - 1e9 * ~L);
    text(ax, PP.evoked_change(k), PP.total_change(k), ['  ' PP.channels{k}], 'Color', col.ink, 'FontSize', 9);
else
    text(ax, .5, .5, 'No phase-locked contact', 'Units','normalized', 'HorizontalAlignment','center', 'Color', col.ink2);
end
xlabel(ax, 'Evoked power gain (% of baseline power)'); ylabel(ax, 'Total power change (% of baseline power)');
title(ax, 'B. Phase-locked contacts', 'FontWeight','bold');
style(ax, col)
if any(L), xlim(ax, [min(0, min(ev)) - .1*m, m]); ylim(ax, [-m m]); end

% C, D: the contact with the strongest phase locking
E = PP.example; t = E.times;
ax = nexttile(T, 3); hold(ax,'on')
fill(ax, [t fliplr(t)], [E.ppc_null(1,:) fliplr(E.ppc_null(2,:))], col.band, 'EdgeColor','none');
plot(ax, t, E.ppc, '-', 'Color', col.ink, 'LineWidth', 2);
xline(ax, 0, ':', 'Color', col.ink2);
ylabel(ax, 'HRPC'); title(ax, sprintf('C. %s: phase locking', E.channel), 'FontWeight','bold', 'Interpreter','none');
text(ax, t(end), E.ppc_null(2,end), ' surrogates', 'Color', col.ink2, 'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', 'FontSize', 9);
xlim(ax, t([1 end])); style(ax, col); shade(ax, PP.window);

ax = nexttile(T, 6); hold(ax,'on')
fill(ax, [t fliplr(t)], [E.total_null(1,:) fliplr(E.total_null(2,:))], col.band, 'EdgeColor','none');
hl = [plot(ax, t, E.total, '-', 'Color', col.ink, 'LineWidth', 2), ...
      plot(ax, t, E.evoked, '--', 'Color', col.ink2, 'LineWidth', 2), ...
      plot(ax, t, E.induced, ':', 'Color', col.ink2, 'LineWidth', 2.5)];
xline(ax, 0, ':', 'Color', col.ink2);
style(ax, col); xlim(ax, t([1 end]));
legend(ax, hl, {'total' 'evoked (locked)' 'non-locked'}, 'Location','southoutside', 'Orientation','horizontal', 'Box','off');
xlabel(ax, 'Time from R-peak (ms)'); ylabel(ax, 'Change from baseline (%)');
title(ax, 'D. Power: total, evoked, non-locked', 'FontWeight','bold');
shade(ax, PP.window);
try finish_figure(fig); catch, end
end

function [h, lab] = class_marks(ax, x, y, cls, col, h, lab, mask)
if nargin < 8, mask = true(size(x)); end
spec = {'phase reset', col.reset, 'filled', 'phase reset'; 'additive evoked', col.add, 'filled', 'additive evoked'; ...
        'mixed', col.other, 'filled', 'mixed'; 'unclear', col.other, 'open', 'unclear (too little locked power)'};
for i = 1:size(spec,1)
    sel = mask & strcmp(cls, spec{i,1});
    if ~any(sel), continue, end
    if strcmp(spec{i,3}, 'filled')
        h(end+1) = scatter(ax, x(sel), y(sel), 56, spec{i,2}, 'filled', 'MarkerEdgeColor','w', 'LineWidth', 1); %#ok<AGROW>
    else
        h(end+1) = scatter(ax, x(sel), y(sel), 56, spec{i,2}, 'LineWidth', 1.5); %#ok<AGROW>
    end
    lab{end+1} = spec{i,4}; %#ok<AGROW>
end
end

function shade(ax, w)
% the analysis window, behind the data
yl = ylim(ax);
p = patch(ax, [w(1) w(2) w(2) w(1)], yl([1 1 2 2]), [.95 .95 .95], 'EdgeColor','none', 'HandleVisibility','off');
uistack(p, 'bottom'); ylim(ax, yl);
end

function style(ax, col)
set(ax, 'Box','off', 'TickDir','out', 'XColor', col.ink2, 'YColor', col.ink2, 'FontSize', 10, 'Layer','top');
grid(ax, 'off'); axis(ax, 'tight');
yl = ylim(ax); ylim(ax, yl + [-1 1] * 0.06 * max(diff(yl), eps));
end
