function [fig, ax] = ov_fig(w, h, S)
% Figure of w x h CSS pixels (saved at S.ss times) on the poster background
fig = figure('Visible','off','Color',S.bg,'Units','inches','Position',[0 0 w h]/96, ...
    'InvertHardcopy','off','PaperPositionMode','auto');
ax = axes(fig,'Units','normalized','Position',[0 0 1 1],'Color','none');
setappdata(fig,'ss',S.ss); setappdata(fig,'bg',S.bg);
end
