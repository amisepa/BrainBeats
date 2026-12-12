function ov_axes(ax, S)
% Recessive axes in the poster's type
set(ax,'FontName',S.font,'FontSize',S.fs,'XColor',S.text,'YColor',S.text,'Color','none', ...
    'TickDir','out','TickLength',[.015 .015],'LineWidth',.8,'Box','off');
ax.XLabel.FontSize = S.fs; ax.YLabel.FontSize = S.fs;
end
