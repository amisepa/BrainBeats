function ov_save(fig, file)
% Save at ss x 96 dpi on the poster background (topoplot changes the figure color)
set(fig,'Color',getappdata(fig,'bg'));
print(fig, file, '-dpng', sprintf('-r%d', 96*getappdata(fig,'ss')));
close(fig)
end
