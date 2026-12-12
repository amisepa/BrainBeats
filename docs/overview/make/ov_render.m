function ov_render()
% Render ../overview.html to figures/overview.png with Microsoft Edge
% (headless, Windows), at 2 output pixels per CSS pixel, and crop the empty
% space below the footer. Edge is started through PowerShell with its own
% profile folder: otherwise it can hand over to a running Edge and write nothing.
here = fileparts(mfilename('fullpath'));
[~, ~, bbroot] = ov_dirs();
edge = 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe';
url = ['file:///' strrep(strrep(fullfile(fileparts(here), 'overview.html'), '\', '/'), ' ', '%20')];
shot = [tempname '.png']; prof = fullfile(tempdir, 'ov_edge_profile');
args = {'--headless=new' '--disable-gpu' ['--user-data-dir=' prof] '--hide-scrollbars' ...
    '--force-device-scale-factor=2' '--window-size=1600,3200' ['--screenshot=' shot] url};
args = strjoin(strcat('''', args, ''''), ',');   % each one quoted for PowerShell
system(sprintf('powershell -NoProfile -Command "Start-Process -Wait -FilePath ''%s'' -ArgumentList %s"', edge, args));
if ~exist(shot, 'file'), error('Edge wrote no screenshot.'); end
I = imread(shot); delete(shot)
last = find(any(any(I ~= I(end,1,:), 3), 2), 1, 'last');
I = I(1:min(size(I,1), last + 48), :, :);
out = fullfile(bbroot, 'figures', 'overview.png');
imwrite(I, out);
fprintf('%s: %d x %d px\n', out, size(I,2), size(I,1));
end
