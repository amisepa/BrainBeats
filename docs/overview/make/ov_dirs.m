function [cache, panels, bbroot, ds3838] = ov_dirs()
% Folders of the overview figure: cache/ (intermediate .mat files, not in
% git), ../panels (the PNGs that overview.html shows), the BrainBeats root,
% and the preprocessed ds003838 rest recordings (expected next to the
% BrainBeats folder).
here = fileparts(mfilename('fullpath'));
cache = fullfile(here, 'cache'); if ~exist(cache, 'dir'), mkdir(cache); end
panels = fullfile(fileparts(here), 'panels');
bbroot = fileparts(fileparts(fileparts(here)));
ds3838 = fullfile(fileparts(bbroot), 'ds003838', 'derived');
