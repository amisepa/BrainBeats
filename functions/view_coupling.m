% VIEW_COUPLING - Interactive view of the brain-heart coupling results: the
% EEG channels around the heart (or on the scalp), in a BrainBeats window.
% Buttons switch the measure, the EEG band and the heart rhythm:
%   Strength, one link per channel (COMPUTE_COMOD)
%   - coherence: total
%   - partial coherence: respiration removed
%     Width: value above chance; colored when p < .05 corrected over
%     channels, EEG bands and heart rhythms. The color and the wide end show
%     the signal that changes first, when the 95% confidence interval of
%     the lag excludes 0
%   Direction, one arrow per region and direction (COMPUTE_COUPLING)
%   - Granger, total (pairwise): direct and mediated links
%   - Granger, direct (conditional on respiration and the other EEG bands);
%     hollow when the direction does not reverse with time (TRGC)
%   - transfer entropy: direct, on ranks (Gaussian copula)
%   - respiration: what it predicts in the EEG and the heart period
%     Filled: p < .05 corrected (FDR; respiration: Bonferroni); dashed:
%     before correction only
% A table sets all the measures of a band side by side, with a reading per
% region (direct, through respiration or other bands, moving together).
% 'Save figure' writes the figure as SVG. The view is one file that needs no
% internet connection; File > Save the view keeps it, with its buttons.
%
% Usage:
%   file = view_coupling(EEG)
%   file = view_coupling(coupling, file, opt)
%
% INPUTS:
%   coupling - EEG structure processed with 'analysis','coupling', or its
%              EEG.brainbeats.coupling
%   file     - file to write (default: in the temporary folder)
%   opt      - struct (optional): .title, .subtitle, .heart_signal ('ecg' or
%              'ppg'), .show (open the window; default true), .browser (in
%              the web browser instead of a window; default false)
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function file = view_coupling(coupling, file, opt)

if nargin < 3, opt = struct; end
if isfield(coupling, 'brainbeats')
    EEG = coupling; coupling = EEG.brainbeats.coupling;
    if ~isfield(opt, 'heart_signal') && isfield(EEG.brainbeats, 'parameters') && isfield(EEG.brainbeats.parameters, 'heart_signal')
        opt.heart_signal = EEG.brainbeats.parameters.heart_signal;
    end
end
if nargin < 2 || isempty(file), file = [tempname '_coupling_view.html']; end
if ~isfield(coupling, 'comod') || isempty(coupling.comod) || ~isfield(coupling.comod, 'band')
    error('BrainBeats:viewCoupling', 'No comodulation coherence in these results: run the coupling analysis with ''coupling_comod'' on.')
end
C = coupling.comod; S = coupling.series; B = C.band;
nChan = size(B.pcoh, 1); nb = numel(C.band_names); nF = numel(C.f);
r4 = @(x) round(double(x(:))', 4);

D = struct;
D.title = get_opt(opt, 'title', 'Brain-heart coupling');
[nBeats, dur, hr] = coupling_data_summary(S);
D.subtitle = get_opt(opt, 'subtitle', sprintf('%d heartbeats, %.0f min, mean heart rate %.0f bpm. How EEG power and the heart period fluctuate together%s.', ...
    nBeats, dur/60, hr, ...
    ifelse(isempty(C.cond_names), ' (respiration not recorded)', '')));
D.heart_signal = lower(get_opt(opt, 'heart_signal', 'ecg'));
D.bands = C.band_names(:)'; D.band_lo = C.bands(:,1)'; D.band_hi = C.bands(:,2)';
D.mods = C.mod_names(:)'; D.mod_bands = C.mod_bands(:)'; D.f = round(C.f, 5);
D.resp = ~isempty(C.cond_names);

% Channels: name, position on the head (x right, y front), region
D.chans = arrayfun(@num2str, 1:nChan, 'UniformOutput', false); D.x = []; D.y = [];
if isfield(C, 'chanlocs') && numel(C.chanlocs) == nChan
    D.chans = {C.chanlocs.labels};
    if all(isfield(C.chanlocs, {'theta','radius'}))
        th = {C.chanlocs.theta}; ra = {C.chanlocs.radius};
        if ~any(cellfun(@isempty, th) | cellfun(@isempty, ra))
            D.x = r4([ra{:}].*sind([th{:}])); D.y = r4([ra{:}].*cosd([th{:}]));
        end
    end
end
D.regions = {S.regions.name};
D.chan_region = zeros(1, nChan);
for r = numel(S.regions):-1:1, D.chan_region(S.regions(r).chans) = r; end

% Strength, p and lag: channel x EEG band x heart rhythm
D.pcoh = r4(B.pcoh); D.coh = r4(B.coh); D.p = r4(B.p_corr);
D.lag = r4(B.lag); D.lo = r4(B.lag_lo); D.hi = r4(B.lag_hi);
D.cp = r4(B.coh_p_corr); D.clag = r4(B.coh_lag); D.clo = r4(B.coh_lag_lo); D.chi = r4(B.coh_lag_hi);

% Coherence at each speed of fluctuation, mean over the carriers of the band
for k = {'pcoh','s_pcoh'; 'coh','s_coh'; 'pcoh_null','s_null'; 'coh_null','s_cnull'}'
    A = nan(nChan, nb, nF);
    for b = 1:nb
        in = C.carriers >= C.bands(b,1) & C.carriers < C.bands(b,2);
        if any(in), A(:,b,:) = mean(C.(k{1})(:,in,:), 2); end
    end
    D.(k{2}) = r4(A);
end

% Regions, directed links, ECG reference, checks
t = C.table;
e = strcmp(t.region, 'ECG channel');
T = t(ismember(t.measure, {'COH' 'PCOH'}) & ~e, :);
D.region_table = struct('measure', T.measure, 'region', T.region, 'band', T.band, 'freq', T.freq, 'value', num2cell(T.value), 'p', num2cell(T.p_corr));
D.ecg_lag = [];
if any(e)
    D.ecg_lag = nan(nb, numel(C.mod_names));
    for b = 1:nb
        for m = 1:numel(C.mod_names)
            i = e & strcmp(t.measure, 'LAG') & strcmp(t.band, C.band_names{b}) & strcmp(t.freq, C.mod_names{m});
            if any(i), D.ecg_lag(b,m) = t.value(i); end
        end
    end
    D.ecg_lag = r4(D.ecg_lag);
end
[L, chk, ~, Rs] = coupling_links(coupling, S);
D.links = L; D.resp_links = Rs;
% Influence at each speed (spectral Granger): region x band x frequency
in = find(coupling.freqs <= max(C.mod_bands(:))); in = in(1:max(1, floor(numel(in)/64)):end);
D.gf = round(coupling.freqs(in), 5); sp = coupling.spectra;
for k = {'gc_eh','g_eh'; 'gc_he','g_he'; 'gc_eh_pair','g_ehp'; 'gc_he_pair','g_hep'; 'gc_eh_null95','g_eh95'; 'gc_he_null95','g_he95'}'
    D.(k{2}) = round(reshape(sp.(k{1})(:,:,in), 1, []), 6);
end
D.checks = cell2struct(chk, {'name','value','status'}, 2);
D.report = {}; if isfield(coupling, 'report'), D.report = coupling.report(:)'; end
D.warnings = {}; if isfield(coupling, 'warnings'), D.warnings = unique(coupling.warnings(:)', 'stable'); end

fid = fopen(fullfile(fileparts(mfilename('fullpath')), 'view_coupling.html'), 'r', 'n', 'UTF-8');
txt = fread(fid, [1 Inf], '*char'); fclose(fid);
js = strrep(jsonencode(D), '<', ['\' 'u003c']);             % a label cannot close the script element
txt = strrep(txt, '__BRAINBEATS_DATA__', js);
fid = fopen(file, 'w', 'n', 'UTF-8');
if fid < 0, error('BrainBeats:viewCoupling', 'Cannot write %s', file); end
fwrite(fid, txt, 'char'); fclose(fid);
fprintf('Interactive brain-heart view: %s\n', file);
if ~get_opt(opt, 'show', true), return; end
if get_opt(opt, 'browser', false) || ~exist('uihtml', 'file') || verLessThan('matlab', '9.9')   % R2020b
    web(file, '-browser');
else
    show_window(file, D.title);
end


function show_window(file, ttl)
% The view in its own MATLAB window
scr = get(0, 'ScreenSize'); w = min(1260, scr(3) - 80); h = min(960, scr(4) - 120);
f = uifigure('Name', ['BrainBeats: ' ttl], 'Tag', 'brainbeats_view', 'Position', [(scr(3)-w)/2 (scr(4)-h)/2 w h]);
g = uigridlayout(f, [1 1], 'Padding', 0);
p = uihtml(g, 'HTMLSource', file);
p.DataChangedFcn = @(src, ~) save_figure(f, src.Data);
m = uimenu(f, 'Text', 'File');
uimenu(m, 'Text', 'Save the view...', 'MenuSelectedFcn', @(~,~) save_copy(f, file));
uimenu(m, 'Text', 'Open in the web browser', 'MenuSelectedFcn', @(~,~) web(file, '-browser'));


function save_figure(f, d)
if ~isstruct(d) || ~isfield(d, 'svg'), return; end
[n, p] = uiputfile({'*.svg', 'Vector figure (*.svg)'}, 'Save the figure', d.name); figure(f)
if isequal(n, 0), return; end
fid = fopen(fullfile(p, n), 'w', 'n', 'UTF-8'); fwrite(fid, d.svg, 'char'); fclose(fid);


function save_copy(f, file)
[n, p] = uiputfile({'*.html', 'Interactive view (*.html)'}, 'Save the view', 'brain_heart_view.html'); figure(f)
if ~isequal(n, 0) && ~strcmp(fullfile(p, n), file), copyfile(file, fullfile(p, n)); end


function v = get_opt(opt, f, d)
if isfield(opt, f) && ~isempty(opt.(f)), v = opt.(f); else, v = d; end


function o = ifelse(c, a, b)
if c, o = a; else, o = b; end
