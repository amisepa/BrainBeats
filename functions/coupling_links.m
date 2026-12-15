% COUPLING_LINKS - The directed EEG <-> heart links of COMPUTE_COUPLING sorted
% into classes, and the quality checks of the recording. Used by the report
% (REPORT_COUPLING) and the interactive view (VIEW_COUPLING).
%
% Usage: [L, chk, t, R] = coupling_links(out, S)
%
% INPUTS:
%   out - output of COMPUTE_COUPLING (.comod optional: COMPUTE_COMOD)
%   S   - output of GET_COUPLING_SERIES
%
% OUTPUTS:
%   L   - struct array: region, band, dir (1 EEG -> heart, 2 heart -> EEG),
%         gc (conditional), q (FDR), p, p_pair (pairwise), lf and hf (GC in
%         each band), class ('direct' q < .05, 'mediated' pairwise only,
%         'uncorrected' p < .05 only, 'none'), trgc_ok (it is the net
%         direction, and the net direction reverses on reversed time);
%         p_lf, p_hf (bootstrap, uncorrected); pairwise GC (nothing
%         accounted for): pair, pair_lf, pair_hf, q_pair; conditional
%         transfer entropy (bits): te, p_te, q_te
%   chk - n x 3 cell: check, result, status (g good, y caution, r poor, n note)
%   t   - out.table with its q column
%   R   - struct array: respiration -> region and band (band '': -> heart,
%         per region model), gc, p; empty without respiration
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function [L, chk, t, R] = coupling_links(out, S)

t = out.table;
if ~ismember('q', t.Properties.VariableNames)            % results from before the FDR column
    t.q = t.p_F;
end
regs = {S.regions.name};
bands = S.band_names(:)';
nr = numel(regs); nb = numel(bands);
pval = @(m) m.p_F;                                         % as the FDR (q)

% Link classification
L = struct('region', {}, 'band', {}, 'dir', {}, 'gc', {}, 'q', {}, 'p', {}, 'p_pair', {}, ...
    'lf', {}, 'hf', {}, 'class', {}, 'trgc_ok', {}, 'p_lf', {}, 'p_hf', {}, 'pair', {}, 'pair_lf', {}, 'pair_hf', {}, ...
    'q_pair', {}, 'te', {}, 'p_te', {}, 'q_te', {});
for r = 1:nr
    for b = 1:nb
        tr = t(strcmp(t.region, regs{r}) & strcmp(t.band, bands{b}) & strcmp(t.measure,'TRGC'), :);
        for d = 1:2
            if d == 1, src = bands{b}; tgt = 'heart'; else, src = 'heart'; tgt = bands{b}; end
            m = strcmp(t.region, regs{r}) & strcmp(t.source, src) & strcmp(t.target, tgt) & strcmp(t.measure,'GC');
            c = t(m & strcmp(t.model,'conditional') & strcmp(t.freq,'all'), :);
            if isempty(c), continue; end
            pw = t(m & strcmp(t.model,'pairwise') & strcmp(t.freq,'all'), :);
            lf = t.value(m & strcmp(t.model,'conditional') & strcmp(t.freq,'LF'));
            hf = t.value(m & strcmp(t.model,'conditional') & strcmp(t.freq,'HF'));
            p = pval(c); q = c.q;
            cell1 = @(ms, md, fr, col) first(t.(col)(strcmp(t.region, regs{r}) & strcmp(t.source, src) & strcmp(t.target, tgt) & ...
                strcmp(t.measure, ms) & strcmp(t.model, md) & strcmp(t.freq, fr)), NaN);
            if q < 0.05, cls = 'direct';
            elseif ~isempty(pw) && pw.p_F < 0.05 && p >= 0.05, cls = 'mediated';
            elseif p < 0.05, cls = 'uncorrected';
            else, cls = 'none'; end
            ok = true;
            if ~isempty(tr) && strcmp(cls,'direct')
                g = @(a, z) t.value(strcmp(t.region, regs{r}) & strcmp(t.source, a) & strcmp(t.target, z) & ...
                    strcmp(t.measure,'GC') & strcmp(t.model,'conditional') & strcmp(t.freq,'all'));
                net = g(src, tgt) - g(tgt, src);          % along this link; on reversed time:
                netRev = net - (3 - 2*d)*tr.value;        % TRGC = net - reversed net, EEG -> heart
                ok = net > 0 && netRev < 0;
            end
            L(end+1) = struct('region', regs{r}, 'band', bands{b}, 'dir', d, 'gc', c.value, 'q', q, 'p', p, ...
                'p_pair', first(pw.p_F, NaN), 'lf', lf, 'hf', hf, 'class', cls, 'trgc_ok', ok, ...
                'p_lf', cell1('GC','conditional','LF','p'), 'p_hf', cell1('GC','conditional','HF','p'), ...
                'pair', cell1('GC','pairwise','all','value'), 'pair_lf', cell1('GC','pairwise','LF','value'), ...
                'pair_hf', cell1('GC','pairwise','HF','value'), 'q_pair', cell1('GC','pairwise','all','q'), ...
                'te', cell1('TE','conditional','all','value'), 'p_te', cell1('TE','conditional','all','p'), ...
                'q_te', cell1('TE','conditional','all','q')); %#ok<AGROW>
        end
    end
end

% Respiration -> bands and heart
R = struct('region', {}, 'band', {}, 'gc', {}, 'p', {});
e = t(strcmp(t.model,'exogenous') & (strcmp(t.target, 'heart') | ismember(t.target, bands)), :);
for i = 1:height(e)
    R(end+1) = struct('region', e.region{i}, 'band', e.band{i}, 'gc', e.value(i), 'p', e.p(i)); %#ok<AGROW>
end

% Checks
% one row per region: a region that was not modelled has no Ljung-Box p and is not 'bad'
bad = false(numel(out.models), 1); spc = nan(1, numel(out.models));
for r = 1:numel(out.models)
    lb = out.models(r).ljungbox_p;
    if ~isempty(lb), bad(r) = any(lb*numel(lb) < 0.01); spc(r) = out.models(r).samples_per_coef; end
end
hasC = isfield(out, 'comod') && ~isempty(out.comod);
chk = {};
if isempty(S.resp), chk(end+1,:) = {'Respiration', 'none', 'r'};
else
    v = max(out.resp_heart_coh); c = 'g'; if v < 0.5, c = 'y'; end; if v < 0.2, c = 'r'; end
    chk(end+1,:) = {'Respiration tracks breathing', sprintf('HF coherence %.2f', v), c};
end
chk(end+1,:) = {'Residuals white', sprintf('%d of %d regions', sum(~bad), nr), ifelse(any(bad), 'y', 'g')};
chk(end+1,:) = {'Samples per coefficient', sprintf('%.0f (>= 10)', min(spc)), ifelse(min(spc) < 10, 'r', 'g')};
if isfield(S.cfa,'share_var') && ~isempty(S.cfa.share_var)
    chk(end+1,:) = {'Cardiac field removed', sprintf('%s, median %.1f%%', S.cfa.method, 100*median(S.cfa.share_var)), 'g'};
else
    chk(end+1,:) = {'Cardiac field removed', 'no', 'y'};
end
if hasC
    c = 'g'; if out.comod.K < 20, c = 'y'; end
    chk(end+1,:) = {'Comodulation segments', sprintf('%d of %g s', out.comod.K, out.comod.seglen), c};
end
chk(end+1,:) = {'Chance level (Granger)', sprintf('%d tests: ~%.1f expected at p < .05', numel(L), 0.05*numel(L)), 'n'};


function v = first(a, b)
if isempty(a) || isnan(a(1)), v = b; else, v = a(1); end
if isempty(v), v = NaN; end



function o = ifelse(c, a, b)
if c, o = a; else, o = b; end

