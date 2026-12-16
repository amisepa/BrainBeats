% HMD_COMOD_PKG_SUMMARY - Group summary of HMD_COMOD_PKG (COMPUTE_COMOD on
% the HMD meditation recordings): per carrier, the LF and HF partial
% coherence above the null (channel mean, then mean per participant), its
% group t, the share of channel x carrier cells at p < .05, the lag, and the
% ECG reference.
%
% Usage: hmd_comod_pkg_summary            % comod_pkg4 (real pairing)
%        hmd_comod_pkg_summary('comod_fake3')   % EEG and heart of different participants
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function hmd_comod_pkg_summary(sub)

if nargin < 1, sub = 'comod_pkg4'; end
[~, valDir] = hmd_paths(false);
d = fullfile(valDir, sub);
f = dir(fullfile(d, 'sub-*.mat'));
R = struct([]);
for i = 1:numel(f)
    Q = load(fullfile(d, f(i).name));
    if isfield(Q, 'error') || Q.K < 20, continue; end
    r.sub = Q.sub;
    r.ex = squeeze(mean(Q.chan.pcoh - Q.chan.pcoh_null, 1));           % carriers x LF/HF
    r.exc = squeeze(mean(Q.chan.coh - Q.chan.coh_null, 1));
    r.sig = squeeze(mean(Q.chan.p_pcoh < .05, 1));
    r.lag = squeeze(median(Q.chan.lag, 1, 'omitnan'));
    r.ecg = [mean(Q.ecg_ref.pcoh(:,1) - Q.ecg_ref.pcoh_null(:,1)), median(Q.ecg_ref.lag(:,1), 'omitnan')];
    r.nq = sum(Q.table.p_corr < .05 & strcmp(Q.table.measure, 'PCOH'));
    R = [R r]; %#ok<AGROW>
end
car = Q.carriers;
[subs, ~, g] = unique({R.sub});
fprintf('%d recordings with K >= 20, %d participants\n', numel(R), numel(subs));
per = @(F) cell2mat(arrayfun(@(s) mean(cat(3, R(g == s).(F)), 3), reshape(1:numel(subs), 1, 1, []), ...
    'UniformOutput', false));                                     % carriers x LF/HF x participants
names = {'LF', 'HF'};
for b = 1:2
    E = squeeze(subsref(per('ex'), substruct('()', {':', b, ':'})))';
    C = squeeze(subsref(per('exc'), substruct('()', {':', b, ':'})))';
    S = squeeze(subsref(per('sig'), substruct('()', {':', b, ':'})))';
    L = squeeze(subsref(per('lag'), substruct('()', {':', b, ':'})))';
    fprintf('\n%s  carrier: %s\n', names{b}, sprintf('%6.1f', car));
    fprintf('  pcoh - null    %s\n  group t        %s\n  coh - null     %s\n  share p<.05    %s\n  median lag (s) %s\n', ...
        sprintf('%6.3f', mean(E)), sprintf('%6.1f', mean(E) ./ (std(E)/sqrt(size(E,1)))), ...
        sprintf('%6.3f', mean(C)), sprintf('%6.2f', mean(S)), sprintf('%6.2f', median(L, 'omitnan')));
end
ecg = cat(1, R.ecg);
fprintf('\nECG reference LF (carrier mean): pcoh - null median %.2f [IQR %.2f %.2f], lag median %.2f s\n', ...
    median(ecg(:,1)), prctile(ecg(:,1), 25), prctile(ecg(:,1), 75), median(ecg(:,2), 'omitnan'));
fprintf('Recordings with >= 1 PCOH row p_corr < .05: %d of %d\n', sum([R.nq] > 0), numel(R));
