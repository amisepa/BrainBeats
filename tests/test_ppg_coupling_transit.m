% TEST_PPG_COUPLING_TRANSIT - Brain-heart coupling from a PPG: the pulse
% beats are shifted back to the heartbeats by the pulse arrival time
% ('ppg_transit'; 'default' for the coupling), on the sample recording
% (sub-047: ECG and finger PPG).
%
% Checks:
%   1. Default: shifted by DEFAULT_PAT (252 ms for the default 'upslope',
%      113 ms for 'valleys'), recorded in preprocessings.ppg_transit and in
%      the history.
%   2. 'auto' with the ECG of the file: the measured delay to the upslopes
%      (about 250 ms).
%   3. 'off': no shift, and a warning.
%   4. The beat grid of the shifted PPG run sits within 30 ms of the ECG
%      run's (median), the unshifted one about one pulse arrival time later.
%
%   5. PPG-derived respiration (pulse baseline and amplitude): kept for the
%      shifted beats, the same values as without the shift (onsets), and close
%      to them with the upslopes. The shift once left it out silently.
%
% Why: on 57 resting recordings of ds003838, coupling from the shifted PPG
% beats agreed better with the ECG's (Granger -log10 p r .91 vs .82,
% comodulation decisions kappa .97 vs .78, lag bias +0.08 vs +0.17 s;
% BrainBeats-validation/ppg_vs_ecg, 2026-12-22).
%
% Usage: run from this folder with EEGLAB on the path (eeglab; close).
% About 5 min.
%
% Copyright (C) - Cedric Cannard, 2026

bb = fileparts(fileparts(mfilename('fullpath')));
addpath(bb, fullfile(bb, 'functions'));
EEG = pop_loadset('filename', 'sub-047_rest.set', 'filepath', fullfile(bb, 'sample_data'));
common = {'analysis','coupling', 'clean_eeg',false, 'coupling_nboot',0, 'coupling_comod',false, ...
    'vis_cleaning',false, 'vis_outputs',false, 'save',false, 'gong',false};
ppgOnly = pop_select(EEG, 'nochannel', {'ECG'});
w = warning('off', 'all');

% ECG reference
Oe = brainbeats_process(pop_select(EEG, 'nochannel', {'PPG'}), common{:}, 'heart_signal','ecg', 'heart_channels',{'ECG'});
tE = Oe.brainbeats.coupling.series.t;

% 1. default shift
[O1, com1] = brainbeats_process(ppgOnly, common{:}, 'heart_signal','ppg', 'heart_channels',{'PPG'});
p1 = O1.brainbeats.preprocessings.ppg_transit;
assert(p1.median == 252 && strcmp(p1.method, 'default'), 'coupling from the PPG: default shift of 252 ms (upslope) expected')
assert(contains(com1, '''ppg_transit'',''default''') && contains(com1, '''ppg_detect_mode'',''upslope'''), ...
    'the history must keep ''ppg_transit'' and ''ppg_detect_mode''')
O1v = brainbeats_process(ppgOnly, common{:}, 'heart_signal','ppg', 'heart_channels',{'PPG'}, 'ppg_detect_mode','valleys');
assert(O1v.brainbeats.preprocessings.ppg_transit.median == 113, 'valleys: default shift of 113 ms expected')

% 2. measured from the ECG of the file
O2 = brainbeats_process(EEG, common{:}, 'heart_signal','ppg', 'heart_channels',{'PPG'}, 'ppg_transit','auto');
p2 = O2.brainbeats.preprocessings.ppg_transit;
assert(abs(p2.median - 252) < 60 && contains(p2.method, 'ECG'), 'measured pulse arrival time %.0f ms (upslopes)', p2.median)

% 3. no shift
warning('on', 'all');
[txt3, O3] = evalc('brainbeats_process(ppgOnly, common{:}, ''heart_signal'',''ppg'', ''heart_channels'',{''PPG''}, ''ppg_transit'',''off'')');
warning('off', 'all');
assert(~isfield(O3.brainbeats.preprocessings, 'ppg_transit'), '''off'' must not shift the beats')
assert(contains(txt3, 'follow the heartbeats'), '''off'': a warning about the lags expected')

% 4. beat grid against the ECG's
off = @(t) 1000*median(arrayfun(@(x) min(abs(tE - x)), t));
d1 = off(O1.brainbeats.coupling.series.t); d3 = off(O3.brainbeats.coupling.series.t);
fprintf('beat grid vs ECG (median): shifted %.0f ms, not shifted %.0f ms\n', d1, d3);
assert(d1 < 30 && d3 > 80, 'the shifted PPG beat grid must sit on the ECG''s')

% 5. PPG-derived respiration
args = [common {'heart_signal','ppg', 'heart_channels',{'PPG'}, 'coupling_resp','ppg'}];
few = pop_select(ppgOnly, 'channel', {'Fz' 'Cz' 'Pz' 'Oz' 'PPG'});
Rv = brainbeats_process(few, args{:}, 'ppg_detect_mode','valleys');
R0 = brainbeats_process(few, args{:}, 'ppg_detect_mode','valleys', 'ppg_transit','off');
Ru = brainbeats_process(few, args{:});
sv = Rv.brainbeats.coupling.series; s0 = R0.brainbeats.coupling.series; su = Ru.brainbeats.coupling.series;
for s = {sv s0 su}
    assert(strcmp(s{1}.resp_source, 'ppg_riiv+ppg_riav') && mean(isfinite(s{1}.resp(:))) > .95, 'PPG-derived respiration missing')
end
k = all(isfinite(sv.resp) & isfinite(s0.resp), 1);
assert(max(abs(sv.resp(:,k) - s0.resp(:,k)), [], 'all') < 1e-6, 'the shift must not change the PPG-derived respiration')
for i = 1:2
    ru = interp1(su.t(isfinite(su.resp(i,:))), su.resp(i,isfinite(su.resp(i,:))), s0.t);
    k = isfinite(ru(:)') & isfinite(s0.resp(i,:)); r = corr(ru(k)', s0.resp(i,k)');
    fprintf('PPG-derived respiration %d, upslope vs onsets: r %.3f\n', i, r);
    assert(r > .9, 'PPG-derived respiration differs between upslopes and onsets')
end
warning(w);
disp('test_ppg_coupling_transit: all checks passed')
