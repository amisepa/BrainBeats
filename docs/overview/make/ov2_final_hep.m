function ov2_final_hep(sub, ref)
% ref: 'average' (default) or 'infinity'; saved as cache/final_<sub>.mat or final_<sub>_infinity.mat
% Final HEP outputs of the chosen ds003838 recording for the overview
[sp, pnl] = ov_dirs();
[~, ~, ~, din] = ov_dirs();
[~, ~, bbroot] = ov_dirs();
eeglab; close
p = strsplit(path, pathsep); old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bbroot));
if ~isempty(old), rmpath(old{:}); end
addpath(bbroot, fullfile(bbroot,'functions'));
set(groot,'DefaultFigureVisible','off'); cd(tempdir)
rng(1000 + sscanf(sub,'sub-%d'));
if nargin < 2, ref = 'average'; end
tag = sub; if ~strcmp(ref,'average'), tag = [sub '_' ref]; end
common = {'clean_eeg',true,'ref',ref,'icamethod',1,'save',false,'gong',false,'vis_cleaning',false,'vis_outputs',false};
EEG0 = pop_loadset('filename',[sub '_rest.set'],'filepath',din);
O.sub = sub;
lab = {EEG0.chanlocs.labels};
O.raw.fs = EEG0.srate; O.raw.labels = lab;
O.raw.ecg = double(EEG0.data(strcmpi(lab,'ECG'),:));
if any(strcmpi(lab,'PPG')), O.raw.ppg = double(EEG0.data(strcmpi(lab,'PPG'),:)); end
EEG = EEG0; if any(strcmpi(lab,'PPG')), EEG = pop_select(EEG,'nochannel',{'PPG'}); end

% main: heart artifact regressed out, channels and ICs, 1000 surrogates
H = brainbeats_process(EEG,'analysis','hep','heart_signal','ECG','heart_channels',{'ECG'}, ...
    'heart_removal','ecg_regression','hep_level','both','hep_surrogates',500,common{:});   % HEP: 1000 anyway
bb = H.brainbeats; O.roi = bb.roi; O.prestim = bb.prestim; O.pre = bb.preprocessings;
if isfield(bb,'ics'), O.ics = bb.ics; end
if isfield(bb,'cfa'), O.cfa = bb.cfa; end
roiIdx = ismember({H.chanlocs.labels}, bb.roi.channels);
O.trials = squeeze(mean(H.data(roiIdx,:,:),1));          % time x beats, ROI
O.times = H.times; O.chanlocs = H.chanlocs;
O.events = H.event; O.epoch = H.epoch;
save(fullfile(sp,['final_' tag '.mat']),'-struct','O','-v7.3');
fprintf('MAIN DONE\n');

% no heart removal (same cleaning otherwise), for the check
N = brainbeats_process(EEG,'analysis','hep','heart_signal','ECG','heart_channels',{'ECG'}, ...
    'heart_removal','none',common{:});
O.none.roi_hep = N.brainbeats.roi.hep; O.none.hep_times = N.brainbeats.roi.hep_times;
save(fullfile(sp,['final_' tag '.mat']),'-struct','O','-v7.3');
fprintf('NONE DONE\n');

% PPG, shifted back by the pulse arrival time measured from the ECG
if isfield(O.raw,'ppg')
    P = brainbeats_process(EEG0,'analysis','hep','heart_signal','PPG','heart_channels',{'PPG'}, ...
        'ppg_transit','auto',common{:});   % no removal, compared with the ECG run without it
    O.ppg.roi_hep = P.brainbeats.roi.hep; O.ppg.hep_times = P.brainbeats.roi.hep_times;
    O.ppg.pat = P.brainbeats.preprocessings.ppg_transit;
    save(fullfile(sp,['final_' tag '.mat']),'-struct','O','-v7.3');
end
fprintf('FINAL DONE\n');
