% Sample-data inputs of ov2_panels_a (cache/ov_data.mat): ECG, PPG and NN
% intervals of sub-047, alpha asymmetry of dataset.set
[~, ~, bbroot] = ov_dirs();
out = fullfile(ov_dirs(),'ov_data.mat');
eeglab; close
p = strsplit(path, pathsep);
old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bbroot));
if ~isempty(old), rmpath(old{:}); end
addpath(bbroot, fullfile(bbroot,'functions'));
set(groot,'DefaultFigureVisible','off');
cd(tempdir)
common = {'save',false,'gong',false,'vis_cleaning',false,'vis_outputs',false};
dpath = fullfile(bbroot,'sample_data');

% sub-047: the HEP run gives the NN intervals of the HRV spectrum (no surrogates needed)
EEG = pop_loadset('filename','sub-047_rest.set','filepath',dpath);
ecg047 = struct('data', double(EEG.data(strcmp({EEG.chanlocs.labels},'ECG'),:)), 'srate', EEG.srate);
ppg047 = struct('data', double(EEG.data(strcmp({EEG.chanlocs.labels},'PPG'),:)), 'srate', EEG.srate);
EEG = pop_select(EEG,'nochannel',{'PPG'});
H = brainbeats_process(EEG,'analysis','hep','heart_signal','ECG','heart_channels',{'ECG'}, ...
    'clean_eeg',true,'icamethod',1,'hep_surrogates',0,common{:});
hep = H.brainbeats; hep_chanlocs = H.chanlocs;
save(out,'hep','hep_chanlocs','ecg047','ppg047','-v7.3');
fprintf('HEP saved\n');

% Features on dataset.set (as 'features')
EEG = pop_loadset('filename','dataset.set','filepath',dpath);
ecgds = struct('data', double(EEG.data(strcmp({EEG.chanlocs.labels},'ECG'),:)), 'srate', EEG.srate);
EEG = pop_select(EEG,'nochannel',{'PPG'});
F = brainbeats_process(EEG,'analysis','features','heart_signal','ECG','heart_channels',{'ECG'}, ...
    'clean_eeg',true,'linenoise',50,'eeg_features',{'frequency'},common{:});
feat = F.brainbeats; feat_chanlocs = F.chanlocs;
save(out,'feat','feat_chanlocs','ecgds','-append');
fprintf('ALL DONE\n');
