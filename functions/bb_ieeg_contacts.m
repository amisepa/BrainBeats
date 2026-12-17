% BB_IEEG_CONTACTS - Which channels of an intracranial dataset are contacts.
%
% Usage:
%   isContact = bb_ieeg_contacts(EEG)
%
% A channel is a contact when its type (EEG.chanlocs.type) is SEEG, ECOG,
% DBS or IEEG. A channel without a type is a contact unless its label names
% an auxiliary signal (ECG, EKG, PPG, EOG, EMG, GSR, EDA, AUX, RESP, TRIG).
% Types are used first because contact names (e.g. 'LEDA1') can contain
% those letters.
%
% Copyright (C) - Cedric Cannard, 2026

function isContact = bb_ieeg_contacts(EEG)
n = numel(EEG.chanlocs);
ty = repmat({''}, 1, n);
if isfield(EEG.chanlocs,'type')
    ty = cellfun(@(x) upper(strtrim(char(string(x)))), {EEG.chanlocs.type}, 'UniformOutput', false);
end
lab = lower({EEG.chanlocs.labels});
noType = cellfun(@isempty, ty) | strcmp(ty, 'N/A');
aux = contains(lab, {'ecg' 'ekg' 'ppg' 'eog' 'emg' 'gsr' 'eda' 'aux' 'resp' 'trig'});
isContact = ismember(ty, {'SEEG' 'ECOG' 'DBS' 'IEEG'}) | (noType & ~aux);
