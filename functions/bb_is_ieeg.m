% BB_IS_IEEG - Whether a dataset holds intracranial EEG (sEEG, ECoG, DBS).
%
% Usage:
%   tf = bb_is_ieeg(EEG)
%   tf = bb_is_ieeg(EEG, datatype)
%
% Inputs:
%   EEG      - EEGLAB dataset
%   datatype - 'auto' (default), 'eeg' or 'ieeg'. 'eeg' and 'ieeg' decide;
%              'auto' calls a dataset iEEG when the iEEGLAB plugin prepared
%              it (EEG.ieeglab) or when at least half of its channels are
%              typed SEEG, ECOG, DBS or IEEG (EEG.chanlocs.type, as the BIDS
%              channels.tsv), the rule of iEEGLAB's ieeglab_is_ieeg.
%
% Output:
%   tf       - true for iEEG
%
% Copyright (C) - Cedric Cannard, 2026

function tf = bb_is_ieeg(EEG, datatype)
if nargin < 2 || isempty(datatype), datatype = 'auto'; end
switch lower(char(datatype))
    case 'ieeg', tf = true; return
    case 'eeg',  tf = false; return
    case 'auto'
    otherwise
        error('BrainBeats:input', "'datatype' must be 'auto', 'eeg' or 'ieeg'.")
end
tf = false;
if isfield(EEG,'ieeglab') && ~isempty(EEG.ieeglab)
    tf = true; return
end
if isfield(EEG,'chanlocs') && ~isempty(EEG.chanlocs) && isfield(EEG.chanlocs,'type')
    ty = cellfun(@(x) upper(strtrim(char(string(x)))), {EEG.chanlocs.type}, 'UniformOutput', false);
    tf = mean(ismember(ty, {'SEEG' 'ECOG' 'DBS' 'IEEG'})) >= 0.5;
end
