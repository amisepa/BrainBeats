% BB_ADD_HEART - Put back the heart channels that the iEEGLAB plugin kept aside.
%
% iEEGLAB reads the ECG and PPG channels of an intracranial recording with the
% contacts but keeps them out of the channels, in EEG.ieeglab.heart (labels,
% types, data, srate), so that its steps (bad channels, filters, common
% average, montages) never treat them as contacts. They keep the recording's
% sampling rate and are not filtered. Here they are resampled to the dataset's
% rate when it changed (with pop_resample, as the contacts were) and appended
% after the contacts with their type, so that 'heart_channels' can name them.
% EEG.ieeglab.heart is then removed, so that they are not added twice.
%
% Usage:
%   EEG = bb_add_heart(EEG)
%
% Datasets without EEG.ieeglab.heart are returned unchanged. The data must be
% continuous and cover the time that was imported (not epoched or cut).
%
% Copyright (C) - Cedric Cannard, 2026

function EEG = bb_add_heart(EEG)
if ~isstruct(EEG) || ~isfield(EEG,'ieeglab') || ~isstruct(EEG.ieeglab) || ...
        ~isfield(EEG.ieeglab,'heart') || isempty(EEG.ieeglab.heart)
    return
end
H = EEG.ieeglab.heart;
if EEG.trials > 1
    error('BrainBeats:heart', ['The heart channels kept aside by iEEGLAB can only be added to continuous ' ...
        'data (this dataset has %d epochs).'], EEG.trials)
end
X = double(H.data);
if abs(H.srate - EEG.srate) > 1e-6 * EEG.srate
    T = eeg_emptyset();
    T.data = X; T.nbchan = size(X,1); T.pnts = size(X,2); T.trials = 1; T.srate = H.srate; T.xmin = 0;
    T.chanlocs = struct('labels', cellstr(H.labels));
    [~, T] = evalc('pop_resample(eeg_checkset(T), EEG.srate)');
    X = double(T.data); clear T
end
d = size(X,2) - EEG.pnts;
if abs(d) > max(2, ceil(1e-4 * EEG.pnts))
    error('BrainBeats:heart', ['The heart channels cover %.3f s and the iEEG %.3f s: the data were cut after ' ...
        'the import. Keep the whole imported time, or add the heart channels before cutting (ieeglab_add_heart).'], ...
        size(X,2)/EEG.srate, EEG.pnts/EEG.srate)
end
if d > 0
    X = X(:,1:EEG.pnts);
elseif d < 0
    X(:,end+1:EEG.pnts) = repmat(X(:,end), 1, -d);
end
labels = cellstr(H.labels);
add = find(~ismember(lower(labels), lower({EEG.chanlocs.labels})));
n0 = EEG.nbchan;
EEG.data(n0+(1:numel(add)),:) = cast(X(add,:), 'like', EEG.data);
for k = 1:numel(add)
    EEG.chanlocs(n0+k).labels = labels{add(k)};
    EEG.chanlocs(n0+k).type = H.types{add(k)};
end
EEG.nbchan = size(EEG.data,1);
EEG.ieeglab = rmfield(EEG.ieeglab,'heart');
EEG = eeg_checkset(EEG);
if ~isempty(add)
    fprintf('Heart channel(s) %s kept aside by iEEGLAB added back for BrainBeats.\n', strjoin(labels(add), ', '));
end
