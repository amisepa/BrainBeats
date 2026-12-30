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
% continuous and cover the time that was imported: epoched data, data with a
% stretch cut out, and data where the place of the heartbeats cannot be told stop
% with an error. The latter are data with breaks (pauses) resampled in several
% steps, or resampled and their boundary events deleted, some data downsampled and
% then upsampled, and data with breaks that a first version of iEEGLAB imported
% (without EEG.ieeglab.heart.breaks) and that were resampled. Import again with the
% current iEEGLAB, and add the heart channels first (ieeglab_add_heart).
%
% A cut is recognised by its 'boundary' event and by the number of samples. In
% resampled data whose cut lost its event, a cut shorter than two samples at the new
% rate can pass, with the heartbeats off by less than one sample: the help of
% ieeglab_add_heart in iEEGLAB gives the limits.
%
% Copyright (C) - Cedric Cannard, 2026

function EEG = bb_add_heart(EEG)
if ~isstruct(EEG) || ~isfield(EEG,'ieeglab') || ~isstruct(EEG.ieeglab) || ...
        ~isfield(EEG.ieeglab,'heart') || isempty(EEG.ieeglab.heart)
    return
end
H = EEG.ieeglab.heart;
labels = cellstr(H.labels);
add = find(~ismember(lower(labels), lower({EEG.chanlocs.labels})));
if isempty(add), EEG.ieeglab = rmfield(EEG.ieeglab,'heart'); return; end    % already channels
if EEG.trials > 1
    error('BrainBeats:heart', ['The heart channels kept aside by iEEGLAB can only be added to continuous ' ...
        'data (this dataset has %d epochs).'], EEG.trials)
end
% Breaks (latency, duration): those of the data now, and those the recording had,
% noted by iEEGLAB in H.breaks (known too if the data are still whole)
B = list_breaks(EEG);
whole = EEG.srate == H.srate && EEG.pnts == size(H.data,2);    % or a cut made up by samples added in two resamplings
noted = true; breaks = zeros(0,2);
if isfield(H,'breaks'), breaks = H.breaks;
elseif whole, breaks = B;
else, noted = false;
end
% EEGLAB gives the boundary event of a cut the length of the cut as duration
own = breaks(:,2)' * EEG.srate / H.srate;
isCut = B(:,2) > 0 & ~any(abs(B(:,2) - own) <= 1e-6 * own, 2);
if any(isCut)
    c = B(find(isCut,1),:) / EEG.srate;
    error('BrainBeats:heart', ['The iEEG has a boundary event of %.4g s at %.3f s that the import did not note. EEGLAB ' ...
        'marks a cut this way, and the heartbeats after a cut would be shifted. Add the heart channels before ' ...
        'cutting (ieeglab_add_heart), or import again.'], c(2), c(1))
end
% The event of a cut may be gone: count the samples. pop_resample rounds every stretch
% between breaks up: the heart channels get the same breaks, and whole data are never
% shorter. Resampled in several steps they can be longer by a sample or two: at their
% end without breaks, but at every break otherwise, and the heartbeats would drift.
[X, at] = resample_heart(H, EEG.srate, breaks(:,1)');
extra = EEG.pnts - size(X,2);
spare = 2 * (noted && ~any([breaks(:,1); B(:,1)] > 1));
if extra < 0 || extra > spare
    error('BrainBeats:heart', ['The heartbeats could be shifted: the iEEG has %d samples, the heart channels %d at ' ...
        'the same rate. A stretch was cut out after the import, or the data were resampled in several steps or have ' ...
        'breaks (boundary events) that were deleted or not noted. Import again with the current iEEGLAB, and add the ' ...
        'heart channels (ieeglab_add_heart) before resampling or cutting.'], EEG.pnts, size(X,2))
end
% A cut over a pause of the recording takes its unknown duration (NaN)
lost = B(:,2) ~= 0 & B(:,1) > 1 & ~any(abs(B(:,1) - at) < 0.5, 2);
if any(lost)
    error('BrainBeats:heart', ['The heartbeats could be shifted: the iEEG has a break (boundary event) at %.3f s ' ...
        'that the import did not note there. Import again with the current iEEGLAB, and add the heart channels ' ...
        '(ieeglab_add_heart) before resampling or cutting.'], B(find(lost,1),1) / EEG.srate)
end
% Samples added at the breaks can make up for a cut whose event was deleted: every
% break of the recording must still be there, in its place (not in data as long as the
% recording: their events may have been replaced)
gone = ~whole & at > 1 & at <= size(X,2) & ~any(abs(B(:,1) - at) < 0.5, 1);
if any(gone)
    error('BrainBeats:heart', ['The heartbeats could be shifted: the recording has a break at %.3f s, and the iEEG no ' ...
        'boundary event there. It was deleted, or the data were resampled in several steps or cut. Import again with ' ...
        'the current iEEGLAB, and add the heart channels (ieeglab_add_heart) before resampling or cutting.'], at(find(gone,1)) / EEG.srate)
end
X(:,end+1:EEG.pnts) = repmat(X(:,end), 1, extra);
n0 = EEG.nbchan;
EEG.data(n0+(1:numel(add)),:) = cast(X(add,:), 'like', EEG.data);
for k = 1:numel(add)
    EEG.chanlocs(n0+k).labels = labels{add(k)};
    EEG.chanlocs(n0+k).type = H.types{add(k)};
end
EEG.nbchan = size(EEG.data,1);
EEG.ieeglab = rmfield(EEG.ieeglab,'heart');
EEG = eeg_checkset(EEG);
fprintf('Heart channel(s) %s kept aside by iEEGLAB added back for BrainBeats.\n', strjoin(labels(add), ', '));
end

function B = list_breaks(EEG)
% Latency and duration of the boundary events: NaN when the duration is not known
% (BrainVision), 0 for a row of events.tsv (tsv_row), which is not a cut
B = zeros(0,2);
if isempty(EEG.event), return; end
b = EEG.event(eeg_findboundaries(EEG.event));
B = zeros(numel(b),2);
for k = 1:numel(b)
    B(k,1) = b(k).latency;
    listed = isfield(b,'tsv_row') && any(isfinite(b(k).tsv_row));
    if ~listed && isfield(b,'duration') && ~isempty(b(k).duration), B(k,2) = b(k).duration; end
end
end

function [X, at] = resample_heart(H, srate, breaks)
% Heart channels at the dataset's rate, with the resampler of the contacts, and
% where the breaks fall
X = double(H.data); at = breaks;
if abs(H.srate - srate) <= 1e-6 * srate, return; end
T = eeg_emptyset();
T.data = X; T.nbchan = size(X,1); T.pnts = size(X,2); T.trials = 1; T.srate = H.srate; T.xmin = 0;
T.chanlocs = struct('labels', cellstr(H.labels));
if ~isempty(breaks), T.event = struct('type', 'boundary', 'latency', num2cell(breaks)); end
[~, T] = evalc('pop_resample(eeg_checkset(T), srate)');
X = double(T.data);
if ~isempty(breaks), at = reshape([T.event.latency], 1, []); end
end
