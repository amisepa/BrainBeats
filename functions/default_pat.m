% DEFAULT_PAT - Default PPG pulse arrival time (PAT), used to shift the PPG
% beats back to the heartbeats for the HEP when the file has no ECG to
% measure it ('ppg_transit','auto') or the EEG cardiac field artifact is not
% clear enough ('ppg_transit','eeg').
%
% The defaults are the medians of 64 resting recordings of OpenNeuro
% ds003838 (ECG and finger PPG; R-peaks and PPG beats from GET_RR, pairs from
% ESTIMATE_PAT):
%   'valleys' (pulse onsets, default): 113 ms (IQR 100-124 ms); it was within
%             40 ms of the recording's own PAT on 95% of the recordings
%   'upslope' (steepest point of the upstroke): 252 ms (IQR 236-264 ms);
%             within 40 ms on 87%
%   'peaks'   (systolic peaks): 407 ms (IQR 384-423 ms); within 40 ms on 70%
% The PAT changes with the sensor site (ear, wrist), age, blood pressure and
% posture: when possible, measure it with an ECG on the same device and site.
%
% Usage:
%   [pat, info] = default_pat(detectMode)
%
% Input:
%   detectMode - 'valleys' (default), 'upslope' or 'peaks' (GET_RR's
%                'ppg_detect_mode')
%
% Outputs:
%   pat  - default PAT (ms)
%   info - struct: .median (ms), .method ('default'), .fiducial,
%          .source, .note (the warning text, without the reason)
%
% Copyright (C) - Cedric Cannard, 2026

function [pat, info] = default_pat(detectMode)

if nargin < 1 || isempty(detectMode), detectMode = 'valleys'; end
n = 64;   % recordings
if strcmpi(detectMode, 'peaks')
    pat = 407; fiducial = 'systolic peaks'; fit = 'within 40 ms of their own value on 70% of them';
elseif strcmpi(detectMode, 'upslope')
    pat = 252; n = 62; fiducial = 'steepest point of the pulse upstroke'; fit = 'within 40 ms of their own value on 87% of them';
else
    pat = 113; fiducial = 'pulse onsets'; fit = 'within 40 ms of their own value on 95% of them';
end
source = sprintf('median of %d resting recordings of OpenNeuro ds003838 (ECG and finger PPG, %s)', n, fiducial);
note = sprintf(['the PPG beats are shifted back by a default pulse arrival time of %d ms (%s; %s). ' ...
    'It can be wrong for another sensor site, age group or condition: set ''ppg_transit'' to the delay ' ...
    'in ms if it was measured (e.g. with an ECG on the same device and sensor site).'], pat, source, fit);
info = struct('median', pat, 'method', 'default', 'fiducial', fiducial, 'source', source, 'note', note);
