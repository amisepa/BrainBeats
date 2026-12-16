function [root, valDir] = hmd_paths(needData)
% HMD_PATHS - Folders used by the HMD meditation scripts (tests/hmd_*.m and
% tests/comod_review/): the preprocessed Heartbeam meditation recordings
% (ds008836; one .set per session, ECG and RESP among the channels) and the
% results folder.
%
%   [root, valDir] = hmd_paths(needData)
%
%   root   - environment variable BB_HMD_DATA (setenv('BB_HMD_DATA', folder))
%   valDir - <BB_VALIDATION>/hmd_coupling; BB_VALIDATION defaults to the
%            BrainBeats-validation folder next to this repository
%   needData - error when BB_HMD_DATA is not set (default true); the summary
%            scripts only read valDir
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

if nargin < 1, needData = true; end
root = getenv('BB_HMD_DATA');
if needData && isempty(root)
    error('hmd_paths: set BB_HMD_DATA to the preprocessed HMD data folder: setenv(''BB_HMD_DATA'', folder).')
end
v = getenv('BB_VALIDATION');
if isempty(v)
    v = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'BrainBeats-validation');
end
valDir = fullfile(v, 'hmd_coupling');
end
