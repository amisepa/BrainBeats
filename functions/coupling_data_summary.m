% COUPLING_DATA_SUMMARY - How much data the coupling analysis used: the grid
% samples with a heart period and the band power of at least one region.
%
% Usage: [nBeats, dur, hr] = coupling_data_summary(S)
%
%   S      - output of GET_COUPLING_SERIES
%   nBeats - heartbeats ('beat' grid: the samples; 'uniform' grid: the
%            duration times the heart rate, rounded)
%   dur    - duration (s)
%   hr     - mean heart rate (bpm)
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function [nBeats, dur, hr] = coupling_data_summary(S)

T = numel(S.heart);
ok = isfinite(S.heart(:))' & any(isfinite(reshape(S.eeg, [], T)), 1);
hr = 60000/mean(S.heart(ok));
if strcmpi(S.grid, 'beat')
    nBeats = sum(ok);
    dur = sum(S.heart(ok))/1000;
else
    dur = sum(ok)/S.fs_out;
    nBeats = round(dur*hr/60);
end
end
