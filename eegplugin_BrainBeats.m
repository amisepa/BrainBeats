% EEGPLUGIN_BRAINBEATS - EEGLAB plugin entry point for BrainBeats.
%
% Adds the plugin folders to the MATLAB path and a 'BrainBeats' entry in the
% EEGLAB menu bar, which opens the BrainBeats window (POP_BRAINBEATS).
% Called by EEGLAB at startup.
%
% Usage:
%   vers = eegplugin_BrainBeats(fig, try_strings, catch_strings);
%   vers = eegplugin_BrainBeats;     % version only
%
% Inputs:
%   fig           - EEGLAB main figure handle
%   try_strings   - EEGLAB try strings for menu callbacks
%   catch_strings - EEGLAB catch strings for menu callbacks
%
% Output:
%   vers          - plugin version (string)
%
% Copyright (C) - Cedric Cannard, 2023
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 3 of the License, or
% (at your option) any later version (see LICENSE).
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program.  If not, see <https://www.gnu.org/licenses/>.

function vers = eegplugin_BrainBeats(fig,try_strings,catch_strings)

% Plugin version (no arguments: just return it)
vers = '1.7.1';
if nargin < 3, return; end

% Add paths to subfolders
p = fileparts(which('eegplugin_BrainBeats.m'));
addpath(p);
addpath(fullfile(p,'functions'))
addpath(fullfile(p,'sample_data'))

% One 'BrainBeats' entry in the EEGLAB menu bar: it opens the BrainBeats
% window (a dataset can also be loaded from there), runs the analysis on the
% dataset, and stores the command in the EEGLAB history. Enabled with an
% epoched dataset too (the HEP output is one): the window then asks for a
% continuous dataset, which can be loaded from it
uimenu(fig, 'Label', 'BrainBeats', 'Tag', 'brainbeats', ...
    'userdata', 'startup:on;continuous:on;epoch:on;study:off;erpset:off', ...
    'CallBack', [try_strings.no_check '[EEG, LASTCOM] = pop_brainbeats(EEG);' catch_strings.new_and_hist]);
