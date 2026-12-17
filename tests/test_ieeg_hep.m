function test_ieeg_hep
% TEST_IEEG_HEP - HEP on intracranial EEG (datatype 'ieeg', automatic).
%
% The ECG of the sample dataset with 12 simulated sEEG contacts on two leads
% (LA1-LA6, LEDA1-LEDA6: 'EDA' in a contact name must not make it an
% auxiliary channel), 1/f-like noise (AR(1), 10 uV), a heartbeat-locked
% response (4 uV, Gaussian at 300 ms, SD 40 ms) planted in LA3 and LA4, plus
% a scalp channel (type EEG) and a trigger channel (type TRIG) that must be
% left out. Checks:
%   1. the dataset is detected as iEEG (channel types), and 'clean_eeg'
%      (scalp cleaning) and 'hep_level','ics' are refused;
%   2. the output holds the 12 contacts, and the contact of the plots is a
%      planted one (no frontocentral ROI);
%   3. the surrogate control (max statistic, family-wise over contacts and
%      latencies) finds the planted response in LA3 and LA4 at 200-400 ms,
%      and nothing in the 10 noise-only contacts;
%   4. the figures: contacts x latencies image (12 rows), the single
%      heartbeats, the QRS map as one value per contact (no scalp map).
% Errors on the first failed check.
%
% Usage:
%   test_ieeg_hep          % in MATLAB, EEGLAB on the path
%
% Copyright (C) - Cedric Cannard, 2026

bb = fileparts(fileparts(mfilename('fullpath')));
if ~exist('pop_loadset','file'), eeglab; close; end
p = strsplit(path, pathsep);
old = p(contains(p,'BrainBeats','IgnoreCase',true) & ~startsWith(p,bb));
if ~isempty(old), rmpath(old{:}); end
addpath(bb, fullfile(bb,'functions'));

vis = get(groot,'DefaultFigureVisible');
set(groot,'DefaultFigureVisible','off');
cleanup = onCleanup(@() set(groot,'DefaultFigureVisible',vis));
close all force

% Real ECG and its R-peaks; simulated contacts
S = pop_loadset('filename','dataset.set','filepath',fullfile(bb,'sample_data'));
ecg = double(S.data(strcmpi({S.chanlocs.labels},'ECG'),:));
fs = S.srate; n = S.pnts;
[~, ~, rp] = get_RR(ecg, S.times, struct('fs',fs,'heart_signal','ecg'));
rs = RandStream('twister','Seed',7);
labels = [compose('LA%d',1:6) compose('LEDA%d',1:6)];
X = zeros(numel(labels), n);
for c = 1:numel(labels)
    e = randn(rs, 1, n);
    X(c,:) = filter(1, [1 -0.95], e);
    X(c,:) = 10 * X(c,:) / std(X(c,:));
end
t = (0:round(0.6*fs)) / fs;
resp = 4 * exp(-(t - 0.3).^2 / (2*0.04^2));
for b = rp(:)'
    i = b + (0:numel(t)-1);
    if i(end) <= n, X(3:4, i) = X(3:4, i) + resp; end
end
X = filtfilt_hp(X, fs);
EEG = eeg_emptyset;
EEG.data = single([X; randn(rs,1,n); zeros(1,n); ecg]);
EEG.srate = fs; EEG.nbchan = size(EEG.data,1); EEG.pnts = n; EEG.trials = 1; EEG.xmin = 0;
types = [repmat({'SEEG'},1,numel(labels)) {'EEG' 'TRIG' 'ECG'}];
labs = [labels {'Cz' 'TRIG1' 'ECG'}];
for c = 1:EEG.nbchan
    EEG.chanlocs(c).labels = labs{c}; EEG.chanlocs(c).type = types{c};
end
EEG.setname = 'test_ieeg_hep';
EEG = eeg_checkset(EEG);

% 1. detection and refusals
assert(bb_is_ieeg(EEG) && ~bb_is_ieeg(EEG,'eeg'), 'iEEG not detected from the channel types')
args = {'analysis','hep','heart_signal','ecg','heart_channels',{'ECG'},'vis_cleaning',false, ...
    'vis_outputs',false,'save',false,'gong',false};
for bad = {{'clean_eeg',true} {'clean_eeg',false,'hep_level','ics'}}
    try
        brainbeats_process(EEG, args{:}, bad{1}{:});
        error('test:noRefusal', 'Not refused on iEEG: ''%s''', bad{1}{end-1})
    catch ME
        assert(~strcmp(ME.identifier,'test:noRefusal'), '%s', ME.message)
    end
end
fprintf('OK: iEEG detected; clean_eeg and hep_level ics refused\n')

% 2-4. HEP with surrogates and the figures
args{find(strcmp(args,'vis_outputs'))+1} = true;
HEP = brainbeats_process(EEG, args{:}, 'clean_eeg',false, 'hep_surrogates',100);
assert(isequal({HEP.chanlocs.labels}, labels), 'Output channels are not the 12 contacts: %s', strjoin({HEP.chanlocs.labels}, ' '))
roi = HEP.brainbeats.preprocessings.hep_roi;
assert(any(strcmp(roi, {'LA3' 'LA4'})), 'Contact of the plots %s is not a planted one', strjoin(roi))
fprintf('OK: 12 contacts kept (Cz, TRIG1 left out), plots on %s\n', roi{1})
w = HEP.brainbeats.preprocessings.hep_winsor;
assert(w.k == 10 && numel(w.clipped) == 12, 'iEEG data not winsorized at the default 10 robust SD')

sig = HEP.brainbeats.surrogate.hep.p_tmax < .05;
win = HEP.times >= 200 & HEP.times <= 400;
assert(all(any(sig(3:4, win), 2)), 'Planted response not found in LA3/LA4')
noise = setdiff(1:12, 3:4);
assert(~any(sig(noise,:), 'all'), 'Family-wise points in noise-only contacts: %s', strjoin(labels(noise(any(sig(noise,:),2))), ' '))
fprintf('OK: planted response found in LA3 and LA4 (%d and %d points), none in the 10 noise contacts\n', sum(sig(3,:)), sum(sig(4,:)))

f = findall(0,'type','figure','Name','HEP');
assert(isscalar(f), 'No ''HEP'' figure')
sz = arrayfun(@(h) size(get(h,'CData')), findall(f,'type','image'), 'UniformOutput', false);
assert(any(cellfun(@(s) isequal(s, [12 HEP.pnts]), sz)), 'No contacts x latencies image (12 rows) in the ''HEP'' figure')
assert(any(cellfun(@(s) s(2) == HEP.pnts && s(1) > 1 && s(1) <= HEP.trials, sz)), 'No image of the single heartbeats')
f = findall(0,'type','figure','Name','QRS map (cardiac field artifact)');
assert(isscalar(f) && ~isempty(findall(f,'type','stem')), 'QRS map is not drawn per contact')
assert(isempty(findall(0,'type','figure','Name','Heartbeat-evoked potentials (HEP) - all electrodes')), 'Scalp maps drawn for iEEG')
fprintf('OK: figures (contacts x latencies, single heartbeats, QRS value per contact)\n')
close all force
disp('All iEEG HEP checks passed')


function Y = filtfilt_hp(X, fs)
% 0.5-Hz high-pass (BrainBeats refuses unfiltered data for HEP without cleaning)
[b, a] = butter(2, 0.5/(fs/2), 'high');
Y = filtfilt(b, a, X')';
