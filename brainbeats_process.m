% BRAINBEATS_PROCESS - Process an EEGLAB dataset containing EEG and
% cardiovascular (ECG or PPG) signals recorded simultaneously.
%
% Usage:
%   [EEG, com] = brainbeats_process(EEG);                 % GUI (also: EEGLAB menu 'BrainBeats')
%   [EEG, com] = brainbeats_process(EEG, 'key', val, ...) % command line
%
% Main inputs:
%   'analysis'       - 'hep'       heartbeat-evoked potentials and oscillations
%                      'features'  EEG and HRV features
%                      'coupling'  brain-heart coupling between EEG band power
%                                  and heart rate variability ('coherence' is
%                                  accepted as an alias; see COMPUTE_COUPLING)
%   'heart_signal'   - 'ecg', 'ppg', 'rr' (beat times detected elsewhere), or
%                      'off' (EEG features only)
%   'heart_channels' - cell array of heart channel labels, e.g. {'ECG'}. With
%                      several channels, the one with the fewest abnormal
%                      heartbeats (then the best SQI) is used.
%   'beat_latencies' - ('rr' only) beat times in s from the start of the data.
%                      Peak detection, SQI and RR cleaning are skipped.
%   'clean_eeg'      - preprocess the EEG (default false): FIR filter (0.5-30 Hz
%                      for 'hep', 1-40 Hz otherwise),
%                      re-reference, remove and
%                      interpolate bad channels, remove bad epochs ('hep') or
%                      segments with ASR, then remove artifactual ICA components
%                      with ICLabel (or GEDAI instead, see 'clean_method').
%                      'hep' without it: the EEG must be high-pass filtered
%                      already (the HEP is not baseline-corrected), else an
%                      error.
%   'vis_cleaning'   - plot the preprocessing steps (default true)
%   'vis_outputs'    - plot the outputs (default true)
%   'save'           - save the output dataset next to the input file, and the
%                      features in a .mat file (default true)
%   'parpool'        - parallel computing for the EEG features and GEDAI
%                      (default false)
%   'gpu'            - GPU computing for the EEG features and cleaning
%                      (default false)
%   'gong'           - play a sound when done (default true)
%   'datatype'       - 'auto' (default), 'eeg' or 'ieeg'. Intracranial EEG
%                      (sEEG, ECoG; 'auto': a dataset from the iEEGLAB plugin,
%                      or at least half of the channels typed SEEG, ECOG or
%                      DBS) is analysed contact by contact, 'hep' only, on
%                      data preprocessed beforehand ('clean_eeg' off: bad
%                      contacts, line noise, 0.5-Hz high-pass and a bipolar or
%                      Laplacian montage, e.g. with iEEGLAB). Channels whose
%                      type is not a contact type are left out. No scalp ROI
%                      or maps: the HEP of all contacts against the surrogates
%                      (contacts x latencies), the contacts given in 'hep_roi'
%                      or else the contact with the strongest HEP for the
%                      single-contact plots (display only: the surrogate test
%                      is family-wise over all contacts).
%   Sampling rate: at most 1024 Hz, 512 Hz recommended (higher rates only cost
%   memory and time). Above 1024 Hz the command line stops with an error
%   (EEG = pop_resample(EEG, 512) first); above 512 Hz it warns. The GUI asks.
%
% Heart options:
%   'ppg_detect_mode' - 'upslope' (steepest point of each pulse's rise,
%                       default for HRV and coupling: intervals closest to the
%                       ECG's, see GET_RR), 'valleys' (pulse-wave onsets,
%                       default for the HEP) or 'peaks'
%                      (systolic peaks). An inverted PPG (light intensity, as
%                      most raw device outputs) is detected and flipped first
%                      ('ppg_polarity' to force it). PPG pulses are detected
%                      with a prominence relative to the local pulse amplitude,
%                      and their quality is scored on the filtered PPG (bad =
%                      beats of unacceptable quality, Li & Clifford, 2012).
%   'ecg_peakthresh', 'ecg_refperiod', 'ecg_searchback', 'ecg_bandpass',
%   'ecg_polarity', 'ecg_adaptive_pol', 'ppg_bandpass', 'ppg_height_method',
%   'ppg_polarity'   - see GET_RR
%   'keep_heart'     - keep the heart channel in the output (default false),
%                      filtered like the EEG (HEP epochs)
%   RR artifacts are corrected by CLEAN_RR (implausible beats removed, missing
%   beats inserted in gaps, ectopic beats replaced).
%   'ectopic_rule'   - 'adaptive' (default: Lipponen & Tarvainen, 2019,
%                      thresholds scaled to the recording's beat-to-beat
%                      variability), 'ratio' (fixed 20% rule of v1.6) or 'none'.
%                      A warning flags heart rhythms the cleaning cannot fix:
%                      frequent ectopic beats or atrial fibrillation
%                      (RR_ALTERNATION above 10%).
%   For ECG, RPEAK_QA reports beats detected on the wrong wave (e.g. T-wave).
%
% HEP options ('hep'):
%   'hep_window'       - epoch window [start end] in ms (default [-300 600]), or
%                        'adaptive': the end is set from this recording's heart
%                        rate (within-subject analyses; see RUN_HEP). Heartbeats
%                        followed by the next one before the end + 50 ms are
%                        rejected.
%   'ppg_transit'      - (PPG) pulse arrival time (PAT), to shift the PPG beats
%                        back to the heartbeats; applied only when chosen.
%                        'off' (default for the HEP): no shift, the HEP is
%                        time-locked to the pulses (with a warning). The
%                        coupling uses 'default' unless set. 'auto': measured from an
%                        ECG channel of the file (ESTIMATE_PAT; stops without
%                        one), or the label of the ECG channel to use. A delay
%                        in ms (e.g. measured with an ECG on the same device
%                        and sensor site). 'default': DEFAULT_PAT, 113 ms to
%                        the pulse onsets, 252 ms to the upslopes or 407 ms to
%                        the systolic peaks (medians of the ds003838 recordings
%                        at the finger).
%                        'eeg': estimated from the cardiac field artifact of
%                        the EEG (ESTIMATE_PAT_EEG: check its figure; on 6 test
%                        subjects it was right on 3, wrong on 1 and not clear
%                        enough on 2; stops when not clear).
%   'hep_baseline_win' - window in ms of each heartbeat's exported baseline
%                        voltage (default [-150 -50], which ends before the QRS
%                        onset). The HEP is not baseline-corrected (Steinfath et
%                        al., 2026); the baselines are for a regression-based
%                        correction in the group-level model (Alday, 2019).
%                        ('hep_baseline' was removed in v1.7.)
%   'hep_roi'          - channel labels of the ROI of the time-frequency
%                        measures and plots (default frontocentral: F1-F4, Fz,
%                        FC1-FC4, FCz, C1-C4, Cz; those present are used)
%   'hep_level'        - where the HEP, HRSP and HRPC (and surrogate control)
%                        are computed: 'channels' (default: all channels, in
%                        EEG.brainbeats.hrsp and .surrogate, and the ROI of the
%                        plots, .roi), 'ics' (all independent components, in
%                        EEG.brainbeats.ics with their maps and ICLabel classes;
%                        no IC is selected) or 'both'. The HEP epochs of all
%                        channels are the output dataset in every case.
%   'hep_tf_freqs'     - frequency range in Hz (default [4 30]) of the HRSP
%                        (heartbeat-related spectral perturbations) and HRPC
%                        (heartbeat-related phase consistency: pairwise phase
%                        consistency across heartbeats); see COMPUTE_HEP_TF
%   'hep_surrogates'   - number of surrogate heartbeat trains to test the
%                        heartbeat locking of the HEP, HRSP and HRPC, e.g. 100
%                        (default 0 = none; 100 in the GUI). Results in
%                        EEG.brainbeats.surrogate (HEP, all channels) and
%                        EEG.brainbeats.roi or .ics (ROI/IC HEP, HRSP, HRPC).
%                        One surrogate beat at a random position in each
%                        inter-beat interval, so at random cardiac phases
%                        ('hep_surrogate_mode','rigid' was removed in v1.7).
%   'hep_surr_stat'    - points of the HEP, HRSP and HRPC shown as different
%                        from the surrogates (p < .05): 'tmax' (default: max
%                        statistic, family-wise over all points), 'tfce'
%                        (threshold-free cluster enhancement along time,
%                        family-wise; slower, computed only when chosen) or
%                        'fdr' (per point, FDR-corrected). tmax and FDR are
%                        always stored. The HEP uses at least 1000
%                        surrogates (HRSP and HRPC: 'hep_surrogates').
%   'hep_tf_power'     - HRSP plotted: 'induced' (default: the HEP, cardiac field
%                        artifact included, subtracted from each heartbeat
%                        before the power is taken; Cohen & Donner, 2013) or
%                        'total'. Both are stored (.hrsp, .hrsp_induced).
%   'hep_cfa'          - QRS map of the cardiac field artifact and whether it
%                        changed during the recording (default true; CFA_MAP):
%                        EEG.brainbeats.cfa, with notes on how to use it; with
%                        'save', also <file>_HEP_CFA.png and _HEP_CFA.txt.
%   'hep_winsor'       - each channel's continuous data winsorized at this many
%                        robust SDs (median +/- k x 1.4826 x MAD) before the HEP,
%                        HRSP, HRPC and surrogates are computed, the same for
%                        real and surrogate heartbeats (default 10 for
%                        intracranial EEG, whose interictal discharges make the
%                        surrogate HEPs heavy-tailed and the max statistic blind;
%                        0 = off, the default for scalp EEG). The HEP epochs of
%                        the output are not winsorized.
%   'hep_phase_power'  - phase reset or added evoked response? For each
%                        contact, phase locking (HRPC) against the total,
%                        evoked and non-locked power, against the surrogates
%                        (Park et al., 2018; BB_PHASE_POWER): one figure and a
%                        short report (EEG.brainbeats.phase_power; with 'save',
%                        <file>_HEP_phase_power.png and .txt). Default true for
%                        intracranial EEG with 'hep_surrogates' > 0, false for
%                        scalp EEG (its cardiac field artifact is additive).
%   'hep_pp_band'      - its band, [low high) Hz (default [4 8]: theta, where
%                        Park et al. found the phase locking; below 4 Hz is the
%                        pulse artifact).
%   'hep_pp_window'    - its window after the R-peak, ms (default [100 300]).
%   Each heartbeat's baseline voltage ('hep_baseline_win') and band power
%   before the QRS are stored in EEG.brainbeats.prestim (and, with 'save', the
%   ROI values in <file>_HEP_beats.csv), for group-level covariates or
%   single-trial models.
%
% EEG preprocessing options (with 'clean_eeg'):
%   'clean_method'   - 'asr_ica' (default: bad epochs ('hep') or ASR, then ICA +
%                      ICLabel) or 'gedai' (GEDAI plugin, installed if missing;
%                      Ros et al., 2025): removes artifacts from the continuous
%                      data without ICA
%   'ref'            - 'average' (default), 'infinity' (REST), 'csd' (surface
%                      Laplacian, applied after artifact removal; channels must
%                      have 10-05 labels) or 'off'
%   'highpass' (default 0.5 Hz for 'hep', 1 Hz otherwise; ICA is fitted on a
%   1-Hz high-passed copy), 'lowpass' (Hz), 'filttype' ('noncausal' default,
%   or 'causal'), 'linenoise' (50 or 60 Hz),
%   'ica_asr', 'ica_lowpass' ('hep': the copy the ICA is fitted on is
%   continuous, cleaned with ASR at 'ica_asr' SD, default 80, 0 = off, and
%   low-passed at 'ica_lowpass' Hz, default 0 = none, line noise notched;
%   ICLabel runs on it), 'ica_epochs' (true: epoch that copy like the HEP
%   data), 'ica_srate' (resample it),
%   'flatline', 'corrThresh', 'maxBad', 'asr_cutoff', 'detectMethod'
%   (bad epochs: 'grubbs' default, 'median', 'mean'), 'icamethod' or
%   'ica_method' (1 = Picard, fast; 2 = Infomax, default; 3 = Infomax with
%   lrate 1e-5, slow but replicable). See CLEAN_EEG.
%
% Features options ('features'):
%   'hrv_features'   - any of {'time' 'frequency' 'nonlinear'} (default all), or 'off'
%   'hrv_spec'       - 'LombScargle' (default, ms^2), 'LombScargle_norm', 'welch', 'fft'
%   'hrv_norm', 'hrv_overlap', 'prsa_thresh' - see GET_HRV_FEATURES
%   'eeg'            - 'off' to turn off all EEG operations
%   'eeg_features'   - any of {'time' 'frequency' 'nonlinear'} (default all), or 'off'
%   'eeg_frange', 'eeg_wintype', 'eeg_winlen', 'eeg_winoverlap', 'eeg_norm',
%   'eeg_freqbounds' ('conventional' default, or 'individualized': alpha set
%   from the individual alpha peak), 'asy_norm' - see GET_EEG_FEATURES
%   Nonlinear HRV and EEG features: fuzzy entropy and fractal dimension come
%   from the ASCENT plugin (2.1 or later, installed if missing; NaN without
%   it). Fuzzy entropy is higher than with BrainBeats 1.6 and earlier (see
%   BB_FUZZY_FRACTAL): do not pool it with older results.
%
% Brain-heart coupling options ('coupling'; ECG, PPG or beat times):
%   Strength: comodulation coherence (COMPUTE_COMOD). For each channel and
%   carrier frequency (2-28 Hz), the slow fluctuations of EEG power against
%   those of the heart period, per modulation frequency: coherence, partial
%   coherence given respiration, and the lag (s) between them, against
%   circular shifts (EEG.brainbeats.coupling.comod, with a table).
%   VIEW_COUPLING shows these results in an interactive window, with buttons
%   to switch between coherence, partial coherence, total and direct
%   Granger causality, transfer entropy and respiration (opened with
%   'vis_outputs', saved as _coupling_view.html with 'save').
%   Direction: one sample per heartbeat (the NN interval, the mean power of
%   each EEG band per region and of respiration over that interval); EEG
%   bands and heart modelled together with respiration as an exogenous
%   input (VARX, lag orders by BIC per equation): conditional and pairwise
%   Granger causality (time domain, LF and HF), Gaussian-copula transfer
%   entropy, time-reversed GC, and respiration -> heart and -> band
%   (EEG.brainbeats.coupling.table). See COMPUTE_COUPLING and
%   GET_COUPLING_SERIES.
%   'coupling_resp'    - respiration: the label of a respiration channel,
%                        'ecg' (ECG-derived, from the R-S amplitude of each
%                        QRS), 'ppg' (PPG-derived, from the pulse foot and
%                        amplitude), 'none', several of these in a cell
%                        array (all enter the model), or 'auto' (default: a
%                        channel labelled resp/rsp/breath if any, else 'ecg'
%                        with an ECG, else 'ppg' with a PPG). Without
%                        respiration, HF coupling may be the respiratory
%                        drive of both heart and EEG.
%   'coupling_vascular' - PPG series modelled with the heart period: 'pat'
%                        (pulse arrival time from the R-peak; ECG + PPG),
%                        'pamp' (pulse amplitude), {'pat' 'pamp'}, or {}
%                        (default)
%   'coupling_ppg'     - label of the PPG channel used next to an ECG for
%                        'ppg' respiration or vascular series (default 'auto')
%   'coupling_regions' - 'auto' (default: frontal, central, temporal,
%                        posterior), 'all', 'channels', or {name, {labels}; ...}
%   'coupling_bands'   - band limits in Hz (default [1 4; 4 8; 8 13; 13 30])
%   'coupling_cfa'     - cardiac field artifact, removed before the band power
%                        so that power does not follow the number of beats:
%                        'evoked' (default: the heartbeat-locked average EEG,
%                        i.e. cardiac field and HEP, subtracted), 'ssp' (its
%                        first 2 topographies projected out), 'both', 'none'
%   'coupling_grid'    - 'beat' (default: one sample per heartbeat) or
%                        'uniform' (a grid at 'coupling_fs' Hz, default 2; the
%                        NN series is then interpolated)
%   'coupling_window'  - analysis window in s (default 300)
%   'coupling_maxlag'  - longest lag for the model order in s (default 5)
%   'coupling_nboot'   - bootstrap samples of the conditional GC tests
%                        (default 200; 0 = F-tests only)
%   'coupling_comod'   - comodulation coherence (default true)
%   'coupling_comod_nnull' - its circular shifts (default 500)
%   'coupling_comod_seglen' - its segment length in s, or 'auto' (default:
%                        60 s, 30 s when the data give fewer than 20 segments)
%
% Heart components:
%   'heart_removal'  - ('hep' with 'clean_eeg') 'none' (default and
%                      recommended: see the README), 'ica' (heart components
%                      found by ICLabel, 'conf_thresh'), 'ica_ecg' (components
%                      whose time course correlates with the ECG, |r| >=
%                      'ecg_corr', default .6), 'ica_caracas' (cardiac
%                      components found by CARACAS, Champetier et al., in the
%                      SASICA plugin; no ECG needed), 'ecg_regression' (ECG shifted
%                      by -20 to +20 ms regressed out of each channel, see
%                      REMOVE_HEART_REGRESSION) or 'ssp' (signal-space
%                      projection of the 'ssp_n' first topographies of the
%                      heartbeat-locked average, default 2, see
%                      REMOVE_HEART_SSP). The last three need an ECG.
%   'conf_thresh'    - minimum ICLabel heart probability to remove a component
%                      (default 0.75)
%
% Outputs:
%   EEG - processed dataset. EEG.brainbeats holds the parameters used
%         (.parameters), the preprocessing outputs (.preprocessings, e.g. NN
%         intervals, SQI, removed channels, beats, components, PPG transit),
%         and the features (.features), coupling (.coupling), or for HEP the
%         ROI and IC results (.roi / .ics), HRSP/HRPC of all channels (.hrsp),
%         surrogate control (.surrogate), QRS map (.cfa) and pre-R-peak
%         values of each heartbeat (.prestim).
%   com - command line reproducing the call (EEGLAB history)
%
% Examples:
%   EEG = brainbeats_process(EEG, 'analysis','hep', 'heart_signal','ecg', ...
%       'heart_channels',{'ECG'}, 'clean_eeg',true, 'hep_surrogates',100);
%   EEG = brainbeats_process(EEG, 'analysis','hep', 'heart_signal','ppg', ...
%       'heart_channels',{'PPG'}, 'clean_eeg',true, 'hep_level','both');
%   EEG = brainbeats_process(EEG, 'analysis','coupling', 'heart_signal','ecg', ...
%       'heart_channels',{'ECG'}, 'clean_eeg',true, 'coupling_resp','RESP');
%
% See brainbeats_tutorial.m for more examples.
%
% Reference:
%   Cannard, C., Wahbeh, H., & Delorme, A. (2024). BrainBeats as an
%   Open-Source EEGLAB Plugin to Jointly Analyze EEG and Cardiovascular
%   Signals. Journal of Visualized Experiments, (206).
%
% Copyright (C) - Cedric Cannard, 2023

function [EEG, com] = brainbeats_process(EEG, varargin)

Features = [];
com = '';

% Basic checks on inputs
if nargin < 1
    help brainbeats_process; return;
end

% Add path to subfunctions
mainpath = fileparts(which('eegplugin_BrainBeats.m'));
addpath(fullfile(mainpath, 'functions'));

% iEEG prepared with iEEGLAB: its ECG/PPG channels, kept aside, come back
EEG = bb_add_heart(EEG);

% GUI: parameters (a dataset can be loaded from the main window)
if nargin == 1
    [params, abort, EEG] = getparams_gui(EEG);
    if abort
        disp('Aborted.'); return
    end
end

% Basic checks on EEG data (failures: an error on the command line, a dialog
% in the GUI)
isCmd = nargin > 1;
if isempty(EEG) || isempty(EEG.data)
    bb_fail(isCmd, 'Empty EEG dataset: load a dataset with EEG and ECG/PPG channels first.');
    return
end
if isempty(EEG.chanlocs(1).labels)
    bb_fail(isCmd, 'No channel labels.');
    return
end

% Command line parameters
if nargin > 1
    params = getparams_cmd(varargin{:});
end

% Routine checks, defaults, plugin installs, parallel pool
[EEG, params, err] = run_checks(EEG,params,isCmd);
if err, return; end  % errordlg does not stop execution
params.version = eegplugin_BrainBeats;

% Separate the heart channels (CARDIO) from the EEG
if strcmpi(params.heart_signal, 'rr')
    CARDIO = [];  % no heart channel when using pre-detected beats
else
    CARDIO = pop_select(EEG,'channel',params.heart_channels);
    EEG = pop_select(EEG,'nochannel',params.heart_channels);
end

% ECG channel used to estimate the PPG pulse arrival time ('ppg_transit'):
% the one named, or with 'auto' an ECG channel of the file if there is one
ECGREF = [];
if isfield(params,'ppg_transit') && (ischar(params.ppg_transit) || isstring(params.ppg_transit))
    params.ppg_transit = char(params.ppg_transit);
    labels = {EEG.chanlocs.labels};
    if strcmpi(params.ppg_transit, 'auto')
        ecgLabel = labels(contains(lower(labels), {'ecg' 'ekg'}));
    elseif any(strcmpi(params.ppg_transit, {'eeg' 'off' 'default'}))
        ecgLabel = {};
    else
        ecgLabel = labels(strcmpi(labels, params.ppg_transit));
        if isempty(ecgLabel)
            error("ECG channel '%s' ('ppg_transit') not found.", params.ppg_transit)
        end
    end
    if ~isempty(ecgLabel)
        ECGREF = pop_select(EEG,'channel',ecgLabel(1));
        EEG = pop_select(EEG,'nochannel',ecgLabel);
    end
end

% Respiration channel and PPG of the coupling analysis ('coupling_resp',
% 'coupling_vascular', 'coupling_ppg')
RESP = []; PPGCH = [];
if strcmp(params.analysis,'coupling')
    labels = {EEG.chanlocs.labels};
    rc = cellstr(params.coupling_resp);
    if isequal(lower(rc), {'auto'})
        hit = labels(contains(lower(labels), {'resp' 'rsp' 'breath'}));
        if ~isempty(hit)
            rc = hit(1);
        elseif strcmpi(params.heart_signal, 'ecg')
            rc = {'ecg'};
        elseif strcmpi(params.heart_signal, 'ppg')
            rc = {'ppg'};
        else
            rc = {'none'};
        end
    end
    if any(strcmpi(rc, 'ecg')) && ~strcmpi(params.heart_signal, 'ecg')
        error("'coupling_resp','ecg' needs an ECG ('heart_signal','ecg'): give a respiration channel, 'ppg' or 'none'.")
    end
    src = {};
    for k = 1:numel(rc)
        if any(strcmpi(rc{k}, {'ecg' 'ppg' 'none'}))
            src{end+1} = lower(rc{k}); %#ok<AGROW>
            continue
        end
        idx = find(strcmpi(labels, rc{k}));
        if isempty(idx)
            error("Respiration channel '%s' ('coupling_resp') not found.", rc{k})
        end
        fprintf('Respiration channel: %s \n', labels{idx(1)});
        RESP = pop_select(EEG, 'channel', idx(1));
        EEG = pop_select(EEG, 'nochannel', idx(1));
        labels = {EEG.chanlocs.labels};
        src{end+1} = 'channel'; %#ok<AGROW>
    end
    params.coupling_resp_source = src;   % 'channel', 'ecg', 'ppg', 'none'

    % PPG for PPG-derived respiration or vascular series, with an ECG
    needPPG = any(strcmp(src, 'ppg')) || ~isempty(params.coupling_vascular);
    if needPPG && strcmpi(params.heart_signal, 'ecg')
        if strcmpi(params.coupling_ppg, 'auto')
            idx = find(contains(lower(labels), {'ppg' 'pleth'}), 1);
        else
            idx = find(strcmpi(labels, params.coupling_ppg), 1);
        end
        if isempty(idx)
            error("No PPG channel found for 'coupling_resp','ppg' or 'coupling_vascular': set 'coupling_ppg' to its label.")
        end
        fprintf('PPG channel for the coupling analysis: %s \n', labels{idx});
        PPGCH = pop_select(EEG, 'channel', idx);
        EEG = pop_select(EEG, 'nochannel', idx);
    end
    if any(strcmp(params.coupling_vascular, 'pat')) && ~strcmpi(params.heart_signal, 'ecg')
        error("'coupling_vascular','pat' (pulse arrival time) needs an ECG ('heart_signal','ecg') and a PPG.")
    end
end

% Other auxiliary channels would bias EEG preprocessing and features
% (detection based on channel labels only)
idx = contains(lower({EEG.chanlocs.labels}), {'ecg' 'ekg' 'ppg' 'aux' 'gsr' 'eda' 'eog' 'emg'});
if params.ieeg
    % intracranial: by channel type, no question (the types say what each
    % channel is; scalp EEG recorded with the contacts goes too)
    idx = ~bb_ieeg_contacts(EEG);
    if any(idx)
        fprintf('Intracranial EEG: leaving out the channels that are not contacts (by type): %s\n', strjoin({EEG.chanlocs(idx).labels}));
        EEG = pop_select(EEG,'nochannel',find(idx));
    end
    idx = false;
end
if any(idx)
    auxChan = strjoin({EEG.chanlocs(idx).labels});
    opts.Interpreter = 'tex';
    opts.Default = 'Yes';
    quest = sprintf("The following channels may not be EEG or ECG/PPG and may cause serious inaccuracies: \n\n %s \n\n They are about to be removed, please confirm", auxChan);
    if exist('batchStartupOptionUsed') > 0 && batchStartupOptionUsed %#ok<EXIST>
        answer = 'Yes';   % no one to answer a dialog under 'matlab -batch'
        fprintf('Removing channels that may not be EEG or ECG/PPG: %s\n', auxChan);
    else
        answer = questdlg(quest,'Potentially undesirable electrodes','Yes','No','Cancel',opts);
    end
    if isempty(answer) || strcmp(answer,'Cancel')   % closing the window cancels too (it kept the channels as EEG)
        disp('Aborted.'); return
    elseif strcmp(answer,'Yes')
        EEG = pop_select(EEG,'nochannel',{EEG.chanlocs(idx).labels});
    end
end

%%%%% Heartbeats: RR, SQI, NN (and HRV features) %%%%%
if ~strcmpi(params.heart_signal,'off')

    if strcmp(params.analysis, 'hep') || isfield(params,'hrv_features')

      if strcmpi(params.heart_signal, 'rr')
        % Pre-detected beats: convert seconds to sample indices. Peak
        % detection, SQI and clean_rr are skipped (the beats are taken as
        % clean; clean_rr can distort intervals that were already cleaned).
        fprintf('Using pre-detected beat latencies (%g beats provided).\n', length(params.beat_latencies));
        beat_sec = params.beat_latencies(:)';
        if any(~isfinite(beat_sec))
            warning('%d beat latencies are not finite and were left out.', sum(~isfinite(beat_sec)))
            beat_sec = beat_sec(isfinite(beat_sec));
        end
        Rpeaks = round(beat_sec * EEG.srate) + 1;   % EEGLAB sample 1 is t = 0
        Rpeaks(Rpeaks < 1) = [];
        Rpeaks(Rpeaks > EEG.pnts) = [];
        RR = diff(Rpeaks) / EEG.srate;         % sec
        fprintf('RR intervals: mean=%.0f ms, std=%.0f ms, n=%d\n', mean(RR)*1000, std(RR)*1000, length(RR));

        % For HRV features: the provided beats are taken as clean (NN = RR)
        NN   = RR;
        NN_t = (Rpeaks(2:end) - 1) / EEG.srate;   % sec, time of the beat ending each interval
        HR   = 60 ./ NN;
        idx_interp = false(size(NN));             % no synthetic intervals
        EEG.brainbeats.preprocessings.NN = NN;
        EEG.brainbeats.preprocessings.NN_times = NN_t;

      else  % ECG or PPG

        % Heart and EEG data must share the sampling rate for HEP
        if  strcmp(params.analysis, 'hep') && EEG.srate~=CARDIO.srate
            fprintf('Resampling cardiovascular data to match EEG sampling rate. \n')
            CARDIO = pop_resample(CARDIO,EEG.srate);
        end

        % Flag bad portions of the cardiovascular signal before peak detection
        % ------------------------------------------------------------------
        % DETECT_ECG_ARTIFACTS marks the stretches get_RR should never see
        % (muscle bursts, cable movement, electrode pull, non-finite samples).
        % Whatever is cut from CARDIO must be cut from EEG over the same time
        % range, or the R-peak markers inserted later land on the wrong EEG
        % samples. Optional, and it shortens the recording, so it is left
        % commented: uncomment to use.
        %
        % % 1) Flag. HFthresh 15 catches gross artifacts only (5 is stricter);
        % %    AmpThresh 6 adds slow movement, Inf leaves that mask off.
        % [~, bad_seg] = detect_ecg_artifacts(CARDIO, 'HFthresh',15, ...
        %     'AmpThresh',6, 'Plot',true);
        %
        % if ~isempty(bad_seg)
        %     % 2) The same time ranges in EEG samples. Identical to bad_seg in
        %     %    HEP-mode, where CARDIO was resampled to EEG.srate above.
        %     bad_sec = [bad_seg(:,1)-1, bad_seg(:,2)] / CARDIO.srate;
        %     seg_eeg = [round(bad_sec(:,1)*EEG.srate)+1, round(bad_sec(:,2)*EEG.srate)];
        %     seg_eeg(:,2) = min(seg_eeg(:,2), EEG.pnts);
        %
        %     % 3) Record which samples survive, so VIS_ARTIFACTS can put the
        %     %    cleaned data back on the original time axis to compare.
        %     EEG_before = EEG;
        %     EEG.etc.clean_sample_mask = true(1,EEG.pnts);
        %     for iSeg = 1:size(seg_eeg,1)
        %         EEG.etc.clean_sample_mask(seg_eeg(iSeg,1):seg_eeg(iSeg,2)) = false;
        %     end
        %
        %     % 4) Cut both. pop_select shifts event latencies and drops the
        %     %    events that fall inside the removed ranges.
        %     EEG    = pop_select(EEG, 'nopoint', seg_eeg);
        %     CARDIO = pop_select(CARDIO, 'nopoint', bad_seg);
        %
        %     % 5) Inspect: the removed stretches show as gaps against the
        %     %    original. Press 'd' in the figure for the difference view.
        %     vis_artifacts(EEG, EEG_before);
        % end

        % RR and NN intervals for each heart channel. Outputs are stored in
        % structures (one field per channel) because beat counts differ
        % across channels; the best channel is kept afterwards.
        signal = CARDIO.data;
        sqi = [];
        nElec = size(signal,1);
        for iElec = 1:nElec
            elec = sprintf('elec%g',iElec);
            fprintf('Detecting R peaks from cardiovascular time series %g (%s)... \n', iElec, CARDIO.chanlocs(iElec).labels)
            [RR.(elec), RR_t.(elec), Rpeaks.(elec), sig(iElec,:), sig_t(iElec,:)] = get_RR(signal(iElec,:), CARDIO.times, params);

            % Sample indices are shared with the EEG below
            factor = EEG.srate / CARDIO.srate;
            if factor ~= 1
                error('BrainBeats:input', 'Your EEG and cardiovascular data must have the same sampling rate.')
            end

            % Signal quality index (SQI; Vest et al., 2018)
            % ECG: agreement of two QRS detectors per window; bad = SQI < .9.
            % PPG: beat-template correlation (Li & Clifford, 2012) on the
            % filtered PPG used for detection (the raw signal's drift lowered
            % it: 33% of the clean sample PPG was < .9, 6% once filtered); bad
            % = beats Li's rule calls unacceptable ('Q'), since the direct
            % template comparison also penalizes normal long beats (sinus
            % arrhythmia), so a .9 cut flags clean recordings.
            SQIthresh = .9; % minimum SQI recommended
            maxThresh = 20; % maximum % of bad windows or abnormal beats recommended
            if strcmpi(params.heart_signal, 'ecg')
                sqi.(elec) = get_sqi_ecg(Rpeaks.(elec), signal(iElec,:), params.fs);
                badRatio = sum(sqi.(elec) < SQIthresh) / length(sqi.(elec)) * 100;
                badWhat = 'of the ECG windows have an SQI below .9';
            elseif strcmpi(params.heart_signal, 'ppg')
                [sqi.(elec),~,annot] = get_sqi_ppg(Rpeaks.(elec), sig(iElec,:)', params.fs);
                badRatio = sum(strcmp(annot,'Q')) / numel(annot) * 100;
                badWhat = 'of the PPG beats are of unacceptable quality (Li & Clifford, 2012)';
            else
                error("Heart channel should be either 'ECG' or 'PPG' ")
            end
            % per-electrode structs: beat counts differ across electrodes, so
            % SQI values cannot share one numeric array
            SQI_mu.(elec) = round(mean(sqi.(elec), 'omitnan'),2);
            SQI_badRatio.(elec) = round(badRatio,1);
            if SQI_mu.(elec) < .9
                warning("Mean signal quality index (SQI): %g. Minimum recommended SQI = .9. See Vest et al. (2018) for more detail. \n",  SQI_mu.(elec))
            else
                fprintf("Mean SQI is within recommendations (>0.9): %g\n",  SQI_mu.(elec));
            end
            msg = sprintf("%g%% %s, before correction of RR artifacts. Maximum recommended: %g%%.", SQI_badRatio.(elec), badWhat, maxThresh);
            if SQI_badRatio.(elec) > maxThresh
                warning('%s', msg)
                bb_warndlg(msg,'Signal quality warning')
            else
                fprintf("%s \n", msg)
            end

            % Correct RR artifacts (e.g. ectopic beats, missed or false
            % detections) to obtain the NN series
            disp("Correcting abnormal RR intervals...")
            rrOpts = {};
            if isfield(params,'ectopic_rule'), rrOpts = {'ectopic_rule', params.ectopic_rule}; end
            [nn, nn_t, nPeaks, idx_bad.(elec), idx_interp.(elec)] = clean_rr(RR_t.(elec), RR.(elec),  sig(iElec, Rpeaks.(elec)), Rpeaks.(elec), ...
                'interpolate_missing', true, 'ecg_signal', sig(iElec,:), 'sig_t', sig_t(iElec,:), 'fs', params.fs, rrOpts{:});
            % Abnormal beats = removed + synthetic (inserted) + gaps left unfilled
            nRemoved = numel(RR.(elec)) - (numel(nn) - sum(idx_interp.(elec)));
            nFlagged.(elec) = nRemoved + sum(idx_interp.(elec)) + sum(idx_bad.(elec));
            flaggedRatio.(elec) = nFlagged.(elec) / numel(RR.(elec)) * 100;
            Npeaks.(elec) = nPeaks;
            NN.(elec) = nn;  NN_t.(elec) = nn_t;
        end

        % Keep the heart channel with the fewest abnormal heartbeats (ties,
        % e.g. none flagged on any channel, go to the best mean SQI). Note
        % that get_RR already ignores the first heartbeat.
        fr = cell2mat(struct2cell(flaggedRatio));
        sq = cell2mat(struct2cell(SQI_mu));
        cand = find(fr == min(fr));
        [~,j] = max(sq(cand));
        best_elec = cand(j);
        elec = sprintf('elec%g',best_elec);
        if nElec > 1
            fprintf('Using heart channel %s (fewest abnormal heartbeats, then best SQI). \n', CARDIO.chanlocs(best_elec).labels);
        end
        EEG.brainbeats.preprocessings.heart_channel_used = CARDIO.chanlocs(best_elec).labels;
        flaggedRatio = flaggedRatio.(elec);
        nFlagged = nFlagged.(elec);
        idx_bad = idx_bad.(elec);
        idx_interp = idx_interp.(elec);
        sig_t = sig_t(best_elec,:);
        sig = sig(best_elec,:);
        RR = RR.(elec);
        RR_t = RR_t.(elec);
        Rpeaks = Rpeaks.(elec);
        Npeaks = Npeaks.(elec);
        NN_t = NN_t.(elec);
        NN = NN.(elec);
        HR = 60 ./ NN;      % heart rate from the clean NN series (not the raw RR)
        SQI_mu = SQI_mu.(elec);
        SQI_badRatio = SQI_badRatio.(elec);
        if flaggedRatio > 0
            fprintf('Portion of abnormal heartbeats corrected: %g/%g (%.2f%%). \n', nFlagged, length(RR), flaggedRatio);
        end
        if flaggedRatio > maxThresh
            warning("%g%% of the RR series on your best electrode was flagged as artifact and corrected. Maximum recommendation is 20%%. You may want to check for abnormal sections (e.g. electrode disconnections for long periods of time) in your cardiovascular signal and try BrainBeats again. ", round(flaggedRatio,2));
        end
        % Frequent ectopic beats or atrial fibrillation: RR cleaning corrects
        % only occasional ectopic beats and leaves a short-long alternation
        % (RR_ALTERNATION; tests/validate_ectopic_mitbih.m)
        altRatio = 100 * rr_alternation(NN);
        EEG.brainbeats.preprocessings.rr_alternation = altRatio;
        if altRatio > 10
            if strcmp(params.analysis,'hep')
                what = 'HEP epochs include ectopic beats';
            elseif strcmp(params.analysis,'coupling')
                what = 'the heart period does not follow the autonomic rhythms and its coupling with the EEG cannot be read';
            else
                what = 'HRV measures are unreliable';
            end
            msg = sprintf(['%.1f%% of the heartbeats alternate between short and long intervals after RR cleaning: ' ...
                'frequent ectopic beats, or an arrhythmia such as atrial fibrillation. RR cleaning corrects only ' ...
                'occasional ectopic beats, so %s. Check the RR series (vis_cleaning).'], altRatio, what);
            warning('BrainBeats:irregularRR', '%s', msg)
            bb_warndlg(msg, 'Irregular heart rhythm')
        end

        % Print average SQI
        fprintf("Overall signal quality index (SQI): %g. Note: SQI > 0.9 is considered good.\n", SQI_mu)

        % R-peak misdetection check (beats locked on the T or S wave), which
        % SQI and RR cleaning cannot see. Report only.
        if strcmpi(params.heart_signal, 'ecg')
            qa = rpeak_qa(sig, Rpeaks, params.fs);
            EEG.brainbeats.preprocessings.rpeak_qa = qa;
            fprintf('R-peak QA: %s (median beat-template r = %.2f; %.1f%% low-correlation beats; %.1f%% low-amplitude beats; RR lag-1 = %.2f). \n', ...
                qa.flag, qa.MedCorr, 100*qa.FracLowCorr, 100*qa.FracLowAmp, qa.RRlag1);
            if ~any(strcmp(qa.flag, {'ok' 'too-few-beats'}))
                warning(['R-peak QA flagged "%s": some beats may be detected on the wrong wave (e.g. T-wave). ' ...
                    'Check the R-peaks in the ECG plot (vis_cleaning) before interpreting HEPs.'], qa.flag)
            end
        end

        % Plot the filtered heart signal with its beats, and the RR and NN
        % series of the channel kept
        if params.vis_cleaning
            % y-axis unit: from a 'unit(s)' channel field when an importer
            % added one (EEGLAB has none), else arbitrary units
            unit = 'a.u.';
            for f = {'unit' 'units'}
                if isfield(CARDIO.chanlocs, f{1}) && ischar(CARDIO.chanlocs(best_elec).(f{1})) ...
                        && ~isempty(strtrim(CARDIO.chanlocs(best_elec).(f{1})))
                    unit = strtrim(CARDIO.chanlocs(best_elec).(f{1}));
                end
            end
            plot_NN(sig_t, sig, RR_t, RR, Rpeaks, NN_t, NN, Npeaks, params.heart_signal, unit)
            pause(1)  % draw it now rather than after the EEG preprocessing
        end

        % Preprocessing outputs
        EEG.brainbeats.preprocessings.bad_heartbeats = idx_bad; % gaps clean_rr could not fill
        EEG.brainbeats.preprocessings.interpolated_heartbeats = idx_interp; % synthetic beats inserted in gaps
        EEG.brainbeats.preprocessings.abnormal_heartbeats_percent = flaggedRatio; % removed + inserted + unfilled
        if exist('sqi','var')
            EEG.brainbeats.preprocessings.heart_SQI_mean = SQI_mu;
            EEG.brainbeats.preprocessings.heart_SQI_badportion = SQI_badRatio;
        end
        EEG.brainbeats.preprocessings.NN = NN;
        EEG.brainbeats.preprocessings.NN_times = NN_t;

        % HEP is time-locked to the beats clean_rr kept (not the ones it
        % removed, nor the synthetic ones it inserted in gaps); all detected
        % beats are kept for RUN_HEP's next-QRS rule (a removed premature
        % beat still has its QRS)
        params.detected_beats = Rpeaks;
        Rpeaks = Npeaks(~idx_interp);

        % PPG: shift the pulse beats back to the heartbeats by the pulse
        % arrival time (PAT), only when chosen ('ppg_transit'; 'off' by
        % default): from an ECG channel ('auto' or its label), a delay given
        % by the user, a default (DEFAULT_PAT: medians of 64 ds003838
        % recordings, 113 ms to the pulse onsets, 407 ms to the systolic
        % peaks), or the cardiac field artifact of the EEG ('eeg'). No silent
        % estimate: on 6 subjects of ds003838 the EEG estimate was right on 3,
        % wrong on 1 (404 ms, peak/median GFP 2.05, just above the 2 needed)
        % and not clear enough on 2.
        % Brain-heart coupling: 'default' unless set. On 57 ds003838
        % recordings, coupling from the PPG onsets shifted back by the default
        % PAT agreed better with the ECG's (Granger -log10 p r .91 vs .82,
        % comodulation decisions kappa .97 vs .78, lag bias +0.08 vs +0.17 s;
        % upslopes: .92 vs .70, .90 vs .87, +0.04 vs +0.23 s):
        % unshifted, the beat-grid EEG windows sit a PAT after the heartbeats.
        isCoup = strcmp(params.analysis,'coupling');
        if strcmpi(params.heart_signal,'ppg') && (strcmp(params.analysis,'hep') || isCoup)
            if ~isfield(params,'ppg_transit') || isempty(params.ppg_transit)
                params.ppg_transit = 'off';
                if isCoup, params.ppg_transit = 'default'; end
            end
            params.ppg_pulses = Rpeaks;    % the pulses themselves (PPG features of the coupling)
            detectMode = 'valleys';
            if isfield(params,'ppg_detect_mode') && ~isempty(params.ppg_detect_mode)
                detectMode = params.ppg_detect_mode;
            end
            [patDef, def] = default_pat(detectMode);
            choices = sprintf(['set ''ppg_transit'' to the delay in ms (e.g. measured with an ECG on the same device ' ...
                'and sensor site), or to ''default'' for %d ms (%s).'], patDef, def.source);
            pat = NaN; patInfo = struct();
            if isnumeric(params.ppg_transit)
                pat = params.ppg_transit;
                patInfo = struct('median',pat,'method','user');
            elseif strcmpi(params.ppg_transit,'off') && isCoup
                warning(['Coupling on the PPG pulses, which follow the heartbeats by ~110 ms (onsets) to ~410 ms ' ...
                    '(systolic peaks): lags read as EEG-first by that delay.'])
            elseif strcmpi(params.ppg_transit,'off')
                warning(['HEP time-locked to the PPG pulses, which follow the heartbeats by ~110 ms (onsets) to ~410 ms ' ...
                    '(systolic peaks) at the finger (pulse arrival time): ''ppg_transit'' is ''off'' (the default). To ' ...
                    'time-lock it to the heartbeats, set ''ppg_transit'' to ''auto'' (measured from an ECG channel), a ' ...
                    'delay in ms, ''default'' (%d ms here) or ''eeg''.'], patDef)
            elseif strcmpi(params.ppg_transit,'default')
                pat = patDef;
                patInfo = rmfield(def, 'note');
                if isCoup     % a constant shift of the slow series: an error of tens of ms barely matters
                    fprintf('Coupling: %s\n', def.note);
                else
                    warning('BrainBeats:defaultPAT', '%s', ['Default pulse arrival time: ' def.note])
                end
            elseif ~isempty(ECGREF)
                if ECGREF.srate ~= EEG.srate
                    ECGREF = pop_resample(ECGREF, EEG.srate);
                end
                fprintf('Estimating the PPG pulse arrival time from ECG channel %s... \n', ECGREF.chanlocs(1).labels)
                ecgParams = params;
                ecgParams.heart_signal = 'ecg';
                [~, ~, rEcg] = get_RR(ECGREF.data(1,:), ECGREF.times, ecgParams);
                [pat, ~, patInfo] = estimate_pat(rEcg, Rpeaks, EEG.srate);
                patInfo.method = sprintf('estimated from ECG channel %s', ECGREF.chanlocs(1).labels);
                fprintf('Pulse arrival time: median %.0f ms (IQR %.0f ms, %g/%g beats paired). \n', ...
                    pat, patInfo.iqr, patInfo.nPaired, patInfo.nPPG)
            elseif strcmpi(params.ppg_transit,'eeg')
                % The QRS field in the EEG precedes each pulse by the PAT
                [patEEG, patInfo] = estimate_pat_eeg(EEG.data, EEG.srate, Rpeaks);
                patInfo.method = 'estimated from the EEG cardiac field artifact';
                if params.vis_outputs && ~isempty(patInfo.gfp)
                    figure('Color','w','Name','PPG pulse arrival time from the EEG','NumberTitle','Off');
                    plot(patInfo.times, patInfo.gfp, 'k', 'LineWidth', 1.5); hold on
                    if ~isnan(patInfo.pat), xline(-patInfo.pat, 'r--', sprintf('%.0f ms', patInfo.pat)); end
                    xline(0, 'b:', 'PPG beat'); box on
                    xlabel('Latency from the PPG beats (ms)'); ylabel('GFP of the median EEG (\muV)')
                    title('The QRS field should be a single clear peak before the PPG beats: check it')
                    finish_figure(gcf)
                end
                if isnan(patEEG)
                    bb_fail(isCmd, sprintf(['The cardiac field artifact of the EEG is not clear enough to estimate the ' ...
                        'PPG pulse arrival time (peak/median GFP = %.1f, 2 needed): %s'], patInfo.ratio, choices));
                    return
                end
                pat = patEEG;
                warning(['Pulse arrival time from the EEG cardiac field artifact: %.0f ms (peak/median GFP %.1f, %g beats). ' ...
                    'Check the figure: this estimate was wrong on 1 of 6 test subjects.'], pat, patInfo.ratio, patInfo.nBeats)
            else
                % 'auto' without an ECG channel
                bb_fail(isCmd, ['No ECG channel to measure the PPG pulse arrival time (''ppg_transit'',''auto''): ' choices ...
                    ' ''eeg'' estimates it from the cardiac field artifact of the EEG (check its figure), and ''off'' ' ...
                    'time-locks the HEP to the pulses.']);
                return
            end
            if ~isnan(pat)
                Rpeaks = Rpeaks - round(pat/1000*EEG.srate);
                Rpeaks(Rpeaks < 1) = [];
                params.detected_beats = params.detected_beats - round(pat/1000*EEG.srate);
                params.detected_beats(params.detected_beats < 1) = [];
                EEG.brainbeats.preprocessings.ppg_transit = patInfo;
                if isCoup, NN_t = NN_t - pat/1000; params.ppg_shift = pat/1000; end
                fprintf('PPG beats shifted by -%.0f ms to estimate the heartbeat times (%s). \n', pat, patInfo.method)
            end
        end

      end  % ECG/PPG


      %%%%% HRV features %%%%%
      if ~isempty(params.hrv_features) && params.hrv_features ~= 0

          % The whole series is used, to allow ULF and VLF when long enough
          file_length = floor(EEG.xmax)-1;
          if file_length < 300
              warning('File length is less than 5 minutes! The minimum recommended is 300 s for estimating reliable HRV metrics.')
              bb_warndlg('File length is less than 5 minutes! The minimum recommended is 300 s for estimating reliable HRV metrics.')
          end
          params.file_length = file_length;

          % Extract HRV measures
          [features_hrv, params] = get_hrv_features(NN, NN_t, params, idx_interp);

          Features.HRV = features_hrv;
          Features.HRV.time.heart_rate = round(mean(HR,'omitnan'),1);

          if strcmp(params.analysis,'features') && ~params.eeg_features
              EEG.brainbeats.features = Features;
              disp('Done processing cardiovascular signals')
          end
      end
    end
end

% EEG preprocessing, step 0: filter, re-reference, bad channels
if params.clean_eeg
    params.clean_eeg_step = 0;
    params.orichanlocs = EEG.chanlocs;
    if strcmp(params.analysis,'hep') && isfield(params,'clean_method') && strcmpi(params.clean_method,'gedai')
        params.cfa_beats = Rpeaks;   % heart-locked amplitude before and after GEDAI
    end
    [EEG, params] = clean_eeg(EEG, params);

    % Preprocessing outputs
    EEG.brainbeats.preprocessings.removed_eeg_channels = params.removed_eeg_channels;
    if isfield(params,'cfa_gedai')
        EEG.brainbeats.preprocessings.cfa_gedai = params.cfa_gedai;
        params = rmfield(params, {'cfa_gedai' 'cfa_beats'});
    end

    % HEP: cardiac field artifact removed by regressing the ECG out of the EEG
    if strcmp(params.analysis,'hep') && isfield(params,'heart_removal') && strcmp(params.heart_removal,'ecg_regression')
        if strcmpi(params.heart_signal,'ecg') && ~isempty(CARDIO)
            [EEG, EEG.brainbeats.preprocessings.heart_regression] = remove_heart_regression(EEG, CARDIO, Rpeaks, params);
        else
            warning('ECG regression needs an ECG channel: the heart artifact is not removed.')
        end
    end
    % HEP: cardiac field artifact projected out (SSP of the heartbeat-locked average)
    if strcmp(params.analysis,'hep') && isfield(params,'heart_removal') && strcmp(params.heart_removal,'ssp')
        [EEG, EEG.brainbeats.preprocessings.heart_ssp] = remove_heart_ssp(EEG, Rpeaks, params);
        % the same projection on the ICA copy: an ICA fitted with the projected
        % topographies would add them back when its artifact ICs are removed
        if isfield(params,'ica_cont')
            U = EEG.brainbeats.preprocessings.heart_ssp.patterns;
            if size(U,1) == params.ica_cont.nbchan
                C = double(params.ica_cont.data);
                params.ica_cont.data = cast(C - U * (U' * C), 'like', params.ica_cont.data);
                clear C
            else
                warning('SSP: the ICA copy has other channels than the data; its projection is skipped.')
            end
        end
    end
end

%%%%% MODE 1: Heartbeat-evoked potentials (HEP) %%%%%
if strcmp(params.analysis,'hep')
    EEG = run_HEP(EEG, CARDIO, params, Rpeaks); % CARDIO: to add the heart channel back ('keep_heart')
    if isfield(params,'ica_cont'), params = rmfield(params,'ica_cont'); end   % ICA copy (data), used by RUN_HEP

%%%%% MODE 2: EEG features %%%%%
elseif isfield(params,'eeg_features') && ~isempty(params.eeg_features) && params.eeg_features~=0

    % EEG preprocessing, step 1: bad segments (ASR) and bad components (ICLabel)
    if params.clean_eeg
        [EEG, params] = clean_eeg(EEG, params);
        if isfield(params,'removed_eeg_segments')
            EEG.brainbeats.preprocessings.removed_eeg_segments = params.removed_eeg_segments;
        end
        if isfield(params,'removed_eeg_components')
            EEG.brainbeats.preprocessings.removed_eeg_components = params.removed_eeg_components;
        end
        if isfield(params,'ica_report')
            EEG.brainbeats.preprocessings.ica = params.ica_report;
            params = rmfield(params,'ica_report');
        end
        if strcmp(params.ref,'csd')
            EEG = apply_csd(EEG);   % surface Laplacian, after artifact removal
        end
    end

    params.chanlocs = EEG.chanlocs;
    [features_eeg, params] = get_eeg_features(EEG.data, params);
    Features.EEG = features_eeg;

%%%%% MODE 3: Brain-heart coupling %%%%%
elseif strcmp(params.analysis,'coupling')
    disp("Computing brain-heart coupling...")
    if strcmp(params.coupling_grid,'uniform') && abs(EEG.srate/params.coupling_fs - round(EEG.srate/params.coupling_fs)) > 1e-9
        error("The sampling rate (%g Hz) must be a multiple of 'coupling_fs' (%g Hz): resample the data first.", EEG.srate, params.coupling_fs)
    end
    nPts0 = EEG.pnts;

    % EEG preprocessing, step 1: bad segments (ASR) and bad components (ICLabel)
    if params.clean_eeg
        [EEG, params] = clean_eeg(EEG, params);
        if isfield(params,'removed_eeg_segments')
            EEG.brainbeats.preprocessings.removed_eeg_segments = params.removed_eeg_segments;
        end
        if isfield(params,'removed_eeg_components')
            EEG.brainbeats.preprocessings.removed_eeg_components = params.removed_eeg_components;
        end
        if isfield(params,'ica_report')
            EEG.brainbeats.preprocessings.ica = params.ica_report;
            params = rmfield(params,'ica_report');
        end
        if strcmp(params.ref,'csd')
            EEG = apply_csd(EEG);   % surface Laplacian, after artifact removal
        end
    end

    % Back on the original time line (the beats' time line): the segments
    % removed by ASR become gaps, which no filter or model crosses
    keep = true(1, nPts0);
    if isfield(params,'removed_eeg_segments')
        for k = 1:size(params.removed_eeg_segments,1)
            keep(params.removed_eeg_segments(k,1):params.removed_eeg_segments(k,2)) = false;
        end
    end
    if sum(keep) ~= EEG.pnts
        error('BrainBeats:coupling', 'The cleaned EEG (%d samples) does not match the samples kept (%d).', EEG.pnts, sum(keep))
    end
    X = nan(EEG.nbchan, nPts0);
    X(:, keep) = EEG.data;

    % PPG pulses: a PPG channel next to the ECG, or the heart signal itself
    ppg = [];
    if ~isempty(PPGCH)
        [~, ~, pOn, psig] = get_RR(double(PPGCH.data(1,:)), PPGCH.times, struct('fs', EEG.srate, 'heart_signal', 'ppg'));
        ppg = struct('onsets', pOn(:)', 'raw', double(PPGCH.data(1,:)), 'sig', psig(:)', 'window', [0.04 0.5]);
    elseif strcmpi(params.heart_signal,'ppg') && ~isempty(CARDIO)
        pOn = params.ppg_pulses(:)';      % not shifted by the PAT
        win = [-0.02 0.05];               % onset from the beat (s): the beat itself
        if isfield(params,'ppg_detect_mode') && strcmpi(params.ppg_detect_mode,'upslope')
            % Pulse amplitude and baseline are measured from the onsets: those
            % of the clean beats, up to 0.3 s before each upslope
            [~, ~, on] = get_RR(double(CARDIO.data(best_elec,:)), CARDIO.times, setfield(params, 'ppg_detect_mode', 'valleys')); %#ok<SFLD>
            on = on(:)';
            pOn = on(arrayfun(@(o) any(pOn >= o & pOn <= o + 0.3*EEG.srate), on));
            win = [-0.32 0.02];
        end
        if isfield(params,'ppg_shift'), win = win + params.ppg_shift; end   % beats moved back by the PAT
        ppg = struct('onsets', pOn, 'raw', double(CARDIO.data(best_elec,:)), 'sig', sig(:)', 'window', win);
    end

    % Respiration: one or several proxies, all exogenous inputs
    resp = struct('source', {}, 'signal', {}, 't', {}, 'amp', {});
    for k = 1:numel(params.coupling_resp_source)
        switch params.coupling_resp_source{k}
            case 'channel'
                resp(end+1) = struct('source','channel', 'signal', double(RESP.data(1,:)), 't', [], 'amp', []); %#ok<AGROW>
            case 'ecg'      % ECG-derived respiration: R-S amplitude of each QRS
                w = round(0.06*EEG.srate);
                amp = arrayfun(@(b) sig(b) - min(sig(b:min(b+w, numel(sig)))), Rpeaks);
                resp(end+1) = struct('source','ecg', 'signal', [], 't', (Rpeaks-1)/EEG.srate, 'amp', amp); %#ok<AGROW>
            case 'ppg'      % PPG-derived respiration: pulse foot (intensity) and amplitude
                resp(end+1) = struct('source','ppg_riiv', 'signal', [], 't', [], 'amp', []); %#ok<AGROW>
                resp(end+1) = struct('source','ppg_riav', 'signal', [], 't', [], 'amp', []); %#ok<AGROW>
        end
    end
    if isempty(resp), resp = struct('source','none', 'signal', [], 't', [], 'amp', []); end

    % Series (band power per region, NN, respiration) and coupling
    if strcmpi(params.heart_signal,'ppg') && ~isfield(params,'ppg_shift')
        cfaWin = [-0.6 0.6];   % pulse beats follow the QRS by 0.1-0.4 s
    else
        cfaWin = [-0.3 0.7];
    end
    sopt = struct('grid', params.coupling_grid, 'fs_out', params.coupling_fs, 'bands', params.coupling_bands, ...
        'band_names', {band_labels(params.coupling_bands)}, 'regions', {params.coupling_regions}, ...
        'cfa', params.coupling_cfa, 'cfa_window', cfaWin, 'ppg', ppg, 'vascular', {params.coupling_vascular});
    [S, Xc] = get_coupling_series(X, EEG.srate, EEG.chanlocs, Rpeaks, NN_t, NN, resp, sopt);
    copt = struct('window', params.coupling_window, 'maxlag', params.coupling_maxlag, ...
        'nboot', params.coupling_nboot);
    coupling = compute_coupling(S, copt);           % direction: Granger causality
    coupling.series = S;

    % Strength: comodulation coherence of each channel's EEG envelopes with
    % the heart period, given respiration (respiration channel: the signal,
    % breath amplitude and rate; otherwise the derived proxies)
    if params.coupling_comod
        disp("Computing brain-heart comodulation coherence...")
        cr = struct;
        isChan = strcmp(params.coupling_resp_source, 'channel');
        if any(isChan)
            cr.signal = double(RESP.data(1,:));
        elseif ~isempty(S.resp)
            cr.series = S.resp; cr.t = S.t;         % the proxies are values at the beats
            cr.names = strsplit(S.resp_source, '+');
        end
        mopt = struct('regions', S.regions, 'bands', params.coupling_bands, 'band_names', {S.band_names}, ...
            'nnull', params.coupling_comod_nnull, 'seglen', params.coupling_comod_seglen);
        if exist('idx_interp', 'var') && numel(idx_interp) == numel(NN), mopt.synthetic = idx_interp; end
        if strcmpi(params.heart_signal, 'ecg') && ~isempty(CARDIO) && size(CARDIO.data, 2) == nPts0
            mopt.ecg = double(CARDIO.data(best_elec,:));
        end
        try
            coupling.comod = compute_comod(Xc, EEG.srate, NN_t, NN, cr, mopt);
            coupling.comod.chanlocs = EEG.chanlocs;
            coupling.warnings = [coupling.warnings coupling.comod.warnings];
        catch err                                     % e.g. too little clean data: keep the Granger results
            coupling.warnings{end+1} = ['Comodulation coherence not computed: ' err.message];
            warning('BrainBeats:coupling', '%s', coupling.warnings{end});
        end
    end
    clear Xc
    if exist('altRatio','var') && altRatio > 10              % no sinus rhythm (see RR_ALTERNATION above)
        coupling.warnings{end+1} = sprintf(['%.1f%% of the heartbeats alternate between short and long intervals ' ...
            '(frequent ectopic beats or atrial fibrillation): the heart period does not follow the autonomic ' ...
            'rhythms, and its coupling with the EEG cannot be read.'], altRatio);
    end
    coupling.report = report_coupling(coupling, S, params.vis_outputs);   % text (printed) and one-page figure
    EEG.brainbeats.coupling = coupling;
    disp("Brain-heart coupling outputs can be found in: EEG.brainbeats.coupling (see .table and .report)")

    if params.vis_outputs
        if params.save
            [name, folder] = output_file(EEG, '_coupling_report.png');
            hr = findobj(groot, 'Type','figure', 'Name','Brain-heart coupling report');
            exportgraphics(hr(1), fullfile(folder, name), 'Resolution', 150);   % the newest
        end
        plot_coupling(coupling, S)                    % detailed maps, spectra and series
    end
    % Interactive page (a file with the results, or a temporary one)
    if isfield(coupling, 'comod') && (params.save || params.vis_outputs)
        vf = '';
        if params.save, [name, folder] = output_file(EEG, '_coupling_view.html'); vf = fullfile(folder, name); end
        view_coupling(EEG, vf, struct('heart_signal', params.heart_signal, ...
            'show', params.vis_outputs && ~batchStartupOptionUsed));
    end
    if params.save
        [name, folder] = output_file(EEG, '_coupling.mat');
        outputPath = fullfile(folder, name);
        fprintf("Exporting the coupling results in a .mat file at this location: %s \n", outputPath);
        save(outputPath, 'coupling', 'params');
    end
end

% Store parameters in EEG structure for reporting (without the beats passed
% to RUN_HEP)
if isfield(params,'detected_beats'), params = rmfield(params,'detected_beats'); end
EEG.brainbeats.parameters = params;

% Store, save and plot features
if strcmp(params.analysis,'features')
    EEG.brainbeats.features = Features;
    disp("Features are stored in the EEG.brainbeats.features field")

    % Save next to the input file
    if params.save
        [name, folder] = output_file(EEG, '_features.mat');
        outputPath = fullfile(folder, name);
        fprintf("Exporting all features in a .mat file at this location: %s \n", outputPath);
        save(outputPath,'Features','params');
    end

    % Plot features
    if params.vis_outputs
        plot_features(Features,params)
    end
end

% Command line reproducing this call (EEGLAB history, 'eegh')
if strcmpi(params.heart_signal,'rr')
    heartArgs = sprintf('''heart_signal'',''rr'',''beat_latencies'',%s', mat2str(params.beat_latencies(:)',8));
elseif strcmpi(params.heart_signal,'off')
    heartArgs = '''heart_signal'',''off''';
else
    heartArgs = sprintf('''heart_signal'',''%s'',''heart_channels'',{%s}', params.heart_signal, ...
        strjoin(strcat('''', params.heart_channels, ''''), ' '));
end
common = sprintf(',''vis_cleaning'',%g,''vis_outputs'',%g,''save'',%g', params.vis_cleaning, params.vis_outputs, params.save);
heartOpts = argstr(params, {'ecg_peakthresh' 'ecg_refperiod' 'ecg_searchback' 'ecg_bandpass' 'ecg_polarity' ...
    'ecg_adaptive_pol' 'ppg_bandpass' 'ppg_height_method' 'ppg_polarity' 'ppg_detect_mode' 'ectopic_rule'});
cleanOpts = sprintf(',''clean_eeg'',%g', params.clean_eeg);
if params.clean_eeg
    cleanOpts = [cleanOpts argstr(params, {'clean_method' 'ref' 'highpass' 'lowpass' 'linenoise' ...
        'filttype' 'flatline' 'corrThresh' 'maxBad' 'detectMethod' 'asr_cutoff' 'icamethod' 'heart_removal'})];
    if strcmp(params.analysis,'hep')
        cleanOpts = [cleanOpts argstr(params, {'conf_thresh' 'ecg_corr' 'ssp_n' 'ica_asr' 'ica_lowpass' 'ica_epochs' 'ica_srate'})];
    end
elseif strcmp(params.analysis,'hep') && isfield(params,'hep_level') && any(strcmp(params.hep_level, {'ics' 'both'}))
    cleanOpts = [cleanOpts argstr(params, {'highpass' 'filttype'})];   % the ICA of the IC measures uses them
end
switch params.analysis
    case 'hep'
        hepArgs = argstr(params, {'hep_level' 'hep_roi' 'hep_window' ...
            'hep_baseline_win' 'hep_tf_freqs' 'hep_surrogates' 'hep_surr_stat' 'hep_tf_power' ...
            'hep_cfa' 'hep_winsor' 'hep_phase_power' 'hep_pp_band' 'hep_pp_window' 'ppg_transit' 'keep_heart'});
        if isfield(params,'datatype') && ~strcmp(params.datatype,'auto')
            hepArgs = [argstr(params, {'datatype'}) hepArgs];
        end
        com = sprintf('EEG = brainbeats_process(EEG,''analysis'',''hep'',%s%s%s%s%s);', ...
            heartArgs, heartOpts, cleanOpts, hepArgs, common);
    case 'features'
        opt = {'time' 'frequency' 'nonlinear'};
        if params.hrv_features
            idx = logical([params.hrv_time params.hrv_frequency params.hrv_nonlinear]);
            hrv_features = ['{' sprintf(' ''%s'' ', opt{idx}) '}'];
        else
            hrv_features = '''off''';
        end
        if params.eeg_features
            idx = logical([params.eeg_time params.eeg_frequency params.eeg_nonlinear]);
            eeg_features = ['{' sprintf(' ''%s'' ', opt{idx}) '}'];
        else
            eeg_features = '''off''';
        end
        featOpts = argstr(params, {'hrv_spec' 'hrv_norm' 'hrv_overlap' 'prsa_thresh' 'eeg_frange' 'eeg_wintype' ...
            'eeg_winlen' 'eeg_winoverlap' 'eeg_freqbounds' 'eeg_norm' 'asy_norm'});
        com = sprintf('EEG = brainbeats_process(EEG,''analysis'',''features'',%s%s%s,''hrv_features'',%s,''eeg_features'',%s%s,''parpool'',%g,''gpu'',%g%s);', ...
            heartArgs, heartOpts, cleanOpts, hrv_features, eeg_features, featOpts, params.parpool, params.gpu, common);
    otherwise   % 'coupling'
        coupArgs = argstr(params, {'coupling_resp' 'coupling_regions' 'coupling_bands' 'coupling_cfa' ...
            'coupling_grid' 'coupling_fs' 'coupling_window' 'coupling_maxlag' 'coupling_nboot' ...
            'coupling_vascular' 'coupling_ppg' 'coupling_comod' 'coupling_comod_nnull' 'coupling_comod_seglen' 'ppg_transit'});
        com = sprintf('EEG = brainbeats_process(EEG,''analysis'',''coupling'',%s%s%s%s%s);', ...
            heartArgs, heartOpts, cleanOpts, coupArgs, common);
end

% Downsampled in the GUI (RUN_CHECKS): part of the history
if isfield(params,'resampled')
    com = sprintf('EEG = pop_resample(EEG, %g); %s', params.resampled(2), com);
end

% Final message with ref to cite
fprintf('\n')
fprintf("Done! Thank you for using the BrainBeats toolbox! Please cite: \n");
fprintf("Cannard, C., Wahbeh, H., Delorme, A. BrainBeats as an Open-Source EEGLAB Plugin to Jointly Analyze EEG and Cardiovascular Signals. J. Vis. Exp. (2024). \n")
fprintf("https://www.jove.com/t/65829/brainbeats-as-an-open-source-eeglab-plugin-to-jointly-analyze-eeg \n")

if params.gong
    gong
end


function out = argstr(params, names)
% 'key',value pairs of the parameters present in params, as text for the
% command line (EEGLAB history)
out = '';
for i = 1:numel(names)
    if ~isfield(params, names{i}) || isempty(params.(names{i})), continue; end
    v = params.(names{i});
    if ischar(v) || isstring(v)
        txt = sprintf('''%s''', char(v));
    elseif iscellstr(v)
        txt = ['{' strjoin(strcat('''', v(:)', ''''), ' ') '}'];
    elseif (isnumeric(v) || islogical(v)) && isscalar(v)
        txt = sprintf('%g', v);
    elseif isnumeric(v)
        txt = mat2str(v);
    else
        continue
    end
    out = [out sprintf(',''%s'',%s', names{i}, txt)]; %#ok<AGROW>
end


function names = band_labels(bands)
% Names of the EEG bands of the coupling analysis
std5 = {[1 4] 'delta'; [4 8] 'theta'; [8 13] 'alpha'; [13 30] 'beta'; [30 40] 'gamma'};
names = cell(1, size(bands,1));
for b = 1:size(bands,1)
    hit = find(cellfun(@(x) isequal(x, bands(b,:)), std5(:,1)), 1);
    if isempty(hit)
        names{b} = sprintf('%g-%gHz', bands(b,1), bands(b,2));
    else
        names{b} = std5{hit,2};
    end
end
