# BrainBeats tests and validation scripts

Each script starts with a help block (purpose, usage, and for the validation scripts the
results and the date they were obtained). Run them from this folder, with EEGLAB on the path
(`eeglab; close`).

## Before a release
| Script | What it checks | Time |
|---|---|---|
| `run_tutorial_headless.m` | Every analysis of the tutorial and the options added since (32 cases), plots off; `run_tutorial_headless(ids)` runs a subset | 30-60 min |
| `run_command_lines.m` | The tutorial, the help examples and the README quick tutorial, run as they are written | ~30 min |
| `test_gui_params.m` | GUI defaults and mappings for every analysis without opening windows, and one GUI-driven run with its history command | ~5 min |
| `test_hep_figures.m` | Content of the HEP figures (drawn invisible) | ~5 min |
| `test_eeglab_menu.m` | The 'BrainBeats' menu of EEGLAB stays usable after a HEP run (opens EEGLAB) | ~5 min |
| `test_ieeg_hep.m` | Intracranial EEG: detection, refusal of 'clean_eeg' and IC level, non-contact channels left out, the 'hep_winsor' default, a response planted in two contacts found and none in ten noise contacts, the figures | ~5 min |
| `test_phase_power.m` | Phase reset or added evoked response (`bb_phase_power`) on simulated contacts with a known mechanism: two phase resets (reset index near 1), one added wave (near 0), three noise contacts not phase-locked; the heart channels iEEGLAB keeps aside put back at the data's rate (`bb_add_heart`) | ~1 min |
| `test_add_heart.m` | The heart channels iEEGLAB keeps aside, on simulated data whose contact carries the ECG: same samples at four rates, without and with pauses; cuts of 1 sample to 1 s refused, also resampled or with their event deleted; the breaks and lengths that tell a cut from a pause (`bb_add_heart`) | seconds |
| `test_compute_hep_tf.m` | HEP/HRSP/HRPC and surrogate statistics on synthetic data (no EEGLAB needed) | ~2 min |
| `test_clean_rr_ectopic.m` | Ectopic-beat replacement and RR_ALTERNATION on synthetic RR series | seconds |
| `test_thresholds.m` | Thresholds that must not depend on the data's units (rank, ECG flatline, PPG clipping) | seconds |
| `test_detect_ecg_artifacts.m` | ECG artifact detection on a synthetic ECG with a muscle burst, a movement excursion and two close bursts and a baseline drift and a stretch of taller heartbeats that must not be flagged ('window' and 'moving'; same mask in uV and V) | seconds |
| `test_fuzzy_fractal.m` | Fuzzy entropy and fractal dimension from ASCENT (values, warnings, NaN without ASCENT) | seconds |
| `test_hrv_coherence.m` | Heart rhythm coherence: one window against a direct DFT, pure rhythms at 0.05-0.25 Hz at 60 and 90 bpm, invariance to amplitude, rise with the share of the rhythm, two rhythms, rhythms just outside and just inside 0.04-0.26 Hz, short recordings, gaps (left as they are or filled by clean_rr), NaN intervals, constant NN | seconds |
| `test_features_synthetic.m` | HRV and EEG features against synthetic data with known values, and through the whole 'features' pipeline from a synthetic ECG | ~1 min |
| `test_ppg_upslope.m` | PPG beats at the steepest point of the upstroke (`'ppg_detect_mode','upslope'`) on sub-047: same pulses as the onsets, intervals closer to the ECG's RR, its default pulse arrival time, HRV through the pipeline | ~1 min |
| `test_ppg_coupling_transit.m` | Coupling from a PPG: beats shifted back by the pulse arrival time ('default', 'auto' from the ECG, 'off' with a warning), the beat grid on the ECG's, the history, the PPG-derived respiration kept | ~5 min |
| `test_comod.m` | Comodulation coherence (COMPUTE_COMOD) against planted links with known lags, a common respiratory drive, one link among 32 tests, flat channels and gaps | ~1 min |
| `test_comod_null.m` | Its circular-shift null on 40 simulated recordings without coupling, cut into short runs | ~2 min |
| `test_coupling_engine.m` | The VAR engine of the coupling (fit, orders, state-space Granger causality, spectra, simulation) against long regressions and known models | ~2 min |
| `test_coupling_stats.m` | Calibration of COMPUTE_COUPLING's tests on simulated 2-Hz series with a known structure | ~5 min |
| `test_coupling_sim.m` | The whole coupling analysis on simulated EEG, ECG and respiration (SIM_BRAINHEART): rejection rates without a link, planted directions detected | ~10 min (20 recordings) |
| `make_readme_figures.m` | Regenerates the README figures (`figures/`) from the sample data (`'coherence'`: the heart rhythm coherence figure, ~30 s) | ~15 min |

## Validation (numbers quoted in the README and in function help)
Most need the ds003838 recordings prepared by `prep_ds003838.m` (OpenNeuro, not in the repo).

| Script | Question |
|---|---|
| `validate_ectopic_mitbih.m` | Ectopic rules on the MIT-BIH Arrhythmia Database (download from PhysioNet) |
| `validate_ppg_polarity.m` | PPG polarity statistics on 70 PPGs of known polarity, clean and with injected artifacts |
| `validate_subsample_rr.m` | Sub-sample beat times vs the sample grid: synthetic ECG, ds003838 ECG and PPG, MIT-BIH, resampled to 128-250 Hz |
| `compare_coherence_variants.m` | Heart rhythm coherence: get_hrv_coherence against HeartMath's 0.030-Hz peak integral, the wide integral without its 0.04-Hz floor, Lomb-Scargle, individualized peak bounds, 52-s windows and a 0.04-Hz lower limit of the total power (synthetic rhythms, broad bands, 1/f noise; with the ds003838 path, ECG-PPG agreement and split-half reliability) |
| `validate_hrv_coherence.m` | Heart rhythm coherence on the ds003838 resting recordings, from the ECG and from the PPG of each recording (get_RR, clean_rr and its synthetic beats, as brainbeats_process) |
| `validate_coherence_breathing.m` | Positive control for heart rhythm coherence on OpenNeuro ds008836 (meditators, ECG and respiration): the coherence frequency against the breathing frequency of each window, the score against the breathing rate, each task block against the resting baseline, and the peak integral (0.0625 Hz with its 0.04-Hz floor, 0.030 Hz, no floor) against how regular the breathing is (~1 h) |
| `check_rr_alternation.m` | RR_ALTERNATION on healthy resting recordings (no false warning) |
| `compare_ectopic_rules.m` | Ectopic rules on real RR series with injected premature, missed and extra beats |
| `compare_hrv_windows.m` | HRV band powers with LF and HF from the same 120-s windows |
| `compare_badepoch_metrics.m` | Bad-epoch detection for HEP, with injected muscle bursts |
| `compare_heart_removal.m` | Heart artifact left and synthetic brain response kept by each removal method |
| `compare_regression_copy.m` | ECG regression applied to the ICA copy too, or not |
| `compare_iclabel_source.m` | ICLabel on the broadband ICA copy vs on the 0.5-30 Hz data |
| `compare_ppg_transit.m` | PPG pulse arrival time correction vs the ECG-locked HEP |
| `ica_compare.m` | ICA settings of the HEP cleaning |
| `sim_hep_fwer.m` | False positives and power of the HEP surrogate statistics |
| `sim_surrogate_reference.m`, `check_surrogate_reference.m` | Reference of the surrogate test (simulation, real recordings) |
| `sim_cfa_drift.m` | Sensitivity of the QRS-map change test |
| `sim_coupling_familywise.m` | Family-wise rate of the direct brain-heart links (any link at q < .05 in a recording) on simulated recordings without a link, and their power with one; resumable, one file per recording (~70 s each) |
| `cache_coupling_data.m`, `cohort_coupling.m`, `summarize_cohort_coupling.m` | Coupling of the ds003838 cohort under several analysis variants (respiration proxies, cardiac field options, PPG), and the real-data null with recordings paired at random |
| `hmd_coupling_*.m`, `hmd_comod*.m` | Coupling and comodulation coherence on the HMD meditation recordings (ds008836, ECG and respiration belt): real pairing, participants mismatched as a null, confound checks, depth of meditation. Data folder in `BB_HMD_DATA`, results in BrainBeats-validation (`hmd_paths.m`) |
| `comod_review/` | Checks of the comodulation coherence made for its review (lag sign with a pure delay, null bias with slow drifts, variants on HMD recordings) |

## Beats detected elsewhere ('rr' mode), Muse 2 data in `data/`
`check_alignment.m`, `check_drift.m` (timestamps of the Muse EEG, optics and beat
detections), `test_clean_rr.m` (clean_rr on beats already detected), `test_rr_vs_ppg.m` (HEP
from the Muse beats vs BrainBeats PPG detection; figures in `figures/`).

## Helpers
`highpass_eeg.m` (high-passed copy of a test dataset), `prep_ds003838.m` (the ds003838
recordings used above), `prep_sampledata.m` (how `sample_data/dataset.set` was built),
`sim_brainheart.m` (simulated EEG, ECG and respiration with a known coupling), `sim_comod.m`
(ground truth of the comodulation coherence), `prep_sample_coherence.m` (how `sample_data/sub-022_ses-2_meditation.set` was built from
ds008836).
