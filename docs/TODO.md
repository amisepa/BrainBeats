# BrainBeats TODO

Open items only. What was done, with its numbers, is in CHANGELOG.md, docs/methods.md and the
headers of the test and validation scripts.

## v1.7.1 release (tagged 2026-12-16): left to do by hand
- [ ] Click through the GUI in the MATLAB desktop (EEGLAB runs eeglab/plugins/BrainBeats, a
      clone: `git pull` there first after each push): 'BrainBeats' in the EEGLAB menu bar, main
      window (Load dataset / Sample dataset, analysis, heart channels and the '...' list,
      'Perform analysis on'), parameters window for HEP and for features (heart artifact
      removal options, PPG pulse arrival time options) and for brain-heart coupling, the
      coupling report and its interactive view window after a run with plots on, and that the
      HEP output appears as a new dataset. Automated tests check the parameters and the history command but draw no
      window.
      Done 2026-12-17 (driven in-process, 9c62304): menu, both main-window paths, the three
      parameters windows, the channel question. Still to see: the coupling report and its
      view window, the HEP run's new dataset, the Options windows, and the parameters windows
      after 9c62304's layout fix (the machine was saturated by other jobs).
- [ ] ASCENT 2.1 or later on the EEGLAB extension manager, under the name 'ASCENT': BrainBeats
      installs it from there for the fuzzy entropy and fractal dimension (it is only on GitHub
      now). Rename ASCENT's compute_psd first: BrainBeats 1.5-1.6 (1.5 is on the extension
      manager) has a compute_psd with another signature, and whichever comes first on the path
      breaks the other plugin.
- [ ] GitHub release of the tag `eeglab_brainbeats_v1.7.1` (zip; v1.7 needs no release of its
      own), then the EEGLAB extension manager (version 1.7.1 and the zip link).

## Brain-heart coupling (branch brain-heart, merged for v1.7 on 2026-12-16)
- [ ] Transfer entropy is liberal family-wise: some TE link at q < .05 in 10.9% of 1000
      no-link simulations (conditional GC 5.1%, so BH stays; tests/sim_coupling_familywise.m,
      BrainBeats-validation/coupling_familywise/run1). The excess is in the extreme tail
      (p = 1/1001 in 0.49% of tests), mostly heart -> alpha. Find why (respiration history in
      the TE conditioning set? the shift null?) before reading TE links on their own.
- [ ] The ds003838 cohort numbers in docs/methods.md section 3 and ds003838/coupling_cache
      were made with ASR in RAM-sized chunks (since fixed on main: the cleaned data changed
      between runs). Rebuild the cache and rerun the cohort before quoting them in a paper.
- [ ] From the HMD meditation run (worklog 2026-12-10-coupling-meditation-depth): breath
      amplitude and breathing rate per beat as respiration inputs of the Granger model
      (changed 9% of decisions; compute_comod already uses them); cap 'maxlag_white' to a
      fraction of the median run length; a muscle (EMG) input to check the dominant beta ->
      heart link (the 15-28 Hz comodulation may be muscle too).
- [ ] Does the comodulation lag agree with the Granger direction (HMD)?
- [ ] Still ~1 point above 5% in places on real nulls: an FDR-significant link in 11% of the
      ds003838 null models (4% in the belt dataset); 6.5% on HEP-NF swaps with each segment
      cut in two. Watch it in the paper's null.
- [ ] Respiratory phase inputs ('resp_phase' in get_coupling_series): helped EEG -> heart
      calibration in simulation only; test on the belt dataset before exposing it.
- [ ] Belt-dataset heart residuals are heavy-tailed (kurtosis ~14 vs ~4 in ds003838):
      artifacts in its RR series (cached before the adaptive ectopic rule)?
- [ ] Respiration from a PPG alone: its proxies (pulse baseline, amplitude) changed the
      comodulation far more than the PPG heart period did (r .30 vs ECG-derived respiration;
      ds003838, 2026-12-22). Which is closer to breathing needs EEG + PPG + a respiration belt
      (polysomnography with the pulse-oximeter waveform, e.g. MESA or SHHS via NSRR, which needs
      a data use agreement).
- [ ] Python port (brainbeats-python): PPG 'upslope' default for HRV and coupling, and the
      coupling's PAT shift ('ppg_transit','default'), as in MATLAB since 2026-12-22.
- [ ] Interpolate single missed PPG pulses: scattered misses break the PPG series into pieces
      < 20 beats, and the PPG proxies are then left out (3 of 61 in ds003838).
- [ ] A dataset with a belt and long recordings for the paper (MIT-BIH Polysomnographic, CAP
      sleep); a paced-breathing recording.
- [ ] Python: keep view_coupling.html identical in both (test_view_coupling checks it).

## Intracranial EEG (branch ieeg, 2026-12-16)
- [ ] Pulse artifact: a heartbeat-locked sEEG response that reverses between adjacent bipolar
      pairs is local, so not volume-conducted ECG, but arterial pulsation near large vessels
      (insula, MCA branches) is also local and heartbeat-locked. Find a check (a pulse or blood
      pressure channel; the delay of the response against the pulse arrival; contacts' distance
      to vessels) before reading such a response as neural.
- [ ] Winsor default (10 robust SD) rests on one participant (ds004696 sub-07, 20 shifted
      beat trains). Repeat the false-positive check on more iEEG recordings and with 1000
      simulated nulls before release.
- [ ] Features and coupling analyses on iEEG (refused for now); the GUI's main window on iEEG
      data (not clicked through).
- [ ] Patients' heart rates are often high (90-120 bpm in ds004696): the default HEP window
      [-300 600] rejects most beats; consider 'hep_window','adaptive' as the iEEG default.
- [ ] Phase-versus-power test (`bb_phase_power`): tried on one recording only (ds004696 sub-07: 3
      phase-locked pairs, all unclear, locked power at most 2% of theta power). Run it on
      recordings with stronger heartbeat-locked theta (insula, operculum: Park et al., 2018) and
      check the 2/3 and 1/3 reset-index cut-offs; a 'hep_pp_baseline' option if users need one;
      the BrainBeats window has no control for it yet (on by default for iEEG).

## v2.0: step-based redesign (decided 2026-11-06, own branch)
- Steps instead of exclusive analyses: heart (beats, QA, RR cleaning, PPG transit), EEG
  cleaning, optional heart-component removal, then any subset of measures (HEP with
  HRSP/HRPC and surrogates, HRV features, EEG features, coupling) in one run. 'measures' key;
  the 'analysis' values map onto it so existing scripts keep working.
- A measure's results must not depend on which other measures are selected.
- One shared cleaning: one ICA, fitted on the continuous 1-Hz copy (lax ASR, reconstruct
  mode), the same components removed for every measure; then a second pass by data type: bad
  epochs for the HEP, ASR in reconstruct mode after the ICA for the continuous data (cutoff to
  validate on 10/15/20/30 SD; 15 suggested). Low-pass per output (continuous 40 Hz, HEP 30 Hz).
- Heart-component removal reuses the cleaning ICA; off by default for every measure ('ica':
  ICLabel heart >= .75; the features path's fixed .99 heart rule goes).
- Outputs: [EEG, com, HEP]: the continuous cleaned dataset and the HEP epochs (a new dataset in
  EEGLAB). 'analysis','hep' keeps returning the epochs first.
- GUI: successive windows (data and heart signal; preprocessing; measures with an Options
  button each), with Back.
- Colormap: the red-blue diverging map ('RdBu_r') for every signed map (HEP topographies and
  images, QRS map, z-scores, HRSP in dB), limits symmetric around 0; a sequential map for
  unsigned ones (HRPC, power, probabilities). One helper for every figure.
- Validation before switching: HEP-only v1.7 vs v2.0 (expected identical), EEG features v1.7 vs
  v2.0 (report the change), on the two sample datasets and ds003838 sub-033/040/062/070.
- Package the generic helper names (filter_fast, plot_topo, ...) to avoid path clashes.

## Next release, after v2.0
- Methods paper: one or two well-known public HEP datasets analyzed with different approaches,
  showing how each changes the results, with guidelines: Alday's regressor at the group level,
  GLMs with inverse-variance weighting, covariates (respiration, QRS amplitude, pre-R power),
  surrogate controls, IC vs scalp domain; group-analysis tools released in BrainBeats.
- `tests/readme_numbers.m`: the numbers quoted in the README, with tolerances.

## Science and validation
- IC figure: fewer plots, sorted by heartbeat locking (max |z|), optionally only the ICs that
  pass the surrogate test or are classified brain; across subjects, cluster ICs in a STUDY.
- A better sample dataset than sub-047: screen other public EEG + ECG resting datasets (clear
  late HEP, flat pre-R, low frontal-pole activity, late map unlike the QRS map).
- Line-noise detection: tested on 50-Hz recordings and a synthetic 60-Hz one only; find a real
  60-Hz recording.
- HRSP: size of the induced-power residual on real data, where the QRS amplitude varies with
  breathing.
- Lomb-Scargle has no taper: VLF power adds to LF (+7-10% on synthetic series with VLF, welch
  +/-2%). Try detrending or tapering each window (tests/compare_hrv_windows.m).
- Ectopic rule: frequent ectopy is only flagged (RR_ALTERNATION); MIT-BIH records 207
  (ventricular flutter, false detections) and 232 (atrial premature beats with long pauses)
  are not.
- Heart artifact removal: test the IC methods on recordings with a larger cardiac field (more
  channels, supine); a realistic synthetic HEP (variable amplitude and latency, cortical
  topography); report the ECG's heartbeat-locked average per condition next to the HEP.
- Surrogates for HEP contrasts between conditions (per-condition beat subsets).
- PAT: show the method in the HEP figure titles; check the pairing in 'peaks' mode; locate the
  pulse onset on a less smoothed signal (e.g. maximum of the second derivative).
- Validation beyond the sample data: other ds003838 subjects, an annotated ECG/PPG benchmark,
  an HRV cross-check, and a table of outputs changed since v1.4.
- Rest vs task check on PhysioNet eegmat ("EEG During Mental Arithmetic Tasks", Zyma et al.
  2019; 36 subjects, 19-ch EEG + 1-lead ECG at 500 Hz, rest and arithmetic): HRV, HEP and the
  coupling on a contrast with a known heart-rate change. Used by Saibene et al. 2026
  (Front Netw Physiol, doi:10.3389/fnetp.2026.1930070) for PCMI brain-heart directionality;
  PCMI itself not adopted (no surrogates, no code; the MVAR DTF/PDC already gives direction).
- 'individualized' EEG bands: only alpha is individualized.
- EEG aperiodic activity: exponent and offset, and the spectrum and band power with the
  aperiodic component removed, as in ASCENT (specparam; offer to install it when missing).

## Robustness
- IBIs are computed after synthetic beats are dropped: compute them before.
- 'rr' mode cannot take a PAT: accept a numeric 'ppg_transit'.
- clean_rr: with a MAD of 0 (more than half the intervals equal: a paced rhythm, beat times
  quantized at 10 ms or coarser with little variability), min RR = the median and every
  shorter interval is removed; same for the amplitudes. The Python streaming cleaner floors
  the MADs at 5 ms and 1% of the median amplitude; measure before choosing a floor here.
- Nonlinear EEG features are O(N^2) on whole recordings and on by default (ASCENT's fuzzy
  entropy is twice as fast as v1.6's, still O(N^2)): use 30-60 s windows.
- get_sqi_ppg (from Li & Clifford's code, kept as is): the first template beat starts at the
  autocorrelation peak, not at the first beat; the template counters reset after the first
  beat; draw_dtw's de-duplication skips the last pair; SQI2's comment says linear resampling,
  the code uses a spline. Check against the paper before changing (it changes the SQI).

## Python port (pip package: github.com/amisepa/brainbeats-python, clone in ../brainbeats-python)
- v1.7 is ported (2026-12-04): the heart and HRV side, heart rhythm coherence, the EEG
  features and the HEP, identical to MATLAB on the parity references (heart and HRV: sample
  data, 64 ds003838 ECG + PPG recordings, 48 MIT-BIH records; EEG and HEP: the sample
  recordings). Not checked against MATLAB: run_hep's
  EEG cleaning (different ICA), the heart-field regression and the EEG estimate of the pulse
  arrival time; the figures are not ported. On GitHub (public) since 2026-12-07; open
  items and the alpha release (CI, PyPI): docs/TODO.md in brainbeats-python.
- Python only, not in the plugin: a real-time path for an ECG or R-R intervals
  (`brainbeats.stream`, 2026-12-07: beats, NN intervals and heart rhythm coherence, 0.4 s
  after each R peak), checked against the batch functions, not yet on devices.

## Decisions (with the reason, so they are not reopened)
- 2026-12-04: the coherence peak is the highest local maximum between 0.04 and 0.26 Hz, not the
  highest value: the highest value can be the flank of a peak just outside the range (a pure
  rhythm at 0.27 Hz scored 6.7, above an in-range one). Windows mostly filled by clean_rr's
  synthetic beats are left out (clean_rr fills every gap, so the coverage rule alone never
  triggered).
- 2026-12-03: heart rhythm coherence follows HeartMath's published method (a peak integral of
  fixed width, 0.030 Hz then, widened on 2026-12-04 below; power below and above it from
  0.0033 Hz). Individualized peak bounds made the score
  depend on the rhythm's frequency and separate a sinusoid from a broad band less well; a
  0.04-Hz lower limit made the 2025 score explode on noise and fall as a rhythm grew;
  Lomb-Scargle and 52-s windows changed little (`tests/compare_coherence_variants.m`).
- 2026-12-04 (author's call): the coherence peak integral is 0.0625 Hz (the main lobe of the
  Hann-tapered 64-s window), never below 0.04 Hz, not HeartMath's 0.030 Hz, which kept 89% of a
  pure rhythm and capped it at 5.7 (sinusoidal-looking rhythms scored 3-4). On ds008836 it
  follows breathing regularity as the 0.030 Hz did (-0.39 both; within blocks -0.24 vs -0.29)
  and separates pre-meditation from rest as well (dz 0.77 vs 0.75); without the 0.04-Hz floor,
  slow drifts scored high (23% of the top windows peaked below 0.06 Hz, 4% with it). Costs: a
  0.04-Hz-wide band scores closer to a sinusoid; rhythms at 0.04-0.06 Hz score lower
  (`tests/validate_coherence_breathing.m`, `tests/compare_coherence_variants.m`).
- 2026-11-02: heart artifact not removed by default; ICA, CARACAS, ECG correlation, ECG
  regression and SSP are options to compare (each removed part of a synthetic response).
- 2026-11-02: no silent PPG pulse-arrival-time correction without an ECG (the EEG estimate was
  wrong on 1-2 of 6 subjects).
- 2026-11-03: ICA for HEP on a continuous 1-Hz copy with lax ASR (80); ICLabel eye threshold .90
  kept.
- 2026-11-04: no recording-level baseline regression (a centered regressor cannot change the
  average HEP); pre-R values exported for group models instead.
- 2026-11-05: surrogate reference is the cardiac-cycle average (no pre-R window is quiet on real
  recordings); max statistic by default (TFCE costs 28% more time).
- 2026-11-05: fewer than 30 channels: no re-reference, a warning.
- 2026-11-05: posture/head-orientation paper on the CFA map dropped.
