# BrainBeats TODO

Open items only. What was done, with its numbers, is in CHANGELOG.md, docs/methods.md and the
headers of the test and validation scripts.

## Before the v1.7 release
- [ ] Click through the GUI in the MATLAB desktop (EEGLAB runs eeglab/plugins/BrainBeats, a
      clone: `git pull` there first after each push): 'BrainBeats' in the EEGLAB menu bar, main
      window (Load dataset / Sample dataset, analysis, heart channels and the '...' list,
      'Perform analysis on'), parameters window for HEP and for features (heart artifact
      removal options, PPG pulse arrival time options), and that the HEP output appears as a
      new dataset. Automated tests check the parameters and the history command but draw no
      window.
- [ ] Regenerate the README figures (`tests/make_readme_figures`, ~15-20 min), look at them in
      the MATLAB desktop, and commit them: they date from 2026-11-06 (the ECG plot still says
      uV, now a.u.; HRV values from before the sub-sample beat times).
- [ ] ASCENT 2.1 or later on the EEGLAB extension manager, under the name 'ASCENT': BrainBeats
      installs it from there for the fuzzy entropy and fractal dimension (it is only on GitHub
      now). Rename ASCENT's compute_psd first: BrainBeats 1.5-1.6 (1.5 is on the extension
      manager) has a compute_psd with another signature, and whichever comes first on the path
      breaks the other plugin.
- [ ] Release: date in CHANGELOG.md, tag `eeglab_brainbeats_v1.7`, GitHub
      release (zip), EEGLAB extension manager.

## v1.8: brain-heart coupling
- Merge branch `brain-heart` (coupling replaces the experimental coherence analysis; plan in
  docs/brain-heart-plan.md on that branch) after the v1.7 release, then the release check.
- Conflicts to expect: brainbeats_process.m (help: main dropped 'asr_mem' and documents the
  ASCENT features; the coupling section and history), clean_eeg.m (the branch renames
  'coherence' to 'coupling' in the ASR branch; main replaced the RAM-sized ASR call there),
  getparams_cmd.m ('asr_mem' now warns), README.md (restructured on 2026-11-15: a short
  tutorial; method details in docs/methods.md, version history in CHANGELOG.md, so the
  branch's coupling text goes there), docs/TODO.md, brainbeats_tutorial.m,
  tests/run_tutorial_headless.m, tests/make_readme_figures.m. The branch calls none of the
  renamed or removed functions (compute_psd, scrollplot, compute_fe, fractal_volatility).
- The coupling cleaning gets main's fixed ASR chunks: the branch's cohort numbers and
  ds003838/coupling_cache were made with RAM-sized chunks, which change the cleaned data
  between runs. Rebuild the cache and rerun the cohort before quoting numbers.
- From the HMD meditation run (2026-12-10, worklog 2026-12-10-coupling-meditation-depth): breath
  amplitude and breathing rate per beat as respiration inputs (changed 9% of decisions); cap
  'maxlag_white' to a fraction of the median run length; a muscle (EMG) input to check the
  dominant beta -> heart link.
- Comodulation coherence (compute_comod, uncommitted on brain-heart; worklogs 2026-12-11 and 2026-12-14): now
  the strength measure of the coupling mode, with the VARX Granger model for direction. Null
  calibrated on HMD with mismatched participants (5.6%; corrected, 7% of recordings with any
  band). Interactive page: view_coupling. Left: EMG control from the raw HMD
  files (the 15-28 Hz coupling may be muscle); does the model-based lag agree with Granger;
  the model's COH/PCOH/DC/GPDC are gone from the output (say so in the changelog at merge).
- Family-wise rate of the direct links: in 125 no-link simulations (respiration driving alpha and
  the heart), some direct GC passed the FDR in 12% of recordings, TE in 8% (per test 5.6% and
  6.4%, as calibrated). Too few sims to tell from seed noise: run >= 1000 (Hermes job), and if
  it holds, correct over the recording (max-statistic, as comod) instead of BH.
- Python: brainbeats-python has the coupling port and view_coupling (same page); keep
  view_coupling.html identical in both (test_view_coupling checks it).
- Found by the Python port (2026-12-14), not yet checked here except the first two:
  - Fixed in both: a region not modelled dropped its row from the residual checks, so the
    report named the wrong regions (vertcat of empty ljungbox_p).
  - Fixed in both (2026-12-15, coupling_data_summary): the report's 'Data' line and the view's
    subtitle counted 2-Hz grid samples as heartbeats with coupling_grid 'uniform' (592 beats,
    8.4 min for 4.7 min of data) and heart samples where the EEG is missing.
  - compute_comod with an ECG channel: single-precision ECG envelopes appended to Y turn the
    heart and respiration series to single (spectra off by ~1e-5): cast to double.
  - A flat channel in its own region (coupling_regions 'channels', e.g. the reference):
    log10(0) = -Inf drops respiration from every model; checks say 'median NaN%'.
  - breaths() band-pass in transfer-function form is ill-conditioned at high sampling rates
    (7e-4 at 2000 Hz vs second-order sections): use SOS.
  - pop_run_coupling end-to-end parity waits for main's get_RR/clean_rr on the branch.
- Not committed on the branch: tests/hmd_* (meditation cohort scripts behind the README's
  meditation numbers) and tests/comod_review/ hold hard-coded local paths. Pass the data and
  validation folders as arguments (as validate_coherence_breathing does), then commit them.

## v2.0: step-based redesign (decided 2026-11-06, own branch, after v1.8)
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
  v1.8 coupling on a contrast with a known heart-rate change. Used by Saibene et al. 2026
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
