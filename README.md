# BrainBeats

<p align="center" width="100%">
  <img width="30%" alt="BrainBeats logo"
       src="https://raw.githubusercontent.com/amisepa/BrainBeats/main/brainbeats_logo2.png">
</p>

BrainBeats is an EEGLAB plugin to analyze EEG together with an ECG or PPG recorded at the same time, for brain-heart research. It works from its own menu in EEGLAB or from the command line, and provides:

1. **Heartbeat-locked EEG**: heartbeat-evoked potentials (HEP), with their time-frequency power (HRSP) and phase consistency (HRPC), on channels or independent components, tested against surrogate heartbeats, with the heart's own electrical artifact measured. Also on intracranial EEG (sEEG, ECoG), contact by contact.
2. **Heart rate variability (HRV) and EEG features** in the time, frequency and nonlinear domains, with heart rhythm coherence and alpha asymmetry.
3. **Brain-heart coupling** between the slow fluctuations of EEG power and the heart period, with respiration as a confound: how strong (comodulation coherence, with respiration partialled out), at what delay, and which way (Granger causality, transfer entropy), directly or through respiration.

<p align="center" width="100%">
  <img width="90%" alt="BrainBeats overview on real recordings: EEG with ECG or PPG; heartbeats and EEG preprocessing; heartbeats marked in the EEG, epochs and their average (HEP), HRSP, HRPC and independent components; the baseline as a regressor; surrogate heartbeats, heart artifact and PPG checks; HRV and EEG features" src="figures/overview.png">
</p>
<p align="center"><em>What BrainBeats does, on real recordings (click to enlarge). The heartbeat-locked panels show one recording picked for its clear HEP, not a group result; how the figure is made: <a href="docs/overview/make/README.md">docs/overview</a>.</em></p>

<sub>ASR: artifact subspace reconstruction. GEDAI: generalized eigenvalue de-artifacting instrument. GC: Granger causality. HF, LF: high- (0.15-0.4 Hz) and low-frequency (0.04-0.15 Hz) heart rate variability. HRPC: heartbeat-related phase consistency. HRSP: heartbeat-related spectral perturbation. ICA: independent component analysis. NN: normal-to-normal (cleaned) inter-beat intervals. PPC: pairwise phase consistency. PRSA: phase-rectified signal averaging. REST: reference electrode standardization technique. SSP: signal-space projection.</sub>


## Installation

- MATLAB with the Signal Processing and the Statistics and Machine Learning toolboxes (Parallel Computing optional).
- [EEGLAB](https://github.com/sccn/eeglab) with its default plugins (clean_rawdata, ICLabel, firfilt). PICARD, REST and GEDAI are installed when an option needs them; [ASCENT](https://github.com/amisepa/Ascent) 2.1 or later computes fuzzy entropy and fractal dimension.
- BrainBeats: in EEGLAB, File > Manage extensions, search for BrainBeats, install. Or clone this repository into `eeglab/plugins`.
- Your data: one continuous EEGLAB dataset with the EEG and the heart channel(s), sampled at 1024 Hz at most (512 Hz is enough).
- Python: [brainbeats-python](https://github.com/amisepa/brainbeats-python) (alpha) is a pip package of the heart and HRV side, heart rhythm coherence, the EEG features and the HEP, with the same results as this plugin, and a real-time path for an ECG or R-R intervals.


## Quick tutorial

The sample data in `sample_data` are 63-channel EEG with ECG and PPG at rest, eyes open, from [ds003838](https://nemar.org/dataexplorer/detail?dataset_id=ds003838): `sub-047_rest.set` (5 min, a clear heartbeat-evoked response) and `dataset.set` (4 min, with added artifacts). `sub-022_ses-2_meditation.set` holds the ECG and respiration of a meditator from [ds008836](https://openneuro.org/datasets/ds008836) (section 5). The figures below come from these commands (made by `tests/make_readme_figures.m`).

### 1. Open BrainBeats

Click **BrainBeats** in the EEGLAB menu bar. Choose the dataset (or the sample dataset), the analysis and the heart channel, then **Next** for the parameters.

<p align="center" width="100%">
  <img width="55%" alt="BrainBeats window" src="figures/gui_main.png">
</p>

Or from the command line:

```matlab
eeglab; close
sample = fullfile(fileparts(which('brainbeats_process')), 'sample_data');
EEG = pop_loadset('filename','sub-047_rest.set', 'filepath',sample);
```

### 2. Heartbeat-evoked potentials from the ECG

```matlab
HEP = brainbeats_process(pop_select(EEG,'nochannel',{'PPG'}), 'analysis','hep', ...
    'heart_signal','ecg', 'heart_channels',{'ECG'}, 'clean_eeg',true, ...
    'hep_level','both', 'hep_surrogates',100, 'save',false);
```

BrainBeats first finds the heartbeats: R-peaks of the ECG, with false, missed and ectopic beats corrected.

<p align="center" width="100%">
  <img width="70%" alt="ECG, R-peaks and RR/NN intervals" src="figures/heartbeats_ecg.png">
</p>
<p align="center"><em>The ECG with its R-peaks, and the inter-beat intervals before (RR) and after correction (NN).</em></p>

It cleans the EEG (filters, bad channels, bad epochs, ICA), cuts it from -300 to 600 ms around each heartbeat, and averages: the HEP.

<p align="center" width="100%">
  <img width="60%" alt="HEP from ECG" src="figures/hep_ecg.png">
</p>
<p align="center"><em>HEP at every electrode, with scalp maps at the R-peak and at the largest later deflections (r<sub>CFA</sub>: how much each map resembles the heart artifact), and the single heartbeats of the frontocentral region.</em></p>

The surrogate control asks whether the activity is locked to the heartbeats: the same analysis at random times of the cardiac cycle.

<p align="center" width="100%">
  <img width="70%" alt="HEP, HRSP and HRPC of the ROI" src="figures/hep_tf.png">
</p>
<p align="center"><em>Frontocentral HEP against 1000 surrogate heartbeat trains (gray: 95% of them; red: different, family-wise p < .05), its time-frequency power (HRSP) and phase consistency (HRPC). Here the HEP differs at the QRS, around 180 ms and at 400-430 ms. Between the dashed lines, the time-frequency values include the QRS.</em></p>

The heart's electrical field reaches the scalp at every heartbeat, like the HEP. BrainBeats maps it and checks that it stayed the same during the recording.

<p align="center" width="100%">
  <img width="60%" alt="QRS map and its stability" src="figures/hep_cfa.png">
</p>
<p align="center"><em>QRS map: the scalp map of the heart artifact, and its stability over the recording (here stable).</em></p>

With `'hep_level','both'`, the same is done for each independent component.

<p align="center" width="100%">
  <img width="90%" alt="HEP of the independent components, ECG" src="figures/hep_ics_ecg.png">
</p>
<p align="center"><em>Map, ICLabel class and HEP of each component against the surrogates. Some components labeled brain follow the QRS: heart artifact that ICLabel did not catch.</em></p>

### 3. The same from a PPG

The pulse reaches the finger about 110 ms after the heartbeat. With `'ppg_transit','auto'`, BrainBeats shifts the PPG pulses back by this delay, measured from the ECG of the file. Without an ECG, give the delay in ms, or `'default'` (113 ms to the pulse onsets, the median of 64 recordings at the finger). Without `'ppg_transit'`, the HEP stays time-locked to the pulses.

```matlab
HEP_ppg = brainbeats_process(EEG, 'analysis','hep', 'heart_signal','ppg', ...
    'heart_channels',{'PPG'}, 'ppg_transit','auto', 'clean_eeg',true, 'save',false);
```

<p align="center" width="100%">
  <img width="60%" alt="HEP from the ECG and the PPG" src="figures/hep_ecg_ppg.png">
</p>
<p align="center"><em>Frontocentral HEP from the ECG (black), from the PPG shifted back (blue), and from the PPG without the shift (orange), which comes one pulse arrival time too early.</em></p>

<details>
<summary>Independent components from the PPG</summary>
<p align="center" width="100%">
  <img width="90%" alt="HEP of the independent components, PPG" src="figures/hep_ics_ppg.png">
</p>
</details>

### 4. HRV and EEG features

```matlab
EEG = pop_loadset('filename','dataset.set', 'filepath',sample);
EEG = brainbeats_process(pop_select(EEG,'nochannel',{'PPG'}), 'analysis','features', ...
    'heart_signal','ecg', 'heart_channels',{'ECG'}, 'clean_eeg',true, 'linenoise',50, 'save',false);
```

| | HRV | EEG (each channel) |
|---|---|---|
| **Time** | SDNN, RMSSD, pNN50 | RMS, variance, skewness, kurtosis, interquartile range |
| **Frequency** | VLF, LF and HF power, LF/HF (and ULF in 24-h recordings) | delta, theta, alpha, beta and gamma power (absolute, relative), band ratios, individual alpha frequency, spectral edge frequencies |
| **Specific** | heart rhythm coherence: score, ratio and frequency (section 5) | alpha asymmetry between left and right electrodes |
| **Nonlinear** | Poincaré SD1, SD2 and SD1/SD2, fuzzy entropy, fractal dimension, acceleration and deceleration capacity (PRSA) | fuzzy entropy, fractal dimension |

<p align="center" width="100%">
  <img width="60%" alt="HRV and EEG power spectra" src="figures/features_psd.png">
</p>
<p align="center"><em>Power spectra of the heart rate variability and of the EEG, with the frequency bands and the individual alpha frequency (IAF).</em></p>

<p align="center" width="100%">
  <img width="80%" alt="EEG features" src="figures/features_eeg.png">
</p>
<p align="center"><em>EEG features on the scalp: band power, individual alpha frequency, fuzzy entropy, fractal dimension and alpha asymmetry.</em></p>

### 5. Heart rhythm coherence

Heart rhythm coherence is high when the heart rhythm is one slow, regular wave, as with slow breathing. `sub-022_ses-2_meditation.set` holds 5 min of rest, then 5 min of meditation with slow, deep breathing, from an experienced meditator.

```matlab
EEG = pop_loadset('filename','sub-022_ses-2_meditation.set', 'filepath',sample);
t = @(type) (EEG.event(strcmp({EEG.event.type}, type)).latency - 1) / EEG.srate;   % s
for block = {'baseline' 'pre-meditation'}
    B = pop_select(EEG, 'channel',{'ECG'}, 'time',[t([block{1} '-begin']) t([block{1} '-end'])]);
    B = brainbeats_process(B, 'analysis','features', 'heart_signal','ecg', 'heart_channels',{'ECG'}, ...
        'eeg_features','off', 'save',false);
    c = B.brainbeats.features.HRV.frequency.coherence;
    fprintf('%s: coherence score %.2f, at %.3f Hz\n', block{1}, c.score, c.freq);
end
```

<p align="center" width="100%">
  <img width="80%" alt="Heart rhythm coherence at rest and with slow breathing" src="figures/coherence.png">
</p>
<p align="center"><em>At rest, the heart rate follows fast, irregular breathing (coherence score 1.82). With one breath every 11 s, it becomes a regular wave at the breathing frequency (5.65, at 0.092 Hz). Bottom: the score of each 64-s window, every 5 s (logarithmic).</em></p>

### 6. Brain-heart coupling

Do EEG power and the heart period rise and fall together at the slow time scales of heart rate variability, and which changes first? The coupling analysis (MATLAB R2022a or later) measures the strength per channel and EEG frequency (comodulation coherence, with respiration partialled out) and the direction per region and band (Granger causality and transfer entropy), with respiration from a belt, the ECG or the PPG.

```matlab
EEG = pop_loadset('filename','sub-047_rest.set', 'filepath',sample);
C = brainbeats_process(pop_select(EEG,'nochannel',{'PPG'}), 'analysis','coupling', ...
    'heart_signal','ecg', 'heart_channels',{'ECG'}, 'coupling_resp','ecg', 'clean_eeg',true, 'save',false);
C.brainbeats.coupling.comod.table   % strength: per region, band, LF and HF
C.brainbeats.coupling.table         % direction: per region, band and direction
view_coupling(C)                    % interactive view of all measures
```

<p align="center" width="100%">
  <img width="90%" alt="Brain-heart coupling report" src="figures/coupling_report.png">
</p>
<p align="center"><em>Coupling report of sub-047 (resting state, respiration from the ECG): the links per region and their tests, the comodulation coherence per band, the strongest links and the quality checks.</em></p>

With the plots on (from the BrainBeats window or `'vis_outputs',true`), the interactive view opens in its own MATLAB window after the report; `view_coupling(C)` opens it again. Buttons choose the measure (coherence and partial coherence per channel; total and direct Granger causality, transfer entropy and respiration per region), the EEG band, the heart rhythm (LF, HF) and the layout (the channels in a ring around the heart, or on the scalp). Click a channel for its spectrum and values (with the Granger and transfer entropy measures, those of its region); a table sets all the measures of a band side by side, with a reading per region. File > Save the view keeps it as one HTML file that opens in any web browser, with its buttons; Save figure writes the figure as SVG. With `'save',true`, the view is also saved next to the data (`<file>_coupling_view.html`).

<p align="center" width="100%">
  <img width="90%" alt="Interactive view of the brain-heart coupling" src="figures/coupling_view.png">
</p>
<p align="center"><em>The interactive view of sub-047, on the direct Granger causality: theta power and the slow (LF) heart rhythm. Arrows point in the direction tested; dashed: significant before correction only (here frontal and posterior theta -> heart, as in the report); solid: after correction (none in this recording).</em></p>

From a PPG (`'heart_signal','ppg'`), the pulse beats are shifted back to the heartbeats by the pulse arrival time (`'ppg_transit'`, 252 ms by default for the pulses timed at their steepest rise; `'auto'` measures it from an ECG channel), and the coupling then agrees closely with the ECG's (57 recordings with both). Respiration is better taken from a respiration channel or an ECG than from the PPG. The coupling is with the heart period: the coherence of the raw EEG with the raw ECG or PPG waveform is the cardiac field, measured by the HEP.

The measures, their tests and their validation on simulated and real recordings: [docs/methods.md](docs/methods.md#3-brain-heart-coupling).

### 7. Intracranial EEG (sEEG, ECoG)

BrainBeats runs the HEP analysis on intracranial recordings, contact by contact. Data from the [iEEGLAB](https://github.com/sccn/iEEGLAB) plugin, or with at least half of the channels typed SEEG, ECOG or DBS, are recognized as intracranial (`'datatype'` forces it either way). Preprocess the contacts first (bad contacts, line noise, 0.5-Hz high-pass, a bipolar or Laplacian montage) with the ECG kept out of these steps, and run BrainBeats with `'clean_eeg'` off: its cleaning (bad channels by correlation, average reference, ASR, ICLabel) is made for scalp EEG and is refused on intracranial data. iEEGLAB keeps the ECG (and PPG) out of its steps by itself: its import reads them with the contacts and keeps them aside, unfiltered (`EEG.ieeglab.heart`), and BrainBeats puts them back.

```matlab
% iEEGLAB: the recording (its ECG kept aside), contacts preprocessed, bipolar montage, 512 Hz
EEG = ieeglab_import(file);
EEG = ieeglab_load(EEG, struct());
EEG = ieeglab_preprocess(EEG, struct('apply_highpass',true, 'highpass',0.5, 'apply_notch',true, 'notch',60, ...
    'line_method','fit', 'remove_bad_channels',true, 'apply_epoch',false, 'apply_car',false, ...
    'apply_baseline',false, 'plot',false));
EEG = ieeglab_apply_montage(EEG, ieeglab_montage(EEG, 'bipolar'), false);
EEG = pop_resample(EEG, 512);

% BrainBeats: the ECG back; HEP, HRSP and HRPC of every contact against surrogate heartbeats;
% phase reset or added wave
HEP = brainbeats_process(EEG, 'analysis','hep', 'heart_signal','ecg', 'heart_channels',EEG.ieeglab.heart.labels(1), ...
    'clean_eeg',false, 'hep_surrogates',100);
```

<p align="center" width="100%">
  <img width="90%" alt="Heartbeat-evoked responses of an sEEG recording" src="figures/ieeg_hep.png">
</p>
<p align="center"><em>OpenNeuro ds004696 sub-07 at rest (Ojeda Valencia et al., 2024; 168 bipolar pairs, 430 heartbeats). (a) HEP of every pair against 1000 surrogate heartbeat trains (z), outlined where family-wise significant; (b) the two pairs of lead LK, with the 95% range of their surrogates and the ECG (grey); (c) HRSP and (d) HRPC of LK4-LK5. The response starts before the R-peak, and without a pulse recording it cannot be told apart from arterial pulsation (see Good to know). Script: iEEGLAB's <a href="https://github.com/sccn/iEEGLAB/blob/main/validation/hep_brainbeats_ds004696.m">validation/hep_brainbeats_ds004696.m</a>.</em></p>

On intracranial data there are no scalp maps or scalp ROI: the HEP figure shows every contact against the latencies, the QRS map is given per contact, and the single-contact plots show `'hep_roi'` or else the contact with the largest effect after 150 ms (for display; the test is family-wise over all contacts). Channels that are not contacts (ECG, scalp EEG, triggers) are left out by their type.

**Phase reset or added wave?** A response locked to the heartbeat can come from two mechanisms (Sauseng et al., 2007; Park et al., 2018). In a *phase reset*, the ongoing rhythm realigns its phase at each heartbeat: the phase locks (HRPC rises) but no power is added, so the power that became locked (evoked) is taken from the power that is not (non-locked). In an *added evoked response*, a wave is added on top of the ongoing rhythm at each heartbeat: the total power rises by the power of that wave. On intracranial data BrainBeats tests this for every contact (`'hep_phase_power'`, on by default with surrogates): in the theta band (4-8 Hz, `'hep_pp_band'`; below 4 Hz is the pulse) and 100 to 300 ms after the R-peak (`'hep_pp_window'`), where Park et al. (2018) found the phase locking, it compares the phase locking (family-wise over contacts) and the change of total, evoked and non-locked power from before the R-peak with the surrogate heartbeats. The reset index (1 - total change / evoked gain) is 1 for a pure phase reset and 0 for a pure added wave, and classes each phase-locked contact: phase reset, additive evoked, mixed, or unclear when the locked power is too small to tell. It prints a short report and draws one figure (`HEP.brainbeats.phase_power`).

<p align="center" width="100%">
  <img width="90%" alt="Phase reset or added wave, on simulated contacts" src="figures/ieeg_phase_power_sim.png">
</p>
<p align="center"><em>Simulated contacts with a known mechanism (<a href="tests/test_phase_power.m">tests/test_phase_power.m</a>): R1 and R2 restart a 6-Hz rhythm at each heartbeat, A1 gets a 6-Hz wave added at each heartbeat. (A) Phase locking against the total power change, every contact; dashed, the family-wise threshold. (B) Phase-locked contacts: on the diagonal the power rose by the power of the locked wave (additive), on the zero line it did not rise (phase reset). (C, D) The contact with the strongest locking: its phase locks while its total power stays within the surrogates (grey), because the evoked power rises as the non-locked power falls.</em></p>

<p align="center" width="100%">
  <img width="90%" alt="Phase reset or added wave, on an sEEG recording" src="figures/ieeg_phase_power.png">
</p>
<p align="center"><em>The same test on ds004696 sub-07 at rest. Three pairs are phase-locked to the heartbeat (LK4-LK5, LK6-LK7, RX4-RX5), but the locked power is at most 2% of their theta power, less than their power changes by chance (grey band in D): all three are unclear, and phase locking and power change are unrelated across contacts (r = -0.03), as Park et al. (2018) found.</em></p>

### Outputs

- Everything is in `EEG.brainbeats` (or `HEP.brainbeats`): parameters, heartbeats and their quality, features, HEP, HRSP, HRPC, surrogate statistics, brain-heart coupling, QRS map, and values of each heartbeat before its QRS for group-level models.
- With `'save'` (on by default), the results are saved next to the input file.
- After a run from the window, `eegh` gives the equivalent command line.


## Good to know

**HEP, HRSP and HRPC** (`'analysis','hep'`, sections 2 and 3)
- The heart artifact is not removed by default. On our test data, every removal method either found nothing to remove or also removed heartbeat-locked brain activity. Check the QRS map (`HEP.brainbeats.cfa`) and the heart-locked amplitudes BrainBeats prints, and compare the ECG between conditions. The removal options and the measurements are in [docs/methods.md](docs/methods.md#heart-artifact).
- The surrogate control (`'hep_surrogates'`, `HEP.brainbeats.surrogate`) tests whether the HEP is locked to the heartbeats. It does not test a brain origin (the heart artifact is heartbeat-locked too) or a difference between conditions.
- Without `'clean_eeg'`, the EEG must already be high-pass filtered: BrainBeats stops otherwise.

**Intracranial EEG** (section 7)
- Interictal discharges give sEEG heavy tails, which make the surrogate HEPs heavy-tailed and the max statistic blind (on ds004696 sub-07, threshold |z| = 10.2). BrainBeats clips each contact's data at 10 robust SDs before the HEP measures and their surrogates, for real and surrogate heartbeats alike (`'hep_winsor'`, 0 to turn off): 0.18% of the samples there, threshold 4.7, and no family-wise point in 200 time-shifted heartbeat trains. The share clipped is in `HEP.brainbeats.preprocessings.hep_winsor`.
- Subtracting the HEP from each heartbeat removes the phase locking in both mechanisms, so it cannot tell a phase reset from an added wave (Sauseng et al., 2007); the power can, when the locked part is large enough (the phase-versus-power test).
- A heartbeat-locked response in a contact is not yet a neural one. Near 0 ms and following the ECG, it is the QRS complex reaching a bipolar pair; local, starting before the R-peak or in white matter, it may be arterial pulsation. Check the latency, the polarity along the lead, the HEP before the R-peak, and record a pulse (PPG) if you can.

**HRV features** (`'analysis','features'`, `EEG.brainbeats.features.HRV`, sections 4 and 5)
- Occasional ectopic beats are corrected. Frequent ones (e.g. bigeminy) or atrial fibrillation give a warning: all HRV values are then unreliable.
- Heart rhythm coherence (`HRV.frequency.coherence`) follows HeartMath's published method with a wider peak (0.0625 Hz instead of 0.030 Hz, to hold the whole peak of the spectrum computed here), and their devices' spectral settings are not published: compare the scores within BrainBeats, not with emWave or Inner Balance scores.

**HRV and EEG features**
- Fuzzy entropy (`HRV.nonlinear.FE`, `EEG.nonlinear.FE`) changed in v1.7 (now from ASCENT): do not pool it with values from older versions.

**Brain-heart coupling** (`'analysis','coupling'`, section 6)
- A direction from scalp data can come from a third, unrecorded source that reaches the heart and the cortex at different delays (arousal, scalp muscle activity): read "precedes", not "drives". Beta-band links can be muscle activity.
- Without a respiration channel, HF coupling may be the respiratory drive of both. Respiration derived from the ECG or the PPG removes only part of it.
- It replaces the experimental brain-heart coherence of earlier versions (`'coherence'` now runs the coupling). It is not heart rhythm coherence, which is an HRV feature.


## Documentation

- `brainbeats_tutorial.m`: every method on the sample data, from the command line.
- `help brainbeats_process`: all options.
- [docs/methods.md](docs/methods.md): the methods in detail, with the measurements behind each choice.
- [CHANGELOG.md](CHANGELOG.md): version history, and how each version changes results.
- [tests/README.md](tests/README.md): tests and validation scripts.
- JoVE [article](https://www.jove.com/t/65829/brainbeats-as-an-open-source-eeglab-plugin-to-jointly-analyze-eeg) and [video](https://www.jove.com/v/65829/author-spotlight-advancing-study-brain-heart-interplay-with) (v1.4: the menus and some defaults have changed since).


## Citation

Cannard, C., Wahbeh, H., & Delorme, A. (2024). BrainBeats as an Open-Source EEGLAB Plugin to Jointly Analyze EEG and Cardiovascular Signals. Journal of visualized experiments: JoVE, (206).

<details>
<summary>BrainBeats was used or cited in</summary>

Abdollahpour, N., & Artan, N. S. (2025). Significant interactions in infant operculum regions when exposed to a bilingual environment: a resting-state fNIRS study. Neurophotonics, 12(4), 045012-045012.

Abdullah, J.et al. (2025). Mathematical Decoding of the Correlation Between Different Organs' Activities: A Review. Fractals, volume 33, issue: 09.

Liu, P., Gao, Y., Ballegaard, M., & Puthusserypady, S. (2025, July). A Novel Framework for Real-Time ECG and Blood Pressure Signal Analysis: Enhancing Accuracy and Interaction through Dynamic Quality Evaluation. In Annual International Conference of the IEEE Engineering in Medicine and Biology Society. IEEE Engineering in Medicine and Biology Society. Annual International Conference (Vol. 2025, pp. 1-7).

Carbone, F., Silva, M., Leemann, B., Hund-Georgiadis, M., & Hediger, K. (2025). Registered Report Stage I: Neurological and physiological effects of animal-assisted treatments for patients in a minimally conscious state: a randomized, controlled cross-over study. Neuroscience.

Balasubramanian, K. et al. (2025). Complexity Measures in Biomedical Signal Analysis: A Clinically-Grounded Survey Across EEG, ECG, Intracranial Pressure, and Photoplethysmogram Modalities. IEEE Access.

Remiszewski, M. (2025). Long-term Aerobic Exercise Enhances Interoception and Reduces Symptoms of Depression and Anxiety in Physically Inactive Young Adults: A Randomized Controlled Trial. Psychology of Sport and Exercise, 102939.

Chowdhury, et al. (2025). Neural Signals, Machine Learning, and the Future of Inner Speech Recognition. Frontiers in Human Neuroscience, 19, 1637174.

Naaz, R., & Ahmad, S. (2025). ECG Data Mining Approach for Detection of Arrhythmia Using Machine Learning. In 2025 3rd International Conference on Device Intelligence, Computing and Communication Technologies (DICCT) (pp. 52-57). IEEE.

Cheng, X., Maess, B., & Schirmer, A. (2025). A Pleasure That Lasts: Convergent neural processes underpin comfort with prolonged gentle stroking. Cortex.

Georgaras, E., & Vourvopoulos, A. (2025). Physiological assessment of brain, cardiovascular, and respiratory changes in multimodal motor imagery brain-computer interface training. Research in Biomedical Engineering and Technology, 12(1), 2471680.

Park, S., Ha, J., & Kim, L. (2025). Improving single-trial detection of error-related potentials by considering the effect of heartbeat-evoked potentials in a motor imagery-based brain-computer interface. Computers in Biology and Medicine, 195, 110563.

Perez, T. M., Drake, E., & Sullivan, S. (2024). Assessing central nervous system and peripheral nervous system functioning in resting and non-resting conditions in a healthy adult population: A feasibility study. Chiropractic Journal of Australia (Online), 51(1), 1-32.

Akuthota, S., Rajkumar, K., & Janapati, R. (2024). Intelligent EEG Artifact Removal in Motor ImageryBCI: Synergizing FCIF, FCFBCSP, and Modified DNN with SNR, PSD, and Spectral Coherence Evaluation. In 2024 International Conference on Circuit, Systems and Communication (ICCSC) IEEE.

Ingolfsson et al. (2024). Brainfusenet: Enhancing wearable seizure detection through eeg-ppg-accelerometer sensor fusion and efficient edge deployment. IEEE Transactions on Biomedical Circuits and Systems.

Fields, C., et al. (2024). Search for entanglement between spatially separated Living systems: Experiment design, results, and lessons learned. Biophysica, 4(2), 168-181.

Cannard, C., Delorme, A., & Wahbeh, H. (2024). Identifying HRV and EEG correlates of well-being using ultra-short, portable, and low-cost measurements. bioRxiv, 2024-02.

Arao, H., Suwazono, S., Kimura, A., Asano, H., & Suzuki, H. (2023). Measuring auditory event‐related potentials at the external ear canal: A demonstrative study using a new electrode and error‐feedback paradigm. European Journal of Neuroscience, 58(11), 4310-4327.

Goodwin, A. J., et al. (2023). The truth Hertz—synchronization of electroencephalogram signals with physiological waveforms recorded in an intensive care unit. Physiological Measurement, 44(8), 085002.

</details>


## License

GPL-3.0 or later (see LICENSE). The signal quality functions include code from the PhysioNet Cardiovascular Signal Toolbox and from J. Behar (GPL), the filters from C. Kothe (GPL), the surface Laplacian from the CSD toolbox (J. Kayser, GPL), the individual alpha frequency from restingIAF (A. W. Corcoran), the scalp maps from EEGLAB's headplot, and two small utilities (progressbar; gong, by J. Gooden). GEDAI, installed on request, has its own noncommercial license.
