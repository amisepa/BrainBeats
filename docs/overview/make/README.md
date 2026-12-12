# Overview figure

`figures/overview.png` is `docs/overview/overview.html` (layout and text) rendered to PNG. Its plots
are the panels of `docs/overview/panels/`, drawn by these scripts from real recordings. Run them from
this folder in MATLAB, with EEGLAB installed. They use the sample data and, for the 63-channel EEG and
the heartbeat-locked panels, the rest recordings of OpenNeuro ds003838 as EEGLAB datasets
(`sub-XXX_rest.set`, 250 Hz, with the ECG and PPG channels) in `ds003838/derived`, next to the
BrainBeats folder (see `ov_dirs.m`). Intermediate results go to `cache/` (not in git).

| Order | Script | Makes |
|---|---|---|
| 1 | `ov_compute` | `cache/ov_data.mat`: ECG, PPG and NN intervals of sub-047, alpha asymmetry of `dataset.set` |
| 2 | `ov2_final_hep('sub-073','infinity')` | `cache/final_sub-073_infinity.mat`: HEP with ECG regression on channels and ICs (1000 surrogates for the HEP, 500 for the HRSP and HRPC), without removal, and from the PPG (~1 h) |
| 3 | `ov2_panels_a`, `ov2_panels_b('sub-073_infinity')` | the PNGs of `../panels/` |
| 4 | `ov_render` | `figures/overview.png` (Windows, with Microsoft Edge) |

The recording of the heartbeat-locked panels is an illustration, not a typical result: sub-073 was
picked among the 64 for its slow late wave with little alpha ripple (`proxy_classic.m`, a quick ranking
that is not BrainBeats code), and the infinity reference for showing it best. The numbers in the
captions are those printed by `ov2_panels_a` and `ov2_panels_b`: update them when the panels change.
