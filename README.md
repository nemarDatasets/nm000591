[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000591-blue)](https://doi.org/10.82901/nemar.nm000591)

# Companion dataset to an open-source toolbox for Multi-patient Intracerebral EEG Analysis (MIA)

## What this dataset is

BIDS (derivative) iEEG dataset: Companion dataset to an open-source toolbox for Multi-patient Intracerebral EEG Analysis (MIA). This deposit contains 15 participant(s); 15 iEEG recording(s); task(s): naming. Source record: https://zenodo.org/records/4767855.
Derivative NEMAR BIDS release of picture-naming SEEG epochs from Zenodo record 10.5281/zenodo.4767855 (concept 10.5281/zenodo.4767854). The record is openly released under the licence quoted below.


## Citation and contact

A.-Sophie Dubarry, Catherine Liégeois-Chauvel, Agnès Trébuchon, Christian Bénar, F.-Xavier Alario. "Companion dataset to an open-source toolbox for Multi-patient Intracerebral EEG Analysis (MIA)". https://zenodo.org/records/4767855. This deposit is a converted from upstream recordings BIDS conversion of that release.

## Source and licence
- Zenodo: "Companion dataset to an open-source toolbox for Multi-patient Intracerebral EEG Analysis (MIA)",
  A.-Sophie Dubarry, Catherine Liégeois-Chauvel, Agnès Trébuchon, Christian Bénar, F.-Xavier Alario (2021).
  doi:10.5281/zenodo.4767855 (concept record 10.5281/zenodo.4767854).
- Licence stated by the record: "Creative Commons Attribution 4.0 International" (CC-BY-4.0).
- Record description: "Human Intracranial data collected in a picture naming task as described in: Dubarry, A.S., Llorens,
  A., Trébuchon, A., Carron, R., Liégeois-Chauvel, C., Bénar, C.G., Alario, F.X., 2017. Estimating Parallel Processing in a
  Language Task Using Single-Trial Intracerebral Electroencephalography. Psychological Science 28, 414-426. This data was
  collected by Anais Llorens and organized as a MIA (open-source toolbox) database."

## Why this is a DERIVATIVE dataset
The release has only single-trial epochs (3 s each, -1 s to +2 s around picture onset, 1000 Hz) per patient, not continuous
recordings. Each patient's epochs are concatenated in release order into one run (`RecordingType` = epoched); the run is
therefore discontinuous at every epoch boundary (every 3000 samples).

## Contents
- 15 patients (`sub-PTxx` = release `PT_xx`), task `naming`, 1307 epochs, 1.089 h of epoched signal.
- Values: float32, bit-identical to the release array `F` (channels x time x trials), checked for every run. The release gives
  no unit and no reference, so channels.tsv `units` and `reference` are `n/a` (the amplitudes are of the order of tens to
  hundreds, consistent with microvolts, but this is not stated).
- `events.tsv`: one `epoch` row per epoch, a `picture_onset` row at time zero, and `vocal_response_onset` at picture onset +
  response time when the response falls inside the epoch. Response times come from `DENOVIS_Rts_MIA.xlsx` (rows with
  `indata` = 1, in `order`, matched to the epochs only when their number equals the number of epochs; otherwise `n/a`).
- Electrodes: no coordinates in the release. `electrodes.tsv` (space-Other, x/y/z = n/a) carries the authors' side and
  region labels from `loc_table_MIA.xlsx` verbatim.
- `sourcedata/zenodo-4767855/`: all release MAT files (only the MAT text-header creation day set to 01; data bytes
  identical) and the two spreadsheets as TSV. The release field `Favg` (trial average) stays in the MAT files only.

## Ethics

Comité de Protection des Personnes (CPP, France); written informed consent from patients or legal representatives (Dubarry et al. 2017, Psychological Science 28(4):414-426, doi:10.1177/0956797616681296).

## Licence and ethics status (2026-12-02)

- Licence recorded for this deposit: CC-BY-4.0 (matching the open licence stated by the source record).
- Ethics approvals recorded in dataset_description.json: Comité de Protection des Personnes (CPP, France); written informed consent from patients or legal representatives (Dubarry et al. 2017, Psychological Science 28(4):414-426, doi:10.1177/0956797616681296)..

## At a glance

- 15 participant(s); task(s): naming (conversion is converted from upstream recordings).

## Conversion

Converted to BIDS iEEG (`DatasetType`: `derivative`) using Authors' MIA database export, dep1023_conv.py without altering the underlying signal values. Sidecar sampling frequency: 1000.0 Hz.
