# Reproduce the allulose–sucrose paper

This study compares allulose, a sweetener with few calories, with sucrose
(table sugar) and water in mice. It examines feeding behavior and markers of
brain activity after prior exposure, focusing on the hypothalamus, which helps
regulate appetite.

This repository contains code and source tables for **all 13 figures
(1–5 and S1–S8)**. It includes analysis scripts, figure source tables, saved
human microglial labels and trained-model downloads. The workflow retrieves
microscopy datasets from Zenodo and combines them with the figure graphics,
analysis scripts and portable numerical inputs in this repository.

## Version 2

The [GitHub release](https://github.com/cfarkas/allulose-sucrose-hypothalamus/releases/tag/v2.0.0) and
[Zenodo version 2](https://doi.org/10.5281/zenodo.25511745) provide the revised
manuscripts, study calendar, Figure 4 immunoblots and animal-level spatial
analyses. Both repositories contain the same four ZIP archives. The DOI in
the manuscripts now resolves to the public record.

## Author information

The [current manuscript byline](manuscript-authors.csv) lists 21 authors in
the order used in both journal formats. Matías A. Carrillo-Muñoz of
Universidad Católica de la Santísima Concepción follows Daniela Mennickent
and precedes Ricardo Flores of Universidad San Sebastián. Matías provided the
D-allulose used in the study, assessed its purity and reviewed the manuscript.

The [release plan](release_plan.json) describes the original 18-creator
data and software release. The four original Zenodo records retain their
publication dates.

## Study calendar

The authors confirmed **2 April 2025** as the start of single-bottle
exposure for cages E1–E12. The archived weight and bottle files date the
readings to January 2025, before the ethics certificate of 31 March 2025.
The authors attributed the discrepancy to an error in recording dates.
The working tables for Figures 1, S1 and S2 use the author-confirmed calendar
in both Date and RecordedDate. DateBasis identifies the correction.
The [calendar register](figures/Fig1/provenance/Study_dates.csv) preserves
the source dates. The shift of 80 days leaves the elapsed times, measured
values and analysis windows unchanged.

| Event | Archived date | Author timeline | Analysis label |
| --- | --- | --- | --- |
| Start of exposure | 12 Jan 2025 | 2 Apr 2025 | No reading |
| First reading | 13 Jan 2025 | 3 Apr 2025 | 1 |
| Second reading | 15 Jan 2025 | 5 Apr 2025 | 3 |
| Reading before the transfer of FR5-4 | 17 Jan 2025 | 7 Apr 2025 | 6 |
| Follow-up | 20 Jan 2025 | 10 Apr 2025 | 9 |
| Follow-up | 22 Jan 2025 | 12 Apr 2025 | 11 |

The [study calendar](figures/Fig1/provenance/Study_dates.csv) also covers the
separate August 2025 water series and the October–November 2025 two-bottle
experiment. Both retain their recorded dates.

The authors confirmed **15 April 2025** as the start of the Figure 2C series.
The [three image records](figures/Fig2/source_data/panel_C_image_dates.csv)
give the original CZI acquisition dates of 17 June, 4 August and 6 August 2025.
Individual tissue collection dates are unavailable.

For the separate immunoblot cohort, the authors confirmed collection of eight
basal hypothalamus samples on 27 November 2026. UMEB authorized access from
17 through 27 November 2026. The original scans and published Zenodo records
are unchanged.

### Treatment and cage labels

E10 was a water cage. The working Treatment field uses Water for FR5-4 and FR6-2. ArchivedTreatment preserves the original labels. FR5-4 moved from E2 (allulose) to E10 after the measurement on 7 April 2025. Only the pre-transfer E2 measurements entered the primary comparison. POMC and Mixed describe the cages for this transfer. The genotype of FR8-1 in E9 remains unknown. NPY labels the bottle volume record only.

### Supplementary records

The [Hoja 2 correction table](figures/FigS4/source_data/Hoja_2_weight_corrections.csv)
identifies 16 weights stored as dates in the archived workbook. The Figure S4
analysis uses Hoja 4 with validation against Hoja 3. Its results are unchanged.

For Figure S5, the [NPY-M record](figures/FigS5/source_data/NPY_M_acquisition_date.csv)
gives **6 July 2026** as the acquisition date confirmed by the authors. The
original folder and acquisition ID retain their 10 July prefix for linking
the images, masks and annotations.

## 1. Prepare your computer

Use a computer with:

- **A 64-bit Linux operating system and an Intel or AMD processor.** A GPU is not needed.
- **About 800 GB of free disk space** and **at least 32 GiB of available RAM**.
- **Python 3.10 or newer, Git, and Conda.** [Install these first if needed →](SETUP.md)

**The download is about 240 GB.** Keeping the download and unpacked data takes
about 560 GB, with extra space needed while the program runs. If the data and
`/tmp` are on different drives, allow 700 GB on the data drive and 100 GB in
`/tmp`. The program checks these space and memory allowances before downloading.

Native Windows and macOS are not supported by this workflow. Use a suitable
Linux computer or server.

## 2. Clone the repository, download the data and run

### Paper and data on Zenodo

The automated workflow uses the four original records listed below.
The preparation command below downloads, verifies and unpacks them, then sets
up the scientific environments. Individual records do not need to be downloaded
manually.

| Contents | Zenodo record |
| --- | --- |
| Original software, manuscript and figure files | [22265239](https://zenodo.org/records/22265239) |
| Main-figure data (1–5) | [22265241](https://zenodo.org/records/22265241) |
| Supplementary-figure data (S1–S5) | [22265243](https://zenodo.org/records/22265243) |
| Full-resolution tissue scans for Figure S3 | [22284125](https://zenodo.org/records/22284125) |

Open **Terminal** in the folder where you want to keep the project. Run these
commands in order, waiting for each one to finish successfully:

```bash
# Clone the repository and enter its directory
git clone https://github.com/cfarkas/allulose-sucrose-hypothalamus.git
cd allulose-sucrose-hypothalamus

# Download and verify the data, then prepare the scientific environments
python3 reproduce.py --prepare-only

# Run the figure workflow using the prepared data and software
python3 reproduce.py
```

`--prepare-only` stops before figure generation. The final command reuses the
prepared inputs and environments, runs the figure workflow, and checks its
outputs. The default microglial review branch uses the saved human choices
and matching candidate classifier.

**Keep the terminal open and the computer awake.** Downloading may take several
hours. Total runtime for the thirteen-figure workflow has not been benchmarked.

When everything has passed, you will see:

```text
SUCCESS: All 13 figures reproduced and verified.
```

## 3. Find your results

Inside this repository, open:

- `Paper/Fig1/` through `Paper/Fig5/` for the main figures.
- `Paper/FigS1/` through `Paper/FigS8/` for the supplementary figures.

Each folder contains PNG/PDF figures and a `source_data/` folder with plotted
values and statistics. Complete figures are in English; individual panels and
legends are available in English and Spanish. Run logs are saved in `logs/`.

## Figures and analyses

| Figures | Contents |
| --- | --- |
| 1, S1 and S2 | Single-bottle fluid consumption and body-weight change |
| 2–4 | Hypothalamic c-FOS labeling, NPY/POMC co-labeling and spatial profiles |
| 5 and S6 | Glial signals, microglial morphology and comparison with human review |
| S3 | Liver, kidney and spleen histology |
| S4 | Two-bottle consumption and food intake |
| S5 | ACTH/CLIP-associated c-FOS labeling after first oral exposure |
| S7 and S8 | Cellpose training and pilot-based sample-size estimates |

The [figure guide](FIGURE_GUIDE.md) links every complete figure, panel set,
caption and source table, including [Figure 2](figures/Fig2/).
[Download all 74 Spanish individual panels](https://github.com/cfarkas/allulose-sucrose-hypothalamus/releases/download/v1.1.0/Spanish_single_panels_v1.1.0.zip)
in PNG and PDF. Combined figure masters are in English.

**Normal runs reuse the 203 saved human microglial choices without prompting.**
To classify the cells yourself and retrain, add the optional flag:
`python3 reproduce.py --do_microglial_choices`.

## Trained models

[Download the 21 project-trained model binaries and 13 training-loss arrays](models/README.md).
The model guide provides SHA-256 checksums, model roles and a download helper,
and identifies the manuscript checkpoints and development candidates.
The [model implementation notes](figures/Fig5/source_data/deep_learning_implementation.md)
describe TinyMorphCNN's architecture and 79,780 parameters, frozen DINOv2
features, downstream fitting, training settings and computational hardware.

## NPY and POMC analysis

Figure 3 includes **five water, three sucrose and three allulose
animals**. Its NPY-associated spatial comparison uses three estimable water
animals and does not reach significance after correction for multiple
comparisons. The Figure 4 spatial comparisons use biological cages and are
nonsignificant. These are exploratory analyses with acquisition/batch and
independence limitations.

The [interpretation notes](MICROSCOPY_AND_INTERPRETATION.md) explain
what ROI normalization controls, why magnification alone does not invalidate
these measurements, the remaining acquisition differences, behavioral units
and the limits of neuronal/glial marker interpretation.

Recompute all current cell-pair moments, spatial curves, envelope tests and
NPY abundance statistics without downloading microscopy:

```bash
python3 -m venv .figures-venv
.figures-venv/bin/python -m pip install -r requirements-figures.txt
.figures-venv/bin/python figures/scripts/shared/recheck_current_statistics.py
```

The [NPY inputs](figures/Fig3/source_data/current_statistics/) and
[POMC inputs](figures/Fig4/source_data/current_statistics/) contain
reviewed cell coordinates, classifications, geometry maps and reference
results. This check begins after segmentation. Raw images for WATER_NPY4–5 are not
included in the Zenodo data; their reviewed coordinates and classifications
are included here for numerical reproduction.

## If something stops

Read the message, fix the reported problem, and run `python3 reproduce.py`
again. Completed downloads are reused. The program stops if a check fails.

To check your computer without downloading or installing anything:

```bash
python3 reproduce.py --check-only
```

For manual commands, checksums, troubleshooting and software requirements,
see the [detailed guide](DETAILED_GUIDE.md).

## Verification and interpretation

Validation includes input checksums, figure/script consistency, numerical
recomputation, bilingual output validation and individual reconstruction checks. A complete
end-to-end replay of all thirteen figures has not been performed. The
[figure guide](FIGURE_GUIDE.md#verification) describes the scope of those checks.

Figure 5's classifier-derived labels are provisional morphological assignments.
The S6 benchmark uses an internal human-review sample; morphology alone does
not establish functional microglial activation.

**Reusing this work:** cite the relevant Zenodo records using their DOIs.
Code is MIT-licensed; original documents and data are CC BY 4.0
([license details](LICENSE)).
