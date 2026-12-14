# fmri-qc-raw

English | [中文](README.md)

An intake check for raw fMRI data. It answers one question right after the data comes off the scanner: **can this dataset be used, and if not, which runs are the problem and why.**

It is also a [Claude Code](https://claude.com/claude-code) skill. Clone it into `~/.claude/skills/fmri-qc-raw` and drive it in natural language, or run the scripts directly from the command line without Claude Code.

```bash
git clone https://github.com/Aliceconan/fmri-qc-raw ~/.claude/skills/fmri-qc-raw
```

> Naming: the skill and the repository are called `fmri-qc-raw`, but the script name (`qc_raw.py`) and the BIDS output path (`derivatives/qc-raw/`) are unchanged, so existing output directories and `--rejudge` keep working.

This README is the only English document. `SKILL.md`, the reference notes, the report and the `reason` strings in the output tables are in Chinese.

## What it checks

Ordered by how much it pays to find the problem early. Missing data and protocol drift are worse than head motion, because once the participant has left you cannot get the data back.

| Layer | What is checked | Typical problems |
|---|---|---|
| **0 Shim** (DICOM stage) | Shim box vs. imaging volume; consistency of positioning and shim results across runs | Misplaced shim box, reverse-PE image that did not inherit the positioning, AP/PA acquired under different B0 fields |
| **1 Completeness** | Whether all runs are present, whether each has enough volumes, whether anat / fmap / json / events exist | Aborted runs, scanner stopped midway, missing sidecars |
| **2 Consistency** | TR, slice count, voxel size, matrix, TE, flip angle and PE direction across runs and participants | The operator changed the protocol; one participant was scanned with different parameters |
| **3 Head motion** | Six motion parameters, FD, enorm, maximum displacement; within-run and between-run computed separately | Motion above threshold, large head shifts between runs |
| **4 Signal** | Outlier fraction, DVARS, tSNR, signal drift, non-steady-state volumes | Dummy scans not fully discarded, coil faults, spike artifacts |

No registration to T1 or to a template. Head motion comes from an EPI-to-EPI rigid-body estimate with `3dvolreg`.

## Two entry points with different inputs

```
DICOM ──bids-convert──> bids/ ──qc_raw.py──> derivatives/qc-raw/
  │
  └──qc_shim.py──> qc_shim.tsv    ← only possible here: the shim box never reaches the BIDS sidecar
```

- **`qc_raw.py` takes BIDS** (layers 1–4). It does not take a flat DICOM directory.
- **`qc_shim.py` takes DICOM only** (layer 0) and has to run before conversion.

### qc_raw.py

```bash
# minimal
python3 scripts/qc_raw.py --bids /path/to/bids

# with a config, in parallel
python3 scripts/qc_raw.py --bids /path/to/bids --config qc_config.yaml --jobs 8

# re-judge with new thresholds without recomputing the metrics (takes seconds)
python3 scripts/qc_raw.py --rejudge /path/to/bids/derivatives/qc-raw --config qc_config.yaml
```

Outputs: `qc_raw_runs.tsv` (one row per run, 76 columns, including status and reason), `qc_raw_subjects.tsv` (the list of usable participants), `report.html`, `summary.txt`, and per-run motion time series with column names compatible with BIDS confounds. The exit code is 1 if any run fails.

### qc_shim.py

The shim box (Siemens' adjustment volume) exists only in the ASCCONV text block of the private DICOM header `(0029,1020)`. **dcm2niix does not write it to the BIDS sidecar**, so the information is gone for good once the data has been converted.

```bash
python3 scripts/qc_shim.py --dicom /path/to/dicom_session
python3 scripts/qc_shim.py --dicom /path/to/dcm -o out/     # write tsv + json
python3 scripts/qc_shim.py --dicom /path/to/dcm --verify    # check the coordinate convention on this scanner model
```

It depends only on pydicom and numpy, not on AFNI. About 3.5 seconds for ~4000 files.

Vendor limits: full geometry is available only from Siemens classic DICOM / `.IMA`. On the XA line the private tags moved to `(0021,xxxx)` and may be stripped on export; GE usually has no separate shim box; Philips usually records the shim mode but not the geometry. When the information cannot be read, the script says why and exits normally. It does not report a pass.

## Problems it has caught on real data

Each one is documented in full, with how to reproduce it, in [`references/pitfalls.md`](references/pitfalls.md) (Chinese).

- **The shim box was frozen at the protocol template value and did not follow the FOV.** Across four consecutive sessions the shim box centre was identical to the last digit, while the imaging volume was repositioned to each participant's head. In the worst session the two were 18.8 mm apart with a 15.15° difference in normal direction, so the shim was optimised over tissue offset from what was being imaged. `sAdjData.lCoupleAdjVolTo` was `1` in sessions where the box followed and in sessions where it did not, so **that field cannot be used as the criterion**.
- **When the reverse-PE image and the functional image have different affines, `fslmerge` misaligns them silently.** `fslmerge` stacks voxels and neither reads the affine nor resamples. In one measured case the in-plane difference was 4.100°: the centre barely moved, but the misalignment grew linearly with distance from the centre and reached 6.44 mm (5.4 voxels) at the edge of the FOV. The topup model has no rotation term and will try to explain it as PE displacement.
- **The reference for between-run displacement must not be the registration base volume.** The base volume is chosen by minimum outlier count and can sit at the edge of the head-position distribution. When that happened, four runs with consistent head position were all marked fail and the one outlying run was marked pass, which is the opposite of the truth.

## Relation to MRIQC

The two tools answer different questions. They can be run one after the other; it is not a choice between them.

- **fmri-qc-raw** covers what matters right after acquisition: whether the data are complete, whether the protocol was changed, whether the shim box was placed correctly. It then gives every run a pass / warn / fail with a reason, and exits non-zero when anything fails, so it can sit in a pipeline. Thresholds live in a YAML file and `--rejudge` re-applies them.
- **[MRIQC](https://mriqc.readthedocs.io/)** computes a standardised set of image quality metrics (IQMs), produces visual reports per participant and per group, and also covers structural (T1w / T2w / FLAIR) and diffusion images. It gives metrics and plots. For functional data there is no pass / fail verdict (its documentation mentions only a classifier trained on T1w images that flags low-quality structural scans), so deciding which runs are usable is left to the researcher.

| | fmri-qc-raw | MRIQC |
|---|---|---|
| Shim box, positioning pairs, transmit calibration (read from DICOM) | Yes | No |
| Completeness: run count, volume count, anat / fmap / sidecar / events | Yes | Not checked; `--min-bold-length` only drops runs that are too short |
| Parameter consistency across runs and participants | Yes | Not compared; BIDS metadata is only recorded in the output |
| Head motion | FD, enorm, within-run and between-run displacement | FD (`fd_mean` `fd_num` `fd_perc`), each run on its own, no between-run metric |
| Signal | Outliers, DVARS, tSNR, drift, non-steady-state volumes | DVARS, tSNR, outliers (AOR) and non-steady-state volumes, plus ghosting (GSR), smoothness (FWHM), EFC, FBER, GCOR and others |
| Structural and diffusion QC | No | Yes (T1w / T2w / FLAIR / DWI) |
| Visualisation | A single `report.html` with per-run traces | Per-run reports (including a carpet plot) and group reports |
| Pass / fail decision | Yes, with reasons | None for functional data |
| Runtime environment | AFNI plus a few Python packages | Docker / Singularity, or a pip install plus AFNI, ANTs and FreeSurfer (SynthStrip) |
| Data leaving the machine | Never goes online | Uploads anonymised metrics to a public database by default; `--no-sub` turns it off |

Suggested order: run `qc_shim.py` and `qc_raw.py` on the day of the scan, so that a missing run, a lost sidecar or a misplaced shim box is found while the participant can still be called back. Once the data pass, run MRIQC if you want the fuller set of signal metrics or structural QC, then go on to fMRIPrep.

The head motion and signal layers overlap. FD is the same formula on both sides (the sum of absolute frame-to-frame differences of the six parameters, with rotations converted to displacement on a 50 mm sphere), and MRIQC's default threshold for counting high-motion frames is 0.2 mm. The same formula does not mean the same numbers: FD follows the motion estimate, and MRIQC's own documentation notes that `fd_mean` changes with the head-motion-correction engine. Compare trends and magnitudes between the two tools and do not expect frame-by-frame equality. tSNR and DVARS differ in details such as masking and standardisation and should not be compared directly.

The MRIQC column was checked against the documentation for version 26.1.1 (released 2026-11-11) on 2026-12-14. MRIQC changes quickly, and its documentation takes precedence.

## Dependencies

| | |
|---|---|
| `qc_raw.py` | AFNI (`3dvolreg` `3dToutcount` `3dTstat` `3dAutomask` `3dmaskave` `3dTto1D`), numpy, nibabel; pyyaml and matplotlib are optional |
| `qc_shim.py` | pydicom, numpy |

## Verified agreement

`framewise_displacement` is Power FD (r = 50 mm). On real data it differs from `nipype.algorithms.confounds.FramewiseDisplacement`, which is what fMRIPrep uses, by **2e-16 per frame**. This column can therefore be checked directly against the fMRIPrep column of the same name. If the two disagree, the cause is the motion estimate or the reference volume, not the formula.

Conversion details, sign conventions and the full verification record are in [`references/metrics.md`](references/metrics.md) (Chinese).

## Documentation

- [`SKILL.md`](SKILL.md) — full usage, arguments, how to read the results
- [`references/metrics.md`](references/metrics.md) — definition and unit of each metric, AFNI→BIDS conversion, verification record
- [`references/pitfalls.md`](references/pitfalls.md) — known pitfalls, ordered by whether they can lead you to a wrong conclusion
- [`templates/qc_config.yaml`](templates/qc_config.yaml) — threshold config template

These are in Chinese. The default thresholds are for 3T EPI at 3 mm. **At 7T or high resolution you must change `tsnr_warn/fail`**, otherwise every run is a false alarm.

## License

MIT
