# resegmentation-nf specification

## Contents
1. Inputs
2. Process
3. Outputs
4. Channel flow
5. Profiles
6. Failure modes

## 1. Inputs

| Input | Required | Description |
|-------|----------|-------------|
| `--run_dir` | yes | AVITI run folder with `RunParameters.json`, `Panel.json` and `Projection/Well<loc>/CP<cycle>_<tile_id>_<channel>.tif`. Local or remote (e.g. `s3://`). Only `RunParameters.json`, `Panel.json`, `RunManifest.json` and the selected tiles' Projection TIFFs are staged into the task (`ALL`, `RANDOM`, `SINGLE_TILE` and the default random draw stage every tile of the selected wells). |
| `--models_dir` | yes | Folder of Cellpose model files: `<base>_2ch` / `<base>_3ch` per model key plus one nuclear model per modality. A missing file is a hard error. |
| `--wells` | no | Comma-separated well locations (e.g. `A1,B2`); limits the run to those wells before tile selection. Default: all wells. |
| `--tile_names` | no | Comma-separated tile ids with no spaces (e.g. `L1R11C09S1,L1R11C10S1`), `ALL` (every tile of the selected wells), `RANDOM` (one random tile per well / tissue section) or `SINGLE_TILE` (one random tile in total). Default: 8 random tiles per well (cell runs) or tissue section (tissue runs), or all of a group's tiles when it has fewer; the draw is seeded (`--reseg_random_seed`). |
| `--reseg_*` | no | Evaluation and custom-model options, see [parameters.md](parameters.md). |

Modality (tissue vs. cell, from `KitType`) and channel layout (2ch vs. 3ch, from `Panel.json`) are auto-detected by the script.

## 2. Process

`RESEGMENTATION` (label `process_high`, overridden in `conf/base.config`) runs one task per run:

```
evaluate_segmentation_models.py ${task.ext.args} --run_dir run --models_dir <models_dir> --output_dir out [--custom_cpsam_path ...] [--custom_cp3_3ch_path ...] [--custom_cp3_2ch_path ...]
```

`run/` is built inside the task from the staged files: `RunParameters.json`, `Panel.json`, `RunManifest.json` and `Projection/Well<loc>/` (symlinks to the staged TIFFs). Nothing else from the original run folder is present (no `TissueSegmentation/` or transcript files).

`ext.args` is composed in `conf/modules.config` from the `reseg_*` params. The task loads every model of the detected modality (plus the 2ch variants on 3ch runs and an optional custom model), segments each tile, computes metrics, ranks the models and builds an HTML report. A GPU is used when `--reseg_gpu` is `auto` and CUDA is available.

**Well masks.** The image metrics of cell runs (PPV, balanced accuracies, visual confluency, mask coverage) score only the pixels inside the well. The masks are cells2stats' "confluency masks", shipped in the pipeline's `bin/masks/<WellLayout>/mask_<orientation>.bin.gz` (3648 x 5472 uint8, 1 = inside the well) and found by the script next to itself; the task log prints `Well masks: <folder>` (or a warning when the folder is missing, in which case the whole tile counts as inside). The orientation comes from the tile's row and column, the 3648 x 1824 restricted field of view uses the central window of the full mask, and an unknown layout falls back to the `TwelveWellStandard` centre mask. `--masks_dir` (or `WELL_MASKS_DIR`) points the script at another folder with the same layout.

**Staged tiles.** With an explicit `tile_names` list, `conf/modules.config` adds `--staged_tiles_only`: only those tiles' images are staged, so the script reads each well's tile count from `RunParameters.json` and treats a well as complete (worst-PPV tile dropped) only when every tile listed for it was evaluated. It is set by the pipeline and not meant to be passed by hand.

## 3. Outputs

Published to `<outdir>/<run_name>/` (the `out/` prefix is stripped):

| Path | Description |
|------|-------------|
| `<run_name>-segmentation-model-evaluation.html` | Self-contained report with a suggested model per well or tissue section, top-6 model views with an outline / mask / difference toggle, and a hover view on the cell count vs mean cell area plot |
| `SuggestedModelManifest.csv` | The run's `RunManifest.json` as a cell screening run manifest CSV ([format](https://docs.elembio.io/docs/run-manifest/cyto-prepare-manifest/)) for cells2stats (`--c2s_run_manifest`): a `[Wells]` table (`WellLocation`, `WellLabel`, `CellType`, `CellDiameter`, plus any custom well columns) with `CellType` replaced by the suggested model for that well (the general model is `Other`, as in the report), and a `[RunValues]` table (`KeyName`, `Value`). When `Other` won at a custom diameter (above 15 px), that diameter is written as `CellDiameter`. A tissue well with sections that disagree gets the model suggested for most sections (tie: lowest summed rank sum, then registry order). Wells that were not ranked keep their `CellType`. Not written when `RunManifest.json` is missing |
| `<run_name>_per_tile_outputs.zip` | The per-tile detail, kept out of the report: `per_tile_summary.csv` (each group's tiles with their top 3 models and whether the tile's top model matches the group's suggestion) and `tiles/<tile>/` with that tile's own files (model ranking CSV, saved segmentation window, comparison picture) |
| `pipeline_info/` | Timeline, report, trace and DAG (under `--tracedir`) |

Only the report, `SuggestedModelManifest.csv` and the per-tile zip are published from the task. `versions.yml` and `run.log` are emitted on channels but not published, and the per-tile / per-well CSVs and plots (packed into `<run_name>_results.zip`) stay in the task work directory.

## 4. Channel flow

```
main.nf: [meta, run_params, panel, run_manifest, images, projection], models_dir, custom_model, custom_model_2ch
  -> RESEGMENTATION_SUBWORKFLOW
       -> RESEGMENTATION -> report, suggested_manifest, per_tile_zip, run_log, versions
```

## 5. Profiles

`docker`, `singularity`, `local`, `tower`, `fusion`, `notaskdir`. Combine with commas, e.g. `-profile tower,docker`.

## 6. Failure modes

| Condition | Behaviour |
|-----------|-----------|
| `run_dir` or `models_dir` missing | Exit before launch |
| `RunManifest.json` missing from `run_dir` | Exit before launch |
| A custom model name or diameter without its model path, a non-positive custom diameter, a CPSAM custom diameter, or duplicate custom model names | Exit before launch |
| `reseg_region_size` without a custom model | Exit before launch |
| Missing JSON key or model file | Script error, task fails |
| A model in `reseg_models` that is not valid for `reseg_run_type`, `reseg_run_type` not `cells`/`tissue`, `reseg_diameter` not positive numbers or without the Other model, `reseg_diameter_channels` not `2ch`/`3ch` or without `reseg_diameter`, `reseg_crop_mode` not `full`/`crop`, `reseg_gpu` not `auto`/`true`/`false` | Exit before launch |
| `reseg_run_type` differing from the run's own type, a 3ch custom model on a 2-channel run, or a 2ch custom model on a 3-channel run with `reseg_skip_2ch` | Script error, task fails |
| Exit status 104 or 130-145 (e.g. OOM) | One retry with more memory/time |
| GPU requested but unavailable | Script warns and falls back to CPU |
