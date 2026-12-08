# Parameter Reference

Complete reference for all resegmentation-nf parameters. Evaluation defaults mirror the original script.

## Input/Output Parameters

### Required

| Parameter | Type | Description |
|-----------|------|-------------|
| `run_dir` | Path | AVITI run folder containing `RunParameters.json`, `Panel.json` and `Projection/Well<loc>/`. Local or remote (e.g. `s3://`). Only `RunParameters.json`, `Panel.json`, `RunManifest.json` and the selected tiles' Projection TIFFs are staged into the task; `ALL`, `RANDOM`, `SINGLE_TILE` and the default random draw (no `tile_names`) stage every tile of the selected wells. `RunManifest.json` is required and staged; `TissueSegmentation/` and transcript files are not (see the README). |
| `models_dir` | Path | Folder with the Cellpose model files (tissue/cell `_2ch`/`_3ch` models and the two nuclear models). Staged into the task. |

### Optional

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `wells` | List/String | all wells | Well locations to run (e.g. `A1,B2`), applied before tile selection. With no `tile_names`, 8 tiles per selected well / tissue section are used. Tiles in `tile_names` must belong to these wells. On the CLI pass a comma-separated string. |
| `tile_names` | List/String | 8 random tiles per well / tissue section | Tile ids (e.g. `L1R11C09S1`), or `ALL` (every tile of the selected wells), `RANDOM` (one random tile per well, or per tissue section on tissue runs) or `SINGLE_TILE` (one random tile in total). On the CLI pass a **comma-separated** string without spaces (e.g. `--tile_names L1R11C09S1,L1R11C10S1`); space-separated values are not supported and only the first tile would be used. |
| `id` | String | last segment of `run_dir` | Task tag. |
| `outdir` | Path | `./results` | Output directory. |

## Evaluation Parameters (`reseg_*`)

| Parameter | Script flag | Default | Description |
|-----------|-------------|---------|-------------|
| `reseg_random_seed` | `--random_seed` | `null` | Seed for the default tile selection (8 per well / section; seed 0 when unset) and for `RANDOM` / `SINGLE_TILE`. |
| `reseg_crop_mode` | `--crop_mode` | `full` | `full` or `crop` (center crop of each tile). |
| `reseg_crop_size` | `--crop_size` | `1024` | Crop size in px (only with `crop`). |
| `reseg_region_size` | `--region_size` | script default 1824 | Normalization region size (cell runs). Requires a custom model. |
| `reseg_nuclear_outlines` | `--nuclear_outlines` | `false` | Draw nuclear outlines (cyan). |
| `reseg_skip_2ch` | `--skip_2ch` | `false` | Skip the extra 2-channel rows on 3-channel runs. |
| `reseg_skip_transcripts` | `--skip_transcripts` | `false` | Tissue runs: do not score the on-target-transcripts-in-cell metric (it is otherwise used whenever at least one tile of a group has transcript files). |
| `reseg_skip_cpsam` | `--skip_cpsam` | `false` | Leave Cellpose-SAM out of the comparison. It is otherwise added as one extra model (cell and tissue runs) whenever the `cpsam_v2` file is in `models_dir`. |
| `reseg_gpu` | `--gpu` | `auto` | `auto`, `true` or `false`. |
| `reseg_args` | (raw) | `""` | Extra arguments appended verbatim, e.g. `--save_overlays`, `--auto_resume`, `--skip_region_views` (script options that have no Nextflow parameter of their own). `--masks_dir <folder>` replaces the bundled well masks (`bin/masks`, laid out as `<WellLayout>/mask_<orientation>.bin.gz`) used to restrict the cell runs' image metrics to the well; the `WELL_MASKS_DIR` environment variable does the same. |

### Script-only options (pass through `reseg_args`)

These options have no Nextflow parameter of their own; give them as e.g. `--reseg_args "--auto_resume_attempts 5"`.

| Script flag | Default | Description |
|-------------|---------|-------------|
| `--default_cell_diameter` | `75` | Cell diameter (px) the regular row of the "Other" (general cell) model runs with. Cell runs only; tissue runs and every other model run with no diameter. Extra diameters for "Other" are set with `reseg_diameter`. |
| `--auto_resume_attempts` | `10` | With `--auto_resume`: most restarts of a crashed run. It also stops after two restarts in a row that finish no new tile. |

## Models

Select the models to run. If left empty, every available model is run; if one or more are selected, only those are run. Custom models are always included.

| Parameter | Script flag | Default | Description |
|-----------|-------------|---------|-------------|
| `reseg_run_type` | `--run_type` | unset | `cells` or `tissue`. Limits the Models dropdown to that type's models (cells: HELA, HCT116, HEK293, HEPG2, HUVEC, JURKAT, MCF7, PC3, SHSY5Y, PBMC, IPSCWT, FIBROBLAST; tissue: BREAST, COLON, LUNG, PANCREAS, LIVER; both also have `Other` and `CPSAM`). It must match the run's own type, otherwise the evaluation stops. |
| `reseg_models` | `--models` | `[]` (all models) | List of models to run, e.g. `["BREAST", "LUNG", "Other", "CPSAM"]`. On the CLI a comma-separated string works too (`--reseg_models BREAST,LUNG,Other`). |

## Diameter: Other

When analyzing Other models, you can add a custom diameter (e.g. 40, 70). This cannot be done for other specific type models, and not for custom models (they have their own diameter field).

| Parameter | Script flag | Default | Description |
|-----------|-------------|---------|-------------|
| `reseg_diameter` | `--diameter Other,<value>` | `[]` (auto) | List of diameters in px, e.g. `[40, 70]`. Each adds an extra row for the Other model; its auto-diameter row stays. |
| `reseg_diameter_channels` | `--diameter_nchan` | unset | `2ch` or `3ch`: the channel version of the Other model the diameters apply to. Empty = every channel version of Other in the run. |

## Custom Models

Up to three independent custom models can be added to the comparison and appear in the report, rankings and `SuggestedModelManifest.csv` next to every other model. The model type is always detected from the weights file and has to match the field it is given in. Each model has three fields (path, name and diameter):

| Parameter | Script flag | Default | Description |
|-----------|-------------|---------|-------------|
| `reseg_custom_cpsam_path` | `--custom_cpsam_path` | `null` | Path to a custom Cellpose-SAM model, run on the run's own channels. |
| `reseg_custom_cpsam_name` | `--custom_cpsam_name` | `null` | Report label of the Cellpose-SAM model (default: the file name). |
| `reseg_custom_cpsam_diameter` | `--custom_cpsam_diameter` | `null` | Not allowed: Cellpose-SAM ignores the diameter. |
| `reseg_custom_cp3_3ch_path` | `--custom_cp3_3ch_path` | `null` | Path to a custom Cellpose v3 3-channel model (3-channel runs). |
| `reseg_custom_cp3_3ch_name` | `--custom_cp3_3ch_name` | `null` | Report label of the 3-channel model (default: the file name). |
| `reseg_custom_cp3_3ch_diameter` | `--custom_cp3_3ch_diameter` | `null` | Diameter (px) for the 3-channel model: adds an extra row for it. |
| `reseg_custom_cp3_2ch_path` | `--custom_cp3_2ch_path` | `null` | Path to a custom Cellpose v3 2-channel model (the 2ch comparison of a 3-channel run, or a 2-channel run). |
| `reseg_custom_cp3_2ch_name` | `--custom_cp3_2ch_name` | `null` | Report label of the 2-channel model (default: the file name). |
| `reseg_custom_cp3_2ch_diameter` | `--custom_cp3_2ch_diameter` | `null` | Diameter (px) for the 2-channel model: adds an extra row for it. |

Names must be unique and must not collide with a built-in model.

## Container

| Parameter | Default | Description |
|-----------|---------|-------------|
| `reseg_container_url` | `resegmentation-nf` | Image repository. |
| `reseg_container_tag` | `0.2.0` | Image tag. |

## Resources

`max_cpus` (16), `max_memory` (`64.GB`), `max_time` (`36.h`) cap every task via `process.resourceLimits`. The GPU task asks for 8 CPUs and 32 GB, so on a smaller machine set these to what it has, e.g. `--max_cpus 4 --max_memory 15.GB` on an AWS `g5.xlarge`; otherwise Nextflow stops with "Task requirement exceeds available CPUs".

## Institutional Configs

| Parameter | Default | Description |
|-----------|---------|-------------|
| `custom_config_version` | `main` | Branch, tag or commit of [Elembio/configs](https://github.com/Elembio/configs) to load. |
| `custom_config_pipeline` | `true` | Also load `pipeline/resegmentation_nf.config` from `custom_config_base`. Set `false` when `custom_config_version` points at an Elembio/configs ref without that file; set `NXF_OFFLINE=true` to skip all remote configs. |
| `custom_config_base` | GitHub raw URL for `custom_config_version` | Base location of Elembio/configs. |

`-profile ElembioCloud` comes from `nfcore_custom.config` in Elembio/configs. Routing `RESEGMENTATION` to the GPU queue comes from the pipeline-specific overlay (`pipeline/resegmentation_nf.config`, which points to `conf/pipeline/resegmentation-nf/ElembioCloud.config`), loaded by default.
