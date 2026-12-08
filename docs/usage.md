# Usage Guide

## Smoke test without models

Run `-stub-run` to check the wiring without a GPU or models. It still needs a run folder with `RunParameters.json`, `Panel.json`, `RunManifest.json` and `Projection/`:

```bash
nextflow run . -profile docker -stub-run --run_dir /path/to/run --models_dir .
```

Note: `--tile_names` must be **comma-separated with no spaces**. Space-separated values are not supported; Nextflow would keep only the first tile.

## Default tile selection

`--wells A1,B2` limits everything below to those wells. Without `--tile_names`, 8 random tiles per well (cell runs) or tissue section (tissue runs) are evaluated, or all of a group's tiles when it has fewer. The draw uses a fixed seed (`--reseg_random_seed` changes it), so a repeat run picks the same tiles:

```bash
nextflow run . -profile docker --run_dir /path/to/run --models_dir /path/to/cellpose_models
```

## Specific tiles, full size

```bash
nextflow run . -profile docker \
    --run_dir /path/to/run --models_dir /path/to/cellpose_models \
    --tile_names L1R07C07S1,L1R08C07S1
```

## Cellpose-SAM and the general model ("Other")

Cellpose-SAM (`cpsam_v2`) is compared automatically as one extra row (cell and tissue runs) when the `cpsam_v2` file is in `models_dir`; add `--reseg_skip_cpsam` to leave it out. It is Cellpose v4 while the other models are v3, so it runs in its own environment (see the Dockerfile), needs no diameter, and takes the run's own channels (3ch rows on 3-channel runs, with no separate 2ch copy).

To add Cellpose-SAM to a run you already evaluated, restore its `<run>_results.zip` into the output folder and call `evaluate_segmentation_models.py` with `--cpsam_only` and the same `--tile_names`: only CPSAM (and the nuclear model) runs on the tiles that have saved results, its rows are added to their metrics and segmentation windows, and the rankings and report are rebuilt. This is a script option; the Nextflow workflow always runs the full comparison.

The general model is shown as **Other** in the report, plots and the diameter option.

## Diameter: Other

When analyzing Other models, you can add a custom diameter (e.g. 40, 70). This cannot be done for other specific type models, and not for custom models (they have their own diameter field). `--reseg_diameter_channels` picks the 2ch or 3ch version of Other (empty = both):

```bash
nextflow run . -profile docker \
    --run_dir /path/to/run --models_dir /path/to/cellpose_models \
    --tile_names RANDOM --reseg_random_seed 7 \
    --reseg_diameter 40,70 --reseg_diameter_channels 3ch
```

## Models: all, or only some

Leave `reseg_models` empty to run every model; list models to run only those. Custom models are always included. `reseg_run_type` (`cells` or `tissue`) limits the choices to that type's models.

```bash
nextflow run . -profile docker \
    --run_dir /path/to/run --models_dir /path/to/cellpose_models \
    --reseg_run_type tissue --reseg_models BREAST,LUNG,Other,CPSAM
```

## Custom models

Up to three independent custom models (a model file, an optional name, an optional diameter each); the model type is detected from the weights file:

```bash
nextflow run . -profile docker \
    --run_dir /path/to/run --models_dir /path/to/cellpose_models \
    --reseg_custom_cp3_3ch_path /path/to/my_model_3ch --reseg_custom_cp3_3ch_name my_3ch --reseg_custom_cp3_3ch_diameter 40 \
    --reseg_custom_cp3_2ch_path /path/to/my_model_2ch --reseg_custom_cp3_2ch_name my_2ch \
    --reseg_custom_cpsam_path /path/to/my_cpsam_model --reseg_custom_cpsam_name my_sam
```

## Using a params file

```yaml
run_dir: /path/to/run
models_dir: /path/to/cellpose_models
tile_names: [L1R07C07S1, L1R08C07S1]
reseg_run_type: cells
reseg_models: [HELA, Other, CPSAM]
reseg_diameter: [40, 70]
reseg_diameter_channels: 3ch
```

```bash
nextflow run . -profile docker -params-file params.yaml
```

## Notes

- GPU: the docker profile passes `--gpus all`. Use `--reseg_gpu false` to run on CPU (much slower).
- `ALL` runs every model on every tile and can take a long time; use `reseg_crop_mode crop` or `reseg_skip_2ch` to shorten.
- `run_dir` can be remote (e.g. `s3://`). Explicit tile ids stage only those tiles' Projection TIFFs; `ALL`, `RANDOM`, `SINGLE_TILE` and the default random draw stage the TIFFs of every tile in the selected wells (`wells`; all wells when empty). `RunParameters.json`, `Panel.json`, `RunManifest.json` (required) and those TIFFs are staged; `TissueSegmentation/` and the transcript files are not available to a workflow run (see the README).
- Cell runs' image metrics are restricted to the well with the masks in `bin/masks`. To use another folder: `--reseg_args "--masks_dir /path/to/masks"`.
- Under WSL2, pass Linux paths (e.g. `/mnt/c/...`); network drives must be mounted in WSL first.
- Run `-stub-run` to check the wiring without a GPU or models. It still needs a real run folder (with `RunParameters.json`, `Panel.json`, `RunManifest.json` and `Projection/`).
