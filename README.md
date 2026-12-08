**resegmentation-nf** is a Nextflow pipeline that compares Cellpose (v3) segmentation models on tiles of an AVITI System run and ranks them. Modality (tissue vs. cell) and channel layout (2ch vs. 3ch) are auto-detected from the run's `RunParameters.json` and `Panel.json`; every model of that modality is run on the selected tiles and ranked. It wraps `bin/evaluate_segmentation_models.py` in a single GPU task per run.

> **Version 0.2.0.** The Docker image is not published to a registry: clone the repository, build the image yourself, and get the models (see [Getting started](#getting-started)).

## Quick Start

```bash
nextflow run . -profile docker \
    --run_dir /path/to/aviti/run/directory \
    --models_dir /path/to/cellpose_models \
    --outdir /path/to/output
```

Run it from the cloned repository folder (`.`). Only `--run_dir` and `--models_dir` are required (the run folder must contain `RunManifest.json`); add `--wells A1,B2` to limit the run to some wells and `--tile_names L1R11C09S1,L1R11C10S1` to choose tiles yourself (`--tile_names RANDOM` = one random tile per well, `SINGLE_TILE` = one random tile in total).

`--tile_names` is optional. By default the script evaluates 8 random tiles per well (cell runs) or per tissue section (tissue runs), or all of a group's tiles when it has fewer; the draw is seeded, so a repeat run picks the same tiles (`--reseg_random_seed` changes it). In stability tests on three full runs, 8 tiles per group kept the top 6 models within one model of the all-tile ranking in 96-98% of random draws. Pass comma-separated tile ids (no spaces), `ALL` (every tile; slow) or `RANDOM` (one random complete tile) to choose yourself.

## Getting started

1. **Clone the repository:**

   ```bash
   git clone https://github.com/Elembio/resegmentation-evaluation-nf.git resegmentation-nf
   cd resegmentation-nf
   ```

2. **[Build the Docker image](#container) OR `docker pull elembio/resegmentation-nf-release:0.2.0`**.


3. **Get the Cellpose models.**

   ```bash
   aws s3 sync --no-sign-request --region us-west-2 \
  s3://elembio-static-public-244107694630-us-west-2/segmentation-models/ \
  ./segmentation-models/ \
  --exclude "*breast*" --exclude "*colon*" --exclude "*lung*" \
  --exclude "*pancreas*" --exclude "*liver*" --exclude "*tissue*"
   ```
   
   Pass the folder as `--models_dir`. The files must keep their names, including the `_2ch` / `_3ch` suffixes.

   Cellpose-SAM is compared as one extra model when the `cpsam_v2` file is in this folder (`--reseg_skip_cpsam` leaves it out). The general model (`DEFAULT` / `DEFAULT_TISSUE`) is shown as **Other** in the report.

4. **Run** with only the run folder and the models folder (see Quick Start). Tiles are picked automatically.

**Smaller machines.** The GPU task asks for 8 CPUs and 32 GB of memory by default. A machine with less (for example an AWS `g5.xlarge`: 4 CPUs, 16 GB) refuses to start the task, so cap the request to what the machine has:

```bash
nextflow run . -profile docker --run_dir ... --models_dir ... --outdir ... \
    --max_cpus 4 --max_memory 15.GB
```

A `g5.2xlarge` (8 CPUs, 32 GB, same A10G GPU) needs no cap. Nextflow shows the whole run as one task (`0 of 1`) until it finishes; follow progress in the task's `run.log` (inside the Nextflow `work/` folder).

**Run folders.** The script reads `RunParameters.json`, `Panel.json`, `RunManifest.json` (well names, cell types and the suggested manifest), `Projection/`, and for tissue runs also `TissueSegmentation/` and `Cytoprofiling/Instrument/Wells/` (the transcript files). The workflow stages only `RunParameters.json`, `Panel.json`, `RunManifest.json` and the Projection TIFFs of the selected tiles into the task (this is what lets `run_dir` be remote, e.g. `s3://`). `TissueSegmentation/` and the transcript files are **not** staged, so a tissue run through the workflow gets no section grouping from them and no on-target-transcripts metric. `RunManifest.json` is required: the workflow stops before launching if the run folder has none, because `SuggestedModelManifest.csv` is built from it with the suggested model per well. To use the tissue files, run `bin/evaluate_segmentation_models.py` directly on the full run folder.

## Container

Build once locally (the CUDA 12.4 runtime ships inside the torch wheel; the host needs an NVIDIA driver and the NVIDIA Container Toolkit):

```bash
docker build -t resegmentation-nf:0.2.0 -f docker/Dockerfile .
```

The build takes about 10 minutes. On a network that inspects HTTPS (a corporate proxy), put your CA certificate (`*.crt`) in `docker/certs/` before building; the folder is gitignored and is empty by default. Line endings: this repository forces LF (see `.gitattributes`); on Windows, clone with Git (not a zip copy) so scripts keep LF, otherwise the container reports `python3\r: No such file or directory`.

Pinned stack: Python 3.10, cellpose 3.1.0 (v3, not v4), torch 2.5.1 (CUDA 12.4). Models and run data are mounted at run time, not baked in. For the cloud, push the image to your registry and set `--reseg_container_url` / `--reseg_container_tag`, e.g. `docker tag resegmentation-nf:0.2.0 <registry>/resegmentation-nf:0.2.0 && docker push <registry>/resegmentation-nf:0.2.0`. Registry prefixes are blank by default (local image).

## Profiles

| Profile | Description |
|---------|-------------|
| `docker` | Run with Docker (requests `--gpus all` unless `--reseg_gpu false`; the run files are staged into the task, not mounted) |
| `singularity` | Run with Singularity (`--nv` for the GPU; the run files are staged into the task, not bound); also covers Apptainer images |
| `local` | Local compute |
| `tower` | Seqera Platform (Tower) |
| `fusion` | Seqera Fusion file system |
| `notaskdir` | Flat publish directory |

Combine profiles with commas, e.g. `-profile tower,docker`.

## Outputs

Published to `<outdir>/<run_name>/`: `<run_name>-segmentation-model-evaluation.html` (self-contained; names the suggested model for each group), `SuggestedModelManifest.csv` and `<run_name>_per_tile_outputs.zip`. The script also writes `<run_name>_results.zip`, but it is not published: it stays in the task's work directory (`work/`). That zip holds everything else: `<tile>/` (metrics, areas and ranking CSVs, plots, comparison grid, saved window) and `wells/<group>/` (per-group metrics, ranking, plots and representative region), plus the overlay TIFFs with `--save_overlays`. Running the script on the same output folder again unpacks the zip first. Models are ranked per group, using only that group's tiles: a group is a well on cell runs, and a tissue section (`Well<location>_Section<n>`) on tissue runs, because wells/sections can hold different cell types or tissue. A tile's section comes from `TissueSegmentation/Well<location>/TileGroups.json`, or, when that file is missing, from the tile's section mask `TissueSegmentation/Well<location>/<tile>.tif`.

For each group the report also shows its top 6 models (`--view_top_n`) on one representative region, numbered by group rank, with a toggle between cell outlines, masks (one colour per cell, or flat foreground) and the differences from the group's #1 model (pixels and outlines). The region is a 768 px window (`--view_crop_size`) of the tile whose metrics are closest to the group's median for those models, placed where the window's cell count equals the tile's median. All models of the group are run on that tile once (one extra model pass per group; the window is saved in `wells/<group>/representative/`), so hovering a point on the cell count vs mean cell area plot shows that model in the window plus a sentence on why it sits there (its cell count and cell size against the group's median model). The per-tile detail is not in the report: it is published as `<run_name>_per_tile_outputs.zip` (`per_tile_summary.csv` plus each tile's ranking CSV, saved window `<tile>/<tile>_window.npz` and comparison picture). `--skip_region_views` and `--skip_tile_views` turn these off. `--save_overlays` also writes the large per-model overlay TIFFs (off by default), `--skip_finished_tiles` reuses tiles already on disk, `--auto_resume` restarts a crashed run on the unfinished tiles. These are options of the script itself; with Nextflow pass them through `--reseg_args`, e.g. `--reseg_args "--save_overlays"`.

**Cell runs** also rank the image-evidence metrics (membrane PPV, balanced accuracies, confluency gap): their ranks are summed into one image rank that joins the other criteria, and the full values sit in a dropdown in the report, with a plain-language definition of every column (membrane PPV, the balanced accuracies, confluency gap and the image rank) above the table. These metrics score only the pixels inside the well: a well-edge tile has part of its area outside it. The well masks are the ones cells2stats uses (its "confluency mask"), bundled in `bin/masks/<WellLayout>/mask_<orientation>.bin.gz` (3648 x 5472, 1 = inside the well; layouts `OneWell`, `TwelveWellStandard`, `FortyEightWell`). The orientation (`SW`, `W`, `NW`, `S`, `C`, `N`, `SE`, `E`, `NE`) comes from the tile's row and column; an unknown layout uses the `TwelveWellStandard` centre mask. To use another mask folder with the same layout, pass `--reseg_args "--masks_dir /path/to/masks"` (or set `WELL_MASKS_DIR`).

**Tissue runs** with per-tile transcript files (`Cytoprofiling/Instrument/Wells/Well<location>/<batch>/<tile>_ttranscript.parquet`, all sequencing batches pooled) score each model on the percent of its `OnTarget = True` transcripts that fall inside a cell of the model's mask. This "on-target transcripts in cell" metric is a ranking criterion (higher is better), shown as a column in the ranking tables and as a plot. It is averaged over the tiles of the group that have transcripts, and is left out only when none of them do; `--reseg_skip_transcripts` turns it off.

## Test Run

Check the wiring without a GPU or models (uses the module's `stub:` block). It still needs a real run folder with `RunParameters.json`, `Panel.json`, `RunManifest.json` and `Projection/`:

```bash
nextflow run . -profile docker -stub-run --run_dir /path/to/run --models_dir .
```

Quick container check: `docker run --rm resegmentation-nf:0.2.0 python -c "import cellpose, torch; print(cellpose.version, torch.__version__)"`

## Requirements

Nextflow >= 24.04.0 (uses `process.resourceLimits`; Java 17 or newer), Docker or Singularity/Apptainer, an NVIDIA GPU for reasonable run times (CPU works with `--reseg_gpu false`, slowly). The GPU task requests 8 CPUs and 32 GB by default; use `--max_cpus` / `--max_memory` on smaller machines. Tested on an AWS `g5.xlarge` (A10G, 24 GB GPU) with `--max_cpus 4 --max_memory 15.GB`.

Run timing and resource usage are written to `<outdir>/pipeline_info/`.

## Documentation

- [Parameter Reference](docs/parameters.md)
- [Usage Guide](docs/usage.md)
- [Specification](docs/specification.md)

## License

Use subject to the license available at go.elembio.link/eula
