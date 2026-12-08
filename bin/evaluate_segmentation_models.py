#!/usr/bin/env python3
"""
Segmentation Model Evaluation Workflow (Tissue or Cell)
=======================================================

Compares Cellpose (v3) segmentation models on a set of input tiles and ranks
them. Per run, this script auto-detects:
  - Modality (tissue vs. cell) from that run's RunParameters.json "KitType".
  - Channel count (2ch vs. 3ch) and the actual channel labels used in tile
    filenames from that run's Panel.json AnalysisSettings.
and then compares ALL models in the detected category (tissue or cell)
against each other, using the matching nuclear model for that category.

Usage:
    python evaluate_segmentation_models.py \
        --run_dir "<run_root>" --tile_names L1R11C09S1 [L1R11C10S1 ... | ALL | RANDOM | SINGLE_TILE] \
        [--wells A1 B1] [--output_dir outputs] [--crop_mode crop] [--custom_cp3_3ch_path ...]

Run detection (no --run_name needed):
    --run_dir is the run folder, "<run_root>", which must contain
    Projection/Well<location>/ folders of tile TIFFs and:
      - RunParameters.json: "RunName" (used as the output folder name, e.g.
        "BAL-4252"), "KitType" (if it contains "Tissue" -> tissue models,
        else -> cell models), and "Wells" (each well's "WellLocation", e.g.
        "A1", with the "Tiles" it holds). Each requested tile in --tile_names
        is looked up there to find its well, so tiles from different wells
        can be mixed; the tile's images are read from
        <run_root>/Projection/Well<location>/. Without --tile_names, 8 random
        tiles per well (cell runs) or tissue section (tissue runs) are
        evaluated; or give tile ids, ALL (every tile), RANDOM (one random
        complete tile per well / section) or SINGLE_TILE (one random complete
        tile in total). --wells limits all of this to the listed wells.
      - Panel.json: AnalysisSettings.NuclearTarget / CellBoundaryTarget /
        SupplementaryCellBoundaryTarget name the actual channel labels used
        in tile filenames for nucleus / membrane / third channel. If
        SupplementaryCellBoundaryTarget is empty or absent, the run is 2ch
        (membrane+nucleus only); otherwise 3ch (membrane+nucleus+interior).
    A missing file or a missing required key is a hard error -- no silent
    fallback to a default modality/channel count. See detect_run_context().

Tile input format: per-channel TIFFs, inside the tile's well folder, named
"CP<cycle>_<tile_id>_<channel_label>.tif". Tiles are grouped by tile_id (the
cycle number is ignored for grouping). The channel labels that count as
membrane/nucleus/interior are whatever this run's own Panel.json says, not a
fixed list of synonyms.

Model registry: MODELS_ROOT contains both tissue and cell models, each as a
"_2ch" and a "_3ch" variant. TISSUE_MODEL_MAP / CELL_MODEL_MAP give the base
model name (pre-suffix) per model key; TISSUE_KEYS / CELL_KEYS define which
keys get compared for that modality. Each modality has its own nuclear model
(TISSUE_NUCLEAR_BASENAME / CELL_NUCLEAR_BASENAME). Edit MODELS_ROOT below to
point at your model folder.

Normalization (modality-dependent): tissue runs feed raw tiles to Cellpose
with normalize=True. Cell runs instead pre-normalize every channel with
normalize_image() and call eval with normalize=False -- these cell models
were trained on images normalized that way. normalize_image() works region by
region; --region_size (default NORMALIZE_REGION_SIZE = 1824) changes the
region size, but only together with a custom model, and it applies to
every model in the run (cell runs only). It cannot be larger than the tile
(its smaller side); the script stops with an error if it is.

Custom models: up to three independent custom models can be added to the
comparison/ranking alongside the full auto-detected category -- nothing is
replaced. Each has a path, an optional name (default: the file name) and an
optional diameter:
  --custom_cpsam_path / _name / _diameter      a Cellpose-SAM model (run's own channels)
  --custom_cp3_3ch_path / _name / _diameter    a Cellpose v3 3-channel model (3-channel runs)
  --custom_cp3_2ch_path / _name / _diameter    a Cellpose v3 2-channel model (2ch comparison / 2-channel runs)
The architecture is always detected from the weights and must match the field.
Custom models go through the same per-modality normalization as everything else.

Diameter: every model runs with diameter=None (Cellpose then uses the model's own training diameter), except the
general cell model ("Other") on cell runs, which runs with --default_cell_diameter (75) on every well; the manifest's
CellDiameter is not read. Tissue runs and the cell-type / custom models never get one. The value used is recorded
in the "diameter" column of the metrics CSVs.
--diameter takes one or more Other,DIAMETER pairs, e.g. --diameter "Other,70"
"Other,40". Only the Other model (the general cell / tissue model) is allowed;
a custom model's diameter is set with its own --custom_*_diameter. Each pair
adds an extra row labeled e.g. "Other, diam=70"; the regular None rows stay.
--diameter_nchan 2|3 limits those rows to one channel version. The value used
is also recorded in the "diameter" column of every metrics CSV.

2-channel comparison: on a 3-channel run every model is also run in its 2-channel
("_2ch") version, on the same tile without the third (interior) channel, as extra
rows in the same ranking. Every row is then tagged, e.g. "COLON (3ch)" /
"COLON (2ch)", and the report tables show the tag as a badge. --skip_2ch turns this
off (about half the run time); --custom_cp3_2ch_path supplies a 2ch custom model.
Natively 2-channel runs are unchanged and untagged. --diameter pairs apply to both
channel versions of the Other model unless --diameter_nchan picks one. A 2ch row only ever uses the membrane and
nucleus images (CellBoundaryTarget / NuclearTarget): its model input, its overlay, and
its panel in the comparison grid are all drawn without the third channel.

Cell areas: reported in um^2. The pixel size comes from RunParameters.json
ImageInfo.PixelSizeUm (required; a missing value is an error); area in um^2 =
pixel count x pixel size^2. Metrics CSVs hold mean_cell_area_um2 (ranked and
plotted) and mean_cell_area_px; areas CSVs hold area_um2 and area_px.

Image-evidence metrics (cell runs only; tissue runs are ranked on the mask-only criteria): besides those, every model's cell mask is scored against the raw
(un-normalized) stain by the image-evidence section below (ported from calculate_imaging_target_metrics.py): cell_boundary_ppv,
cell_boundary_ba, nuclear_ba, interior_ba (3-channel runs only) and confluency_gap are ranked criteria that feed
rank_sum / overall_rank as ONE category: their ranks are summed, models are ranked on that sum
(rank_image_evidence), and only that rank joins the other criteria's ranks. In the report the image metrics sit in
their own dropdown. Each tile CSV holds the per-tile value and the raw counts behind it; a well's (or section's) value
is POOLED over its tiles the way the pipeline's calculate_imaging_target_metrics.py does it: PPV = sum of
above-threshold foreground pixels / sum of all above-threshold pixels, balanced accuracy = best threshold on the summed
foreground / background histograms, confluency_gap = |pooled mask coverage - pooled visual confluency| (the 0.95x+0.09
calibration is applied once, to the pooled Otsu fraction), and the mean cell area = total cell area / total cells.
On a FULL well (every tile of the well with its channel images evaluated) each model's worst-PPV tile is left out of its
PPV, as the pipeline does; a part of a well never drops a tile. The tissue runs' on-target transcript share is pooled the
same way (transcripts on a cell / on-target transcripts over the tiles). A criterion is left out of a ranking when any
tile lacks its counts (e.g. tile CSVs from before pooling existed), and the run prints a note to re-run those tiles.

Well mask (cell runs' image metrics): like the pipeline, only the pixels inside the well are scored. A tile's mask is its
well mask cells2stats uses (its "confluency mask", bundled
unchanged in bin/masks, or the folder given with --masks_dir, as <WellLayout>/mask_<orientation>.bin.gz, extracted from the cells2parquet source). Tiles never
overlap and nothing is border-trimmed: the entire selected tile is scored. See load_inside_well().

Nuclear outlines: --nuclear_outlines also draws the nuclear segmentation outlines
(cyan) on the segmentation overlays and the comparison grids; cell outlines stay
white. Off by default.

Crop mode: --crop_mode {full,crop} (default full). 'crop' analyzes only a
--crop_size x --crop_size (default 1024) center crop of each tile instead of
the whole tile -- a faster pass, since the crop becomes "the tile"
for every downstream step (eval, metrics, ranking, plots, overlays, the
comparison grid). See center_crop().

Per-well results: the model is chosen per well (wells can hold different cell types), so tiles are
only ever combined within their own well, never across wells. Each tile's well comes from
RunParameters.json; the well's assigned cell type, when RunManifest.json lists one, is shown in the
report for context only (it does not change the ranking).

Transcripts (tissue runs only; cell runs use the image-evidence metrics instead): when a tile has per-tile transcript
files (<run_root>/Cytoprofiling/Instrument/Wells/Well<location>/<batch>/<tile>_ttranscript.parquet, one per sequencing
batch, pooled), each model is scored on frac_ontarget_transcripts_in_cell: the share of the tile's OnTarget = True
transcripts whose (X, Y) pixel lies on a cell label (> 0) of that model's mask (shown as a percentage; with
--crop_mode crop only the transcripts in the crop count, shifted by the crop offset). It is its own ranked criterion,
higher is better, used only when every tile of the group has transcripts. --skip_transcripts turns it off.

Tissue sections: tissue runs are ranked per section, not per well. A tile's section comes from
TissueSegmentation/Well<loc>/TileGroups.json when that exists, else from the tile's section mask
TissueSegmentation/Well<loc>/<tile>.tif (its single non-zero label).

Outputs: outputs/<run_name>/<tile_name>/ (per tile) and outputs/<run_name>/wells/Well<location>/ (per
well) contain a metrics CSV, areas CSV, model ranking CSV and comparison plots (no nuclear-count plot,
though num_nuclei is tracked in every metrics CSV); tile folders hold white-outline overlays only with --save_overlays. A well's
ranking averages each model's metrics over that well's tiles. outputs/<run_name>/<run_name>-segmentation-model-evaluation.html is a single
self-contained HTML report (images embedded as base64) generated at the end of every run: a "suggested
model per well" table, then one section per well with its suggested model (all tied models are listed if
there is a tie), ranking table, plots, and a collapsed per-tile detail block (each tile's own top model,
ranking table and segmentation-comparison grid, ordered best to worst) showing how consistent the well's
tiles are. The HTML ranking tables show only
model/num_cells/mean_cell_area_um2/frac_cells_with_nucleus/
frac_nuclei_outside_cells/overall_rank (see SUMMARY_TABLE_COLUMNS) -- the
full per-criterion rank_* columns + rank_sum stay in the ranking CSVs on
disk. In the HTML tables each metric cell also shows that model's rank for the metric, e.g.
"738.5 (#1)". Fraction metrics are shown as percentages in the report and plots (the CSVs keep
0-1 fractions). When several tiles are grouped (a well / section), the cell and nucleus counts are the mean over
the tiles, but the nucleus fractions (cells with nucleus, nuclei outside cells), the mean cell area and the
image-evidence metrics (PPV, balanced accuracy, confluency gap) are pooled over the tiles from their raw counts, like
the pipeline's NucleatedCellRate / PPV / balanced accuracy / visual confluency; the per-tile CSVs carry the counts for
that, so the result does not depend on how many tiles were run (1, 2, 8 or all). Per-well plots also include a cell count vs mean cell area plot with the
top-ranked model highlighted, and the cell area distribution plots mark each
model's mean and median.
"""

# ---------------------------------------------------------------------------
# Cellpose-SAM worker mode (this file is its own worker):
#
#     python evaluate_segmentation_models.py --cpsam-worker <model file> <gpu: 0|1>
#
# The worker runs under the Cellpose v4 environment (CPSAM_PYTHON), never under the Cellpose v3 environment the
# evaluation itself runs in: both packages are called `cellpose` and have different APIs, so they cannot live in
# one Python environment. CpsamModel (below) starts this same file in that environment. The mode is dispatched
# here, before any of the evaluation's imports, so the worker only loads numpy and Cellpose v4.
#
# Protocol (one JSON object per line):
#   worker -> parent, on stdout:  {"status": "ready", "device": "...", "gpu": true|false}   after the model loads
#                                 {"status": "ok"}                                          after each request
#                                 {"status": "error", "message": "..."}                     on a failed request
#   parent -> worker, on stdin:   {"image": "<in.npy>", "out": "<out.npy>", "kwargs": {...}}   one request
#                                 {"quit": true}                                            exit
# Images travel as .npy files (channel-last, H x W x C); the mask comes back as an integer .npy file.
# Everything the libraries print goes to stderr, so stdout carries only the protocol.
# ---------------------------------------------------------------------------
import sys

CPSAM_WORKER_FLAG = "--cpsam-worker"
# The only eval() arguments the parent may set (Cellpose v4 CellposeModel.eval); channels are not passed, since
# Cellpose-SAM reads the channels of the array as given.
CPSAM_WORKER_KWARGS = {"resample", "normalize", "diameter", "min_size", "flow_threshold", "cellprob_threshold"}
CPSAM_WORKER_BATCH_SIZE = 4  # tiles per GPU batch; small enough for an 8 GB GPU


def run_cpsam_worker(model_path: str, gpu: bool):
    """Serve Cellpose-SAM requests on stdin/stdout until {"quit": true} or the end of stdin."""
    import json

    # Keep stdout for the protocol; anything a library prints (progress bars, warnings) goes to stderr.
    protocol = sys.stdout
    sys.stdout = sys.stderr

    import numpy as np
    from cellpose import models

    def send(message: dict):
        protocol.write(json.dumps(message) + "\n")
        protocol.flush()

    model = models.CellposeModel(gpu=gpu, pretrained_model=model_path)
    send({"status": "ready", "device": str(model.device), "gpu": bool(model.gpu)})

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        request = json.loads(line)
        if request.get("quit"):
            break
        try:
            image = np.load(request["image"])
            kwargs = {key: value for key, value in request.get("kwargs", {}).items() if key in CPSAM_WORKER_KWARGS}
            masks, _flows, _styles = model.eval(image, batch_size=CPSAM_WORKER_BATCH_SIZE, channel_axis=-1, **kwargs)
            np.save(request["out"], np.asarray(masks).astype(np.uint32))
            send({"status": "ok"})
        except Exception as error:  # report and keep serving: the parent decides whether to stop
            send({"status": "error", "message": f"{type(error).__name__}: {error}"})


if __name__ == "__main__" and sys.argv[1:2] == [CPSAM_WORKER_FLAG]:
    run_cpsam_worker(sys.argv[2], sys.argv[3] == "1")
    sys.exit(0)

import argparse
import atexit
import base64
import csv
import gzip
import io
import json
import logging
import os
import random
import re
import subprocess
import sys
import time
import shutil
import tempfile
import warnings
import zipfile
from html import escape as html_escape
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
import torch
import matplotlib.pyplot as plt
import matplotlib.text as mtext
import seaborn as sns
from PIL import Image
from scipy import ndimage as ndi
from scipy.ndimage import binary_dilation
from skimage.exposure import rescale_intensity
from skimage.morphology import dilation, disk
from skimage.segmentation import find_boundaries

from cellpose import models

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))

from segmentation_report.render import report_filename, write as write_html_report
from segmentation_report.tissue_map import load_tissue_map


warnings.filterwarnings("ignore", category=FutureWarning, module="cellpose")

# ---------------------------------------------------------------------------
# Mixed tissue/cell model registry
# ---------------------------------------------------------------------------

# Folder containing the model files. resegmentation-nf sets it per run via --models_dir (or the
# CELLPOSE_MODELS_DIR environment variable); the placeholder below is only reached if neither is given.
MODELS_ROOT = Path(os.environ.get("CELLPOSE_MODELS_DIR", r"<path-to-cellpose_models>"))

TISSUE_MODEL_MAP = {
    "BREAST": "20260323_breast_15diam",
    "COLON": "20260323_colon_15diam",
    "LUNG": "20260323_lung_15diam",
    "PANCREAS": "20260323_pancreas_15diam",
    "LIVER": "20260118_liver_15diam",
    "DEFAULT_TISSUE": "20260323_general_tissue_15diam",
}
TISSUE_KEYS = ["BREAST", "COLON", "LUNG", "PANCREAS", "LIVER", "DEFAULT_TISSUE"]
TISSUE_NUCLEAR_BASENAME = "20260729_nuclear_tissue_8diam"

CELL_MODEL_MAP = {
    "HELA": "20240905_hela_15diam",
    "HCT116": "20240924_hct116_15diam",
    "HEK293": "20240924_hek293_15diam",
    "HEPG2": "20260709_hepg2_15diam",
    "HUVEC": "20240905_huvec_15diam",
    "JURKAT": "20240924_jurkat_15diam",
    "MCF7": "20240924_mcf7_15diam",
    "PC3": "20240924_pc3_15diam",
    "SHSY5Y": "20250127_sh-sy5y_15diam",
    "PBMC": "20250127_pbmc_15diam",
    "IPSCWT": "20260402_ipsc_15diam",
    "FIBROBLAST": "20260403_fibroblast_15diam",
    "DEFAULT": "20240905_general_15diam",
}
CELL_KEYS = [
    "HELA", "HCT116", "HEK293", "HEPG2", "HUVEC", "JURKAT",
    "MCF7", "PC3", "SHSY5Y", "PBMC", "IPSCWT", "FIBROBLAST", "DEFAULT",
]
CELL_NUCLEAR_BASENAME = "20250212_cellpose_nuc_8diam"

# Cellpose-SAM: one extra model in every comparison (cell and tissue runs). It is Cellpose v4 while every model above
# is Cellpose v3, so it runs in its own Python environment (CPSAM_PYTHON) through this same file's worker mode
# (--cpsam-worker, see the top of the file). It is included automatically when its weights file is in the models
# folder (--skip_cpsam leaves it out).
CPSAM_KEY = "CPSAM"
CPSAM_MODEL_FILE = "cpsam_v2"
CPSAM_DISPLAY = "Cellpose-SAM"  # how the report names it; the manifest and CSVs keep CPSAM
CPSAM_WORKER = Path(__file__).resolve()  # the worker is this script, started with CPSAM_WORKER_FLAG

# The general model (DEFAULT on cell runs, DEFAULT_TISSUE on tissue runs) is shown as "Other" in the report and plots.
# Display only: CSV files, model keys and --diameter keep the DEFAULT / DEFAULT_TISSUE names.
GENERAL_MODEL_KEYS = ("DEFAULT", "DEFAULT_TISSUE")
GENERAL_MODEL_DISPLAY = "Other"

# ---------------------------------------------------------------------------
# Channel discovery: filenames are "CP<cycle>_<tile_id>_<channel_label>.tif".
# The cycle number is NOT consistent across channels for the same tile, so
# tiles are grouped by tile_id. Which channel_label means membrane/nucleus/
# interior is run-specific (from Panel.json), not a fixed list.
# ---------------------------------------------------------------------------

TILE_FILENAME_PATTERN = re.compile(r"^CP\d+_(?P<tile_id>L\d+R\d+C\d+S\d+)_(?P<channel>.+)$")
TIFF_EXTENSIONS = (".tif", ".tiff")

# ---------------------------------------------------------------------------
# Cellpose eval defaults, identical for every model. "normalize"
# is NOT fixed here -- tissue runs use Cellpose's own normalize=True on raw
# tiles, cell runs pre-normalize with normalize_image() below and pass
# normalize=False (see run_evaluation()).
# ---------------------------------------------------------------------------

EVAL_KWARGS_BASE = dict(
    channels=None,
    resample=False,
    diameter=None,
    min_size=7,
    flow_threshold=0.4,
    cellprob_threshold=0.0,
)

# The nuclear model's min_size in the pipeline (segment_nuc_region's default in segmentation.py); the cell models use
# EVAL_KWARGS_BASE's 7, as segment_region does.
NUCLEAR_MIN_SIZE = 8

# Diameter the pipeline gives the general cell model when a well sets none (SegmentationSettings.CellDiameter, Staining.cs).
PIPELINE_DEFAULT_CELL_DIAMETER = 75.0

# ---------------------------------------------------------------------------
# Region-wise percentile normalization for cell-model runs, mitigating
# non-uniform brightness (normalize_image()/norm()/normalize99()). Cell models
# were trained on images normalized this way, unlike the tissue models (which
# use Cellpose's own normalize=True on raw tiles). NORMALIZE_REGION_SIZE=1824
# divides 3648x5472 tiles evenly (2x3 regions) -- adjust it for other tile
# sizes; it is not a universal constant.
# ---------------------------------------------------------------------------

NORMALIZE_REGION_SIZE = 1824


def normalize99(y: np.ndarray, lower=1, upper=99):
    x = y.copy()
    x01 = np.percentile(x, lower)
    x99 = np.percentile(x, upper)
    return (x - x01) / (x99 - x01)


def norm(img: np.ndarray, axis=-1, invert=False):
    img = img.astype(np.float32)
    img = np.moveaxis(img, axis, 0)
    for k in range(img.shape[0]):
        i99 = np.percentile(img[k], 99)
        i1 = np.percentile(img[k], 1)
        if i99 - i1 > 1e-3:
            img[k] = normalize99(img[k])
            if invert:
                img[k] = -1 * img[k] + 1
        else:
            img[k] = 0
    return np.moveaxis(img, 0, axis)


def normalize_image(image: np.ndarray, region_size: int = NORMALIZE_REGION_SIZE):
    """Tile image region-wise normalization to mitigate non-uniform brightness."""
    image_norm = np.zeros_like(image, np.single)
    for xi in range(int(image.shape[1] / region_size)):
        for yi in range(int(image.shape[0] / region_size)):
            cropped = image[yi * region_size: (yi + 1) * region_size, xi * region_size: (xi + 1) * region_size]
            cropped = norm(cropped.reshape(cropped.shape[0], cropped.shape[1], 1)).reshape(
                cropped.shape[0], cropped.shape[1]
            )
            image_norm[yi * region_size: (yi + 1) * region_size, xi * region_size: (xi + 1) * region_size] = cropped
    return image_norm


class RunContext:
    def __init__(self, run_name, is_tissue, membrane_label, nucleus_label, interior_label, nchan, well_by_tile,
                 pixel_size_um, well_cell_types=None,
                 default_cell_diameter=PIPELINE_DEFAULT_CELL_DIAMETER):
        self.run_name = run_name
        self.is_tissue = is_tissue
        self.membrane_label = membrane_label
        self.nucleus_label = nucleus_label
        self.interior_label = interior_label  # None when this run is 2ch
        self.nchan = nchan
        self.well_by_tile = well_by_tile  # tile_id -> well location (e.g. "A1"), from RunParameters.json
        # tile_id -> ranking group: the well, or on tissue runs the tissue section ("A1_Section2"), see read_tile_groups()
        self.group_by_tile = dict(well_by_tile)
        self.pixel_size_um = pixel_size_um  # pixel edge length in um, from RunParameters.json ImageInfo.PixelSizeUm
        self.well_cell_types = well_cell_types or {}  # well location -> assigned cell type(s), from RunManifest.json
        self.default_cell_diameter = default_cell_diameter  # the Other model's diameter on cell runs
        # For the well mask (see load_inside_well): RunParameters.json WellLayout and ImageInfo.
        self.well_layout = "Unknown"
        self.image_shape = None  # (ImageHeight, ImageWidth), None when RunParameters.json does not give them

    def general_model_diameter(self, tile: str):
        """The diameter of the general cell model (Other): the same default on every tile of a cell run, whatever the
        well's manifest says. None on tissue runs, which get no diameter."""
        if self.is_tissue:
            return None
        return self.default_cell_diameter

    @property
    def model_map(self):
        return TISSUE_MODEL_MAP if self.is_tissue else CELL_MODEL_MAP

    @property
    def model_keys(self):
        return TISSUE_KEYS if self.is_tissue else CELL_KEYS

    @property
    def general_key(self):
        """The general (non-tissue/cell-specific) model, the only built-in model --diameter applies to."""
        return "DEFAULT_TISSUE" if self.is_tissue else "DEFAULT"

    @property
    def nuclear_basename(self):
        return TISSUE_NUCLEAR_BASENAME if self.is_tissue else CELL_NUCLEAR_BASENAME

    def resolve_model_paths(self, nchan=None):
        """Model files for the 3-channel ("_3ch") or 2-channel ("_2ch") variant; default is the run's own."""
        suffix = "_3ch" if (nchan or self.nchan) == 3 else "_2ch"
        return {key: MODELS_ROOT / f"{self.model_map[key]}{suffix}" for key in self.model_keys}

    def resolve_nuclear_path(self):
        return MODELS_ROOT / self.nuclear_basename

    @property
    def channel_label_to_key(self):
        mapping = {self.membrane_label: "membrane", self.nucleus_label: "nucleus"}
        if self.interior_label:
            mapping[self.interior_label] = "interior"
        return mapping

    @property
    def required_channel_keys(self):
        return ("membrane", "nucleus", "interior") if self.interior_label else ("membrane", "nucleus")


def _manifest_text(value) -> str:
    """A manifest name is usable only when it is a non-blank string."""
    if isinstance(value, str):
        return value.strip()
    return ""


def read_manifest_names(run_root: Path) -> tuple:
    """WellLocation -> WellLabel and SectionID -> SectionName from RunManifest.json.

    Blank or missing names are left out, so the report title omits the " - name" suffix.
    A missing or unreadable manifest gives empty maps rather than an error.
    """
    manifest_path = run_root / "RunManifest.json"
    if not manifest_path.exists():
        return {}, {}
    try:
        manifest = json.loads(manifest_path.read_text())
        well_labels = {}
        for well in manifest.get("Wells") or []:
            location = well.get("WellLocation")
            label = _manifest_text(well.get("WellLabel"))
            if location and label:
                well_labels[location] = label
        section_names = {}
        for section in manifest.get("TissueSections") or []:
            name = _manifest_text(section.get("SectionName"))
            section_id = section.get("SectionID")
            if not name or section_id is None:
                continue
            try:
                section_names[int(section_id)] = name
            except (TypeError, ValueError):
                continue
        return well_labels, section_names
    except (ValueError, KeyError, TypeError, AttributeError, OSError) as error:
        print(f"Note: could not read well and section names from {manifest_path} ({error}); the report omits them.")
        return {}, {}


def read_well_cell_types(run_root: Path) -> dict:
    """Well location -> assigned cell type(s) (list of str) from <run_root>/RunManifest.json "Wells[].CellType".
    Only used to label wells in the report, so a missing/unreadable manifest gives {} rather than an error.
    """
    manifest_path = run_root / "RunManifest.json"
    if not manifest_path.exists():
        return {}
    try:
        wells = json.loads(manifest_path.read_text()).get("Wells") or []
        cell_types = {}
        for well in wells:
            value = well.get("CellType")
            cell_types[well["WellLocation"]] = [value] if isinstance(value, str) else [str(v) for v in value or []]
        return cell_types
    except (ValueError, KeyError, TypeError, AttributeError) as error:
        print(f"Note: could not read well cell types from {manifest_path} ({error}); the report omits them.")
        return {}


def detect_run_context(run_root: Path) -> RunContext:
    """Derive run_name, modality (tissue/cell), channel labels/count, and the
    tile -> well assignment from <run_root>/{RunParameters.json,Panel.json}.
    Hard-errors on any missing file or missing required key rather than
    silently guessing.
    """
    run_params_path = run_root / "RunParameters.json"
    panel_path = run_root / "Panel.json"

    if not run_params_path.exists():
        raise FileNotFoundError(
            f"RunParameters.json not found at {run_params_path}. --run_dir should be the run folder "
            "that contains RunParameters.json, Panel.json, and a Projection/ folder."
        )
    if not panel_path.exists():
        raise FileNotFoundError(f"Panel.json not found at {panel_path}.")

    run_params = json.loads(run_params_path.read_text())
    panel = json.loads(panel_path.read_text())

    run_name = run_params.get("RunName")
    if not run_name:
        raise ValueError(f"RunParameters.json at {run_params_path} has no 'RunName' field.")

    kit_type = run_params.get("KitType")
    if not kit_type:
        raise ValueError(f"RunParameters.json at {run_params_path} has no 'KitType' field.")
    is_tissue = "tissue" in kit_type.lower()

    analysis_settings = panel.get("AnalysisSettings")
    if not analysis_settings:
        raise ValueError(f"Panel.json at {panel_path} has no 'AnalysisSettings' section.")

    nucleus_label = analysis_settings.get("NuclearTarget")
    membrane_label = analysis_settings.get("CellBoundaryTarget")
    if not nucleus_label or not membrane_label:
        raise ValueError(
            f"Panel.json at {panel_path} AnalysisSettings is missing NuclearTarget and/or CellBoundaryTarget."
        )
    interior_label = analysis_settings.get("SupplementaryCellBoundaryTarget") or None
    nchan = 3 if interior_label else 2

    wells = run_params.get("Wells")
    if not wells:
        raise ValueError(f"RunParameters.json at {run_params_path} has no 'Wells' section (tile -> well assignment).")
    well_by_tile = {}
    for well in wells:
        location = well.get("WellLocation")
        if not location:
            raise ValueError(f"A well in RunParameters.json at {run_params_path} has no 'WellLocation'.")
        for tile in well.get("Tiles", []):
            well_by_tile[tile["Name"]] = location

    # Cell areas are reported in um^2, so the pixel size is required (no silent default).
    pixel_size_um = (run_params.get("ImageInfo") or {}).get("PixelSizeUm")
    if not isinstance(pixel_size_um, (int, float)) or isinstance(pixel_size_um, bool) or pixel_size_um <= 0:
        raise ValueError(
            f"RunParameters.json at {run_params_path} has no positive 'ImageInfo.PixelSizeUm' "
            "(the pixel size in um, needed to report cell areas in um^2)."
        )

    well_cell_types = read_well_cell_types(run_root)
    group_by_tile = read_tile_groups(run_root, well_by_tile) if is_tissue else dict(well_by_tile)

    print(
        f"Run detected: name={run_name} kit_type={kit_type!r} -> "
        f"{'tissue' if is_tissue else 'cell'} models, nchan={nchan} "
        f"(membrane={membrane_label!r}, nucleus={nucleus_label!r}, interior={interior_label!r}); "
        f"{len(well_by_tile)} tiles across {len(wells)} well(s); pixel size {pixel_size_um:g} um"
    )

    ctx = RunContext(run_name, is_tissue, membrane_label, nucleus_label, interior_label, nchan, well_by_tile,
                     pixel_size_um, well_cell_types)
    ctx.group_by_tile = group_by_tile
    ctx.well_layout = run_params.get("WellLayout") or "Unknown"
    image_info = run_params.get("ImageInfo") or {}
    if image_info.get("ImageHeight") and image_info.get("ImageWidth"):
        ctx.image_shape = (int(image_info["ImageHeight"]), int(image_info["ImageWidth"]))
    n_groups = len(set(group_by_tile.values()))
    if n_groups != len(wells):
        print(f"Tissue sections: {len(well_by_tile)} tiles in {n_groups} section group(s) "
              f"({', '.join(group_title(g) for g in sorted(set(group_by_tile.values())))})")
    return ctx


SECTION_SEP = "_Section"  # group label for a tissue section: "<well>_Section<n>", e.g. "A1_Section2"


def group_title(label: str) -> str:
    """Readable name of a ranking group: "A1" for a well, "Section 2" for a tissue section (tissue runs are
    described by sections, not wells)."""
    well, sep, section = label.partition(SECTION_SEP)
    return f"Section {section}" if sep else well


def well_of_group(label: str) -> str:
    return label.partition(SECTION_SEP)[0]


def read_tile_groups(run_root: Path, well_by_tile: dict) -> dict:
    """tile -> ranking group, from <run_root>/TissueSegmentation/Well<loc>/TileGroups.json.

    A tissue run has one well that holds several tissue sections, and each tile belongs to one section
    (TileGroups.json maps tile name -> [group id]). Tiles are ranked per section, not per well, because
    different sections can favor different models. A well with no TileGroups.json, a tile missing from
    it, or a tile in several groups keeps the plain well as its group (with a message).
    """
    group_by_tile = dict(well_by_tile)
    for well in sorted(set(well_by_tile.values())):
        path = run_root / "TissueSegmentation" / f"Well{well}" / "TileGroups.json"
        if not path.exists():
            print(f"Note: {path.name} not found for well {well}; its sections are read from the tile masks "
                  "in TissueSegmentation/ for the tiles that are evaluated.")
            continue
        payload = json.loads(path.read_text())
        # Older files are {tile: [section id]}. Current files are {"Tiles": [{"Name", "TissueSections": [id]}]}.
        tiles = payload.get("Tiles") if isinstance(payload, dict) else None
        if isinstance(tiles, list):
            groups = {
                entry["Name"]: list(entry.get("TissueSections") or [])
                for entry in tiles
                if isinstance(entry, dict) and entry.get("Name")
            }
        else:
            groups = payload
        for tile, ids in groups.items():
            if well_by_tile.get(tile) != well or not isinstance(ids, list):
                continue
            if len(ids) == 1:
                group_by_tile[tile] = f"{well}{SECTION_SEP}{ids[0]}"
            else:
                print(f"Note: tile {tile} is listed in groups {ids} of {path.name}; it stays with the whole well {well}.")
    return group_by_tile


def imread_retry(path, attempts: int = 5, wait_s: float = 2.0):
    """tifffile.imread that retries OSError: reads over a network drive sometimes fail briefly (e.g. Errno 22)."""
    for attempt in range(1, attempts + 1):
        try:
            return tifffile.imread(path)
        except OSError as error:
            if attempt == attempts:
                raise
            print(f"Note: reading {Path(path).name} failed ({error}); retry {attempt}/{attempts - 1}.")
            time.sleep(wait_s * attempt)


def read_sections_from_masks(run_root: Path, well_by_tile: dict, group_by_tile: dict, tiles):
    """Fill group_by_tile for tissue tiles of wells that have no TileGroups.json, from the per-tile section masks.

    <run_root>/TissueSegmentation/Well<loc>/<tile>.tif is a label image whose pixels hold the tile's section id (0 =
    no tissue). A tile whose mask has exactly one non-zero label joins that section ("<well>_Section<n>", the same
    group TileGroups.json would give). A tile with no mask file, no label or several labels keeps the plain well as
    its group, with a message. Only the given tiles are read: the masks are large and read over the network.
    """
    for tile in sorted(tiles):
        well = well_by_tile[tile]
        if group_by_tile.get(tile) != well:
            continue  # already assigned to a section by TileGroups.json
        if (run_root / "TissueSegmentation" / f"Well{well}" / "TileGroups.json").exists():
            continue  # TileGroups.json decides this well; a tile missing from it stays with the whole well
        path = run_root / "TissueSegmentation" / f"Well{well}" / f"{tile}.tif"
        if not path.exists():
            print(f"Note: no section mask {path.name} for tile {tile}; it stays with the whole well {well}.")
            continue
        labels = np.unique(imread_retry(path))
        labels = labels[labels > 0]
        if len(labels) == 1:
            group_by_tile[tile] = f"{well}{SECTION_SEP}{int(labels[0])}"
        else:
            print(f"Note: the section mask of tile {tile} has {len(labels)} section label(s) {labels.tolist()}; "
                  f"it stays with the whole well {well}.")


def discover_run_tiles(run_root: Path, ctx: RunContext, tile_names):
    """Locate the requested tiles: look each tile up in RunParameters.json to find its well,
    then read that tile's channel TIFFs from <run_root>/Projection/Well<location>/.

    Returns a dict: tile_name -> {canonical_key: path, ...}. Unknown tile names and missing
    Projection folders are hard errors; tiles missing a required channel are skipped with a warning.
    """
    unknown = sorted(t for t in tile_names if t not in ctx.well_by_tile)
    if unknown:
        raise ValueError(f"Tile(s) not listed in RunParameters.json for run {ctx.run_name}: {unknown}")

    tiles_by_well = {}
    for tile in tile_names:
        tiles_by_well.setdefault(ctx.well_by_tile[tile], set()).add(tile)

    tiles = {}
    for location, wanted in sorted(tiles_by_well.items()):
        well_dir = run_root / "Projection" / f"Well{location}"
        if not well_dir.is_dir():
            raise FileNotFoundError(f"Projection folder for well {location} not found: {well_dir}")
        print(f"  Well {location}: {sorted(wanted)}")
        tiles.update(discover_tiles(well_dir, ctx.channel_label_to_key, ctx.required_channel_keys, tile_filter=wanted))
    return tiles


TILE_KEYWORD_ALL = "ALL"
TILE_KEYWORD_RANDOM = "RANDOM"  # one random tile per well (cell runs) / tissue section (tissue runs)
TILE_KEYWORD_SINGLE_TILE = "SINGLE_TILE"  # one random tile in the whole run (or in the selected wells)
TILE_KEYWORDS = (TILE_KEYWORD_ALL, TILE_KEYWORD_RANDOM, TILE_KEYWORD_SINGLE_TILE)
DEFAULT_TILES_PER_GROUP = 8  # without --tile_names: this many tiles per well (cell runs) / section (tissue runs)
DEFAULT_TILE_SEED = 0  # --random_seed changes the draw
USER_SEED = None  # --random_seed as given (None = RANDOM / SINGLE_TILE draw unseeded)


def parse_wells(wells) -> list:
    """--wells value (space and/or comma separated) -> list of well locations, order kept, no duplicates."""
    out = []
    for token in wells or []:
        for part in str(token).replace(";", ",").split(","):
            part = part.strip()
            if part and part not in out:
                out.append(part)
    return out


def check_wells(ctx: RunContext, wells) -> list:
    """Validate the requested wells against RunParameters.json; unknown wells are a hard error."""
    wells = parse_wells(wells)
    valid = sorted(set(ctx.well_by_tile.values()))
    unknown = [w for w in wells if w not in valid]
    if unknown:
        raise ValueError(f"--wells: unknown well(s) {unknown} in run {ctx.run_name}. Wells in this run: {valid}.")
    return wells


def _complete_tiles_by_group(run_root: Path, ctx: RunContext, wells=None, transcripts: bool = True,
                             per_group: int = DEFAULT_TILES_PER_GROUP) -> dict:
    """group -> sorted tiles that have all their channel images, limited to `wells` when given.
    Tissue sections rank on the transcript metric only if every tile has transcripts, so when a section has
    at least `per_group` tiles with transcript files the candidates are those."""
    in_wells = [t for t in ctx.well_by_tile if not wells or ctx.well_by_tile[t] in wells]
    complete = set(discover_run_tiles(run_root, ctx, set(in_wells)))
    groups = {}
    for group in sorted({ctx.group_by_tile[t] for t in in_wells if t in ctx.group_by_tile}):
        tiles = sorted(t for t in in_wells if ctx.group_by_tile.get(t) == group and t in complete)
        if ctx.is_tissue and transcripts:
            with_transcripts = [t for t in tiles if find_transcript_files(run_root, ctx.well_by_tile[t], t)]
            if len(with_transcripts) >= per_group:
                tiles = with_transcripts
            elif tiles:
                print(f"Note: {group_title(group)} has only {len(with_transcripts)} of {len(tiles)} tile(s) with "
                      "transcript files; its ranking will not use the on-target transcript metric.")
        groups[group] = tiles
    return groups


def select_default_tiles(run_root: Path, ctx: RunContext, per_group: int = DEFAULT_TILES_PER_GROUP,
                         seed: int = DEFAULT_TILE_SEED, transcripts: bool = True, wells=None) -> list:
    """The default tile selection: `per_group` randomly drawn tiles (fixed seed, so a repeat run picks the same ones)
    from every ranking group (limited to `wells` when given), or all of a group's tiles when it has fewer.
    Only tiles with all their channel images are drawn."""
    rng = random.Random(seed)
    chosen = []
    for group, tiles in _complete_tiles_by_group(run_root, ctx, wells, transcripts, per_group).items():
        picked = sorted(rng.sample(tiles, min(per_group, len(tiles))))
        print(f"Default tile selection: {group_title(group)}: {len(picked)} of {len(tiles)} tile(s).")
        chosen += picked
    if not chosen:
        raise RuntimeError(f"No complete tile found in run {ctx.run_name}.")
    return chosen


def resolve_tile_names(run_root: Path, ctx: RunContext, tile_names, transcripts: bool = True, wells=None, seed=None):
    """Turn the --tile_names / --wells values into a list of tile ids.

    --wells limits the run to those wells; empty = every well.
    Explicit tile ids are returned as given (they must lie in the selected wells). Keywords:
      ALL          every tile of the selected wells;
      RANDOM       one randomly chosen complete tile per well (cell runs) / tissue section (tissue runs);
      SINGLE_TILE  one randomly chosen complete tile in total.
    Omitting --tile_names selects DEFAULT_TILES_PER_GROUP random tiles per well / tissue section (select_default_tiles).
    """
    wells = check_wells(ctx, wells)
    all_tiles = sorted(t for t in ctx.well_by_tile if not wells or ctx.well_by_tile[t] in wells)
    scope = f" in well(s) {wells}" if wells else ""
    if not tile_names:
        return select_default_tiles(run_root, ctx, seed=DEFAULT_TILE_SEED, transcripts=transcripts, wells=wells)

    keywords = [t for t in tile_names if t.upper() in TILE_KEYWORDS]
    if keywords and len(tile_names) > 1:
        raise ValueError(
            f"--tile_names {' / '.join(TILE_KEYWORDS)} must be used on their own, not combined "
            f"with other values (got {list(tile_names)})."
        )
    if not keywords:
        outside = sorted(t for t in tile_names if t in ctx.well_by_tile and ctx.well_by_tile[t] not in wells) if wells else []
        if outside:
            raise ValueError(
                f"--tile_names: tile(s) {outside} are not in the selected --wells {wells} "
                f"(their wells: {sorted({ctx.well_by_tile[t] for t in outside})})."
            )
        return list(tile_names)

    keyword = keywords[0].upper()
    seed = USER_SEED if seed is None else seed
    if keyword == TILE_KEYWORD_ALL:
        print(f"--tile_names {TILE_KEYWORD_ALL}: selecting all {len(all_tiles)} tiles{scope} in run {ctx.run_name}.")
        return all_tiles

    rng = random.Random(seed) if seed is not None else random.Random()
    if keyword == TILE_KEYWORD_RANDOM:
        chosen = []
        for group, tiles in _complete_tiles_by_group(run_root, ctx, wells, transcripts).items():
            if not tiles:
                print(f"--tile_names {TILE_KEYWORD_RANDOM}: {group_title(group)} has no complete tile; skipped.")
                continue
            tile = rng.choice(tiles)
            print(f"--tile_names {TILE_KEYWORD_RANDOM}: {group_title(group)}: selected tile {tile}.")
            chosen.append(tile)
        if not chosen:
            raise RuntimeError(f"--tile_names {TILE_KEYWORD_RANDOM}: no complete tile found{scope} in run {ctx.run_name}.")
        print(f"--tile_names {TILE_KEYWORD_RANDOM}: {len(chosen)} tile(s): {chosen}. Pass them as --tile_names to repeat.")
        return sorted(chosen)

    candidates = all_tiles[:]
    rng.shuffle(candidates)
    for tile in candidates:
        if discover_run_tiles(run_root, ctx, {tile}):
            print(f"--tile_names {TILE_KEYWORD_SINGLE_TILE}: selected tile {tile} (well {ctx.well_by_tile[tile]}). "
                  f"Pass --tile_names {tile} to repeat this exact tile.")
            return [tile]
    raise RuntimeError(f"--tile_names {TILE_KEYWORD_SINGLE_TILE}: no complete tile found{scope} in run {ctx.run_name}.")


def discover_tiles(tiles_dir: Path, channel_label_to_key: dict, required_channel_keys, tile_filter=None):
    """Group per-channel TIFFs in tiles_dir by tile position id (e.g. "L1R11C09S1").

    channel_label_to_key maps this run's actual Panel.json channel labels (e.g.
    "Cell_Membrane") to the canonical keys "membrane"/"nucleus"/"interior".
    Labels not in that mapping (e.g. Bkg_GRN, AFImg_Ch1) are ignored. If
    tile_filter is given (a set/list of tile ids), only those are considered.

    Returns a dict: tile_name -> {canonical_key: path, ...}. Tiles missing any
    of required_channel_keys are skipped with a warning.
    """
    files = [f for f in tiles_dir.iterdir() if f.suffix.lower() in TIFF_EXTENSIONS]

    tiles = {}
    for f in files:
        match = TILE_FILENAME_PATTERN.match(f.stem)
        if not match:
            continue
        tile_id = match.group("tile_id")
        if tile_filter and tile_id not in tile_filter:
            continue
        channel_key = channel_label_to_key.get(match.group("channel"))
        if channel_key is None:
            continue
        tiles.setdefault(tile_id, {})[channel_key] = f

    complete_tiles = {}
    for tile_name, channels in tiles.items():
        missing = [c for c in required_channel_keys if c not in channels]
        if missing:
            print(f"  [skip] tile '{tile_name}' missing channel(s): {missing}")
            continue
        complete_tiles[tile_name] = channels

    return complete_tiles


def load_composite(channels: dict, apply_normalization: bool, region_size: int = NORMALIZE_REGION_SIZE):
    """Load membrane/nucleus/(interior) and stack into a composite.

    When apply_normalization is True (cell-modality runs), each channel
    is pre-normalized with normalize_image(region_size=...) before stacking, and the
    returned nucleus array is also the normalized one (fed to the nuclear
    model directly). Tissue-modality
    runs pass False and get raw arrays (Cellpose does its own normalize=True).
    """
    membrane = imread_retry(channels["membrane"])
    nucleus = imread_retry(channels["nucleus"])
    interior = imread_retry(channels["interior"]) if "interior" in channels else None

    if apply_normalization:
        membrane = normalize_image(membrane, region_size)
        nucleus = normalize_image(nucleus, region_size)
        if interior is not None:
            interior = normalize_image(interior, region_size)

    if interior is not None:
        composite = np.stack([membrane, nucleus, interior], axis=-1)
    else:
        composite = np.stack([membrane, nucleus], axis=-1)
    return composite, nucleus


def load_raw_channels(channels: dict, crop_mode: str, crop_size: int):
    """Raw (un-normalized) membrane/nucleus/(interior) projections, cropped like the composite.

    The image-evidence metrics score each model's mask against the stain itself, so they must not see the
    region-normalized arrays that cell-modality runs feed to Cellpose. Returns (membrane, nucleus, interior);
    interior is None on 2-channel runs.
    """
    membrane = imread_retry(channels["membrane"])
    nucleus = imread_retry(channels["nucleus"])
    interior = imread_retry(channels["interior"]) if "interior" in channels else None
    if crop_mode == "crop":
        membrane, nucleus = center_crop(membrane, nucleus, crop_size)
        if interior is not None:
            interior, _ = center_crop(interior, interior, crop_size)
    return membrane, nucleus, interior


def center_crop(composite: np.ndarray, nucleus: np.ndarray, crop_size: int):
    """Crop a crop_size x crop_size square centered on the tile. Used by --crop_mode crop
    to shorten processing by analyzing only a representative sub-region of each tile.
    Clamped to image bounds (smaller image -> smaller crop, not an error).
    """
    top, bottom, left, right = crop_bounds(composite.shape[0], composite.shape[1], crop_size)
    return composite[top:bottom, left:right], nucleus[top:bottom, left:right]


def crop_bounds(height: int, width: int, crop_size: int):
    """(top, bottom, left, right) of the centered crop_size x crop_size square used by center_crop()."""
    top = max((height - crop_size) // 2, 0)
    left = max((width - crop_size) // 2, 0)
    return top, min(top + crop_size, height), left, min(left + crop_size, width)


# ---------------------------------------------------------------------------
# Well mask: which pixels of a tile lie inside the well. The pipeline scores only those pixels (the foreground and
# background of PPV / balanced accuracy, the visual-confluency counts and the mask coverage all use it), and a well-edge
# tile has a good part of its area outside the well. It is cells2stats' "confluency mask", ported from cells2parquet
# (TileCytoStats::getConfluencyMask / writeConfluencyMaskBin): the masks cells2stats embeds in its binary and unpacks per
# tile are bundled in bin/masks as the very same gzip blobs (<WellLayout>/mask_<orientation>.bin.gz, 3648 x 5472 uint8,
# 1 = inside the well). Order of use:
#   1. the mask of the tile's orientation (from its row / column, see get_mask_orientation_for_well), cropped to
#      the image (the 3648 x 1824 restricted field of view is the full mask's central window, margin 912);
#   2. an unknown WellLayout falls back to the TwelveWellStandard centre mask, as cells2stats does.
# ---------------------------------------------------------------------------

WELL_MASKS_DIR = Path(os.environ.get("WELL_MASKS_DIR", Path(__file__).resolve().parent / "masks"))  # --masks_dir
FULL_FOV_SHAPE = (3648, 5472)  # (height, width) of the bundled masks
MEGAWELL_BASE_ROWS = 21
MEGAWELL_BASE_COLS = 11
TILE_ROW_COL_PATTERN = re.compile(r"^L\d+R(\d+)C(\d+)S\d+$")


def get_mask_orientation_for_well(tile: str, well_layout: str) -> str:
    """The mask orientation of a tile ("SW", "W", "NW", "S", "C", "N", "SE", "E", "NE"; the 48-well layout only has "S"
    and "N"), or "" for a layout cells2stats has no archetypes for (load_full_well_mask then uses the centre mask)."""
    match = TILE_ROW_COL_PATTERN.match(tile)
    if not match:
        return ""
    row, col = int(match.group(1)), int(match.group(2))

    if well_layout == "TwelveWellStandard":
        if row % 3 == 1:
            return {1: "SW", 0: "NW"}.get(col % 4, "W")
        if row % 3 == 2:
            return {1: "S", 0: "N"}.get(col % 4, "C")
        return {1: "SE", 0: "NE"}.get(col % 4, "E")

    if well_layout == "OneWell":
        n_rows, n_cols = MEGAWELL_BASE_ROWS, MEGAWELL_BASE_COLS
        if row % n_rows == 1:
            return {1: "SW", 0: "NW"}.get(col % n_cols, "W")
        if row % n_rows == 0:
            return {1: "SE", 0: "NE"}.get(col % n_cols, "E")
        return {1: "S", 0: "N"}.get(col % n_cols, "C")

    if well_layout == "FortyEightWell":
        # odd columns (C01, C03, ...) are the south tiles, even columns (C02, C04, ...) the north ones
        return "S" if col % 2 == 1 else "N"
    return ""


def center_crop_to_match(array: np.ndarray, target_shape) -> np.ndarray:
    """array center-cropped to target_shape (a smaller array is an error), like the pipeline's helper."""
    if array.shape == tuple(target_shape):
        return array
    h_arr, w_arr = array.shape[:2]
    h_target, w_target = target_shape[:2]
    if h_arr < h_target or w_arr < w_target:
        raise ValueError(f"Array shape {array.shape} smaller than target {tuple(target_shape)}")
    y_offset = (h_arr - h_target) // 2
    x_offset = (w_arr - w_target) // 2
    return array[y_offset:y_offset + h_target, x_offset:x_offset + w_target]


def load_full_well_mask(run_root: Path, ctx: RunContext, tile: str, template_cache: dict):
    """(inside-well bool mask of the whole tile or None, where it came from). None = no mask found (all inside)."""
    mask, source = None, []
    layout = ctx.well_layout
    orientation = get_mask_orientation_for_well(tile, layout)
    if not orientation or not (WELL_MASKS_DIR / layout).is_dir():
        layout, orientation = "TwelveWellStandard", "C"  # cells2stats' fallback for an unknown layout
    template_path = WELL_MASKS_DIR / layout / f"mask_{orientation}.bin.gz"
    if template_path.is_file():
        key = (template_path, tuple(ctx.image_shape or ()))
        if key not in template_cache:
            raw = np.frombuffer(gzip.decompress(template_path.read_bytes()), dtype=np.uint8)
            if raw.size != FULL_FOV_SHAPE[0] * FULL_FOV_SHAPE[1]:
                raise ValueError(f"Well mask {template_path} has {raw.size} pixels, expected {FULL_FOV_SHAPE}.")
            full_mask = raw.reshape(FULL_FOV_SHAPE) > 0
            if ctx.image_shape and tuple(ctx.image_shape) != FULL_FOV_SHAPE:
                full_mask = center_crop_to_match(full_mask, ctx.image_shape)  # restricted FOV: margin 912
            template_cache[key] = full_mask
        mask = template_cache[key]
        source.append(f"mask {layout}/{template_path.name}")
    # Tiles never overlap in this workflow: no AnalysisRegion / dedup_overlap footprint, only the physical well mask.
    return mask, " + ".join(source) if source else "none found (the whole tile counts as inside the well)"


def load_inside_well(run_root: Path, ctx: RunContext, tile: str, region_shape, offset_yx, template_cache: dict):
    """(bool array of region_shape, source text): the inside-well pixels of the analyzed region of a tile (offset_yx is
    the region's top-left inside the tile, non-zero with --crop_mode crop). All True when no mask is found or the mask
    does not fit the image."""
    full, source = load_full_well_mask(run_root, ctx, tile, template_cache)
    inside = np.ones(region_shape, dtype=bool)
    if full is None:
        return inside, source
    if ctx.image_shape and full.shape != ctx.image_shape:
        full = center_crop_to_match(full, ctx.image_shape)
    top, left = offset_yx
    window = full[top:top + region_shape[0], left:left + region_shape[1]]
    if window.shape != tuple(region_shape):
        return inside, f"{source}, but it does not fit the image {tuple(region_shape)}; the whole tile counts as inside"
    return window, source


def _to_display_rgb(image: np.ndarray) -> np.ndarray:
    """Percentile-stretch a 2 or 3 channel image into an RGB float array in [0, 1]."""
    n_channels = image.shape[-1]
    rgb = np.zeros(image.shape[:2] + (3,), dtype=np.float32)
    for c in range(min(n_channels, 3)):
        ch = image[..., c].astype(np.float32)
        p1, p99 = np.percentile(ch, (1, 99))
        if p99 > p1:
            rgb[..., c] = rescale_intensity(ch, in_range=(p1, p99), out_range=(0, 1))
        rgb[..., c] = rgb[..., c] ** 0.7
    return rgb


NUCLEAR_OUTLINE_COLOR = (0.0, 1.0, 1.0)  # cyan: drawn for --nuclear_outlines; cell outlines are always white
NUCLEAR_OUTLINE_COLOR_NAME = "cyan"


def _nuclear_outline(nuclear_mask: np.ndarray, thickness: int) -> np.ndarray:
    """Boolean outline of the nuclei: the inside edge of every nucleus, thickened by `thickness` pixels."""
    outline = find_boundaries(nuclear_mask, mode="inner")
    return dilation(outline, disk(thickness)) if thickness > 0 else outline


def save_overlay(base_image: np.ndarray, mask: np.ndarray, out_path: Path, nuclear_mask: np.ndarray = None):
    """Save an RGB overlay of base_image (2 or 3 channel) with white cell boundaries from mask, and, when
    nuclear_mask is given, the nuclear outlines in NUCLEAR_OUTLINE_COLOR (cell outlines are drawn on top).
    """
    rgb = _to_display_rgb(base_image)
    boundaries = find_boundaries(mask, mode="outer")
    boundaries = dilation(boundaries, disk(2))
    rgb_with_outlines = rgb.copy()
    if nuclear_mask is not None:
        rgb_with_outlines[_nuclear_outline(nuclear_mask, 1)] = NUCLEAR_OUTLINE_COLOR
    rgb_with_outlines[boundaries] = [1, 1, 1]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(str(out_path), (rgb_with_outlines * 255).astype(np.uint8))


# ---------------------------------------------------------------------------
# Per-tile model-comparison region: auto-find where the compared models'
# segmentations disagree most (by local cell-density), crop a square window
# there, and render a small-multiples grid (one panel per model) so the
# report can show a concrete visual of where/how models diverge.
# ---------------------------------------------------------------------------

DISAGREEMENT_GRID_BLOCK = 100  # density-grid resolution (px) used to locate the comparison region
COMPARISON_CROP_SIZE = 600  # pixels, square crop size for the per-model comparison grid


def compute_density_grid(cell_mask: np.ndarray, block_size: int = DISAGREEMENT_GRID_BLOCK) -> np.ndarray:
    """Grid of cell-centroid counts per block_size x block_size block of cell_mask."""
    grid_h = int(np.ceil(cell_mask.shape[0] / block_size))
    grid_w = int(np.ceil(cell_mask.shape[1] / block_size))
    grid = np.zeros((grid_h, grid_w), dtype=np.int32)

    labels = np.unique(cell_mask)
    labels = labels[labels > 0]
    if len(labels) == 0:
        return grid

    centroids = ndi.center_of_mass(cell_mask > 0, labels=cell_mask, index=labels)
    for y, x in centroids:
        gy = min(int(y // block_size), grid_h - 1)
        gx = min(int(x // block_size), grid_w - 1)
        grid[gy, gx] += 1
    return grid


def find_max_disagreement_crop(tile_masks: dict, image_shape, crop_size: int = COMPARISON_CROP_SIZE):
    """Return (top, bottom, left, right) for a crop_size x crop_size window centered on
    the block where cell-density disagrees most across tile_masks (model_label -> mask).
    """
    density_grids = np.stack([compute_density_grid(mask) for mask in tile_masks.values()], axis=0)
    disagreement = density_grids.max(axis=0) - density_grids.min(axis=0)
    gy, gx = np.unravel_index(np.argmax(disagreement), disagreement.shape)
    center_y = gy * DISAGREEMENT_GRID_BLOCK + DISAGREEMENT_GRID_BLOCK // 2
    center_x = gx * DISAGREEMENT_GRID_BLOCK + DISAGREEMENT_GRID_BLOCK // 2

    half = crop_size // 2
    top = int(np.clip(center_y - half, 0, max(image_shape[0] - crop_size, 0)))
    left = int(np.clip(center_x - half, 0, max(image_shape[1] - crop_size, 0)))
    bottom = min(top + crop_size, image_shape[0])
    right = min(left + crop_size, image_shape[1])
    return top, bottom, left, right


def save_model_comparison_grid(model_images: dict, tile_masks: dict, model_order, crop_box, out_path: Path,
                               nuclear_mask: np.ndarray = None, tile_ranks: dict = None):
    """Small-multiples grid: one panel per model, each the same cropped region with that
    model's white outline overlaid, for a direct visual comparison of segmentation differences.
    model_images maps each model label to the image that model was run on, so a 2-channel row is drawn on
    its membrane + nucleus channels only (never the third channel). With nuclear_mask, the nuclear outlines
    are drawn in every panel in NUCLEAR_OUTLINE_COLOR (the cell outlines stay white).
    """
    top, bottom, left, right = crop_box
    crop_rgb_by_channels = {}
    for image in model_images.values():
        n_channels = image.shape[-1]
        if n_channels not in crop_rgb_by_channels:
            crop_rgb_by_channels[n_channels] = _to_display_rgb(image[top:bottom, left:right])

    n_models = len(model_order)
    n_cols = min(4, n_models)
    n_rows = int(np.ceil(n_models / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(4 * n_cols, 4 * n_rows), squeeze=False)
    axes = axes.ravel()

    for ax, model_label in zip(axes, model_order):
        mask_crop = tile_masks[model_label][top:bottom, left:right]
        boundaries = dilation(find_boundaries(mask_crop, mode="outer"), disk(1))
        panel = crop_rgb_by_channels[model_images[model_label].shape[-1]].copy()
        if nuclear_mask is not None:
            panel[_nuclear_outline(nuclear_mask[top:bottom, left:right], 1)] = NUCLEAR_OUTLINE_COLOR
        panel[boundaries] = [1, 1, 1]
        ax.imshow(panel)
        rank_text = f"#{tile_ranks[model_label]}  " if tile_ranks and model_label in tile_ranks else ""
        ax.set_title(f"{rank_text}{model_label}", fontsize=10)
        ax.axis("off")

    for ax in axes[n_models:]:
        ax.axis("off")

    title = f"Segmentation Comparison — Region of Max Disagreement (rows {top}:{bottom}, cols {left}:{right})"
    if nuclear_mask is not None:
        title += f"\nwhite = cell outlines, {NUCLEAR_OUTLINE_COLOR_NAME} = nuclear outlines"
    # The title sits in its own band above the panels (the panels' own titles used to run into it).
    title_band = 0.14 if nuclear_mask is not None else 0.10
    fig.suptitle(title, y=0.995, va="top", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 1 - title_band / n_rows))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight", dpi=120)
    plt.close(fig)


def compute_metrics(cell_mask: np.ndarray, nuclear_mask: np.ndarray, pixel_area_um2: float = 1.0):
    """Vectorized: O(image_size) rather than O(num_cells * image_size). Returns (metrics, areas in pixels);
    pixel_area_um2 (pixel size squared) converts the mean cell area to um^2.
    """
    cell_labels = np.unique(cell_mask)
    cell_labels = cell_labels[cell_labels > 0]
    num_cells = len(cell_labels)

    nuc_labels = np.unique(nuclear_mask)
    nuc_labels = nuc_labels[nuc_labels > 0]
    num_nuclei = len(nuc_labels)

    # Per-label pixel counts via bincount instead of one full-image compare per label.
    counts = np.bincount(cell_mask.ravel())
    areas = counts[cell_labels].astype(int).tolist()
    total_area = int(sum(areas))
    mean_area = total_area / max(num_cells, 1)

    # A cell "has a nucleus" iff its label appears at least once among cell_mask pixels
    # that fall under nuclear_mask > 0 -- look that up directly instead of looping per cell.
    labels_under_nucleus = cell_mask[nuclear_mask > 0]
    labels_under_nucleus = labels_under_nucleus[labels_under_nucleus > 0]
    num_cells_with_nucleus = len(np.unique(labels_under_nucleus))
    cells_without_nuc = num_cells - num_cells_with_nucleus

    frac_cells_without_nucleus = cells_without_nuc / max(num_cells, 1)
    frac_cells_with_nucleus = 1 - frac_cells_without_nucleus

    # A nucleus is "outside a cell" iff its label never appears among nuclear_mask pixels
    # that fall under cell_mask > 0 -- the mirror-image lookup of the one above.
    nuc_labels_in_cells = nuclear_mask[cell_mask > 0]
    nuc_labels_in_cells = nuc_labels_in_cells[nuc_labels_in_cells > 0]
    num_nuclei_in_cells = len(np.unique(nuc_labels_in_cells))
    nuclei_outside_cells = num_nuclei - num_nuclei_in_cells
    frac_nuclei_outside_cells = nuclei_outside_cells / max(num_nuclei, 1)

    metrics = {
        "num_cells": num_cells,
        "num_nuclei": num_nuclei,
        "mean_cell_area_um2": mean_area * pixel_area_um2,
        "mean_cell_area_px": mean_area,
        "frac_cells_with_nucleus": frac_cells_with_nucleus,
        "frac_cells_without_nucleus": frac_cells_without_nucleus,
        "frac_nuclei_outside_cells": frac_nuclei_outside_cells,
        # The raw counts behind the two fractions, so a group of tiles can pool them (sum of counts / sum of
        # totals) instead of averaging per-tile fractions: see pool_nucleus_fractions.
        "num_cells_with_nucleus": num_cells_with_nucleus,
        "num_nuclei_outside_cells": nuclei_outside_cells,
    }
    return metrics, areas


# ---------------------------------------------------------------------------
# Image-evidence metrics (cell runs): score a cell mask against the stain images. The PPV / balanced-accuracy /
# visual-confluency definitions and constants are ported from calculate_imaging_target_metrics.py
# (segmentation_metrics). Differences from that script, because the evaluator scores one model on one tile at a time:
#   - Values are per tile. The script's well-level PPV drops the worst tile and pools counts; here each tile gets its
#     own fg_above / total_above (and its own BA), and the report averages the tiles of a group like every other metric.
#   - Only the pixels inside the well count (see the well mask section); a tile with no mask found counts entirely.
# NaN means "not measurable on this tile" (e.g. no cells), never a score of zero.
# ---------------------------------------------------------------------------

PPV_FOREGROUND_PERCENTILE = 10.0
CONFLUENCY_DOWNSAMPLE_FACTOR = 8
CONFLUENCY_DILATION_PIXELS = 2
MIN_REGION_CONFLUENCY = 0.05  # a subregion / tile with less cell coverage than this is not scored for PPV

HIST_BINS = 200
HIST_MIN = 0.0
HIST_MAX = 8.5
BIN_EDGES = np.linspace(HIST_MIN, HIST_MAX, HIST_BINS + 1)

# Border pixels trimmed before scoring, and the subregion width PPV is computed over (px).
# Both are 0: the evaluator scores the entire selected tile (the pipeline trims 608 / 912 px).
CELL_BORDER_PX = 0
CELL_REGION_PX = 5472
NUCLEAR_BORDER_PX = 0
NUCLEAR_REGION_PX = 1824


def trim_border(image, border_px):
    """Trim border_px from every side; images too small to trim are returned untouched."""
    if border_px <= 0:
        return image
    h, w = image.shape[:2]
    if h <= 2 * border_px or w <= 2 * border_px:
        return image
    return image[border_px:-border_px, border_px:-border_px]


# ---------------------------------------------------------------------------
# PPV: of the pixels brighter than the 10th percentile of foreground intensity,
# the share that lies in the foreground.
# ---------------------------------------------------------------------------
def _ppv_counts_for_region(projection, fg_mask, bg_mask, fg_percentile):
    fg_values = projection[fg_mask]
    if fg_values.size == 0:
        return 0, 0
    threshold = np.percentile(fg_values, fg_percentile)
    fg_above = int(np.sum(fg_values > threshold))
    bg_above = int(np.sum(projection[bg_mask] > threshold))
    return fg_above, fg_above + bg_above


def compute_subregion_ppv_counts(
    projection, fg_mask, bg_mask, inside_cells, inside_well, subregion_px, fg_percentile
):
    """(fg_above, total_above) summed over subregion_px x subregion_px blocks.

    Falls back to the whole tile when the tile is smaller than one block or any block has
    under 5% cell coverage; returns (0, 0) when the whole tile is under 5% covered.
    """
    h, w = projection.shape[:2]
    n_rows = h // subregion_px
    n_cols = w // subregion_px

    use_subregions = n_rows >= 1 and n_cols >= 1
    if use_subregions:
        for r in range(n_rows):
            for c in range(n_cols):
                y0, x0 = r * subregion_px, c * subregion_px
                well_count = int(inside_well[y0:y0 + subregion_px, x0:x0 + subregion_px].sum())
                if well_count == 0:
                    use_subregions = False
                    break
                confluency = inside_cells[y0:y0 + subregion_px, x0:x0 + subregion_px].sum() / well_count
                if confluency < MIN_REGION_CONFLUENCY:
                    use_subregions = False
                    break
            if not use_subregions:
                break

    if not use_subregions:
        well_count = int(inside_well.sum())
        if well_count == 0 or inside_cells.sum() / well_count < MIN_REGION_CONFLUENCY:
            return 0, 0
        return _ppv_counts_for_region(projection, fg_mask, bg_mask, fg_percentile)

    total_fg_above = 0
    total_all_above = 0
    for r in range(n_rows):
        for c in range(n_cols):
            y0, x0 = r * subregion_px, c * subregion_px
            window = (slice(y0, y0 + subregion_px), slice(x0, x0 + subregion_px))
            fg_above, all_above = _ppv_counts_for_region(
                projection[window], fg_mask[window], bg_mask[window], fg_percentile
            )
            total_fg_above += fg_above
            total_all_above += all_above
    return total_fg_above, total_all_above


# ---------------------------------------------------------------------------
# Balanced accuracy: best foreground-vs-background threshold on log1p intensity.
# ---------------------------------------------------------------------------
def _compute_tile_histograms(projection, fg_mask, bg_mask):
    fg_vals = np.log1p(projection[fg_mask].astype(np.float64))
    bg_vals = np.log1p(projection[bg_mask].astype(np.float64))
    if fg_vals.size == 0 or bg_vals.size == 0:
        return np.zeros(HIST_BINS, dtype=np.int64), np.zeros(HIST_BINS, dtype=np.int64)
    fg_hist, _ = np.histogram(fg_vals, bins=BIN_EDGES)
    bg_hist, _ = np.histogram(bg_vals, bins=BIN_EDGES)
    return fg_hist.astype(np.int64), bg_hist.astype(np.int64)


def _balanced_accuracy_from_histograms(fg_hist, bg_hist):
    fg_total = int(fg_hist.sum())
    bg_total = int(bg_hist.sum())
    if fg_total == 0 or bg_total == 0:
        return float("nan")
    fg_cumsum = np.concatenate([[0], np.cumsum(fg_hist)])
    bg_cumsum = np.concatenate([[0], np.cumsum(bg_hist)])
    fg_above = fg_total - fg_cumsum
    bg_below = bg_cumsum
    balanced_acc = (fg_above / fg_total + bg_below / bg_total) / 2.0
    return float(np.max(balanced_acc))


# ---------------------------------------------------------------------------
# Visual confluency: Otsu foreground fraction of the (downsampled) stain image.
# ---------------------------------------------------------------------------
def _otsu_threshold(values, n_bins=256):
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return float("nan")
    vmin = float(np.min(values))
    vmax = float(np.max(values))
    if np.isclose(vmin, vmax):
        return float("nan")
    hist, edges = np.histogram(values, bins=int(max(2, n_bins)), range=(vmin, vmax))
    if hist.sum() == 0:
        return float("nan")
    bin_centers = (edges[:-1] + edges[1:]) / 2.0
    weight_bg = np.cumsum(hist)
    weight_fg = hist.sum() - weight_bg
    mean_bg = np.cumsum(hist * bin_centers) / np.maximum(weight_bg, 1)
    mean_fg = (
        np.cumsum((hist * bin_centers)[::-1]) / np.maximum(np.cumsum(hist[::-1]), 1)
    )[::-1]
    between_class = weight_bg[:-1] * weight_fg[:-1] * (mean_bg[:-1] - mean_fg[1:]) ** 2
    if between_class.size == 0 or np.all(~np.isfinite(between_class)):
        return float("nan")
    return float(bin_centers[int(np.nanargmax(between_class))])


def _downsample_log_projection(log_proj, inside_well, factor):
    factor = int(max(1, factor))
    if factor == 1:
        return log_proj, inside_well
    h, w = log_proj.shape
    h_trim = (h // factor) * factor
    w_trim = (w // factor) * factor
    if h_trim == 0 or w_trim == 0:
        return None, None
    log_crop = log_proj[:h_trim, :w_trim]
    mask_crop = inside_well[:h_trim, :w_trim]
    masked_log = np.where(mask_crop, log_crop, 0.0)
    new_h = h_trim // factor
    new_w = w_trim // factor
    block_log_sum = masked_log.reshape(new_h, factor, new_w, factor).sum(axis=(1, 3))
    block_mask_count = mask_crop.reshape(new_h, factor, new_w, factor).sum(axis=(1, 3))
    ds_inside_well = block_mask_count > 0
    ds_log_proj = np.zeros((new_h, new_w), dtype=np.float64)
    ds_log_proj[ds_inside_well] = block_log_sum[ds_inside_well] / block_mask_count[ds_inside_well]
    return ds_log_proj, ds_inside_well


def _boundary_confluency(projection, inside_well, downsample_factor, dilation_pixels):
    """(fraction, foreground_px, total_px) of the (downsampled) well that is Otsu foreground after dilation.
    Undefined -> (NaN, 0, 0), so a tile like that adds nothing when counts are pooled."""
    undefined = (float("nan"), 0, 0)
    log_proj = np.log1p(projection.astype(np.float64))
    log_proj_ds, inside_well_ds = _downsample_log_projection(log_proj, inside_well, downsample_factor)
    if log_proj_ds is None or inside_well_ds is None:
        return undefined
    total_pixels = int(inside_well_ds.sum())
    if total_pixels == 0:
        return undefined
    threshold = _otsu_threshold(log_proj_ds[inside_well_ds])
    if not np.isfinite(threshold):
        return undefined
    foreground = (log_proj_ds >= threshold) & inside_well_ds
    if dilation_pixels > 0:
        foreground = binary_dilation(foreground, iterations=int(dilation_pixels)) & inside_well_ds
    foreground_pixels = int(foreground.sum())
    return float(foreground_pixels / total_pixels), foreground_pixels, total_pixels


def _cell_boundary_visual_confluency(dil2_value):
    """Calibration from the script: maps the dilated Otsu fraction to visual confluency (0-1)."""
    if dil2_value is None or not np.isfinite(dil2_value):
        return float("nan")
    return float(np.clip(0.95 * float(dil2_value) + 0.09, 0.0, 1.0))


def visual_confluency_counts(membrane, inside_well=None):
    """Model-independent (foreground_px, total_px) of a tile's Otsu visual confluency, from its membrane projection,
    over the pixels inside the well (inside_well, the same shape as membrane; None = the whole tile).
    (0, 0) when undefined: the pipeline leaves such a tile out of its pooled confluency."""
    trimmed = trim_border(membrane, CELL_BORDER_PX)
    inside_well = (np.ones(trimmed.shape[:2], dtype=bool) if inside_well is None
                   else trim_border(inside_well, CELL_BORDER_PX))
    _, foreground_px, total_px = _boundary_confluency(
        trimmed, inside_well, CONFLUENCY_DOWNSAMPLE_FACTOR, CONFLUENCY_DILATION_PIXELS
    )
    return foreground_px, total_px


def calibrated_visual_confluency(foreground_px, total_px):
    """Visual confluency (0-1) of the pooled Otsu fraction; NaN with no pixels. The calibration is applied once, to
    the pooled fraction, as the pipeline does for a well."""
    if not total_px or total_px <= 0:
        return float("nan")
    return _cell_boundary_visual_confluency(float(foreground_px) / float(total_px))


def visual_confluency(membrane):
    """Model-independent visual confluency (0-1) of a tile from its membrane projection."""
    return calibrated_visual_confluency(*visual_confluency_counts(membrane))


# ---------------------------------------------------------------------------
# Per-model scoring.
# ---------------------------------------------------------------------------
def _cellular_masks(cell_mask, inside_well):
    """Cellular vs extracellular, both restricted to the well: cells inside it against the rest of the well."""
    inside_cells = (cell_mask > 0) & inside_well
    return inside_cells, (cell_mask == 0) & inside_well


def _nuclear_masks(cell_mask, nuclear_mask, inside_well):
    """Nuclear vs cytoplasm: the rest of the cell is the background, not extracellular space."""
    inside_cells = (cell_mask > 0) & inside_well
    nuclear = nuclear_mask > 0
    return inside_cells & nuclear, inside_cells & ~nuclear, inside_cells


def _balanced_accuracy(projection, fg_mask, bg_mask):
    fg_hist, bg_hist = _compute_tile_histograms(projection, fg_mask, bg_mask)
    return _balanced_accuracy_from_histograms(fg_hist, bg_hist)


def _safe(label, fn):
    """Run one metric; any failure is a NaN for that metric rather than losing the whole model row."""
    try:
        return float(fn())
    except Exception as exc:
        logging.warning("%s could not be computed: %s", label, exc)
        return float("nan")


# ---------------------------------------------------------------------------
# Pooling: a tile CSV keeps, next to each image metric's per-tile value, the raw counts it was computed from, so a
# well's / section's value can be pooled over however many tiles were run (1, 2, 8 or all) the way the pipeline's
# calculate_imaging_target_metrics.py pools them (sum the counts, then divide), instead of averaging per-tile ratios.
# Histograms are stored as ";"-joined integers (HIST_BINS of them) in one text column each.
# ---------------------------------------------------------------------------
HIST_SEP = ";"
POOLED_COUNT_COLUMNS = {
    "cell_boundary_ppv": ["cell_boundary_ppv_fg", "cell_boundary_ppv_all"],
    "cell_boundary_ba": ["cell_boundary_ba_fg_hist", "cell_boundary_ba_bg_hist"],
    "nuclear_ba": ["nuclear_ba_fg_hist", "nuclear_ba_bg_hist"],
    "interior_ba": ["interior_ba_fg_hist", "interior_ba_bg_hist"],
    "confluency_gap": ["vis_fg_px", "vis_total_px", "mask_fg_px", "mask_total_px"],
    # Tissue runs: on-target transcripts on a cell / on-target transcripts, pooled over the tiles (a tile without a
    # transcript file carries 0 and 0 and adds nothing).
    "frac_ontarget_transcripts_in_cell": ["transcripts_in_cell", "transcripts_ontarget"],
}
POOL_HIST_COLUMNS = [col for cols in POOLED_COUNT_COLUMNS.values() for col in cols if col.endswith("_hist")]
POOL_NUMERIC_COLUMNS = [col for cols in POOLED_COUNT_COLUMNS.values() for col in cols if not col.endswith("_hist")]


def _hist_text(hist) -> str:
    return HIST_SEP.join(str(int(v)) for v in hist)


def _parse_hist(text):
    """The histogram stored by _hist_text, or None when it is missing (a tile CSV from before pooling existed)."""
    if isinstance(text, np.ndarray):
        return text if text.size == HIST_BINS else None
    if not isinstance(text, str) or not text.strip():
        return None
    try:
        values = np.array([int(v) for v in text.split(HIST_SEP)], dtype=np.int64)
    except ValueError:
        return None
    return values if values.size == HIST_BINS else None


def coerce_pool_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Make the pooled-count columns of a tile CSV numeric again (blank -> NaN). The histogram columns stay text."""
    for col in POOL_NUMERIC_COLUMNS:
        if col in frame.columns:
            frame[col] = pd.to_numeric(frame[col], errors="coerce")
    return frame


def compute_image_metrics(cell_mask, nuclear_mask, membrane, nucleus, interior=None, reference_counts=None,
                          inside_well=None):
    """Image-evidence metrics of one cell mask on one tile, with the raw counts behind them.

    cell_mask / nuclear_mask: label images. membrane / nucleus / interior: the RAW (un-normalized)
    projections of the cell-boundary, nuclear and supplementary cell-boundary targets, cropped the same
    way as the masks. reference_counts: visual_confluency_counts(membrane, inside_well), (foreground_px, total_px),
    computed once per tile. inside_well: bool array of the same shape, True inside the well (see load_inside_well);
    None = the whole tile, as in the pipeline when it has no well mask.

    Returns a dict of: cell_boundary_ppv, cell_boundary_ba, nuclear_ba, confluency_gap (all 0-1), plus interior_ba
    when an interior projection is given, plus the counts they are pooled from (POOLED_COUNT_COLUMNS). A metric
    that cannot be computed is NaN with zero counts, as the pipeline treats a failed tile.
    """
    metrics = {}

    well_full = np.ones(cell_mask.shape[:2], dtype=bool) if inside_well is None else inside_well
    cell_trim = trim_border(cell_mask, CELL_BORDER_PX)
    membrane_trim = trim_border(membrane, CELL_BORDER_PX)
    well_trim = trim_border(well_full, CELL_BORDER_PX)
    fg, bg = _cellular_masks(cell_trim, well_trim)

    fg_above, total_above = 0, 0
    try:
        fg_above, total_above = compute_subregion_ppv_counts(
            membrane_trim, fg, bg, fg, well_trim, CELL_REGION_PX, PPV_FOREGROUND_PERCENTILE
        )
    except Exception as exc:
        logging.warning("cell_boundary_ppv could not be computed: %s", exc)
    metrics["cell_boundary_ppv_fg"] = int(fg_above)
    metrics["cell_boundary_ppv_all"] = int(total_above)
    # 0 / 0 means the tile had too little cell coverage to score: not measurable, not "worst".
    metrics["cell_boundary_ppv"] = fg_above / total_above if total_above > 0 else float("nan")

    def score_ba(name, projection, fg_mask, bg_mask):
        try:
            fg_hist, bg_hist = _compute_tile_histograms(projection, fg_mask, bg_mask)
        except Exception as exc:
            logging.warning("%s could not be computed: %s", name, exc)
            fg_hist = bg_hist = np.zeros(HIST_BINS, dtype=np.int64)
        metrics[f"{name}_fg_hist"] = _hist_text(fg_hist)
        metrics[f"{name}_bg_hist"] = _hist_text(bg_hist)
        metrics[name] = _balanced_accuracy_from_histograms(fg_hist, bg_hist)

    score_ba("cell_boundary_ba", membrane_trim, fg, bg)

    nuc_fg, nuc_bg, _ = _nuclear_masks(
        trim_border(cell_mask, NUCLEAR_BORDER_PX), trim_border(nuclear_mask, NUCLEAR_BORDER_PX),
        trim_border(well_full, NUCLEAR_BORDER_PX)
    )
    score_ba("nuclear_ba", trim_border(nucleus, NUCLEAR_BORDER_PX), nuc_fg, nuc_bg)

    if interior is not None:
        score_ba("interior_ba", trim_border(interior, CELL_BORDER_PX), fg, bg)

    vis_fg_px, vis_total_px = reference_counts if reference_counts is not None else (0, 0)
    metrics["vis_fg_px"] = int(vis_fg_px)
    metrics["vis_total_px"] = int(vis_total_px)
    # Mask coverage = cells inside the well / pixels inside the well (the pipeline's confluency denominator),
    # over the FULL tile: the masks are not border-trimmed here (only the stain-based metrics above are).
    metrics["mask_fg_px"] = int(((cell_mask > 0) & well_full).sum())
    metrics["mask_total_px"] = int(well_full.sum())

    def confluency_gap():
        reference = calibrated_visual_confluency(vis_fg_px, vis_total_px)
        if not np.isfinite(reference) or metrics["mask_total_px"] == 0:
            return float("nan")
        return abs(float(metrics["mask_fg_px"]) / metrics["mask_total_px"] - reference)

    metrics["confluency_gap"] = _safe("confluency_gap", confluency_gap)

    return metrics


# ---------------------------------------------------------------------------
# Transcript metric (tissue runs): each tile has "<tile>_ttranscript.parquet" files under
# <run_root>/Cytoprofiling/Instrument/Wells/Well<location>/<batch folder>/ (one folder per sequencing batch, e.g.
# B01..B05), one row per transcript. Columns used: X, Y (pixel position in the tile: X = column, Y = row, the frame of
# the tile images) and OnTarget (True when the transcript matched its intended target). The metric is the share of
# OnTarget transcripts, pooled over all batches, that land on a cell of the model's mask (label > 0 at its X, Y).
# NaN means "not measurable on this tile" (no transcript file, or no on-target transcripts), never a score of zero.
# ---------------------------------------------------------------------------

TRANSCRIPT_FILE_SUFFIX = "_ttranscript.parquet"
TRANSCRIPT_PARQUET_COLUMNS = ["X", "Y", "OnTarget"]


def find_transcript_files(run_root: Path, well: str, tile: str) -> list:
    """The tile's transcript parquet files, one per sequencing batch folder (empty when the run has none)."""
    wells_dir = Path(run_root) / "Cytoprofiling" / "Instrument" / "Wells" / f"Well{well}"
    return sorted(wells_dir.glob(f"*/{tile}{TRANSCRIPT_FILE_SUFFIX}"))


def load_ontarget_points(paths, offset_yx=(0, 0), shape=None):
    """(ys, xs) pixel positions of the OnTarget = True transcripts in the parquet file(s), pooled over batches.

    offset_yx is the (top, left) of the analyzed region inside the tile, subtracted from the positions (non-zero with
    --crop_mode crop). With shape=(height, width) of the analyzed image, transcripts outside it are dropped.
    """
    ys_parts, xs_parts = [], []
    for path in paths:
        transcripts = pd.read_parquet(path, columns=TRANSCRIPT_PARQUET_COLUMNS)
        transcripts = transcripts[transcripts["OnTarget"].astype(bool)]
        ys_parts.append(transcripts["Y"].to_numpy(dtype=np.int64) - offset_yx[0])
        xs_parts.append(transcripts["X"].to_numpy(dtype=np.int64) - offset_yx[1])
    ys = np.concatenate(ys_parts) if ys_parts else np.zeros(0, dtype=np.int64)
    xs = np.concatenate(xs_parts) if xs_parts else np.zeros(0, dtype=np.int64)
    if shape is not None:
        inside = (ys >= 0) & (ys < shape[0]) & (xs >= 0) & (xs < shape[1])
        ys, xs = ys[inside], xs[inside]
    return ys, xs


def transcript_counts(cell_mask: np.ndarray, ys: np.ndarray, xs: np.ndarray):
    """(on-target transcripts on a cell, on-target transcripts) for the points (ys, xs): what the share is pooled from."""
    if len(ys) == 0:
        return 0, 0
    return int(np.count_nonzero(cell_mask[ys, xs] > 0)), int(len(ys))


def frac_transcripts_in_cell(cell_mask: np.ndarray, ys: np.ndarray, xs: np.ndarray) -> float:
    """Share of the points (ys, xs) that fall on a cell (mask label > 0); NaN when there are no points."""
    if len(ys) == 0:
        return float("nan")
    return float(np.mean(cell_mask[ys, xs] > 0))


# Each entry: (column, higher_is_better). frac_nuclei_outside_cells is the one criterion
# where LOWER is better (fewer nuclei missed entirely by the cell model).
RANKING_CRITERIA = [
    ("num_cells", True),
    ("mean_cell_area_um2", True),
    ("frac_cells_with_nucleus", True),
    ("frac_nuclei_outside_cells", False),
    # Image-evidence criteria (cell runs): how well each model's mask agrees with the stain.
    # They are skipped for any table that lacks them (see ranking_columns), e.g. interior_ba on 2-channel
    # runs, which have no supplementary target, or tile CSVs written before these metrics existed.
    ("cell_boundary_ppv", True),
    ("cell_boundary_ba", True),
    ("nuclear_ba", True),
    ("interior_ba", True),
    ("confluency_gap", False),  # |mask coverage - visual confluency| of the membrane stain
    # Transcript criterion (tissue runs): share of OnTarget transcripts that land inside a cell of the
    # model's mask. Ranked whenever every tile of the group has transcripts.
    ("frac_ontarget_transcripts_in_cell", True),
]
RANKING_COLUMNS = [col for col, _ in RANKING_CRITERIA]
MASK_RANKING_COLUMNS = RANKING_COLUMNS[:4]  # the original mask-only criteria
TRANSCRIPT_METRIC = "frac_ontarget_transcripts_in_cell"
TRANSCRIPT_COLUMNS = [TRANSCRIPT_METRIC]
IMAGE_COLUMNS = [col for col in RANKING_COLUMNS if col not in MASK_RANKING_COLUMNS and col not in TRANSCRIPT_COLUMNS]
IMAGE_RANK_SUM = "image_rank_sum"  # sum of the image metrics' per-metric ranks
IMAGE_RANK = "rank_image_evidence"  # rank of that sum: the one rank the image category contributes to rank_sum


def _pool_columns_ready(df: pd.DataFrame, col: str) -> bool:
    """Whether every row of df carries the raw counts column `col` is pooled from (see POOLED_COUNT_COLUMNS)."""
    for count_col in POOLED_COUNT_COLUMNS[col]:
        if count_col not in df.columns:
            return False
        if count_col in POOL_HIST_COLUMNS:
            if any(_parse_hist(value) is None for value in df[count_col]):
                return False
        elif not df[count_col].notna().all():
            return False
    return True


def ranking_columns(df: pd.DataFrame, image_metrics: bool = True, pooled: bool = False) -> list:
    """The RANKING_CRITERIA columns that can be ranked on this table: present and measured in every tile.
    A column that is missing for a whole tile (an older tile CSV) is left out so every model is judged on
    the same set of criteria. A single model with no value (e.g. PPV when its mask covers too little of the
    tile to measure) stays in and ranks last on that criterion. image_metrics=False (tissue runs) keeps only
    the mask-only criteria.

    pooled=True is for a group of tiles that is ranked from pooled counts (rank_group): an image metric is then
    usable when every tile carries the raw counts it is pooled from, even if the metric itself is blank on a
    tile (a tile with too little coverage simply adds zero counts). Tile CSVs from before pooling existed lack
    the counts, so those metrics are left out of the group's ranking until the tiles are re-run.
    """
    tiles = df.groupby("tile") if "tile" in df.columns else [(None, df)]

    def usable(col):
        # The transcript metric is ranked as soon as any tile has transcripts (pooled: the tiles without add nothing);
        # a tile without transcripts must not remove the metric from the table, ranking and plots.
        if col in TRANSCRIPT_COLUMNS:
            if pooled:
                return _pool_columns_ready(df, col) and float(df["transcripts_ontarget"].sum()) > 0
            return df[col].notna().any()
        if pooled and col in POOLED_COUNT_COLUMNS:
            return all(_pool_columns_ready(group, col) for _, group in tiles)
        return all(group[col].notna().any() for _, group in tiles)

    return [col for col in RANKING_COLUMNS if (image_metrics or col in MASK_RANKING_COLUMNS or col in TRANSCRIPT_COLUMNS)
            and col in df.columns and usable(col)]


def compute_ranking(df_per_model: pd.DataFrame) -> pd.DataFrame:
    """Rank-sum ranking: for each criterion in RANKING_CRITERIA present in the table, rank models 1 (best)
    to N (worst) in its own better-direction, sum ranks across criteria, lowest total = best model.

    The image-evidence metrics count as ONE category: their per-metric ranks are summed into
    image_rank_sum, models are ranked on that sum (rank_image_evidence), and only that single rank joins the
    other criteria's ranks in rank_sum. The per-metric rank_* columns of the image metrics are kept for audit.
    """
    ranking = df_per_model.copy()
    rank_cols = []
    image_rank_cols = []
    for col, higher_is_better in RANKING_CRITERIA:
        if col not in ranking.columns:
            continue
        rank_col = f"rank_{col}"
        ranking[rank_col] = ranking[col].rank(ascending=not higher_is_better, method="min", na_option="bottom").astype(int)
        (image_rank_cols if col in IMAGE_COLUMNS else rank_cols).append(rank_col)

    if image_rank_cols:
        ranking[IMAGE_RANK_SUM] = ranking[image_rank_cols].sum(axis=1)
        ranking[IMAGE_RANK] = ranking[IMAGE_RANK_SUM].rank(method="min").astype(int)
        rank_cols.append(IMAGE_RANK)

    ranking["rank_sum"] = ranking[rank_cols].sum(axis=1)
    ranking["overall_rank"] = ranking["rank_sum"].rank(method="min").astype(int)
    ranking = ranking.sort_values("rank_sum").reset_index(drop=True)
    return ranking


NUCLEUS_COUNT_COLUMNS = ["num_cells_with_nucleus", "num_nuclei_outside_cells"]
NUCLEUS_FRACTION_COLUMNS = ["frac_cells_with_nucleus", "frac_cells_without_nucleus", "frac_nuclei_outside_cells"]


def add_nucleus_counts(df: pd.DataFrame) -> pd.DataFrame:
    """df with the num_cells_with_nucleus / num_nuclei_outside_cells columns, rebuilt from the saved fractions when
    a tile CSV written before they existed lacks them. The rebuild is exact: each fraction was an integer count
    divided by num_cells / num_nuclei."""
    out = df.copy()
    if "num_cells_with_nucleus" not in out.columns:
        out["num_cells_with_nucleus"] = (out["frac_cells_with_nucleus"] * out["num_cells"]).round()
    if "num_nuclei_outside_cells" not in out.columns:
        out["num_nuclei_outside_cells"] = (out["frac_nuclei_outside_cells"] * out["num_nuclei"]).round()
    return out


def pool_nucleus_fractions(df: pd.DataFrame) -> pd.DataFrame:
    """Per model, the nucleus fractions pooled over all the tiles in df: sum of counts / sum of totals, the way
    the pipeline's NucleatedCellRate is computed, so a dense tile weighs more than a sparse one. Returns one row
    per model with frac_cells_with_nucleus, frac_cells_without_nucleus and frac_nuclei_outside_cells."""
    sums = add_nucleus_counts(df).groupby("model")[
        ["num_cells", "num_nuclei"] + NUCLEUS_COUNT_COLUMNS
    ].sum()
    with_nucleus = sums["num_cells_with_nucleus"] / sums["num_cells"].clip(lower=1)
    pooled = pd.DataFrame({
        "frac_cells_with_nucleus": with_nucleus,
        "frac_cells_without_nucleus": 1 - with_nucleus,
        "frac_nuclei_outside_cells": sums["num_nuclei_outside_cells"] / sums["num_nuclei"].clip(lower=1),
    })
    return pooled.reset_index()


def is_full_well(df: pd.DataFrame) -> bool:
    """Whether df's tiles are a whole well (the "full_well" column run_evaluation adds); False when it has no such
    column, e.g. a tile's own CSV."""
    if "full_well" not in df.columns or df.empty:
        return False
    return bool(df["full_well"].astype(str).str.lower().eq("true").all())


def pool_image_metrics(df: pd.DataFrame, drop_worst_ppv=None) -> pd.DataFrame:
    """Per model, the metrics pooled over all the tiles in df from the per-tile raw counts, the way the pipeline's
    calculate_imaging_target_metrics.py pools a well's tiles. One row per model with:
      mean_cell_area_px / _um2   total cell area / total cells (every cell weighs the same, not every tile);
      cell_boundary_ppv          sum of above-threshold foreground pixels / sum of all above-threshold pixels;
      cell_boundary_ba, nuclear_ba, interior_ba   best threshold on the summed foreground / background histograms;
      confluency_gap             |pooled mask coverage - calibrated pooled visual confluency|, over the tiles whose
                                 visual confluency is defined (the pipeline leaves the others out of it);
      frac_ontarget_transcripts_in_cell   on-target transcripts on a cell / on-target transcripts (tissue runs).
    drop_worst_ppv: leave each model's lowest-PPV tile out of its PPV, as the pipeline does for a whole well. It is
    only meant for a full well (None = is_full_well(df)), i.e. when every tile of the well is in df. Like the
    pipeline it drops one tile even when the model has a single measurable tile (the PPV is then undefined).
    Every other metric uses all tiles.
    A metric whose counts are missing from any tile of the model is left out of the row (NaN once merged); NaN also
    means "not measurable" (e.g. no cells), never zero. A single tile gives that tile's own value."""
    if drop_worst_ppv is None:
        drop_worst_ppv = is_full_well(df)
    rows = []
    for model, group in df.groupby("model", sort=False):
        row = {"model": model}
        cells = group["num_cells"].astype(float)
        total_cells = max(float(cells.sum()), 1.0)
        for column in ("mean_cell_area_px", "mean_cell_area_um2"):
            if column in group.columns:
                row[column] = float((cells * group[column].astype(float)).sum() / total_cells)

        if _pool_columns_ready(group, "cell_boundary_ppv"):
            fg_above = group["cell_boundary_ppv_fg"].astype(float)
            all_above = group["cell_boundary_ppv_all"].astype(float)
            if drop_worst_ppv:
                tile_ppv = (fg_above / all_above.where(all_above > 0)).dropna()
                if len(tile_ppv) >= 1:  # as _filtered_sum: n_drop = 1, even when only one tile is measurable
                    worst = tile_ppv.idxmin()
                    fg_above, all_above = fg_above.drop(index=worst), all_above.drop(index=worst)
            row["cell_boundary_ppv"] = (float(fg_above.sum()) / float(all_above.sum())
                                        if float(all_above.sum()) > 0 else float("nan"))

        if _pool_columns_ready(group, TRANSCRIPT_METRIC):
            on_target = float(group["transcripts_ontarget"].sum())
            row[TRANSCRIPT_METRIC] = float(group["transcripts_in_cell"].sum()) / on_target if on_target > 0 else float("nan")

        for column in ("cell_boundary_ba", "nuclear_ba", "interior_ba"):
            if _pool_columns_ready(group, column):
                fg_hist = np.sum([_parse_hist(v) for v in group[f"{column}_fg_hist"]], axis=0)
                bg_hist = np.sum([_parse_hist(v) for v in group[f"{column}_bg_hist"]], axis=0)
                row[column] = _balanced_accuracy_from_histograms(fg_hist, bg_hist)

        if _pool_columns_ready(group, "confluency_gap"):
            measured = group[group["vis_total_px"] > 0]
            visual = calibrated_visual_confluency(measured["vis_fg_px"].sum(), measured["vis_total_px"].sum())
            mask_total = float(measured["mask_total_px"].sum())
            if np.isfinite(visual) and mask_total > 0:
                row["confluency_gap"] = abs(float(measured["mask_fg_px"].sum()) / mask_total - visual)
            else:
                row["confluency_gap"] = float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


STAGED_TILES_ONLY = False  # --staged_tiles_only


def full_well_groups(run_root: Path, ctx: RunContext, evaluated: dict) -> set:
    """The groups (wells) of a cell run whose every tile with complete channel images has been evaluated (with this or
    an earlier invocation): the whole well, for which the pipeline drops each model's worst-PPV tile. evaluated:
    group -> set of evaluated tile ids. Only the whole well counts: evaluating some of its tiles is never "full".
    Tissue runs do not use PPV, so none of their groups is."""
    full = set()
    if ctx.is_tissue:
        return full
    for group, tiles_done in evaluated.items():
        well_dir = run_root / "Projection" / f"Well{group}"
        if not well_dir.is_dir():
            continue
        in_well = {tile for tile, well in ctx.well_by_tile.items() if well == group}
        if STAGED_TILES_ONLY:
            # the run folder holds only the requested tiles' images (Nextflow staging), so it cannot show which images the
            # well has: only evaluating every tile RunParameters.json lists for the well makes it a full well
            if in_well and in_well <= set(tiles_done):
                full.add(group)
            continue
        complete = set(discover_tiles(well_dir, ctx.channel_label_to_key, ctx.required_channel_keys, tile_filter=in_well))
        if complete and complete <= set(tiles_done):
            full.add(group)
    return full


def rank_group(group_df: pd.DataFrame, is_tissue: bool, full_group=None):
    """Rank the models on the tiles in group_df (one well or tissue section) and however many tiles it holds. The
    cell / nucleus counts are averaged over the tiles; everything else is pooled from the per-tile raw counts, as the
    pipeline pools a well: the nucleus fractions (pool_nucleus_fractions) and the mean cell area, PPV, balanced
    accuracy, confluency gap and on-target transcript share (pool_image_metrics). Then rank-sum. full_group: whether
    group_df is a whole well, for the worst-PPV-tile drop (None = read it from its "full_well" column). Returns
    (ranking table, the ranking columns that were usable)."""
    columns = ranking_columns(group_df, not is_tissue, pooled=True)
    metrics = group_df.groupby("model", as_index=False)[["num_cells", "num_nuclei"]].mean()
    metrics = metrics.merge(pool_nucleus_fractions(group_df), on="model", how="left")
    metrics = metrics.merge(pool_image_metrics(group_df, drop_worst_ppv=full_group), on="model", how="left")
    # A pooled metric that is NaN for every model (e.g. a one-tile group whose tile was not measurable) is dropped,
    # exactly as the tile's own ranking drops it, so a one-tile group ranks like its tile.
    columns = [col for col in columns if col not in POOLED_COUNT_COLUMNS or metrics[col].notna().any()]
    return compute_ranking(metrics[["model"] + columns]), columns


WELLS_DIR_NAME = "wells"  # per-well rankings/plots live in <run>/wells/Well<location>/
NON_TILE_DIRS = (WELLS_DIR_NAME, "aggregated")  # run subfolders that are not tile folders ("aggregated": pre-per-well runs)


def read_tile_metrics(metrics_csv: Path, pixel_area_um2: float) -> pd.DataFrame:
    """One saved <tile>_metrics.csv, with blank metrics as NaN and pixel-only areas converted to um^2."""
    # keep_default_na=False: the "diameter" column holds the text "None" for auto-estimated
    # rows, which pandas would otherwise read as missing and write back blank.
    frame = pd.read_csv(metrics_csv, keep_default_na=False)
    # A blank (unmeasurable) image metric is read as "" here; make those columns numeric again (NaN).
    for col in IMAGE_COLUMNS + TRANSCRIPT_COLUMNS:
        if col in frame.columns:
            frame[col] = pd.to_numeric(frame[col], errors="coerce")
    coerce_pool_columns(frame)
    if "mean_cell_area_um2" not in frame.columns and "mean_cell_area" in frame.columns:
        frame = frame.rename(columns={"mean_cell_area": "mean_cell_area_px"})
        frame["mean_cell_area_um2"] = frame["mean_cell_area_px"] * pixel_area_um2
    return frame


def load_existing_tile_results(run_dir: Path, pixel_area_um2: float):
    """Load every <tile>_metrics.csv / <tile>_areas.csv already saved under run_dir.

    Lets aggregation include tiles that were processed in a prior invocation of this
    run (e.g. --tile_names restricted this call to only the newly added tiles). Tile CSVs written
    before areas were reported in um^2 hold pixel areas only; they are converted here.
    """
    metrics_frames = []
    area_frames = []
    for tile_dir in sorted(run_dir.iterdir()):
        if not tile_dir.is_dir() or tile_dir.name in NON_TILE_DIRS:
            continue
        metrics_csv = tile_dir / f"{tile_dir.name}_metrics.csv"
        if metrics_csv.exists():
            metrics_frames.append(read_tile_metrics(metrics_csv, pixel_area_um2))
        areas_csv = tile_dir / f"{tile_dir.name}_areas.csv"
        if areas_csv.exists():
            frame = pd.read_csv(areas_csv)
            if "area_um2" not in frame.columns and "area" in frame.columns:
                frame = frame.rename(columns={"area": "area_px"})
                frame["area_um2"] = frame["area_px"] * pixel_area_um2
            area_frames.append(frame)

    combined_df = pd.concat(metrics_frames, ignore_index=True) if metrics_frames else pd.DataFrame()
    area_df = pd.concat(area_frames, ignore_index=True) if area_frames else pd.DataFrame()
    return combined_df, area_df


def parse_diameter_specs(specs):
    """Parse --diameter values into [(model_name, diameter)].

    Each value is "MODEL,DIAMETER", e.g. "Other,70"; several can be given. Spaces
    after the comma are accepted ("Other, 70"), also when the shell split them into separate arguments.
    """
    if not specs:
        return []
    example = 'e.g. --diameter "Other,70" "Other,40"'

    def is_number(text):
        try:
            float(text)
            return True
        except ValueError:
            return False

    if all("," in spec and is_number(spec.rsplit(",", 1)[1].strip()) for spec in specs):
        pairs = [(spec.rsplit(",", 1)[0].strip(), spec.rsplit(",", 1)[1].strip()) for spec in specs]
    else:
        joined = " ".join(specs)
        pattern = re.compile(r"([^\s,]+)\s*,\s*(\d*\.?\d+)")
        pairs = pattern.findall(joined)
        if not pairs or pattern.sub("", joined).strip(" ,;"):
            raise ValueError(f"Could not read --diameter value(s) {list(specs)}: expected MODEL,DIAMETER pairs, {example}.")

    parsed = []
    for name, value in pairs:
        diameter = float(value)
        if not name or diameter <= 0:
            raise ValueError(f"--diameter '{name},{value}': need a model name and a positive diameter, {example}.")
        parsed.append((name, diameter))
    return parsed


def resolve_diameter_targets(parsed_specs, general_key: str):
    """Map each (model_name, diameter) to (model_key, diameter). Only the Other model (the general cell / tissue
    model, internally DEFAULT or DEFAULT_TISSUE) can take a diameter here; a custom model's diameter is set with
    its own --custom_*_diameter.
    """
    targets = []
    for name, diameter in parsed_specs:
        if name.upper() not in ("OTHER", "DEFAULT", general_key):
            raise ValueError(
                f"--diameter can only be set for the Other model; got '{name}'. "
                "Set a custom model's diameter with its own custom diameter option."
            )
        if (general_key, diameter) in targets:
            raise ValueError(f"--diameter lists the Other model with diameter {diameter:g} more than once.")
        targets.append((general_key, diameter))
    return targets


def check_region_size(tiles: dict, region_size: int):
    """--region_size must fit inside the tile: a region larger than the tile's height or width would leave
    that whole direction un-normalized (all zeros). Checked on the full tile (normalization runs before any
    --crop_mode crop), using the smaller of its height and width.
    """
    too_big = []
    for tile_name, channels in sorted(tiles.items()):
        for attempt in range(1, 6):  # network-drive reads fail briefly now and then (see imread_retry)
            try:
                with tifffile.TiffFile(channels["membrane"]) as tif:
                    height, width = tif.pages[0].shape[:2]
                break
            except OSError as error:
                if attempt == 5:
                    raise
                print(f"Note: opening {Path(channels['membrane']).name} failed ({error}); retry {attempt}/4.")
                time.sleep(2.0 * attempt)
        if region_size > min(height, width):
            too_big.append((tile_name, height, width))
    if too_big:
        tile_name, height, width = too_big[0]
        more = f" (and {len(too_big) - 1} more tile(s))" if len(too_big) > 1 else ""
        raise ValueError(
            f"--region_size {region_size} is larger than the tile size: tile {tile_name} is {height}x{width} "
            f"(height x width){more}. The region size cannot exceed the smaller tile side, "
            f"so use a value of at most {min(height, width)}."
        )


DIAMETER_LABEL_MARKER = ", diam="
CHANNEL_TAG_PATTERN = re.compile(r" \((2|3)ch\)")


def model_entry_label(model_label: str, diameter=None, nchan=None) -> str:
    """Display label of a model row: the model name, then its channel tag when the 2-channel comparison
    is on, then a custom diameter, e.g. 'DEFAULT (2ch), diam=70'.
    """
    label = model_label if nchan is None else f"{model_label} ({nchan}ch)"
    return label if diameter is None else f"{label}{DIAMETER_LABEL_MARKER}{diameter:g}"


def split_model_label(label: str):
    """Inverse of model_entry_label(): (model name, channel count or None, diameter or None)."""
    base, marker, diameter = label.partition(DIAMETER_LABEL_MARKER)
    tag = CHANNEL_TAG_PATTERN.search(base)
    return CHANNEL_TAG_PATTERN.sub("", base), (int(tag.group(1)) if tag else None), (float(diameter) if marker else None)


def display_model_name(base: str) -> str:
    """One model name as the report shows it: the general model (DEFAULT / DEFAULT_TISSUE) is "Other", and a name
    written in capitals is shown with only its first letter capitalized (LUNG -> Lung)."""
    if base in GENERAL_MODEL_KEYS:
        return GENERAL_MODEL_DISPLAY
    if base == CPSAM_KEY:
        return CPSAM_DISPLAY
    return base.capitalize() if base.isupper() else base


def display_model_label(label: str) -> str:
    """The label as the report and plots show it: the model name through display_model_name, the channel tag and
    any custom diameter kept, e.g. 'DEFAULT (2ch), diam=70' -> 'Other (2ch), diam=70', 'LUNG (3ch)' -> 'Lung (3ch)'.
    """
    base, nchan, diameter = split_model_label(str(label))
    return model_entry_label(display_model_name(base), diameter, nchan)


def _model_index(base: str) -> int:
    """Position of a model name in the registry order (colors, sort); unknown names (a custom model) come last."""
    if base == GENERAL_MODEL_DISPLAY:
        base = "DEFAULT"
    return MODEL_COLOR_ORDER.index(base) if base in MODEL_COLOR_ORDER else len(MODEL_COLOR_ORDER)


def label_order_key(label: str):
    """Sort key that lists rows by model (in registry order), then 3ch before 2ch, then by diameter."""
    base, nchan, diameter = split_model_label(label)
    return (_model_index(base), base, -(nchan or 0), -1.0 if diameter is None else diameter)


# ---------------------------------------------------------------------------
# Representative-region views: for each ranking group (well / tissue section) the report shows its top models
# side by side on one region. The region comes from the group's own tiles: the tile whose metrics are closest to the
# group's median (over the shown models), and in it the square window whose cell count is that tile's median window.
# The models are run again on that one tile (the masks of the tiles are not kept) and only the window's masks and
# image are saved, in <group folder>/representative/, so the report can be rebuilt without models.
# ---------------------------------------------------------------------------

REGION_DIR_NAME = "representative"
REGION_BLOCK_PX = 64  # window positions step by this many pixels
IOU_DEFINITION = (
    "IoU (intersection over union): for two cells, the area they share divided by the area they cover together, "
    "from 0 (no overlap) to 1 (identical outlines)."
)
REGION_MATCH_IOU = 0.5  # a cell "matches" a reference cell when they overlap by at least this IoU


def order_models_for_views(ranking: pd.DataFrame, count: int) -> list:
    """The `count` best models of a group, ordered by rank sum, ties broken by model name."""
    return ranking.sort_values(["rank_sum", "model"]).head(count)["model"].tolist()


def pick_representative_tile(group_df: pd.DataFrame, models: list, columns: list) -> str:
    """The tile closest to the group's median: for every shown model and ranking metric, the distance of the tile's
    value from the group's median value, in units of that metric's spread across tiles, summed."""
    distance = {}
    for _, model_rows in group_df[group_df["model"].isin(models)].groupby("model"):
        values = model_rows.set_index("tile")[columns].apply(pd.to_numeric, errors="coerce")
        spread = values.std(ddof=0).replace(0, np.nan)
        scaled = ((values - values.median()).abs() / spread).fillna(0).sum(axis=1)
        for tile, value in scaled.items():
            distance[tile] = distance.get(tile, 0.0) + float(value)
    return min(sorted(distance), key=lambda tile: distance[tile])


def pick_median_window(masks: list, size: int, block: int = REGION_BLOCK_PX):
    """(top, left, size, cells in the window, median cells over windows) of the size x size window whose cell count
    (averaged over the masks) is closest to the median count of all non-empty windows of the tile."""
    height, width = masks[0].shape
    size = max(min(size, height // block * block, width // block * block), block)
    grid = sum(compute_density_grid(mask, block).astype(np.float64) for mask in masks) / len(masks)
    n = size // block
    integral = np.pad(grid.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    ys = [y for y in range(grid.shape[0] - n + 1) if y * block + size <= height]
    xs = [x for x in range(grid.shape[1] - n + 1) if x * block + size <= width]
    counts = np.array([[integral[y + n, x + n] - integral[y, x + n] - integral[y + n, x] + integral[y, x]
                        for x in xs] for y in ys])
    nonempty = counts[counts > 0]
    median = float(np.median(nonempty)) if nonempty.size else 0.0
    gy, gx = np.unravel_index(np.argmin(np.abs(counts - median)), counts.shape)
    return int(ys[gy] * block), int(xs[gx] * block), int(size), float(counts[gy, gx]), median


def match_cells(reference: np.ndarray, mask: np.ndarray, min_iou: float = REGION_MATCH_IOU) -> dict:
    """Cells of `mask` against the cells of `reference`: how many reference cells have a match (IoU >= min_iou), and
    how many cells of `mask` have none (extra) / how many reference cells have none (missing)."""
    ref_labels = np.unique(reference[reference > 0])
    mask_labels = np.unique(mask[mask > 0])
    both = (reference > 0) & (mask > 0)
    pair = reference[both].astype(np.int64) * (int(mask.max()) + 1) + mask[both].astype(np.int64)
    pairs, overlap = np.unique(pair, return_counts=True)
    ref_of, mask_of = pairs // (int(mask.max()) + 1), pairs % (int(mask.max()) + 1)
    ref_area = np.bincount(reference.ravel().astype(np.int64))
    mask_area = np.bincount(mask.ravel().astype(np.int64))
    iou = overlap / (ref_area[ref_of] + mask_area[mask_of] - overlap)
    good = iou >= min_iou
    matched_ref, matched_mask = len(np.unique(ref_of[good])), len(np.unique(mask_of[good]))
    return {"reference_cells": len(ref_labels), "cells": len(mask_labels), "matched": matched_ref,
            "missing": len(ref_labels) - matched_ref, "extra": len(mask_labels) - matched_mask}


# Okabe-Ito colours (colour-blind safe) for the difference views.
DIFF_MODEL_ONLY = (230, 159, 0)  # orange: only this model has a cell here / this model's outline
DIFF_REFERENCE_ONLY = (86, 180, 233)  # sky blue: only the reference has a cell here / the reference's outline
DIFF_BOTH = (150, 150, 150)  # grey: both have a cell here
VIEW_BACKGROUND = (18, 18, 18)
# Report image sizes: the images of every model are embedded, so they are kept small (26 models on a cell run).
GROUP_VIEW_PX, GROUP_VIEW_QUALITY = 512, 72  # the representative region of a group
TILE_VIEW_PX, TILE_VIEW_QUALITY = 512, 72  # the per-tile windows (report only; the saved windows are full resolution)
REGION_VIEWS = [
    ("outline", "Outlines"),
    ("instance", "Mask: one colour per cell"),
    ("flat", "Mask: flat foreground"),
    ("maskdiff", "Mask differences vs #1"),
    ("outlinediff", "Outline differences vs #1"),
]


def _outline_pixels(mask: np.ndarray) -> np.ndarray:
    return dilation(find_boundaries(mask, mode="outer"), disk(1))


def _instance_rgb(mask: np.ndarray) -> np.ndarray:
    palette = np.random.default_rng(7).integers(70, 256, size=(int(mask.max()) + 1, 3)).astype(np.uint8)
    palette[0] = VIEW_BACKGROUND
    return palette[mask]


def _flat_rgb(mask: np.ndarray) -> np.ndarray:
    rgb = np.full(mask.shape + (3,), VIEW_BACKGROUND, dtype=np.uint8)
    rgb[mask > 0] = (235, 235, 235)
    return rgb


def _mask_diff_rgb(reference: np.ndarray, mask: np.ndarray) -> np.ndarray:
    rgb = np.full(mask.shape + (3,), VIEW_BACKGROUND, dtype=np.uint8)
    ref, own = reference > 0, mask > 0
    rgb[ref & own] = DIFF_BOTH
    rgb[own & ~ref] = DIFF_MODEL_ONLY
    rgb[ref & ~own] = DIFF_REFERENCE_ONLY
    return rgb


def _outline_diff_rgb(base: np.ndarray, reference: np.ndarray, mask: np.ndarray) -> np.ndarray:
    rgb = base.copy()
    ref_outline, own_outline = _outline_pixels(reference), _outline_pixels(mask)
    rgb[ref_outline] = DIFF_REFERENCE_ONLY
    rgb[own_outline] = DIFF_MODEL_ONLY
    rgb[ref_outline & own_outline] = (255, 255, 255)
    return rgb


def _image_b64(rgb: np.ndarray, jpeg: bool, quality: int = 85) -> str:
    buffer = io.BytesIO()
    if jpeg:
        Image.fromarray(rgb).save(buffer, format="JPEG", quality=quality)
    else:
        Image.fromarray(rgb).save(buffer, format="PNG", optimize=True)
    return base64.b64encode(buffer.getvalue()).decode("ascii")


class CpsamModel:
    """Cellpose-SAM (cpsam_v2) behind the same eval() call as a Cellpose v3 model.

    Cellpose-SAM is Cellpose v4, which cannot be installed next to the v3 package this script runs on, so the model
    lives in a worker process of its own Python environment (CPSAM_PYTHON, default: this interpreter) that runs this
    same file in worker mode (run_cpsam_worker, top of the file). Images and masks pass through temporary .npy
    files; see the protocol described there.
    Cellpose-SAM needs no diameter and takes the channels as given, so `diameter` is ignored.
    """

    # Cellpose-SAM is always given normalize=True (its own percentile normalization): it was trained that way, on
    # any input range, so cell runs do not need the region normalization the Cellpose v3 cell models were trained on.
    EVAL_KEYS = ("resample", "min_size", "flow_threshold", "cellprob_threshold")

    def __init__(self, model_path: Path, gpu: bool):
        python = os.environ.get("CPSAM_PYTHON") or sys.executable
        self._tmp = tempfile.TemporaryDirectory(prefix="cpsam_")
        self._count = 0
        self._proc = subprocess.Popen(
            [python, str(CPSAM_WORKER), CPSAM_WORKER_FLAG, str(model_path), "1" if gpu else "0"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
        )
        reply = self._read_reply()
        if reply.get("status") != "ready":
            raise RuntimeError(f"Cellpose-SAM worker did not start: {reply}")
        self.device, self.gpu = reply["device"], reply["gpu"]
        atexit.register(self.close)

    def _read_reply(self) -> dict:
        line = self._proc.stdout.readline()
        if not line:
            code = self._proc.wait()
            raise RuntimeError(
                f"The Cellpose-SAM worker stopped (exit code {code}). It needs Cellpose v4 in the Python given by "
                "CPSAM_PYTHON (the Docker image has it in /opt/cpsam-venv); use --skip_cpsam to leave Cellpose-SAM out."
            )
        return json.loads(line)

    def eval(self, image, **kwargs):
        self._count += 1
        in_path = Path(self._tmp.name) / f"in_{self._count}.npy"
        out_path = Path(self._tmp.name) / f"out_{self._count}.npy"
        np.save(in_path, np.ascontiguousarray(image))
        request = {"image": str(in_path), "out": str(out_path),
                   "kwargs": dict({key: kwargs[key] for key in self.EVAL_KEYS if key in kwargs}, normalize=True)}
        self._proc.stdin.write(json.dumps(request) + "\n")
        self._proc.stdin.flush()
        reply = self._read_reply()
        in_path.unlink(missing_ok=True)
        if reply.get("status") != "ok":
            raise RuntimeError(f"Cellpose-SAM failed: {reply.get('message')}")
        mask = np.load(out_path)
        out_path.unlink(missing_ok=True)
        return mask, None, None

    def close(self):
        try:
            if self._proc.poll() is None:
                self._proc.stdin.write(json.dumps({"quit": True}) + "\n")
                self._proc.stdin.flush()
                self._proc.wait(timeout=30)
        except Exception:
            self._proc.kill()
        self._tmp.cleanup()


def detect_model_architecture(path: Path) -> str:
    """"cp3" (Cellpose v3: U-Net weights) or "cpsam" (Cellpose-SAM / v4: SAM ViT encoder weights), read from the
    weight names in the model file. Both load in this environment's torch, so this runs here, before the model
    is sent to the matching environment (models.CellposeModel here, the CPSAM_PYTHON worker for cpsam).
    """
    try:
        try:
            state = torch.load(str(path), map_location="cpu", weights_only=True)
        except TypeError:  # older torch without weights_only
            state = torch.load(str(path), map_location="cpu")
    except Exception as error:
        raise ValueError(f"Could not read the custom model '{path}' to detect its architecture ({error}).") from error
    if isinstance(state, dict) and "state_dict" in state and isinstance(state["state_dict"], dict):
        state = state["state_dict"]
    names = [str(name) for name in state] if isinstance(state, dict) else []
    sam = any("encoder." in n or "patch_embed" in n or n.startswith("blocks.") for n in names)
    unet = any("downsample" in n or "upsample" in n for n in names)
    if sam and not unet:
        return "cpsam"
    if unet and not sam:
        return "cp3"
    raise ValueError(f"Could not tell whether '{path}' is a Cellpose v3 or Cellpose-SAM model from its weights.")


# Custom model options: (CLI/argument prefix, architecture, channel count of the model file or None = the run's own)
CUSTOM_MODEL_FIELDS = (
    ("custom_cpsam", "cpsam", None),
    ("custom_cp3_3ch", "cp3", 3),
    ("custom_cp3_2ch", "cp3", 2),
)


def collect_custom_models(options: dict) -> list:
    """Custom model specs from the 3 x (path, name, diameter) options: [{field, kind, nchan, path, name, diameter}].
    `options` maps e.g. "custom_cpsam_path" / "custom_cpsam_name" / "custom_cpsam_diameter" to their values."""
    specs = []
    for field, kind, nchan in CUSTOM_MODEL_FIELDS:
        path, name, diameter = (options.get(f"{field}_{part}") for part in ("path", "name", "diameter"))
        if not path:
            if name or diameter is not None:
                raise ValueError(f"--{field}_name / --{field}_diameter need --{field}_path.")
            continue
        if diameter is not None and diameter <= 0:
            raise ValueError(f"--{field}_diameter must be a positive number.")
        specs.append({"field": field, "kind": kind, "nchan": nchan, "path": Path(path),
                      "name": (name or "").strip() or None, "diameter": diameter})
    return specs


def resolve_model_subset(requested, available_keys, general_key: str):
    """--models: map the requested names to model keys. Names are case-insensitive; "Other" (and "DEFAULT") mean
    the general model, "CPSAM" is Cellpose-SAM. Returns (built-in keys to run, whether to run CPSAM)."""
    names = [n.strip() for n in (requested.split(",") if isinstance(requested, str) else requested or []) if n.strip()]
    if not names:
        raise ValueError("--models needs at least one model name (comma separated), e.g. --models BREAST,LUNG,CPSAM.")
    lookup = {k.upper(): k for k in available_keys}
    lookup["OTHER"] = general_key
    lookup["DEFAULT"] = general_key
    chosen, cpsam = [], False
    for name in names:
        if name.upper() == CPSAM_KEY:
            cpsam = True
        elif name.upper() in lookup:
            if lookup[name.upper()] not in chosen:
                chosen.append(lookup[name.upper()])
        else:
            raise ValueError(
                f"--models: unknown model '{name}'. Choose from "
                f"{sorted(k for k in available_keys if k != general_key)}, Other, {CPSAM_KEY}."
            )
    return chosen, cpsam


def add_model_to_tile_window(tile_dir: Path, tile_name: str, label: str, nchan: int, mask, model_input):
    """--cpsam_only: add one model's mask to the tile's saved comparison window (<tile>_window.npz / .json)."""
    info_path, npz_path = tile_dir / f"{tile_name}_window.json", tile_dir / f"{tile_name}_window.npz"
    if not (info_path.exists() and npz_path.exists()):
        print(f"  Note: no saved comparison window for {tile_name}; {label} is not added to its segmentation views.")
        return
    info = json.loads(info_path.read_text())
    if label in info["models"]:
        return
    with np.load(npz_path) as saved:
        arrays = {name: saved[name] for name in saved.files}
    top, bottom, left, right = info["box"]
    arrays[f"mask_{len(info['models'])}"] = mask[top:bottom, left:right]
    if f"base_{nchan}" not in arrays:
        arrays[f"base_{nchan}"] = (_to_display_rgb(model_input[top:bottom, left:right]) * 255).astype(np.uint8)
    info["models"].append(label)
    info["model_nchan"][label] = nchan
    np.savez_compressed(npz_path, **arrays)
    info_path.write_text(json.dumps(info, indent=2))
    print(f"  Added {label} to the saved comparison window: {npz_path}")


def run_evaluation(
    run_root: Path,
    output_dir: Path,
    gpu: bool,
    tile_names,
    wells=None,
    custom_models=None,
    models_subset=None,
    crop_mode="full",
    crop_size=1024,
    region_size=NORMALIZE_REGION_SIZE,
    diameters=None,
    compare_2ch=True,
    include_cpsam=True,
    cpsam_only=False,
    diameter_nchan=None,
    run_type=None,
    nuclear_outlines=False,
    transcripts=True,
    save_overlays=False,
    skip_finished_tiles=False,
    region_views=True,
    view_crop_size=768,
    view_top_n=6,
    save_tile_views=True,
    default_cell_diameter=PIPELINE_DEFAULT_CELL_DIAMETER,
):
    custom_models = list(custom_models or [])
    if region_size != NORMALIZE_REGION_SIZE and not custom_models:
        raise ValueError("--region_size can only be changed together with a custom model.")
    if models_subset and cpsam_only:
        raise ValueError("--models cannot be combined with --cpsam_only.")
    diameter_specs = parse_diameter_specs(diameters)
    if cpsam_only and (custom_models or diameter_specs):
        raise ValueError("--cpsam_only cannot be combined with a custom model or --diameter.")
    if cpsam_only and not include_cpsam:
        raise ValueError("--cpsam_only cannot be combined with --skip_cpsam.")
    if diameter_nchan is not None and not diameter_specs:
        raise ValueError("--diameter_nchan needs --diameter.")

    ctx = detect_run_context(run_root)
    ctx.default_cell_diameter = default_cell_diameter
    if not ctx.is_tissue:
        print(f"The general cell model (Other) runs with diameter {default_cell_diameter:g} on every well of this "
              f"cell run; every other model runs with diameter=None.")
    if run_type and (run_type == "tissue") != ctx.is_tissue:
        raise ValueError(
            f"The run type was given as '{run_type}' but this run is a {'tissue' if ctx.is_tissue else 'cell'} run "
            "(from its RunParameters.json KitType)."
        )
    # The 2-channel comparison only exists for 3-channel runs (a 2-channel run has no third channel to drop).
    compare_2ch = compare_2ch and ctx.nchan == 3
    channel_counts = [3, 2] if compare_2ch else [ctx.nchan]
    if compare_2ch:
        print("2-channel comparison ON: every model is also run in its 2-channel (membrane + nucleus) version; "
              "rows are tagged (3ch) / (2ch). Use --skip_2ch to turn this off.")
    tile_names = resolve_tile_names(run_root, ctx, tile_names, transcripts=transcripts, wells=wells)
    if crop_mode == "crop":
        print(f"Crop mode: analyzing a {crop_size}x{crop_size} center crop of each tile (not the full tile).")

    # Tissue runs: raw tiles, Cellpose's own normalize=True. Cell runs: pre-normalized
    # with normalize_image() (see that function's docstring), normalize=False.
    apply_normalization = not ctx.is_tissue
    eval_kwargs = dict(EVAL_KWARGS_BASE, normalize=ctx.is_tissue)
    pixel_area_um2 = ctx.pixel_size_um ** 2  # um^2 per pixel
    if region_size != NORMALIZE_REGION_SIZE:
        if apply_normalization:
            print(f"Normalization region size: {region_size} (default {NORMALIZE_REGION_SIZE}).")
        else:
            print("Note: --region_size has no effect on tissue runs (Cellpose normalizes internally); ignoring it.")

    run_dir = output_dir / ctx.run_name
    run_dir.mkdir(parents=True, exist_ok=True)
    restore_results_zip(run_dir)

    print(f"Locating {len(tile_names)} requested tile(s) in: {run_root}")
    tiles = discover_run_tiles(run_root, ctx, set(tile_names))
    if not tiles:
        raise RuntimeError(f"No complete tiles found in {run_root} matching {sorted(tile_names)}")
    print(f"Found {len(tiles)} complete tile(s): {sorted(tiles.keys())}")
    if apply_normalization or region_size != NORMALIZE_REGION_SIZE:
        check_region_size(tiles, region_size)

    # model_paths[nchan][key] -> model file. The run's own channel count always has every model; the
    # 2-channel comparison adds the "_2ch" built-in models (and the custom 2ch model, if one is given).
    # --cpsam_only runs no other model: the tiles' saved results already hold them.
    model_paths = {nchan: {} if cpsam_only else ctx.resolve_model_paths(nchan) for nchan in channel_counts}
    model_keys = [] if cpsam_only else list(ctx.model_keys)
    if models_subset:
        # "Some models" mode: run only the named models (plus the custom model, if one is given).
        chosen, subset_cpsam = resolve_model_subset(models_subset, ctx.model_keys, ctx.general_key)
        if subset_cpsam and not include_cpsam:
            raise ValueError("--models lists CPSAM but --skip_cpsam is set.")
        if not chosen and not subset_cpsam and not custom_models:
            raise ValueError("--models selects no model to run.")
        model_keys = [k for k in model_keys if k in chosen]
        for nchan in channel_counts:
            model_paths[nchan] = {k: p for k, p in model_paths[nchan].items() if k in chosen}
        include_cpsam = subset_cpsam
        print(f"Model subset: {[display_model_name(k) for k in model_keys] + ([CPSAM_KEY] if subset_cpsam else [])}"
              + (" + custom model(s)" if custom_models else ""))

    # Cellpose-SAM is one extra model when its weights are in the models folder. It reads the run's own channels
    # (it has no separate 2-channel copy), so it is only added for the run's channel count.
    cpsam_path = MODELS_ROOT / CPSAM_MODEL_FILE
    use_cpsam = include_cpsam and cpsam_path.exists()
    if use_cpsam:
        model_paths[ctx.nchan][CPSAM_KEY] = cpsam_path
        model_keys.append(CPSAM_KEY)
        print(f"Added Cellpose-SAM ({CPSAM_MODEL_FILE}) to the comparison: {cpsam_path}")
    elif cpsam_only:
        raise FileNotFoundError(f"--cpsam_only needs the Cellpose-SAM weights, but {cpsam_path} does not exist.")
    elif include_cpsam:
        print(f"Note: {CPSAM_MODEL_FILE} not found in {MODELS_ROOT}; Cellpose-SAM is not in this comparison.")

    # Custom models (up to 3, independent): each is a model row of its own in the report, rankings and manifest.
    #   cpsam     -> the run's own channels (like CPSAM), Cellpose-SAM environment
    #   cp3 3ch   -> 3-channel runs only
    #   cp3 2ch   -> the 2-channel comparison of a 3-channel run, or a natively 2-channel run
    custom_info = {}  # label -> {"path", "kind", "diameter", "nchan"}
    for spec in custom_models:
        path, kind = spec["path"], spec["kind"]
        if not path.exists():
            raise FileNotFoundError(f"Custom model not found: {path}")
        label = spec["name"] or path.name
        taken = {key for paths in model_paths.values() for key in paths} | set(custom_info)
        if CHANNEL_TAG_PATTERN.search(label) or DIAMETER_LABEL_MARKER in label:
            raise ValueError(
                f"The custom model name '{label}' cannot contain '(2ch)', '(3ch)' or ', diam=': the report adds those "
                "to its row labels. Choose a different name."
            )
        reserved = {k.upper() for k in set(TISSUE_KEYS) | set(CELL_KEYS) | taken} | {
            CPSAM_KEY, GENERAL_MODEL_DISPLAY.upper(), *GENERAL_MODEL_KEYS}
        if label in taken or label.upper() in reserved:
            raise ValueError(
                f"The custom model name '{label}' collides with an existing model "
                f"({sorted(display_model_name(key) for key in taken)}); choose a different name."
            )
        if spec["nchan"] is None:
            nchan = ctx.nchan
        elif spec["nchan"] == 3 and ctx.nchan != 3:
            raise ValueError(f"The 3-channel custom model '{label}' cannot be used: this run is {ctx.nchan}-channel.")
        elif spec["nchan"] == 2 and ctx.nchan == 3 and not compare_2ch:
            raise ValueError(
                f"The 2-channel custom model '{label}' is only used when the 2-channel comparison runs "
                "(a 3-channel run, without --skip_2ch)."
            )
        else:
            nchan = spec["nchan"]
        try:
            detected = detect_model_architecture(path)
        except ValueError as error:
            detected = None
            print(f"Note: {error} Treating '{label}' as {'Cellpose-SAM' if kind == 'cpsam' else 'Cellpose v3'}.")
        if detected is not None and detected != kind:
            raise ValueError(
                f"The custom model '{label}' ({path}) looks like a {'Cellpose-SAM' if detected == 'cpsam' else 'Cellpose v3'} "
                f"model but was given as a {'Cellpose-SAM' if kind == 'cpsam' else 'Cellpose v3'} model."
            )
        if kind == "cpsam" and spec["diameter"] is not None:
            raise ValueError(f"The Cellpose-SAM custom model '{label}' ignores the diameter; leave its diameter empty.")
        model_paths[nchan][label] = path
        model_keys.append(label)
        custom_info[label] = {"path": path, "kind": kind, "diameter": spec["diameter"], "nchan": nchan}
        print(f"Added custom model '{label}': {path} ({kind}, {nchan}ch, run in the "
              f"{'Cellpose-SAM' if kind == 'cpsam' else 'Cellpose v3'} environment)")

    # Rows to evaluate: (display label, model key, diameter, channel count). Every model runs with
    # diameter=None (auto-estimate). Each --diameter Other,VALUE adds extra rows for the Other model only
    # (in every channel version it exists in, or just --diameter_nchan); each custom model's own diameter adds
    # one extra row for that custom model. Their None rows stay. Labels carry a (3ch)/(2ch) tag only when the
    # 2ch comparison is on.
    def entry(key, nchan, diameter=None):
        return (model_entry_label(key, diameter, nchan if compare_2ch else None), key, diameter, nchan)

    model_entries = [entry(key, nchan) for key in model_keys for nchan in channel_counts if key in model_paths[nchan]]
    diameter_targets = resolve_diameter_targets(diameter_specs, ctx.general_key)
    if diameter_targets:
        if not any(ctx.general_key in model_paths[nchan] for nchan in channel_counts):
            raise ValueError("--diameter needs the Other model, but it is not part of this run (see --models).")
        if diameter_nchan is not None and diameter_nchan not in channel_counts:
            raise ValueError(
                f"--diameter_nchan {diameter_nchan} is not available: this run compares {channel_counts} channel version(s)."
            )
    for key, value in diameter_targets:
        model_entries += [entry(key, nchan, value) for nchan in channel_counts
                          if key in model_paths[nchan] and diameter_nchan in (None, nchan)]
    for label, info in custom_info.items():
        if info["diameter"] is not None:
            model_entries.append(entry(label, info["nchan"], float(info["diameter"])))
    if diameter_targets or any(info["diameter"] is not None for info in custom_info.values()):
        print(f"Custom diameter row(s): {[display_model_label(e[0]) for e in model_entries if e[2] is not None]}")
    entry_labels = sorted((e[0] for e in model_entries), key=label_order_key)

    nuclear_path = ctx.resolve_nuclear_path()
    for nchan, paths in model_paths.items():
        for key, path in paths.items():
            if not path.exists():
                raise FileNotFoundError(f"Model not found for key '{key}' ({nchan}ch): {path}")
    if not nuclear_path.exists():
        raise FileNotFoundError(f"Nuclear model not found: {nuclear_path}")

    n_models = sum(len(paths) for paths in model_paths.values())
    print(f"Loading {n_models} {'tissue' if ctx.is_tissue else 'cell'} model file(s): {model_keys}"
          + (" x (3ch, 2ch)" if compare_2ch else ""))
    cell_models = {
        (key, nchan): (CpsamModel(path, gpu) if (key == CPSAM_KEY or custom_info.get(key, {}).get("kind") == "cpsam")
                       else models.CellposeModel(gpu=gpu, pretrained_model=False, model_type=str(path), nchan=nchan))
        for nchan, paths in model_paths.items()
        for key, path in paths.items()
    }
    for (key, nchan), m in cell_models.items():
        print(f"  {key} ({nchan}ch): device={m.device} gpu={m.gpu}")
        if gpu and not m.gpu:
            print(f"  WARNING: GPU was requested but model '{key}' ({nchan}ch) fell back to CPU (device={m.device}).")

    print("Loading nuclear model...")
    nuclear_model = models.CellposeModel(gpu=gpu, pretrained_model=False, model_type=str(nuclear_path))
    print(f"  nuclear: device={nuclear_model.device} gpu={nuclear_model.gpu}")
    if gpu and not nuclear_model.gpu:
        print(f"  WARNING: GPU was requested but the nuclear model fell back to CPU (device={nuclear_model.device}).")

    all_records = []
    all_area_records = []
    well_mask_templates = {}  # layout template path -> inside-well mask, loaded once

    def load_analysis_composite(tile_channels):
        """The tile's model input (normalized per the run's modality, center-cropped with --crop_mode crop)."""
        composite, nucleus_channel = load_composite(
            tile_channels, apply_normalization=apply_normalization, region_size=region_size
        )
        offset_yx = (0, 0)  # (top, left) of the analyzed region inside the tile
        if crop_mode == "crop":
            top, _, left, _ = crop_bounds(composite.shape[0], composite.shape[1], crop_size)
            offset_yx = (top, left)
            composite, nucleus_channel = center_crop(composite, nucleus_channel, crop_size)
            print(f"  Cropped to {composite.shape[0]}x{composite.shape[1]}")
        return composite, nucleus_channel, offset_yx

    entries_by_label = {entry_[0]: entry_ for entry_ in model_entries}

    def model_diameter_for(tile, key, diameter):
        """The diameter a model row runs with on this tile. A row with no diameter of its own is None (Cellpose
        uses the model's training diameter), except the general cell model on a cell run, which gets the pipeline's
        cell diameter for the tile's well. Rows with an explicit diameter (--diameter, custom models) keep it."""
        if diameter is None and key == ctx.general_key and not ctx.is_tissue:
            return ctx.general_model_diameter(tile)
        return diameter

    def add_cpsam_to_region(group, group_ranking, group_dir):
        """--cpsam_only: add Cellpose-SAM to the group's saved representative window (same tile, same window) and
        put the models back in the group's current rank order, so the window shows the top models of the new ranking."""
        region_dir = group_dir / REGION_DIR_NAME
        info_path, npz_path = region_dir / "region.json", region_dir / "region.npz"
        if not (info_path.exists() and npz_path.exists()):
            print(f"Note: no saved representative window in {region_dir}; {model_entries[0][0]} is not added there.")
            return
        label, key, diameter, nchan = model_entries[0]
        info = json.loads(info_path.read_text())
        models = list(info["models"])
        with np.load(npz_path) as saved:
            arrays = {name: saved[name] for name in saved.files}
        if label not in models:
            tile = info["tile"]
            print(f"Region view for {group_title(group)}: running {label} on tile {tile}.")
            composite, _, _ = load_analysis_composite(discover_run_tiles(run_root, ctx, {tile})[tile])
            mask, _, _ = cell_models[(key, nchan)].eval(
                composite, **dict(eval_kwargs, diameter=model_diameter_for(tile, key, diameter)))
            top, left, size = info["top"], info["left"], info["size"]
            arrays[f"mask_{len(models)}"] = mask.astype(np.uint32)[top:top + size, left:left + size]
            info["model_nchan"][label] = nchan
            models.append(label)
        in_ranking = [m for m in order_models_for_views(group_ranking, len(group_ranking)) if m in models]
        ordered = in_ranking + [m for m in models if m not in in_ranking]
        new_arrays = {f"mask_{i}": arrays[f"mask_{models.index(m)}"] for i, m in enumerate(ordered)}
        new_arrays.update({name: array for name, array in arrays.items() if name.startswith("base_")})
        np.savez_compressed(npz_path, **new_arrays)
        info["models"], info["n_shown"] = ordered, min(view_top_n, len(ordered))
        info_path.write_text(json.dumps(info, indent=2))

    def build_region_assets(group, group_df, group_ranking, group_columns, group_dir):
        """Run the group's top models on its representative tile and save the representative window (masks and
        images) in <group_dir>/representative/. Skipped when that folder already holds the same tile and models."""
        # Every model of the group is segmented in the window (the hover cards of the cells-vs-area plot show all of
        # them); the representative tile and window are chosen from the top `view_top_n` models only.
        all_models = order_models_for_views(group_ranking, len(group_ranking))
        top_models = all_models[:view_top_n]
        unknown = [label for label in all_models if label not in entries_by_label]
        if unknown:
            print(f"Note: no region view for {group_title(group)}: model(s) {unknown} were not run in this invocation.")
            return
        tile = pick_representative_tile(group_df, top_models, group_columns)
        region_dir = group_dir / REGION_DIR_NAME
        info_path = region_dir / "region.json"
        if info_path.exists():
            saved = json.loads(info_path.read_text())
            if (saved.get("tile"), saved.get("models"), saved.get("requested_size"), saved.get("n_shown")) == (
                    tile, all_models, view_crop_size, len(top_models)):
                print(f"Region view for {group_title(group)}: reusing the saved window of tile {tile}.")
                return
        print(f"Region view for {group_title(group)}: running all {len(all_models)} models on tile {tile}.")
        tile_channels = discover_run_tiles(run_root, ctx, {tile})[tile]
        composite, _, _ = load_analysis_composite(tile_channels)
        inputs = {composite.shape[-1]: composite}
        if compare_2ch:
            inputs[2] = np.ascontiguousarray(composite[..., :2])
        full_masks = {}
        for label in all_models:
            _, key, diameter, nchan = entries_by_label[label]
            mask, _, _ = cell_models[(key, nchan)].eval(
                inputs[nchan], **dict(eval_kwargs, diameter=model_diameter_for(tile, key, diameter)))
            full_masks[label] = mask.astype(np.uint32)
        top, left, size, window_cells, median_cells = pick_median_window(
            [full_masks[label] for label in top_models], view_crop_size)
        arrays = {}
        for index, label in enumerate(all_models):
            arrays[f"mask_{index}"] = full_masks[label][top:top + size, left:left + size]
        nchans = sorted({entries_by_label[label][3] for label in all_models})
        for nchan in nchans:
            rgb = _to_display_rgb(inputs[nchan][top:top + size, left:left + size])
            arrays[f"base_{nchan}"] = (rgb * 255).astype(np.uint8)
        region_dir.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(region_dir / "region.npz", **arrays)
        info_path.write_text(json.dumps({
            "tile": tile, "models": all_models, "n_shown": len(top_models),
            "model_nchan": {l: entries_by_label[l][3] for l in all_models}, "requested_size": view_crop_size, "size": size, "top": top, "left": left,
            "window_cells": window_cells, "median_window_cells": median_cells,
            "pixel_size_um": ctx.pixel_size_um, "tiles_in_group": int(group_df["tile"].nunique()),
        }, indent=2))
        print(f"  Saved the {size}x{size} window (rows {top}:{top + size}, cols {left}:{left + size}) to {region_dir}")

    for tile_name, channels in sorted(tiles.items()):
        if skip_finished_tiles and (run_dir / tile_name / f"{tile_name}_metrics.csv").exists():
            print(f"\nSkipping tile {tile_name}: its results are already in {run_dir / tile_name}.")
            continue
        existing_df = None
        if cpsam_only:
            saved_csv = run_dir / tile_name / f"{tile_name}_metrics.csv"
            if not saved_csv.exists():
                print(f"\nSkipping tile {tile_name}: --cpsam_only adds to saved results, and there are none in "
                      f"{run_dir / tile_name}.")
                continue
            existing_df = read_tile_metrics(saved_csv, pixel_area_um2)
            if model_entries[0][0] in set(existing_df["model"]):
                print(f"\nSkipping tile {tile_name}: {model_entries[0][0]} is already in its results.")
                continue
        print(f"\nProcessing tile: {tile_name}")
        tile_dir = run_dir / tile_name
        overlays_dir = tile_dir / "overlays"
        plots_dir = tile_dir / "plots"
        tile_dir.mkdir(parents=True, exist_ok=True)

        # tile_offset_yx: (top, left) of the analyzed region inside the tile, for the transcript positions
        composite, nucleus_channel, tile_offset_yx = load_analysis_composite(channels)

        # On-target transcript positions of this tile (pixels of the analyzed region), shared by every model.
        # The transcript metric is for tissue runs only (cell runs use the image-evidence metrics instead).
        use_transcripts = transcripts and ctx.is_tissue
        transcript_points = None
        if use_transcripts:
            transcript_paths = find_transcript_files(run_root, ctx.well_by_tile[tile_name], tile_name)
            if not transcript_paths:
                print(f"  No transcript file for tile {tile_name}; its transcript metric is left blank.")
            else:
                transcript_points = load_ontarget_points(transcript_paths, tile_offset_yx, composite.shape[:2])
                print(f"  Loaded {len(transcript_points[0]):,} on-target transcripts from {len(transcript_paths)} "
                      "batch file(s) in the analyzed region.")

        print("  Running nuclear model...")
        nuclear_mask, _, _ = nuclear_model.eval(nucleus_channel, **dict(eval_kwargs, min_size=NUCLEAR_MIN_SIZE))
        nuclear_mask = nuclear_mask.astype(np.uint32)

        # Raw stain images for the image-evidence metrics (the composite above may be region-normalized).
        # Image-evidence metrics are for cell runs only; tissue runs are ranked on the mask-only criteria.
        use_image_metrics = not ctx.is_tissue
        if use_image_metrics:
            raw_membrane, raw_nucleus, raw_interior = load_raw_channels(channels, crop_mode, crop_size)
            # The pipeline scores only the pixels inside the well, so well-edge tiles are judged on those.
            inside_well, well_mask_source = load_inside_well(
                run_root, ctx, tile_name, raw_membrane.shape[:2], tile_offset_yx, well_mask_templates)
            print(f"  Well mask: {well_mask_source}; {inside_well.mean():.0%} of the analyzed region is inside the well.")
            reference_counts = visual_confluency_counts(raw_membrane, inside_well)

        # Input per channel count. The 2-channel input is the same normalized composite without its third
        # (interior) channel, so 3ch and 2ch rows differ only in what the model sees.
        model_inputs = {composite.shape[-1]: composite}
        if compare_2ch:
            model_inputs[2] = np.ascontiguousarray(composite[..., :2])

        tile_records = []
        tile_masks = {}
        for model_label, model_key, model_diameter, model_nchan in model_entries:
            print(f"  Running model: {model_label}")
            run_diameter = model_diameter_for(tile_name, model_key, model_diameter)
            cell_mask, _, _ = cell_models[(model_key, model_nchan)].eval(
                model_inputs[model_nchan], **dict(eval_kwargs, diameter=run_diameter)
            )
            cell_mask = cell_mask.astype(np.uint32)
            tile_masks[model_label] = cell_mask

            metrics, areas = compute_metrics(cell_mask, nuclear_mask, pixel_area_um2)
            if use_transcripts:
                # The two counts the share is pooled from; a tile without a transcript file carries 0 and 0.
                in_cell, on_target = (0, 0) if transcript_points is None else transcript_counts(cell_mask, *transcript_points)
                metrics["transcripts_in_cell"] = in_cell
                metrics["transcripts_ontarget"] = on_target
                metrics[TRANSCRIPT_METRIC] = float(in_cell) / on_target if on_target > 0 else float("nan")
            if use_image_metrics:
                metrics.update(compute_image_metrics(
                    cell_mask, nuclear_mask, raw_membrane, raw_nucleus, raw_interior, reference_counts, inside_well
                ))
            # "diameter" records what was passed to Cellpose: "None" = the model's own training diameter.
            record = {
                "tile": tile_name,
                "model": model_label,
                "diameter": "None" if run_diameter is None else f"{run_diameter:g}",
                "channels": f"{model_nchan}ch",
                **metrics,
            }
            tile_records.append(record)
            all_records.append(record)
            all_area_records.extend(
                {"tile": tile_name, "model": model_label, "area_um2": a * pixel_area_um2, "area_px": a} for a in areas
            )

            if save_overlays:
                safe_label = re.sub(r"[^\w.-]+", "_", model_label).strip("_")
                overlay_path = overlays_dir / f"{tile_name}_{safe_label}_overlay.tif"
                # Drawn on the image this model was run on: a 2ch row only uses the membrane + nucleus channels.
                save_overlay(model_inputs[model_nchan], cell_mask, overlay_path,
                             nuclear_mask=nuclear_mask if nuclear_outlines else None)
            print(
                f"    cells={metrics['num_cells']} nuclei={metrics['num_nuclei']} "
                f"mean_area={metrics['mean_cell_area_um2']:.1f} um2"
            )

        tile_df = pd.DataFrame(tile_records)
        if cpsam_only:
            tile_df = pd.concat([existing_df, tile_df], ignore_index=True)
        tile_csv_path = tile_dir / f"{tile_name}_metrics.csv"
        tile_df.to_csv(tile_csv_path, index=False)
        print(f"  Saved per-tile CSV: {tile_csv_path}")

        tile_area_df = pd.DataFrame([r for r in all_area_records if r["tile"] == tile_name])
        if cpsam_only:
            saved_areas = tile_dir / f"{tile_name}_areas.csv"
            if saved_areas.exists():
                tile_area_df = pd.concat([pd.read_csv(saved_areas), tile_area_df], ignore_index=True)
        tile_area_df.to_csv(tile_dir / f"{tile_name}_areas.csv", index=False)

        tile_ranking = compute_ranking(tile_df[["model"] + ranking_columns(tile_df, not ctx.is_tissue)])
        tile_ranking_path = tile_dir / f"{tile_name}_model_ranking.csv"
        tile_ranking.to_csv(tile_ranking_path, index=False)
        print(f"  Best model for {tile_name}: {tile_ranking.iloc[0]['model']}")

        if cpsam_only:
            # The other models' masks were not kept, so the static comparison picture is left as it was; the
            # report's outline / mask toggle reads the saved window, which gets this model's mask added.
            label, _, _, nchan = model_entries[0]
            add_model_to_tile_window(tile_dir, tile_name, label, nchan, tile_masks[label], model_inputs[nchan])
        else:
            # Comparison grid panels follow the ranking order (best to worst), not the fixed
            # category order, so the grid itself reads as a best-to-worst visual comparison.
            ranked_model_order = tile_ranking["model"].tolist()
            crop_box = find_max_disagreement_crop(tile_masks, composite.shape[:2])
            comparison_path = tile_dir / f"{tile_name}_model_comparison.png"
            model_images = {label: model_inputs[nchan] for label, _, _, nchan in model_entries}
            save_model_comparison_grid(model_images, tile_masks, ranked_model_order, crop_box, comparison_path,
                                       nuclear_mask=nuclear_mask if nuclear_outlines else None,
                                       tile_ranks=dict(zip(tile_ranking["model"], tile_ranking["overall_rank"].astype(int))))
            print(f"  Saved model comparison grid: {comparison_path}")
            if save_tile_views:
                # Compact copy of the grid window for the report's toggle (outlines / masks / differences): the cropped
                # masks of every model and the cropped display images, a few MB at most.
                win_top, win_bottom, win_left, win_right = crop_box
                window = {f"mask_{i}": tile_masks[label][win_top:win_bottom, win_left:win_right]
                          for i, label in enumerate(ranked_model_order)}
                for nchan in sorted({nchan_ for _, _, _, nchan_ in model_entries}):
                    rgb = _to_display_rgb(model_inputs[nchan][win_top:win_bottom, win_left:win_right])
                    window[f"base_{nchan}"] = (rgb * 255).astype(np.uint8)
                np.savez_compressed(tile_dir / f"{tile_name}_window.npz", **window)
                (tile_dir / f"{tile_name}_window.json").write_text(json.dumps({
                    "tile": tile_name, "models": ranked_model_order, "box": [int(v) for v in crop_box],
                    "model_nchan": {label: nchan_ for label, _, _, nchan_ in model_entries},
                    "pixel_size_um": ctx.pixel_size_um,
                }, indent=2))
        del tile_masks

        make_comparison_plots(
            tile_df,
            tile_area_df,
            out_dir=plots_dir,
            title_suffix=f" ({tile_name})",
            model_order=(sorted(tile_df["model"].unique(), key=label_order_key) if cpsam_only else entry_labels),
        )

    # Rebuild the per-well results from every tile folder already on disk for this run (not just
    # the tiles processed in this invocation), so re-running a subset of tiles still
    # produces a complete view of each well without recomputing untouched tiles.
    # The segmentation model is chosen per well (wells can hold different cell types), so tiles are
    # only ever combined within their own well -- never across wells.
    combined_df, area_df = load_existing_tile_results(run_dir, pixel_area_um2)
    if combined_df.empty:
        raise RuntimeError(f"No per-tile metrics CSVs found under {run_dir}")
    # "well" holds the ranking group: the well, or on tissue runs a tissue section of it (e.g. "A1_Section2").
    if ctx.is_tissue:
        read_sections_from_masks(run_root, ctx.well_by_tile, ctx.group_by_tile, set(combined_df["tile"]))
    combined_df["well"] = combined_df["tile"].map(ctx.group_by_tile)
    unknown_tiles = sorted(combined_df.loc[combined_df["well"].isna(), "tile"].unique())
    if unknown_tiles:
        raise ValueError(f"Tile folder(s) under {run_dir} are not listed in RunParameters.json: {unknown_tiles}")
    # A full well (every tile with its channel images evaluated) is pooled like the pipeline pools a well, dropping each
    # model's worst-PPV tile; a part of a well is pooled without dropping any (see pool_image_metrics).
    full_groups = full_well_groups(
        run_root, ctx, {group: set(rows["tile"]) for group, rows in combined_df.groupby("well")})
    combined_df["full_well"] = combined_df["well"].isin(full_groups)
    if full_groups:
        print(f"Full well(s) {sorted(full_groups)}: every model's worst-PPV tile is left out of its PPV, as in the pipeline.")
    if not area_df.empty:
        area_df["well"] = area_df["tile"].map(ctx.group_by_tile)

    set_model_colors(combined_df["model"].unique())
    tagged = combined_df["model"].str.contains(CHANNEL_TAG_PATTERN)
    if tagged.any() and not tagged.all():
        print(
            "Note: some tiles in this run were processed with the 2-channel comparison and some without, so the "
            "same model appears both with and without a (3ch) tag. Re-run these tiles: "
            f"{sorted(combined_df.loc[~tagged, 'tile'].unique())}"
        )

    # combined_df may span multiple invocations of this run (e.g. one included a custom
    # model, another didn't), so build plot ordering from whatever's actually present
    # rather than just this invocation's model rows.
    model_order = sorted(combined_df["model"].unique(), key=label_order_key)
    for well, well_df in combined_df.groupby("well"):
        well_tile_names = sorted(well_df["tile"].unique())
        well_area_df = area_df[area_df["well"] == well] if not area_df.empty else area_df
        well_dir = run_dir / WELLS_DIR_NAME / f"Well{well}"
        well_plots_dir = well_dir / "plots"
        well_plots_dir.mkdir(parents=True, exist_ok=True)
        print(f"\n{group_title(well)}: ranking models across {len(well_tile_names)} tile(s): {well_tile_names}")
        missing_areas = (sorted(set(well_tile_names) - set(well_area_df["tile"].unique()))
                         if not well_area_df.empty else well_tile_names)
        if missing_areas:
            print(
                f"Note: no per-tile area CSV on disk for {missing_areas} (generated before per-tile "
                "area CSVs were saved) — cell_area_distribution plot excludes them."
            )

        well_df.to_csv(well_dir / "well_tiles_metrics.csv", index=False)
        well_area_df.to_csv(well_dir / "well_tiles_areas.csv", index=False)

        # Image-evidence criteria are only ranked when every tile of the well has them: tile CSVs from before
        # these metrics existed would otherwise be silently averaged over fewer tiles for some models.
        well_ranking, well_columns = rank_group(well_df, ctx.is_tissue)
        left_out = [] if ctx.is_tissue else [
            col for col in IMAGE_COLUMNS if col != "interior_ba"
            and col not in well_columns]
        if left_out:
            old_tiles = sorted(
                tile for tile, tile_rows in well_df.groupby("tile")
                if not all(_pool_columns_ready(tile_rows, col) for col in left_out if col in POOLED_COUNT_COLUMNS))
            print(f"Note: {group_title(well)} is missing the raw counts needed to pool its image-evidence metrics "
                  f"({', '.join(left_out)}) for tile(s) {old_tiles or 'none (not measurable on any tile)'}, so they are "
                  "left out of its ranking. Re-run those tiles to include them.")
        if TRANSCRIPT_METRIC in well_df.columns and TRANSCRIPT_METRIC not in well_columns:
            print(f"Note: the transcript metric is left out of the ranking of {group_title(well)}: no tile has on-target "
                  "transcripts, or a tile CSV from before the metric was pooled lacks its transcript counts (re-run "
                  "those tiles).")
        elif TRANSCRIPT_METRIC in well_columns and well_df[TRANSCRIPT_METRIC].isna().any():
            print(f"Note: some tiles of {group_title(well)} have no on-target transcripts; its transcript metric is "
                  "pooled over the transcripts of the tiles that do.")
        well_ranking.to_csv(well_dir / "model_ranking.csv", index=False)
        best_models = list(well_ranking.loc[well_ranking["overall_rank"] == well_ranking["overall_rank"].min(), "model"])
        print(f"Saved ranking CSV: {well_dir / 'model_ranking.csv'}")
        print(f"Best model for {group_title(well)} (run={ctx.run_name}): {', '.join(best_models)}")
        if region_views and view_top_n > 0:
            try:
                if cpsam_only:
                    add_cpsam_to_region(well, well_ranking, well_dir)
                else:
                    build_region_assets(well, well_df, well_ranking, well_columns, well_dir)
            except Exception as error:  # a failed extra visual must not lose the ranking of the whole run
                print(f"Note: no region view for {group_title(well)}: {type(error).__name__}: {error}")

        plot_title_suffix = f" ({group_title(well)}, {len(well_tile_names)} tile(s), run={ctx.run_name})"
        make_comparison_plots(
            well_df,
            well_area_df,
            out_dir=well_plots_dir,
            title_suffix=plot_title_suffix,
            model_order=model_order,
        )
        make_cells_vs_area_plot(well_ranking, well_plots_dir / CELLS_VS_AREA_PLOT_FILE, plot_title_suffix)
        print(f"Saved well plots under: {well_plots_dir}")

    notes = []
    if crop_mode == "crop":
        notes.append(f"{crop_size}x{crop_size} center crop per tile")
    if region_size != NORMALIZE_REGION_SIZE and apply_normalization:
        notes.append(f"normalization region size {region_size}")
    report_path = generate_html_report(run_dir, ctx.run_name, crop_note="; ".join(notes) or None,
                                        well_by_tile=ctx.well_by_tile, well_cell_types=ctx.well_cell_types,
                                        run_root=run_root, is_tissue=ctx.is_tissue)
    print(f"Saved HTML report: {report_path}")
    write_suggested_manifest(
        run_dir, run_root, ctx,
        custom_info=custom_info,
        region_size=region_size if (custom_info and apply_normalization) else None,
    )
    rename_general_model_in_rankings(run_dir)  # after everything that reads the rankings by model key
    write_per_tile_zip(run_dir)
    package_results(run_dir)


def general_model_as_other(label: str) -> str:
    """A model row label with the general model (DEFAULT / DEFAULT_TISSUE) named "Other"; the channel tag and
    diameter stay, every other model name is unchanged: 'DEFAULT (2ch), diam=70' -> 'Other (2ch), diam=70'."""
    base, nchan, diameter = split_model_label(label)
    return model_entry_label(GENERAL_MODEL_DISPLAY, diameter, nchan) if base in GENERAL_MODEL_KEYS else label


def rename_general_model_in_rankings(run_dir: Path):
    """Name the general model "Other" (not DEFAULT / DEFAULT_TISSUE) in the saved ranking CSVs: the per-group
    wells/<group>/model_ranking.csv and the per-tile <tile>/<tile>_model_ranking.csv. Run last, once nothing
    reads these files by model key any more."""
    for path in sorted(run_dir.rglob("*model_ranking.csv")):
        if "stability" in path.parts:
            continue
        ranking = pd.read_csv(path)
        if "model" not in ranking.columns:
            continue
        renamed = ranking["model"].astype(str).map(general_model_as_other)
        if not renamed.equals(ranking["model"].astype(str)):
            ranking["model"] = renamed
            ranking.to_csv(path, index=False)


SUGGESTED_MANIFEST_FILE = "SuggestedModelManifest.csv"
PER_TILE_ZIP_SUFFIX = "_per_tile_outputs.zip"


def _suggested_entry(group: str, ranking: pd.DataFrame, n_tiles: int, ctx, custom_info: dict, region_size) -> dict:
    """One manifest entry: the best-ranked model of a well or tissue section and where its weights come from.
    A tie is broken by registry order (built-in models before CPSAM before a custom model)."""
    tied = sorted(_best_models(ranking), key=label_order_key)
    label = str(tied[0])
    base, nchan, diameter = split_model_label(label)
    row = ranking[ranking["model"].astype(str) == label].iloc[0]
    if base in custom_info:
        custom = custom_info[base]
        source, model_file, model_path = "custom", Path(custom["path"]).name, str(custom["path"])
        version = "cellpose-v4" if custom["kind"] == "cpsam" else "cellpose-v3"
        diameter = diameter if diameter is not None else custom["diameter"]
        nchan = nchan or custom["nchan"]
        used_region_size = region_size
    elif base == CPSAM_KEY:
        source, model_file, model_path, version = "models_dir", CPSAM_MODEL_FILE, str(MODELS_ROOT / CPSAM_MODEL_FILE), "cellpose-v4"
        used_region_size = None
    else:
        file_nchan = nchan or ctx.nchan
        model_file = f"{ctx.model_map[base]}_{file_nchan}ch"
        source, model_path, version, used_region_size = "models_dir", str(MODELS_ROOT / model_file), "cellpose-v3", None
    well = well_of_group(group)
    return {
        "well": well,
        "section": _section_number(group),
        "original_cell_type": ctx.well_cell_types.get(well, []),
        "model_key": GENERAL_MODEL_DISPLAY if base in GENERAL_MODEL_KEYS else base,  # COLON, HELA, ...; not the report's capitalization
        "model_label": display_model_label(label),
        "model_source": source,
        "model_file": model_file,
        "model_path": model_path,
        "nchan": nchan or ctx.nchan,
        "diameter": diameter,
        "region_size": used_region_size,
        "cellpose_version": version,
        "tied": len(tied) > 1,
        "tied_models": [display_model_label(str(model)) for model in tied] if len(tied) > 1 else [],
        "overall_rank": float(row["overall_rank"]),
        "rank_sum": float(row["rank_sum"]) if "rank_sum" in ranking.columns else None,
        "n_tiles": n_tiles,
        "differs_from_cell_type": _suggestion_differs_from_manifest(
            [label], ", ".join(ctx.well_cell_types.get(well, []))),
    }


MANIFEST_WELL_COLUMNS = ("WellLocation", "WellLabel", "CellType", "CellDiameter")
MIN_MANIFEST_CELL_DIAMETER = 15  # the cell screening manifest takes a CellDiameter above 15 px


def _manifest_cell(value) -> str:
    """One manifest value as a CSV cell: lists are joined with '+' (the manifest's multi-value separator)."""
    if value is None:
        return ""
    if isinstance(value, (list, tuple)):
        return "+".join(str(v) for v in value)
    if isinstance(value, dict):
        return json.dumps(value)
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


def write_suggested_manifest(run_dir: Path, run_root: Path, ctx, custom_info=None, region_size=None):
    """Write SuggestedModelManifest.csv next to the HTML report: the run's RunManifest.json as a cell screening
    run manifest (https://docs.elembio.io/docs/run-manifest/cyto-prepare-manifest/), a [Wells] table and a
    [RunValues] table, whose CellType is the suggested model per well, so it can be passed to cells2stats as the
    run manifest. CellDiameter holds the winning diameter when the Other model won at a custom diameter.
    A well that was not ranked keeps its assigned CellType and CellDiameter."""
    custom_info = custom_info or {}
    wells_root = run_dir / WELLS_DIR_NAME
    entries = []
    for well_dir in sorted(p for p in wells_root.iterdir() if p.is_dir()) if wells_root.is_dir() else []:
        ranking_path = well_dir / "model_ranking.csv"
        if not ranking_path.exists():
            continue
        metrics_path = well_dir / "well_tiles_metrics.csv"
        n_tiles = 0
        if metrics_path.exists():
            metrics = pd.read_csv(metrics_path)
            n_tiles = int(metrics["tile"].nunique()) if "tile" in metrics.columns else 0
        entries.append(_suggested_entry(well_dir.name.removeprefix("Well"), pd.read_csv(ranking_path), n_tiles, ctx,
                                        custom_info, region_size))
    run_manifest_path = run_root / "RunManifest.json"
    try:
        manifest = json.loads(run_manifest_path.read_text())
        wells = manifest.get("Wells")
        if not isinstance(wells, list):
            raise ValueError('no "Wells" list')
    except (OSError, ValueError, AttributeError) as error:
        print(f"Note: could not read {run_manifest_path} ({error}); {SUGGESTED_MANIFEST_FILE} was not written.")
        return
    suggested = _suggested_cell_type_by_well(entries)
    changed = []
    for well in wells:
        pick = suggested.get(well.get("WellLocation"))
        if pick is None:
            continue  # not ranked: keep the assigned cell type and diameter
        key, diameter = pick
        well["CellType"] = [key]  # RunManifest.json holds CellType as a list, even for one type
        # CellDiameter only goes with the Other model, and the manifest takes values above 15 px
        if key == GENERAL_MODEL_DISPLAY and diameter is not None and diameter > MIN_MANIFEST_CELL_DIAMETER:
            well["CellDiameter"] = diameter
        else:
            well.pop("CellDiameter", None)
            if key == GENERAL_MODEL_DISPLAY and diameter is not None:
                print(f"Note: the winning Other diameter {diameter:g} is not above {MIN_MANIFEST_CELL_DIAMETER} px, "
                      f"so no CellDiameter is written for well {well.get('WellLocation')}.")
        changed.append(key)
    # Built-in cell / tissue types and "Other" are real manifest cell types; CPSAM and a custom model are not.
    non_cell_types = sorted({key for key in changed if key not in TISSUE_KEYS + CELL_KEYS + [GENERAL_MODEL_DISPLAY]})
    if non_cell_types:
        print(f"Note: {', '.join(non_cell_types)} written as CellType; confirm cells2stats accepts these values.")

    # [Wells]: the manifest columns, then every other well key of RunManifest.json as a custom column. The nested
    # "CustomMetadata" object is flattened into one column per key, as in the instrument's RunManifest.csv.
    flat_wells = []
    for well in wells:
        flat = {k: v for k, v in well.items() if k != "CustomMetadata"}
        flat.update({str(k): v for k, v in (well.get("CustomMetadata") or {}).items()})
        flat.setdefault("WellLabel", flat.get("WellLocation"))
        cell_types = flat.get("CellType")
        cell_types = cell_types if isinstance(cell_types, (list, tuple)) else [cell_types]
        flat["CellType"] = [GENERAL_MODEL_DISPLAY if str(c).upper() == "OTHER" else c for c in cell_types if c is not None]
        flat_wells.append(flat)
    extra_columns = []
    for flat in flat_wells:
        extra_columns += [k for k in flat if k not in MANIFEST_WELL_COLUMNS and k not in extra_columns]
    columns = list(MANIFEST_WELL_COLUMNS) + extra_columns
    run_values = manifest.get("RunValues") or {}
    if isinstance(run_values, list):  # [{"KeyName": ..., "Value": ...}]
        run_values = {str(item.get("KeyName")): item.get("Value") for item in run_values if isinstance(item, dict)}
    manifest_path = run_dir / SUGGESTED_MANIFEST_FILE
    width = len(columns)

    def padded(row):
        return list(row) + [""] * (width - len(row))  # every row as wide as the [Wells] header, like a spreadsheet export

    with open(manifest_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(padded(["[RunValues]"]))
        writer.writerow(padded(["KeyName", "Value"]))
        for name, value in run_values.items():
            writer.writerow(padded([name, _manifest_cell(value)]))
        writer.writerow(padded(["[Wells]"]))
        writer.writerow(columns)
        for flat in flat_wells:
            writer.writerow([_manifest_cell(flat.get(column)) for column in columns])
    print(f"Saved suggested model manifest (cell screening run manifest with the suggested CellType per well): {manifest_path}")


def _suggested_cell_type_by_well(entries: list) -> dict:
    """Well -> (suggested model key, its diameter or None). A tissue well has one entry per section, which can
    disagree, so the model suggested for most sections wins; a tie goes to the lowest summed rank_sum, then to
    registry order. The diameter is the winning model's diameter in the first section that picked it."""
    by_well = {}
    for entry in entries:
        by_well.setdefault(entry["well"], []).append(entry)
    suggested = {}
    for well, well_entries in by_well.items():
        stats = {}
        for entry in well_entries:
            count, rank_sum = stats.get(entry["model_key"], (0, 0.0))
            stats[entry["model_key"]] = (count + 1, rank_sum + (entry["rank_sum"] if entry["rank_sum"] is not None else 0.0))
        key = min(stats, key=lambda key: (-stats[key][0], stats[key][1], label_order_key(key)))
        diameter = next((e["diameter"] for e in well_entries if e["model_key"] == key), None)
        suggested[well] = (key, diameter)
    return suggested


def per_tile_zip_path(run_dir: Path) -> Path:
    return run_dir / f"{run_dir.name}{PER_TILE_ZIP_SUFFIX}"


def write_per_tile_zip(run_dir: Path):
    """<run_name>_per_tile_outputs.zip: what used to be the report's per-tile detail, as files.
    per_tile_summary.csv has one row per group and tile (the tile's top models and whether its top model matches the
    group's suggestion); tiles/<tile>/ holds that tile's own files (model ranking CSV, saved segmentation window,
    comparison picture). Written before package_results moves the tile folders into <run>_results.zip."""
    wells_root = run_dir / WELLS_DIR_NAME
    rows, tile_dirs = [], {}
    for well_dir in sorted(p for p in wells_root.iterdir() if p.is_dir()) if wells_root.is_dir() else []:
        ranking_path, metrics_path = well_dir / "model_ranking.csv", well_dir / "well_tiles_metrics.csv"
        if not (ranking_path.exists() and metrics_path.exists()):
            continue
        group = well_dir.name.removeprefix("Well")
        group_best = set(_best_models(pd.read_csv(ranking_path)))
        metrics = pd.read_csv(metrics_path)
        for tile in sorted(metrics["tile"].unique()) if "tile" in metrics.columns else []:
            tile_dir = run_dir / tile
            tile_ranking_path = tile_dir / f"{tile}_model_ranking.csv"
            if not tile_ranking_path.exists():
                continue
            ranking = pd.read_csv(tile_ranking_path)
            best = _best_models(ranking)
            ordered = ranking.sort_values(["overall_rank", "rank_sum"] if "rank_sum" in ranking.columns else ["overall_rank"],
                                          kind="stable")
            row = {
                "group": group_title(group), "tile": tile,
                "top_models": ", ".join(display_model_label(str(model)) for model in best),
                "matches_group_suggestion": bool(set(best) & group_best),
            }
            for place, (_, model_row) in enumerate(ordered.head(3).iterrows(), start=1):
                row[f"model_{place}"] = display_model_label(str(model_row["model"]))
                row[f"model_{place}_overall_rank"] = int(model_row["overall_rank"])
            rows.append(row)
            tile_dirs[tile] = tile_dir
    if not rows:
        print("Note: no per-tile results found; no per-tile zip was written.")
        return
    archive = per_tile_zip_path(run_dir)
    partial = archive.with_suffix(".zip.partial")
    with zipfile.ZipFile(partial, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("per_tile_summary.csv", pd.DataFrame(rows).to_csv(index=False))
        for tile, tile_dir in sorted(tile_dirs.items()):
            for file in sorted(f for f in tile_dir.rglob("*") if f.is_file()):
                zf.write(file, f"tiles/{tile}/{file.relative_to(tile_dir).as_posix()}")
    partial.replace(archive)
    print(f"Saved per-tile outputs: {archive}")


def results_zip_path(run_dir: Path) -> Path:
    return run_dir / f"{run_dir.name}_results.zip"


def restore_results_zip(run_dir: Path):
    """Unpack <run>_results.zip next to itself (files already on disk are kept), so a run that was packaged by
    package_results can be resumed, extended or analysed again."""
    archive = results_zip_path(run_dir)
    if not archive.exists():
        return
    with zipfile.ZipFile(archive) as zf:
        for name in zf.namelist():
            if not (run_dir / name).exists():
                zf.extract(name, run_dir)


def package_results(run_dir: Path):
    """Leave only the HTML report and <run>_results.zip in the run folder: everything else (tile and well folders,
    CSVs, plots, saved windows, overlays if they were written) goes into the zip, which is tested before the loose
    files are removed. A later run on the same folder unpacks the zip again (restore_results_zip)."""
    archive = results_zip_path(run_dir)
    keep = {report_filename(run_dir.name), archive.name, SUGGESTED_MANIFEST_FILE, per_tile_zip_path(run_dir).name}
    loose = [path for path in run_dir.iterdir() if path.name not in keep]
    if not loose:
        return
    partial = archive.with_suffix(".zip.partial")
    with zipfile.ZipFile(partial, "w", zipfile.ZIP_DEFLATED) as zf:
        for top in loose:
            files = [top] if top.is_file() else [f for f in top.rglob("*") if f.is_file()]
            for file in files:
                zf.write(file, file.relative_to(run_dir).as_posix())
    with zipfile.ZipFile(partial) as zf:
        if zf.testzip() is not None:
            raise RuntimeError(f"{partial} failed its integrity check; the loose results were left in place.")
        packed = set(zf.namelist())
    expected = {f.relative_to(run_dir).as_posix() for top in loose
                for f in ([top] if top.is_file() else top.rglob("*")) if f.is_file()}
    if packed != expected:
        raise RuntimeError(f"{partial} is missing files; the loose results were left in place.")
    partial.replace(archive)
    for top in loose:
        shutil.rmtree(top) if top.is_dir() else top.unlink()
    print(f"Packaged the results into {archive} ({archive.stat().st_size / 1e6:,.0f} MB); "
          f"the report is {run_dir / report_filename(run_dir.name)}")


# ---------------------------------------------------------------------------
# Plot styling: one color per model (the same model keeps its color in every plot), recessive grid,
# value labels placed ABOVE the whiskers / tile dots so nothing overlaps.
# ---------------------------------------------------------------------------

PLOT_INK = "#1f2937"
PLOT_MUTED = "#6b7280"
PLOT_GRID = "#e5e7eb"
PLOT_BAR = "#9db9d8"
PLOT_BAR_EDGE = "#5f86b3"
PLOT_ACCENT = "#d97706"

CELLS_VS_AREA_PLOT_FILE = "cells_vs_mean_area.png"

# One fixed color per model key (tab20: 20 distinct colors, all taken by the tissue keys, cell keys and CPSAM; a run
# only uses one of the two key sets, and a custom model takes the first palette color). A model
# evaluated at a custom diameter ("Other, diam=70") keeps its base model's color and gets hatching.
MODEL_COLOR_ORDER = TISSUE_KEYS + CELL_KEYS + [CPSAM_KEY]

# Element color palette. Every model row (each 3ch / 2ch / custom-diameter entry) gets its own color: the mid
# tones first, ordered so neighbours differ in hue, then the deep tones, then the light tints (only reached
# when a run has more than 26 entries). The same registry colors the PNG plots, the report's charts and the layout.
MODEL_PALETTE_HEX = [
    "#1E66DC", "#F3821D", "#0A7537", "#D539A4", "#47CDE6", "#D73240", "#9FC12C", "#6C4BCC",
    "#F3BA25", "#0B9488", "#9D42B7", "#EF6B51", "#729FE9", "#2495AA",
    "#0F41A1", "#8F4802", "#064720", "#801E62", "#005765", "#831922", "#53670E", "#402880",
    "#836412", "#01544D", "#602171", "#8F3220",
    "#E0ECFF", "#FEE6D6", "#D4F5DA", "#FFE2F2", "#D9F4FB", "#FEE0DE", "#E6F7C3", "#EAE8FF",
    "#FFEDC8", "#CFF4EF", "#F7E3FD", "#FFE4DF",
]
_MODEL_COLORS: dict = {}


def set_model_colors(labels) -> None:
    """Give every model row label a distinct palette color, in the registry's model order (then 3ch before 2ch).
    Call with all the labels of a run, so the colors agree across every plot and the report."""
    ordered = sorted({str(label) for label in labels}, key=label_order_key)
    _MODEL_COLORS.clear()
    _MODEL_COLORS.update({label: MODEL_PALETTE_HEX[i % len(MODEL_PALETTE_HEX)] for i, label in enumerate(ordered)})


def _model_style(label: str):
    """(fill color, edge color, hatch) for a model row label. Each row has its own color (see set_model_colors);
    diagonal hatching marks a custom diameter and dots mark the 2-channel version.
    """
    base, nchan, diameter = split_model_label(label)
    hex_color = _MODEL_COLORS.get(str(label))
    if hex_color is None:  # a label that was not registered: stable fallback by its model's position
        hex_color = MODEL_PALETTE_HEX[_model_index(base) % len(MODEL_PALETTE_HEX)]
    fill = tuple(int(hex_color[i:i + 2], 16) / 255 for i in (1, 3, 5))
    edge = tuple(0.62 * c for c in fill)
    hatch = ("//" if diameter is not None else "") + (".." if nchan == 2 else "")
    return fill, edge, (hatch or None)

# column -> (output file stem, title, value-label format)
BAR_PLOT_SPECS = [
    ("mean_cell_area_um2", "mean_cell_area", "Mean Cell Area (\u00b5m\u00b2)", ",.1f"),
    ("num_cells", "cell_count", "Cell Count", ",.0f"),
    ("frac_cells_with_nucleus", "frac_cells_with_nucleus", "Cells With Nucleus (%)", ".1f"),
    ("frac_cells_without_nucleus", "frac_cells_without_nucleus", "Cells Without Nucleus (%)", ".1f"),
    ("cell_boundary_ppv", "cell_boundary_ppv", "Membrane PPV (%)", ".1f"),
    ("cell_boundary_ba", "cell_boundary_ba", "Membrane Balanced Accuracy (%)", ".1f"),
    ("nuclear_ba", "nuclear_ba", "Nuclear Balanced Accuracy (%)", ".1f"),
    ("interior_ba", "interior_ba", "Interior Balanced Accuracy (%)", ".1f"),
    ("confluency_gap", "confluency_gap", "Confluency Gap (% points)", ".1f"),
    (TRANSCRIPT_METRIC, "ontarget_transcripts_in_cell", "On-Target Transcripts in Cell (%)", ".1f"),
]
# frac_* metrics are stored as fractions (0-1) in the CSVs but shown as percentages in plots and the report.
PERCENT_SCALE = 100.0
# Image-evidence metrics, stored as 0-1 fractions like the frac_* metrics.
IMAGE_FRACTION_COLUMNS = {"cell_boundary_ppv", "cell_boundary_ba", "nuclear_ba", "interior_ba", "confluency_gap"}


def _is_fraction_column(column: str) -> bool:
    return column.startswith("frac_") or column in IMAGE_FRACTION_COLUMNS


def _style_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(PLOT_GRID)
    ax.tick_params(colors=PLOT_MUTED, labelsize=9)
    ax.yaxis.grid(True, color=PLOT_GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _bar_mean(metrics_df: pd.DataFrame, model, column: str, values: np.ndarray) -> float:
    """Height of a model's bar: the mean of the per-tile values (already scaled for display), except the metrics the
    ranking pools over the tiles (the nucleus fractions, the mean cell area, PPV, balanced accuracy and confluency
    gap), whose bar is the same pooled value the ranking uses. The dots stay the per-tile values. Tiles without the
    raw counts (CSVs from before pooling existed) fall back to the mean."""
    scale = PERCENT_SCALE if _is_fraction_column(column) else 1.0
    if column in NUCLEUS_FRACTION_COLUMNS:
        pooled = pool_nucleus_fractions(metrics_df[metrics_df["model"] == model])
        if len(pooled):
            return float(pooled[column].iloc[0]) * scale
    if column in POOLED_COUNT_COLUMNS or column == "mean_cell_area_um2":
        pooled = pool_image_metrics(metrics_df[metrics_df["model"] == model])
        if len(pooled) and column in pooled.columns and np.isfinite(pooled[column].iloc[0]):
            return float(pooled[column].iloc[0]) * scale
    return float(np.mean(values))


def _set_title(ax, title: str, title_suffix: str):
    """Bold title on the left, the run/tile context as a muted subtitle line beneath it."""
    ax.set_title(title, loc="left", fontsize=13, fontweight="bold", color=PLOT_INK, pad=26)
    ax.text(0, 1.03, title_suffix.strip(" ()"), transform=ax.transAxes, fontsize=9, color=PLOT_MUTED, va="bottom")


def _plot_metric_bars(metrics_df: pd.DataFrame, column: str, title: str, value_format: str,
                      model_order, title_suffix: str, out_path: Path):
    """Bar per model (mean over tiles, one color per model), with a +-SD whisker through the bar's center
    and one dot per tile spread across the bar when there are several tiles. Every value label sits above
    the highest whisker cap / dot of its bar, so the labels never touch the whiskers or dots.
    """
    multi_tile = metrics_df["tile"].nunique() > 1
    n_models = len(model_order)
    fig, ax = plt.subplots(figsize=(max(10, n_models * 1.15), 6.2))
    _style_axes(ax)

    tops = []
    for i, model in enumerate(model_order):
        values = metrics_df.loc[metrics_df["model"] == model, column].astype(float).to_numpy()
        if _is_fraction_column(column):
            values = values * PERCENT_SCALE
        values = values[~np.isnan(values)]  # a tile where the metric is not measurable has no dot / bar share
        if len(values) == 0:
            continue
        mean = _bar_mean(metrics_df, model, column, values)
        sd = float(np.std(values, ddof=1)) if multi_tile and len(values) > 1 else 0.0
        fill, edge, hatch = _model_style(model)
        ax.bar(i, mean, width=0.7, color=fill, edgecolor=edge, linewidth=1.0, hatch=hatch, zorder=2)
        top = mean + sd
        if multi_tile:
            ax.errorbar(i, mean, yerr=sd, fmt="none", ecolor=PLOT_INK, elinewidth=1.5, capsize=5, capthick=1.5, zorder=3)
            offsets = np.linspace(-0.22, 0.22, len(values)) if len(values) > 1 else np.array([0.0])
            ax.scatter(i + offsets, values, s=30, color=PLOT_INK, edgecolor="white", linewidth=0.9, zorder=4)
            top = max(top, float(values.max()))
        tops.append((i, mean, top))

    if not tops:
        plt.close(fig)
        return
    y_top = max(t for _, _, t in tops)
    for i, mean, top in tops:
        # Fixed 9-point gap above the highest whisker cap / dot (a dot is ~4 pt tall), whatever the y scale.
        ax.annotate(format(mean, value_format), (i, top), xytext=(0, 9), textcoords="offset points",
                    ha="center", va="bottom", fontsize=9, color=PLOT_INK, fontweight="bold")
    ax.set_ylim(0, y_top * 1.18)
    ax.set_xlim(-0.6, n_models - 0.4)
    ax.set_xticks(range(n_models))
    ax.set_xticklabels([display_model_label(m) for m in model_order], rotation=35, ha="right", fontsize=10, color=PLOT_INK)
    ax.set_ylabel(title if _is_fraction_column(column) else title.split(" (")[0], color=PLOT_MUTED, fontsize=10)
    _set_title(ax, title, title_suffix)

    if multi_tile:
        handles = [
            plt.Rectangle((0, 0), 1, 1, facecolor="#d1d5db", edgecolor="#9ca3af"),
            plt.Line2D([0], [0], color=PLOT_INK, marker="_", markersize=9, linestyle="-", linewidth=1.5),
            plt.Line2D([0], [0], marker="o", color="white", markerfacecolor=PLOT_INK, markersize=6, linestyle=""),
        ]
        ax.legend(handles, ["Mean across tiles", "± SD", "Individual tile"], loc="lower right",
                  bbox_to_anchor=(1.0, 1.01), ncol=3, frameon=False, fontsize=9, labelcolor=PLOT_MUTED)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight", dpi=130, facecolor="white")
    plt.close(fig)


def _plot_area_distributions(area_df: pd.DataFrame, model_order, title_suffix: str, out_path: Path):
    """Per-model cell-area histogram filled in that model's color (same colors/hatching as the bar plots),
    with the mean (dashed) and median (solid) marked and their values stated in each panel's legend.
    All panels share one x range and one set of bins so the shapes are directly comparable. The shared range
    ends at the 99.5th percentile of all cell areas so a few very large cells do not squash the histograms
    (the mean/median lines and legend values still use every cell).
    """
    model_order = [m for m in model_order if m in set(area_df["model"])]
    n_models = len(model_order)
    n_cols = min(3 if n_models <= 6 else 4, n_models)
    n_rows = int(np.ceil(n_models / n_cols))
    x_max = float(np.percentile(area_df["area_um2"], 99.5))
    edges = np.linspace(float(area_df["area_um2"].min()), x_max, 51)

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(4.2 * n_cols, 3.3 * n_rows + 0.8), sharex=True, squeeze=False)
    axes = axes.ravel()
    for ax, model in zip(axes, model_order):
        _style_axes(ax)
        areas = area_df.loc[area_df["model"] == model, "area_um2"].to_numpy()
        density, _ = np.histogram(areas, bins=edges, density=True)
        fill, edge, hatch = _model_style(model)
        ax.stairs(density, edges, fill=True, facecolor=(*fill, 0.75), edgecolor=edge, linewidth=1.3, hatch=hatch, zorder=2)
        mean, median = float(np.mean(areas)), float(np.median(areas))
        ax.axvline(mean, color=PLOT_INK, linestyle="--", linewidth=1.5, zorder=3)
        ax.axvline(median, color=PLOT_INK, linestyle="-", linewidth=1.5, zorder=3)
        handles = [
            plt.Line2D([0], [0], color=PLOT_INK, linestyle="--", linewidth=1.5),
            plt.Line2D([0], [0], color=PLOT_INK, linestyle="-", linewidth=1.5),
        ]
        ax.legend(handles, [f"Mean {mean:,.1f}", f"Median {median:,.1f}"], loc="upper right",
                  frameon=True, framealpha=0.85, edgecolor="none", fontsize=8, labelcolor=PLOT_INK)
        ax.set_title(model, fontsize=10, fontweight="bold", color=PLOT_INK)
    for ax in axes[n_models:]:
        ax.axis("off")
    for ax in axes[:n_models]:
        ax.set_ylim(bottom=0)
    for row in range(n_rows):
        axes[row * n_cols].set_ylabel("Density", color=PLOT_MUTED, fontsize=10)
    for ax in axes[max(0, n_models - n_cols):n_models]:
        ax.set_xlabel("Cell area (\u00b5m\u00b2)", color=PLOT_MUTED, fontsize=10)
        ax.tick_params(labelbottom=True)

    fig.tight_layout(rect=(0, 0, 1, 1 - 0.8 / (3.3 * n_rows + 0.8)))
    fig.text(0.01, 0.985, "Cell Area Distribution", ha="left", va="top", fontsize=13, fontweight="bold", color=PLOT_INK)
    fig.text(0.01, 0.985 - 0.4 / (3.3 * n_rows + 0.8),
             f"{title_suffix.strip(' ()')}  |  x axis shown up to the 99.5th percentile of cell areas ({x_max:,.1f} \u00b5m\u00b2)",
             ha="left", va="top", fontsize=9, color=PLOT_MUTED)
    fig.savefig(out_path, bbox_inches="tight", dpi=130, facecolor="white")
    plt.close(fig)


def make_comparison_plots(metrics_df: pd.DataFrame, area_df: pd.DataFrame, out_dir: Path, title_suffix: str, model_order):
    out_dir.mkdir(parents=True, exist_ok=True)
    model_order = [m for m in model_order if m in metrics_df["model"].unique()]

    for column, filename, title, value_format in BAR_PLOT_SPECS:
        # Image-evidence plots are skipped when the metric is absent (interior_ba on 2-channel runs, old tile CSVs).
        if column not in metrics_df.columns or metrics_df[column].isna().all():
            continue
        _plot_metric_bars(metrics_df, column, title, value_format, model_order, title_suffix,
                          out_dir / f"{filename}.png")

    if not area_df.empty:
        _plot_area_distributions(area_df, model_order, title_suffix, out_dir / "cell_area_distribution.png")


# Candidate label offsets (dx, dy, horizontal alignment) in points: rings of growing radius around the
# point, nearest first. Labels are placed greedily on the first candidate that overlaps no earlier label
# and no data marker, so dense clusters fan their labels outward with leader lines.
def _label_candidates():
    candidates = []
    for radius in (12, 26, 44, 66, 92, 122, 156, 194):
        for angle in range(0, 360, 20):
            dx, dy = radius * np.cos(np.radians(angle)), radius * np.sin(np.radians(angle))
            ha = "left" if dx > 4 else ("right" if dx < -4 else "center")
            candidates.append((float(dx), float(dy), ha))
    return candidates


_LABEL_CANDIDATES = _label_candidates()


def _place_point_labels(fig, ax, labels, xs, ys, bold_flags):
    """Annotate each point with its label without letting labels overlap each other or the markers;
    labels that had to move away from their point get a thin leader line.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    points_px = ax.transData.transform(np.column_stack([xs, ys]))
    marker_boxes = [(x - 11, y - 11, x + 11, y + 11) for x, y in points_px]
    placed = []
    axes_box = ax.get_window_extent(renderer)

    def inside_axes(box):
        return box[0] >= axes_box.x0 and box[2] <= axes_box.x1 and box[1] >= axes_box.y0 and box[3] <= axes_box.y1

    def overlaps(box, others):
        return any(not (box[2] < o[0] or box[0] > o[2] or box[3] < o[1] or box[1] > o[3]) for o in others)

    # Top-ranked (bold) labels first so they get the nearest, cleanest spot.
    order = sorted(range(len(labels)), key=lambda k: (not bold_flags[k], k))
    for k in order:
        chosen = None
        for dx, dy, ha in _LABEL_CANDIDATES:
            near = (dx * dx + dy * dy) ** 0.5 <= 13
            ann = ax.annotate(
                labels[k], (xs[k], ys[k]), xytext=(dx, dy), textcoords="offset points", ha=ha,
                fontsize=9, color=PLOT_INK, va="center", fontweight="bold" if bold_flags[k] else "normal", zorder=5,
                arrowprops=None if near else dict(arrowstyle="-", color=PLOT_MUTED, linewidth=0.7, shrinkA=0, shrinkB=5),
            )
            ann.update_positions(renderer)
            bb = mtext.Text.get_window_extent(ann, renderer)
            box = (bb.x0 - 2, bb.y0 - 2, bb.x1 + 2, bb.y1 + 2)
            others = placed + [m for j, m in enumerate(marker_boxes) if j != k]
            if inside_axes(box) and not overlaps(box, others):
                chosen = box
                break
            ann.remove()
        if chosen is None:  # nothing was free: keep the last (farthest) candidate
            dx, dy, ha = _LABEL_CANDIDATES[-1]
            ann = ax.annotate(labels[k], (xs[k], ys[k]), xytext=(dx, dy), textcoords="offset points", ha=ha,
                              fontsize=9, color=PLOT_INK, zorder=5,
                              arrowprops=dict(arrowstyle="-", color=PLOT_MUTED, linewidth=0.7, shrinkA=0, shrinkB=5))
            ann.update_positions(renderer)
            bb = mtext.Text.get_window_extent(ann, renderer)
            chosen = (bb.x0 - 2, bb.y0 - 2, bb.x1 + 2, bb.y1 + 2)
        placed.append(chosen)


def make_cells_vs_area_plot(agg_ranking: pd.DataFrame, out_path: Path, title_suffix: str):
    """Per-well: each model as an unconnected point at (mean cell count, mean cell area); the
    top-ranked model(s) are highlighted. The cloud of points can trace a trade-off curve, and a bend
    ("elbow") in it is a visual cue for a model that balances the two; the suggested model itself still
    comes from the rank-sum ranking.
    """
    df = agg_ranking.sort_values("num_cells").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(10, 6.5))
    _style_axes(ax)
    ax.xaxis.grid(True, color=PLOT_GRID, linewidth=0.8)

    is_top = df["overall_rank"] == df["overall_rank"].min()
    is_2ch = df["model"].str.contains(r"\(2ch\)")
    for marker, mask in (("o", ~is_top & ~is_2ch), ("s", ~is_top & is_2ch)):
        ax.scatter(df.loc[mask, "num_cells"], df.loc[mask, "mean_cell_area_um2"], s=70, marker=marker, color=PLOT_BAR,
                   edgecolor=PLOT_BAR_EDGE, linewidth=1.2, zorder=3)
    ax.scatter(df.loc[is_top, "num_cells"], df.loc[is_top, "mean_cell_area_um2"], s=260, marker="*", color=PLOT_ACCENT,
               edgecolor="white", linewidth=1.2, zorder=4)

    x_span = max(df["num_cells"].max() - df["num_cells"].min(), 1.0)
    y_span = max(df["mean_cell_area_um2"].max() - df["mean_cell_area_um2"].min(), 1.0)
    ax.set_xlim(df["num_cells"].min() - 0.12 * x_span, df["num_cells"].max() + 0.12 * x_span)
    ax.set_ylim(df["mean_cell_area_um2"].min() - 0.12 * y_span, df["mean_cell_area_um2"].max() + 0.12 * y_span)
    ax.set_xlabel("Cell count (mean across tiles)", color=PLOT_MUTED, fontsize=10)
    ax.set_ylabel("Mean cell area (\u00b5m\u00b2)", color=PLOT_MUTED, fontsize=10)
    _set_title(ax, "Cell Count vs Mean Cell Area", title_suffix)
    labels = [f"{display_model_label(r['model'])} (#{int(r['overall_rank'])})" for _, r in df.iterrows()]
    fig.tight_layout()
    _place_point_labels(fig, ax, labels, df["num_cells"].to_numpy(), df["mean_cell_area_um2"].to_numpy(), is_top.tolist())

    handles = [
        plt.Line2D([0], [0], marker="*", color="white", markerfacecolor=PLOT_ACCENT, markersize=14, linestyle=""),
        plt.Line2D([0], [0], marker="o", color="white", markerfacecolor=PLOT_BAR, markeredgecolor=PLOT_BAR_EDGE,
                   markersize=8, linestyle=""),
    ]
    labels_legend = ["Top-ranked model", "Other models (#n = overall rank)"]
    if is_2ch.any():
        handles.append(plt.Line2D([0], [0], marker="s", color="white", markerfacecolor=PLOT_BAR,
                                  markeredgecolor=PLOT_BAR_EDGE, markersize=8, linestyle=""))
        labels_legend[1] = "3ch models (#n = overall rank)"
        labels_legend.append("2ch models")
    ax.legend(handles, labels_legend, loc="lower right", bbox_to_anchor=(1.0, 1.01), ncol=len(handles),
              frameon=False, fontsize=9, labelcolor=PLOT_MUTED)
    fig.tight_layout()

    # Where each model's point lands in the saved image, as fractions of its width / height (the report places hover
    # zones there). savefig(bbox_inches="tight") crops to the tight bounding box plus pad_inches on every side.
    fig.canvas.draw()
    tight = fig.get_tightbbox(fig.canvas.get_renderer())
    pad = plt.rcParams["savefig.pad_inches"]
    left, bottom = tight.x0 - pad, tight.y0 - pad
    width, height = tight.width + 2 * pad, tight.height + 2 * pad
    inches = ax.transData.transform(np.column_stack([df["num_cells"], df["mean_cell_area_um2"]])) / fig.dpi
    points = [{"model": model, "fx": float((x - left) / width), "fy": float(1 - (y - bottom) / height)}
              for model, (x, y) in zip(df["model"], inches)]
    out_path.with_name(f"{out_path.stem}.points.json").write_text(json.dumps(points))

    fig.savefig(out_path, bbox_inches="tight", dpi=130, facecolor="white")
    plt.close(fig)


WELL_PLOT_FILES = [
    CELLS_VS_AREA_PLOT_FILE,
    "mean_cell_area.png",
    "cell_count.png",
    "frac_cells_with_nucleus.png",
    "frac_cells_without_nucleus.png",
    "ontarget_transcripts_in_cell.png",
    "cell_area_distribution.png",
]
IMAGE_PLOT_FILES = [
    "cell_boundary_ppv.png",
    "cell_boundary_ba.png",
    "nuclear_ba.png",
    "interior_ba.png",
    "confluency_gap.png",
]
WELL_PLOT_TITLES = {
    CELLS_VS_AREA_PLOT_FILE: "Cell Count vs Mean Cell Area (\u00b5m\u00b2)",
    "mean_cell_area.png": "Mean Cell Area (\u00b5m\u00b2)",
    "cell_area_distribution.png": "Cell Area Distribution (\u00b5m\u00b2)",
}


def _b64_image(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


CELLS_VS_AREA_NOTE = (
    "Each point is one model: how many cells it finds per tile against the average size of those cells. "
    "A model that finds more, smaller cells may be cutting cells into pieces; one that finds fewer, larger cells may "
    "be merging neighbours. Models near the bend (the \"elbow\") of the cloud balance the two; the suggested model "
    "itself still comes from the rank-sum ranking."
)


def _shrink(array: np.ndarray, out_px, resample) -> np.ndarray:
    """array scaled so its longer side is out_px pixels (unchanged when out_px is None or it is already smaller)."""
    longest = max(array.shape[:2])
    if not out_px or longest <= out_px:
        return array
    scale = out_px / longest
    size = (max(1, round(array.shape[1] * scale)), max(1, round(array.shape[0] * scale)))
    return np.asarray(Image.fromarray(array).resize(size, resample))


def _views_block_html(block_id: str, labels: list, masks: list, bases: dict, model_nchan: dict, rank_texts: list,
                      out_px=None, shown=None, jpeg_quality: int = 85) -> str:
    """Toggle (outlines / masks / differences from the first model) over one panel per model. The first model is the
    reference of the difference views. With `shown`, only that many panels are open and the others sit in a collapsed
    list (the hover cards of the cells-vs-area plot read the panels from there). out_px shrinks the images."""
    reference = masks[0]
    reference_small = _shrink(reference, out_px, Image.NEAREST)
    panels = []
    for index, (label, mask) in enumerate(zip(labels, masks)):
        mask_small = _shrink(mask, out_px, Image.NEAREST)
        base = _shrink(bases[model_nchan[label]], out_px, Image.LANCZOS)
        outline = _image_b64(np.where(_outline_pixels(mask_small)[..., None], 255, base).astype(np.uint8), True, jpeg_quality)
        images = {
            "outline": outline,
            "instance": _image_b64(_instance_rgb(mask_small), False),
            "flat": _image_b64(_flat_rgb(mask_small), False),
        }
        if index == 0:
            images["maskdiff"] = images["flat"]
            images["outlinediff"] = outline
            stats = (f"{len(np.unique(mask[mask > 0]))} cells in the window. This model is the reference of the "
                     "difference views.")
        else:
            images["maskdiff"] = _image_b64(_mask_diff_rgb(reference_small, mask_small), False)
            images["outlinediff"] = _image_b64(_outline_diff_rgb(base, reference_small, mask_small), True, jpeg_quality)
            match = match_cells(reference, mask)
            stats = (f"{match['cells']} cells. Against #1's {match['reference_cells']}: {match['matched']} matched "
                     f"(IoU ≥ {REGION_MATCH_IOU:g}), {match['missing']} missing, {match['extra']} extra.")
        imgs = "".join(
            f'<img data-view="{view}" loading="lazy" src="data:image/{"jpeg" if view in ("outline", "outlinediff") else "png"};'
            f'base64,{images[view]}" alt="{html_escape(display_model_label(label))} {view}" />' for view, _ in REGION_VIEWS
        )
        panels.append(
            f'<figure class="rv-panel" data-model="{html_escape(display_model_label(label))}"><figcaption>'
            f'<span class="rv-rank">{html_escape(rank_texts[index])}</span> {_model_cell_html(label)}<br>'
            f'<span class="note">{html_escape(stats)}</span></figcaption>{imgs}</figure>'
        )

    toggle = "".join(
        f'<label><input type="radio" name="{block_id}" value="{view}"{" checked" if view == "outline" else ""}> {name}</label>'
        for view, name in REGION_VIEWS
    )
    legend = (
        '<span data-view="outline">White lines are the cell outlines of each model.</span>'
        '<span data-view="instance">Each cell has its own colour, so merged or split cells show as one colour '
        "block or several.</span>"
        '<span data-view="flat">Cells in white, background in black: only where the model finds cells.</span>'
        f'<span data-view="maskdiff"><i style="background:rgb{DIFF_BOTH}"></i>both models '
        f'<i style="background:rgb{DIFF_MODEL_ONLY}"></i>only this model '
        f'<i style="background:rgb{DIFF_REFERENCE_ONLY}"></i>only #1</span>'
        f'<span data-view="outlinediff"><i style="background:rgb{DIFF_REFERENCE_ONLY}"></i>#1 outline '
        f'<i style="background:rgb{DIFF_MODEL_ONLY}"></i>this model\'s outline '
        '<i style="background:rgb(255,255,255)"></i>both</span>'
    )
    shown = len(panels) if shown is None else shown
    grid = f'<div class="rv-grid">{"".join(panels[:shown])}</div>'
    if shown < len(panels):
        grid += (f'<details class="rv-more"><summary>Show the other {len(panels) - shown} model(s)</summary>'
                 f'<div class="rv-grid">{"".join(panels[shown:])}</div></details>')
    return (f'<div class="rv" id="{block_id}" data-active="outline"><div class="rv-toggle">{toggle}</div>'
            f'<div class="rv-legend">{legend}</div>{grid}</div>')


def _load_views(npz_path: Path, models: list):
    arrays = np.load(npz_path)
    masks = [arrays[f"mask_{i}"] for i in range(len(models))]
    bases = {int(key.split("_")[1]): arrays[key] for key in arrays.files if key.startswith("base_")}
    return masks, bases


def placement_text(model: str, ranking: pd.DataFrame, tolerance: float = 0.10) -> str:
    """One generic sentence on why a model sits where it does on the cell count vs mean cell area plot: its
    average cell count and cell size against the median model of the same group."""
    cells, area = ranking.set_index("model")["num_cells"], ranking.set_index("model")["mean_cell_area_um2"]
    d_cells = cells[model] / cells.median() - 1 if cells.median() else 0.0
    d_area = area[model] / area.median() - 1 if area.median() else 0.0
    more_cells, fewer_cells = d_cells >= tolerance, d_cells <= -tolerance
    larger, smaller = d_area >= tolerance, d_area <= -tolerance
    count = (f"{abs(d_cells):.0%} {'more' if d_cells > 0 else 'fewer'} cells" if more_cells or fewer_cells
             else "about as many cells")
    size = (f"its cells are {abs(d_area):.0%} {'larger' if d_area > 0 else 'smaller'}" if larger or smaller
            else "its cells are about the same size")
    if more_cells and smaller:
        reading = "so it tends to cut cells into smaller pieces"
    elif fewer_cells and larger:
        reading = "so it tends to merge neighbouring cells into larger ones"
    elif more_cells:
        reading = "so it adds cells without shrinking the others, which can mean extra objects"
    elif fewer_cells:
        reading = "so it misses cells that other models find"
    elif larger:
        reading = "so its outlines run wider than the typical model's"
    elif smaller:
        reading = "so its outlines are tighter than the typical model's"
    else:
        reading = "so it sits close to the typical model"
    return (f"Compared with the typical model of this group (the median of {len(cells)} models) it finds {count} per "
            f"tile and {size}, {reading}.")


def _region_views_html(group: str, group_dir: Path, ranking: pd.DataFrame):
    """The group's top models on its representative window, with the view toggle. Returns (html, block id, models
    with a saved window); empty html when the group has no saved window."""
    info_path = group_dir / REGION_DIR_NAME / "region.json"
    npz_path = group_dir / REGION_DIR_NAME / "region.npz"
    if not (info_path.exists() and npz_path.exists()):
        return "", None, set()
    info = json.loads(info_path.read_text())
    models = info["models"]
    masks, bases = _load_views(npz_path, models)
    group_rank = dict(zip(ranking["model"], ranking["overall_rank"].astype(int)))
    block_id = "rv-" + re.sub(r"[^A-Za-z0-9]+", "-", group)
    n_shown = info.get("n_shown", len(models))
    height, width = masks[0].shape
    size_um = info["size"] * info["pixel_size_um"]
    block = _views_block_html(block_id, models, masks, bases, info["model_nchan"],
                              [f"#{group_rank.get(label, index + 1)}" for index, label in enumerate(models)],
                              out_px=GROUP_VIEW_PX, shown=n_shown, jpeg_quality=GROUP_VIEW_QUALITY)
    html = (
        f"<h3>Top {min(n_shown, len(models))} models in a representative region</h3>"
        f'<p class="note">Models are numbered by their rank in this group (#1 = best; ties share a number). The region is a '
        f"{width}×{height} px window ({size_um:.0f} × {size_um:.0f} µm) of tile "
        f"{html_escape(info['tile'])}, the tile whose metrics are closest to the group's median for the top models "
        f"(of {info['tiles_in_group']}). Within the tile, the window has {info['window_cells']:.0f} cells on average "
        f"over those models, the tile's median window ({info['median_window_cells']:.0f}). Matching uses "
        f'<abbr title="{html_escape(IOU_DEFINITION)}">IoU</abbr> ≥ {REGION_MATCH_IOU:g}; cells cut by the window edge count as they appear in the window. '
        f"Images are shown at {GROUP_VIEW_PX} px.</p>"
        f"{block}"
    )
    return html, block_id, set(models)


def _tile_views_html(tile_dir: Path, ranking: pd.DataFrame, tile_view_px: int = TILE_VIEW_PX) -> str:
    """The tile's segmentation window for every model with the view toggle ('' for tiles without a saved window)."""
    info_path = tile_dir / f"{tile_dir.name}_window.json"
    npz_path = tile_dir / f"{tile_dir.name}_window.npz"
    if not (info_path.exists() and npz_path.exists()):
        return ""
    info = json.loads(info_path.read_text())
    masks, bases = _load_views(npz_path, info["models"])
    order = order_models_for_views(ranking, len(ranking))
    order = [label for label in order if label in info["models"]]
    index_of = {label: i for i, label in enumerate(info["models"])}
    tile_rank = dict(zip(ranking["model"], ranking["overall_rank"].astype(int)))
    top, bottom, left, right = info["box"]
    block = _views_block_html("rv-tile-" + re.sub(r"[^A-Za-z0-9]+", "-", tile_dir.name), order,
                              [masks[index_of[label]] for label in order], bases, info["model_nchan"],
                              [f"#{tile_rank.get(label, i + 1)}" for i, label in enumerate(order)],
                              out_px=tile_view_px, jpeg_quality=TILE_VIEW_QUALITY)
    return (
        f"<h5>Segmentation Comparison (region of max disagreement: rows {top}:{bottom}, cols {left}:{right})</h5>"
        '<p class="note">Models are numbered by their rank on this tile (#1 = this tile\'s best); the difference views '
        f"compare each model with that #1 model. Shown at {tile_view_px} px.</p>{block}"
    )


def _hover_plot_html(points_path: Path, ranking: pd.DataFrame, block_id, labels: set) -> str:
    """The enlarged cells-vs-area plot with a hover zone on every model's point: the hover card shows that
    model's panel of the representative region and a sentence on why it sits there. The image has no src of its
    own: the report script copies it from the grid thumbnail when the plot is opened. Empty when there is
    nothing to show (the plot then opens as a plain image)."""
    image = '<img class="full-img" />'
    if block_id is None or not points_path.exists():
        return ""
    rows = ranking.set_index("model")
    spots = ""
    for point in json.loads(points_path.read_text()):
        model = point["model"]
        if model not in labels or model not in rows.index:
            continue
        row = rows.loc[model]
        spots += (
            f'<span class="hp" style="left:{point["fx"] * 100:.2f}%;top:{point["fy"] * 100:.2f}%" '
            f'data-model="{html_escape(model)}" data-rank="{int(row["overall_rank"])}" '
            f'data-cells="{row["num_cells"]:,.0f}" data-area="{row["mean_cell_area_um2"]:,.1f}" '
            f'data-why="{html_escape(placement_text(model, ranking))}"></span>'
        )
    return (f'<p class="note">Hover over a point to see that model in the representative region.</p>'
            f'<div class="hover-plot" data-block="{block_id}">{image}{spots}</div>')


def _plot_card_html(title: str, plot_path: Path, caption: str = "", full_html: str = "") -> str:
    """One grid card: the title and a thumbnail; clicking opens it full screen. full_html (optional) replaces the
    plain enlarged image, e.g. the hover version of the cells-vs-area plot."""
    template = f'<template class="plot-full">{caption}{full_html}</template>' if (caption or full_html) else ""
    return (f'<figure class="plot-card" data-title="{html_escape(title)}" tabindex="0" role="button">'
            f'<figcaption>{title}</figcaption>'
            f'<img loading="lazy" alt="{html_escape(title)}" src="data:image/png;base64,{_b64_image(plot_path)}" />'
            f'{template}</figure>')


# HTML summary table shows just these columns; the CSVs on disk keep full per-criterion
# rank_* columns + rank_sum for audit purposes. Each metric cell also shows that model's rank
# for the metric, in brackets: "738.5 (#1)". Columns not in RANKED_SUMMARY_COLUMNS stay plain.
SUMMARY_TABLE_COLUMNS = [
    "model",
    "num_cells",
    "mean_cell_area_um2",
    "frac_cells_with_nucleus",
    "frac_nuclei_outside_cells",
    TRANSCRIPT_METRIC,
    IMAGE_RANK,
    "rank_sum",
    "overall_rank",
]
# Cell runs only: the full image-evidence table, shown in its own dropdown under the main ranking table.
IMAGE_TABLE_COLUMNS = ["model"] + IMAGE_COLUMNS + [IMAGE_RANK_SUM, IMAGE_RANK]
_percent = lambda v: f"{v * PERCENT_SCALE:.1f}%"
RANKED_SUMMARY_COLUMNS = {
    "num_cells": lambda v: f"{int(round(v)):,}" if abs(v - round(v)) < 1e-9 else f"{v:,.1f}",
    "mean_cell_area_um2": lambda v: f"{v:,.1f}",
    "frac_cells_with_nucleus": _percent,
    "frac_nuclei_outside_cells": _percent,
    "cell_boundary_ppv": _percent,
    "cell_boundary_ba": _percent,
    "nuclear_ba": _percent,
    "interior_ba": _percent,
    "confluency_gap": _percent,
    TRANSCRIPT_METRIC: _percent,
}
SUMMARY_COLUMN_HEADERS = {
    "model": "Model",
    "num_cells": "Cells",
    "mean_cell_area_um2": "Mean cell area (µm²)",
    "frac_cells_with_nucleus": "Cells with nucleus (%)",
    "frac_nuclei_outside_cells": "Nuclei outside cells (%)",
    "cell_boundary_ppv": "Membrane PPV (%)",
    "cell_boundary_ba": "Membrane balanced accuracy (%)",
    "nuclear_ba": "Nuclear balanced accuracy (%)",
    "interior_ba": "Interior balanced accuracy (%)",
    "confluency_gap": "Confluency gap (% pts)",
    TRANSCRIPT_METRIC: "On-target transcripts in cell (%)",
    IMAGE_RANK_SUM: "Sum of image-metric ranks",
    IMAGE_RANK: "Image-evidence rank",
    "rank_sum": "Rank-sum score",
    "overall_rank": "Overall rank",
}
RANK_NOTE = (
    "<p class=\"note\">(#n) next to a value is the model's rank for that metric (#1 = best). "
    "Higher is better for cells, mean area and % of cells with nucleus; lower is better for "
    "% of nuclei outside cells. The rank-sum score is the sum of the model's per-metric ranks "
    "(lower is better), and the overall rank is the rank of that score.</p>"
)
IMAGE_RANK_NOTE = (
    "<p class=\"note\">Image-evidence rank: the image-based metrics are ranked together as one category. "
    "Each model's ranks on them are summed, models are ranked on that sum, and only this single rank is added "
    "to the other metrics' ranks to give the overall rank. "
    "The metrics score each model's cell mask against the stain: membrane PPV (share of the bright membrane signal that "
    "lies inside cells), balanced accuracy of cells vs background on the membrane, nuclear and interior "
    "stains (higher = the mask follows the stain better), and the confluency gap (how far the mask's "
    "coverage is from the visual confluency of the membrane image; lower is better). Image-based "
    "metrics appear only when every tile has them.</p>"
)


TRANSCRIPT_RANK_NOTE = (
    "<p class=\"note\">On-target transcripts in cell: the share of the tile's OnTarget transcripts whose position "
    "falls inside a cell of the model's mask (higher is better). It is ranked together with the other metrics "
    "and appears only when every tile has transcript data.</p>"
)


_MANIFEST_NOTE = (
    "Cell type: the cell type assigned to the well in the run manifest (RunManifest.json), not a result of this analysis."
)
_MANIFEST_NOTE_TISSUE = (
    "Tissue type: the tissue type assigned in the run manifest (RunManifest.json), not a result of this analysis."
)


def _image_metric_notes() -> list:
    """Plain-language definition of every column of the image-based metrics table (cell runs), shown above it."""
    return [
        "How to read this table: each image-based metric compares the model's cell mask with the stain image itself. "
        "Only pixels inside the well are scored (the area outside the well is ignored). A tile's values are added up "
        "over this group's tiles before dividing, so a tile with more cells counts for more.",
        "Membrane PPV (%): of the bright membrane-stain pixels, the share that lie inside a cell of the model's mask. "
        "\"Bright\" means brighter than the dimmest 10% of the pixels inside the cells. Higher is better: a low value "
        "means much bright membrane signal sits outside every cell, i.e. the model missed cells or drew them too small.",
        "Membrane balanced accuracy (%): how well one brightness cut-off on the membrane stain separates pixels inside "
        "cells (should be brighter) from background pixels (should be dimmer). It is the average of the share of cell "
        "pixels above the cut-off and the share of background pixels below it, using the best cut-off. 50% is no "
        "better than guessing and 100% is a perfect separation; higher is better.",
        "Nuclear balanced accuracy (%): the same idea on the nuclear stain, inside the model's cells only: how well "
        "one brightness cut-off separates the nucleus pixels (should be bright) from the rest of the cell (should be "
        "dim). Higher is better.",
        "Interior balanced accuracy (%): the same as the membrane balanced accuracy, but on the second cell-boundary "
        "(interior) stain. It is only available on 3-channel runs. Higher is better.",
        "Confluency gap (% pts): how far the area the model's cells cover is from the cell coverage the image itself "
        "suggests. Mask coverage is the share of the well covered by the model's cells. Visual confluency is the share "
        "of the well that looks cell-covered in the membrane image (found by thresholding the image, independent of "
        "any model). The gap is the difference between the two in percentage points, ignoring the sign. Lower is "
        "better: 0 means the model covers as much area as the image shows; a large gap means it over- or "
        "under-segments.",
        "Sum of image-metric ranks and Image-evidence rank: each model is ranked on each metric above (#1 = best) and "
        "the ranks are added (lower is better). The image-evidence rank orders the models by that sum. It counts as one "
        "criterion in the overall rank.",
    ]


def _metric_notes(is_tissue: bool) -> list:
    """Plain-language definition of every column of the ranking table, shown in "Show definitions"."""
    return [
        "Cells: the average number of cells the model finds per tile, over this group's tiles (higher ranks better).",
        "Mean cell area (µm²): the average area of the model's cells, in square micrometres (higher ranks better).",
        "Cells with nucleus (%): the share of the model's cells that contain at least part of a nucleus, "
        "i.e. cells with a nucleus / all cells, pooled over the tiles (total cells with a nucleus / total cells, so "
        "a tile with more cells counts for more; the other metrics are averaged over tiles). Higher is better: a "
        "cell with no nucleus is likely an artifact or a fragment.",
        "Nuclei outside cells (%): the share of detected nuclei that do not overlap any cell in the model's mask, "
        "i.e. nuclei outside every cell / all nuclei, pooled over the tiles the same way. Lower is better: a "
        "nucleus outside every cell means the model missed the cell that nucleus belongs to.",
        "Rank-sum score and overall rank: each model is ranked on every metric above (#1 = best); the rank-sum "
        "score is those ranks added up (lower is better) and the overall rank orders the models by that score.",
    ]


def _model_notes(ranking: pd.DataFrame, is_tissue: bool) -> list:
    """Definitions shown with a group's ranking table: IoU first, then the models that need an explanation
    (the general model shown as "Other", and Cellpose-SAM) when this group's ranking has them."""
    notes = [f"{IOU_DEFINITION} Cells of two models match when their IoU is at least {REGION_MATCH_IOU:g}."]
    notes.append(
        "2ch vs. 3ch: each model is evaluated with both channel configurations where available, and the results "
        "across a variety of metrics, not a fixed preference, pick the model, so either 2ch or 3ch can rank higher."
    )
    notes.append(
        f"Training data: individual models were trained on {'tissue' if is_tissue else 'cell'}-type-specific data, "
        f"while the \"Other\" model generalizes across a span of multiple {'tissue' if is_tissue else 'cell'} types."
    )
    bases = {split_model_label(str(label))[0] for label in ranking["model"]}
    if bases & set(GENERAL_MODEL_KEYS):
        kind = "tissue" if is_tissue else "cell"
        notes.append(
            f"{GENERAL_MODEL_DISPLAY}: the general {kind} model, trained across {kind} types rather than for one "
            f"specific {'tissue' if is_tissue else 'cell type'}."
        )
    if CPSAM_KEY in bases:
        notes.append(
            f"{CPSAM_DISPLAY} ({CPSAM_MODEL_FILE}), a different architecture (Cellpose v4) from the other "
            "models (Cellpose v3). It runs in its own environment and needs no cell diameter."
        )
    return notes


def _scope_note(unit: str) -> str:
    """Scope call-out for one ranking group; unit is "well" or "section" (a tissue section of a well)."""
    reason = ("Wells can hold different cell types" if unit == "well"
              else "Sections of a tissue well can differ in tissue and morphology")
    return (
        f"<div class=\"scope scope-well\"><strong>Scope: this {unit} only.</strong> Models are compared using only "
        f"the tiles of this {unit} (each model's average across them), never mixed with other {unit}s. {reason}, "
        f"so the best model can differ from {unit} to {unit}; the suggestion below is for this {unit} alone.</div>"
    )


_REPORT_IS_TISSUE = False  # set by generate_html_report: a tissue report talks about sections, never wells


def _unit(label: str) -> str:
    return "section" if (SECTION_SEP in label or _REPORT_IS_TISSUE) else "well"


def _plain_group_name(label: str) -> str:
    """"Section 2" for a tissue section; a tissue group that matched no section ("A1") is still a section."""
    if SECTION_SEP in label:
        return group_title(label)
    return f"Section {label}" if _REPORT_IS_TISSUE else f"well {label}"


def _group_phrase(label: str) -> str:
    """How report text names a ranking group: "well A1", or "Section 2" for a tissue section."""
    return html_escape(_plain_group_name(label))


def _model_cell_html(name) -> str:
    """Model name for the summary tables, with its (2ch)/(3ch) tag shown as a colored badge."""
    return CHANNEL_TAG_PATTERN.sub(
        lambda m: f' <span class="ch ch{m.group(1)}">{m.group(1)}ch</span>',
        html_escape(display_model_label(str(name))),
    )


def _ranking_df_to_html(df: pd.DataFrame, columns: list = None) -> str:
    table = pd.DataFrame(index=df.index)
    for col in (columns or SUMMARY_TABLE_COLUMNS):
        if col != "model" and col not in df.columns:
            continue  # e.g. image-evidence metrics absent from older ranking CSVs, interior_ba on 2ch runs
        if col == "model":
            table[col] = df[col].map(_model_cell_html)
        elif col in RANKED_SUMMARY_COLUMNS and f"rank_{col}" in df.columns:
            table[col] = [
                f"{RANKED_SUMMARY_COLUMNS[col](v)} <span class=\"rk{' top' if r == 1 else ''}\">(#{int(r)})</span>"
                for v, r in zip(df[col], df[f"rank_{col}"])
            ]
        elif col in RANKED_SUMMARY_COLUMNS:
            table[col] = df[col].map(RANKED_SUMMARY_COLUMNS[col])
        elif col == IMAGE_RANK:
            table[col] = [f"#{int(r)}" for r in df[col]]
        else:
            table[col] = df[col].astype(int)
    table = table.rename(columns=SUMMARY_COLUMN_HEADERS)
    html = table.to_html(index=False, escape=False, classes="ranking-table", border=0)
    if "overall_rank" in df.columns:
        # Highlight the #1 row(s) (all of them when tied): tag the matching <tr> of the body by position.
        is_best = (df["overall_rank"] == df["overall_rank"].min()).tolist()
        head, sep, body = html.partition("<tbody>")
        rows = body.split("<tr>")
        rows = [rows[0]] + [("<tr class=\"best\">" if b else "<tr>") + r for r, b in zip(rows[1:], is_best)]
        html = head + sep + "".join(rows)
    return html


def _best_models(ranking: pd.DataFrame) -> list:
    return list(ranking.loc[ranking["overall_rank"] == ranking["overall_rank"].min(), "model"])


DEFAULT_TYPE_NAME = re.compile(r"\s*default[\s_-]*(tissue)?\s*", re.IGNORECASE)


def _other_if_default(text) -> str:
    """The report calls the default cell / tissue type (DEFAULT, DEFAULT_TISSUE, "Default tissue") "Other"."""
    text = str(text or "")
    return GENERAL_MODEL_DISPLAY if DEFAULT_TYPE_NAME.fullmatch(text) else text


def _cell_type_text(cell_types: dict, well: str) -> str:
    return ", ".join(_other_if_default(t) for t in cell_types.get(well, [])) or "not specified"


def _identity_token(text: str) -> str:
    """A type or model name reduced to letters and digits, capitals; every spelling of the default is one token."""
    return re.sub(r"[^A-Za-z0-9]", "", _other_if_default(text)).upper()


def _suggestion_differs_from_manifest(best: list, cell_type: str) -> bool:
    """True when none of the suggested models is the cell type named in the manifest."""
    manifest = {
        _identity_token(part)
        for part in str(cell_type or "").split(",")
        if part.strip() and part.strip() != "not specified"
    }
    if not manifest or not best:
        return False
    suggested = {_identity_token(split_model_label(str(model))[0]) for model in best}
    return manifest.isdisjoint(suggested)


def _flowcell_was_name(location: str, cell_type: str, well_labels: dict) -> str:
    """Name shown on a change strip: the manifest well label, or the cell type when the label is blank or just the well id."""
    label = str((well_labels or {}).get(location) or "").strip()
    if label and label.casefold() != str(location).casefold():
        return label
    if cell_type and cell_type != "not specified":
        return cell_type
    return ""


def _flowcell_model_label(best: list) -> str:
    if len(best) > 1:
        return "Tied"
    if not best:
        return ""
    base, nchan, _diameter = split_model_label(str(best[0]))
    base = display_model_label(base)
    return f"{base} ({nchan}ch)" if nchan else base


def _flowcell_payload(run_root: Path, groups: list, well_cell_types: dict):
    """Every well on the flowcell, labeled with the recommended model when this run ranked that well."""
    params_path = Path(run_root) / "RunParameters.json"
    if not params_path.is_file():
        return None
    params = json.loads(params_path.read_text())
    well_labels, _section_names = read_manifest_names(Path(run_root))
    by_well = {group["well"]: group for group in groups if group.get("section") is None}
    wells = []
    for well in params.get("Wells") or []:
        location = well.get("WellLocation")
        if not location:
            continue
        cell_type = _cell_type_text(well_cell_types, location)
        group = by_well.get(location)
        best = list(group.get("best") or []) if group else []
        wells.append({
            "well": location,
            "model": _flowcell_model_label(best),
            "color": _style_hex(str(best[0])) if len(best) == 1 else None,
            "cell_type": "" if cell_type == "not specified" else cell_type,
            "was": _flowcell_was_name(location, cell_type, well_labels),
            "changed": _suggestion_differs_from_manifest(best, cell_type),
            "group_id": group.get("id") if group else None,
        })
    if not wells:
        return None
    return {"layout": params.get("WellLayout") or "", "wells": wells}


def _suggestion_html(well: str, ranking: pd.DataFrame, n_tiles: int, cell_type: str) -> str:
    """Call-out at the top of a well's section: the model(s) with the best overall rank across that well's tiles."""
    best = ranking[ranking["overall_rank"] == ranking["overall_rank"].min()]
    unit, phrase = _unit(well), _group_phrase(well)
    scope = f"{len(ranking)} models compared across {n_tiles} tile(s) of {phrase}"
    context = f"Assigned cell type (from the run manifest): {html_escape(cell_type)}. "
    if len(best) == 1:
        row = best.iloc[0]
        return (
            f"<div class=\"suggestion\"><h3>Suggested model for {phrase}: "
            f"{_model_cell_html(row['model'])}</h3>"
            f"<p>{context}It ranked best for this {unit} by the rank-sum method (summed rank {int(row['rank_sum'])}; "
            f"{scope}). Averaged per tile it found {RANKED_SUMMARY_COLUMNS['num_cells'](row['num_cells'])} cells "
            f"with a mean area of {row['mean_cell_area_um2']:,.1f} µm², "
            f"{row['frac_cells_with_nucleus']:.1%} of cells containing a nucleus, and "
            f"{row['frac_nuclei_outside_cells']:.1%} of nuclei outside any cell.</p>"
            + ("<p>This is a 2-channel result: the model was run without the interior channel.</p>"
               if split_model_label(str(row["model"]))[1] == 2 else "")
            + "</div>"
        )
    names = ", ".join(_model_cell_html(m) for m in best["model"])
    return (
        f"<div class=\"suggestion\"><h3>Suggested models for {phrase} (tied): {names}</h3>"
        f"<p>{context}These {len(best)} models tied for best for this {unit} by the rank-sum method (summed rank "
        f"{int(best['rank_sum'].iloc[0])}; {scope}). Compare their rows in the table and the plots below to choose.</p></div>"
    )


def _well_summary_html(wells: list) -> str:
    """Run-level overview: one row per well with its tile count and suggested model(s).
    wells: [(well, cell type text, n_tiles, best model labels)] (the cell type is not shown)."""
    body = "".join(
        f"<tr><td><a href=\"#well-{html_escape(well)}\">{html_escape(group_title(well))}</a></td>"
        f"<td>{n_tiles}</td>"
        f"<td>{', '.join(_model_cell_html(m) for m in best)}{' (tied)' if len(best) > 1 else ''}</td></tr>"
        for well, cell_type, n_tiles, best in wells
    )
    distinct = {tuple(sorted(best)) for *_, best in wells}
    unit = "section" if all(SECTION_SEP in w for w, *_ in wells) else "well"
    note = (
        f"The suggested model differs between {unit}s, so these {unit}s need different models."
        if len(distinct) > 1 else (f"All {unit}s share the same suggested model." if len(wells) > 1 else "")
    )
    return (
        f"<div class=\"suggestion\"><h2>Suggested model per {unit}</h2>"
        f"<p>The model is chosen for each {unit} separately from that {unit}'s own tiles. {note}</p>"
        f"<table class=\"ranking-table\"><thead><tr><th>{unit.capitalize()}</th><th>Tiles</th>"
        f"<th>Suggested model</th></tr></thead><tbody>{body}</tbody></table></div>"
    )


def _well_tiles_html(tile_rankings: list, well_best: list) -> str:
    """Collapsed per-tile detail for one well: each tile's own ranking and comparison grid, as supporting
    evidence for how consistent the tiles of the well are. tile_rankings: [(tile_dir, ranking_df)]."""
    sections = ""
    n_same = 0
    for tile_dir, ranking in tile_rankings:
        tile_best = _best_models(ranking)
        same = bool(set(tile_best) & set(well_best))
        n_same += same
        comparison_path = tile_dir / f"{tile_dir.name}_model_comparison.png"
        comparison_html = _tile_views_html(tile_dir, ranking)
        if not comparison_html and comparison_path.exists():
            # Tiles processed before the masks were kept have only the static picture (no toggle).
            comparison_html = (
                '<div class="plot"><h5>Segmentation Comparison (region of max disagreement)</h5>'
                '<p class="note">Static picture: this tile was processed before its masks were saved, so the '
                'outline / mask toggle needs the tile to be run again.</p>'
                f'<img src="data:image/png;base64,{_b64_image(comparison_path)}" /></div>\n'
            )
        sections += (
            f'<div class="tile-ranking"><h4>{html_escape(tile_dir.name)}</h4>'
            f"<p class=\"note\">Top model for this tile only: <strong>"
            f"{', '.join(_model_cell_html(m) for m in tile_best)}</strong> "
            f"({'matches' if same else 'differs from'} the suggestion for this group)</p>"
            f"{_ranking_df_to_html(ranking)}{comparison_html}</div>\n"
        )
    return (
        f"<details><summary>Per-tile detail ({len(tile_rankings)} tile(s); the top model matches the "
        f"suggestion on {n_same} of {len(tile_rankings)})</summary>{sections}</details>"
    )


def _plain_note(fragment: str) -> str:
    return re.sub(r"<[^>]+>", "", fragment).strip()


def _finite(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def _style_hex(label: str) -> str:
    fill, _edge, _hatch = _model_style(label)
    channels = [max(0, min(255, int(round(channel * 255)))) for channel in fill[:3]]
    return "#{:02X}{:02X}{:02X}".format(*channels)


def _format_metric(column: str, value) -> str:
    number = _finite(value)
    if number is None:
        return ""
    formatter = RANKED_SUMMARY_COLUMNS.get(column)
    if formatter:
        return formatter(number)
    if column == IMAGE_RANK:
        return f"#{int(number)}"
    if float(number).is_integer():
        return f"{int(number)}"
    return f"{number:,.1f}"


def _ranking_payload(df: pd.DataFrame, columns: list = None) -> dict:
    used = []
    headers = []
    for col in (columns or SUMMARY_TABLE_COLUMNS):
        if col != "model" and col not in df.columns:
            continue
        used.append(col)
        headers.append(SUMMARY_COLUMN_HEADERS.get(col, col))
    rows = []
    is_best = (df["overall_rank"] == df["overall_rank"].min()).tolist() if "overall_rank" in df.columns else []
    for index, (_, record) in enumerate(df.iterrows()):
        cells = []
        for col in used:
            if col == "model":
                cells.append({"html": _model_cell_html(record[col])})
                continue
            cell = {"text": _format_metric(col, record[col])}
            rank_col = f"rank_{col}"
            if col in RANKED_SUMMARY_COLUMNS and rank_col in df.columns:
                rank = _finite(record[rank_col])
                if rank is not None:
                    cell["rank"] = int(rank)
            cells.append(cell)
        rows.append({"best": bool(is_best[index]) if index < len(is_best) else False, "cells": cells})
    return {"headers": headers, "rows": rows}


def _scope_text(unit: str) -> str:
    reason = ("Wells can hold different cell types" if unit == "well"
              else "Sections of a tissue run can differ in tissue and morphology")
    return (
        f"Scope: this {unit} only. Models are compared using only the tiles of this {unit} "
        f"(each model's average across them), never mixed with other {unit}s. {reason}, "
        f"so the best model can differ from {unit} to {unit}; the suggestion below is for this {unit} alone."
    )


def _group_dom_id(label: str) -> str:
    return "group-" + re.sub(r"[^A-Za-z0-9]+", "-", label).strip("-")


def _section_number(label: str):
    _well, sep, section = label.partition(SECTION_SEP)
    if not sep:
        return None
    try:
        return int(section)
    except ValueError:
        return None


def section_name(label: str) -> str:
    """Tissue sections are named without the well: "Section 2". Wells stay "A1"."""
    well, sep, section = label.partition(SECTION_SEP)
    return f"Section {section}" if sep else well


def _suggestion_payload(well: str, ranking: pd.DataFrame, n_tiles: int, cell_type: str) -> dict:
    best = ranking[ranking["overall_rank"] == ranking["overall_rank"].min()]
    unit = _unit(well)
    phrase = _plain_group_name(well)
    scope = f"{len(ranking)} models compared across {n_tiles} tile(s) of {phrase}"
    context = f"Assigned {'tissue' if unit == 'section' else 'cell'} type (from the run manifest): {cell_type}. "
    if len(best) == 1:
        row = best.iloc[0]
        paragraphs = [
            f"{context}It ranked best for this {unit} by the rank-sum method (summed rank {int(row['rank_sum'])}; "
            f"{scope}). Averaged per tile it found {RANKED_SUMMARY_COLUMNS['num_cells'](row['num_cells'])} cells "
            f"with a mean area of {row['mean_cell_area_um2']:,.1f} µm², "
            f"{row['frac_cells_with_nucleus']:.1%} of cells containing a nucleus, and "
            f"{row['frac_nuclei_outside_cells']:.1%} of nuclei outside any cell."
        ]
        if split_model_label(str(row["model"]))[1] == 2:
            paragraphs.append("This is a 2-channel result: the model was run without the interior channel.")
        heading = f"Suggested model for {html_escape(phrase)}: {_model_cell_html(row['model'])}"
    else:
        names = ", ".join(_model_cell_html(model) for model in best["model"])
        heading = f"Suggested models for {html_escape(phrase)} (tied): {names}"
        paragraphs = [
            f"{context}These {len(best)} models tied for best for this {unit} by the rank-sum method (summed rank "
            f"{int(best['rank_sum'].iloc[0])}; {scope}). Compare their rows in the table and the plots below to choose."
        ]
    return {"heading_html": heading, "paragraphs": paragraphs}


def _bar_chart(metrics_df: pd.DataFrame, column: str, title: str, model_order) -> dict | None:
    if metrics_df is None or column not in metrics_df.columns or metrics_df[column].isna().all():
        return None
    multi = metrics_df["tile"].nunique() > 1
    models, means, sds, colors, tiles = [], [], [], [], []
    for model in model_order:
        values = metrics_df.loc[metrics_df["model"] == model, column].astype(float).to_numpy()
        if _is_fraction_column(column):
            values = values * PERCENT_SCALE
        values = values[np.isfinite(values)]
        if len(values) == 0:
            continue
        models.append(display_model_label(str(model)))
        means.append(_bar_mean(metrics_df, model, column, values))
        sds.append(float(np.std(values, ddof=1)) if multi and len(values) > 1 else 0.0)
        colors.append(_style_hex(str(model)))
        if multi:
            tiles.extend({"model": display_model_label(str(model)), "value": float(value)} for value in values)
    if not models:
        return None
    return {
        "kind": "bar",
        "title": title,
        "ylabel": title if _is_fraction_column(column) else title.split(" (")[0],
        "models": models,
        "means": means,
        "sds": sds if multi else None,
        "colors": colors,
        "tiles": tiles,
    }


def _scatter_chart(ranking: pd.DataFrame) -> dict:
    best_rank = ranking["overall_rank"].min()
    points = []
    for _, row in ranking.iterrows():
        label = str(row["model"])
        points.append({
            "model": display_model_label(label),
            "x": float(row["num_cells"]),
            "y": float(row["mean_cell_area_um2"]),
            "rank": int(row["overall_rank"]),
            "top": bool(row["overall_rank"] == best_rank),
            "ch2": split_model_label(label)[1] == 2,
            "color": _style_hex(label),
            "cells": RANKED_SUMMARY_COLUMNS["num_cells"](row["num_cells"]),
            "area": f"{row['mean_cell_area_um2']:,.1f}",
            "why": placement_text(label, ranking),
        })
    return {
        "kind": "scatter",
        "title": "Cell Count vs Mean Cell Area (µm²)",
        "note": CELLS_VS_AREA_NOTE,
        "points": points,
    }


def _histogram_chart(area_df: pd.DataFrame, model_order) -> dict | None:
    if area_df is None or area_df.empty or "area_um2" not in area_df.columns:
        return None
    present = [model for model in model_order if model in set(area_df["model"])]
    values = area_df["area_um2"].to_numpy(dtype=float)
    values = values[np.isfinite(values)]
    if not present or len(values) == 0:
        return None
    x_min = float(values.min())
    x_max = float(np.percentile(values, 99.5))
    if x_max <= x_min:
        x_max = x_min + 1.0
    edges = np.linspace(x_min, x_max, 41)
    centers = ((edges[:-1] + edges[1:]) / 2).tolist()
    densities, means, medians, colors = [], [], [], []
    for model in present:
        areas = area_df.loc[area_df["model"] == model, "area_um2"].to_numpy(dtype=float)
        areas = areas[np.isfinite(areas)]
        density, _edges = np.histogram(areas, bins=edges, density=True)
        densities.append([float(item) for item in density])
        means.append(float(np.mean(areas)))
        medians.append(float(np.median(areas)))
        colors.append(_style_hex(str(model)))
    return {
        "kind": "hist",
        "title": "Cell Area Distribution (µm²)",
        "note": f"X axis shown up to the 99.5th percentile of cell areas ({x_max:,.1f} µm²). "
                 "Dashed line is the mean and the solid line is the median, both from every cell.",
        "models": [display_model_label(str(model)) for model in present],
        "centers": [float(center) for center in centers],
        "densities": densities,
        "means": means,
        "medians": medians,
        "colors": colors,
        "x_min": x_min,
        "x_max": x_max,
    }


def _group_charts(metrics_df, area_df, ranking, model_order, image: bool) -> list:
    charts = []
    if not image:
        charts.append(_scatter_chart(ranking))
    for column, _filename, title, _fmt in BAR_PLOT_SPECS:
        if (column in IMAGE_COLUMNS) != image:
            continue
        chart = _bar_chart(metrics_df, column, title, model_order)
        if chart:
            charts.append(chart)
    if not image:
        histogram = _histogram_chart(area_df, model_order)
        if histogram:
            charts.append(histogram)
    return charts


def _report_info(run_root: Path, run_name: str, is_tissue: bool) -> dict:
    info = {"name": run_name, "type": "Spatial Profiling" if is_tissue else "Cell Screening"}
    if run_root is None:
        return info
    params_path = Path(run_root) / "RunParameters.json"
    panel_path = Path(run_root) / "Panel.json"
    params = json.loads(params_path.read_text()) if params_path.is_file() else {}
    panel = json.loads(panel_path.read_text()) if panel_path.is_file() else {}
    operator = str(params.get("OperatorName") or "").strip()
    info.update({
        "description": params.get("RunDescription") or None,
        "instrument_name": params.get("InstrumentName") or None,
        "instrument_type": params.get("InstrumentType") or None,
        "side": params.get("Side") or None,
        "date": params.get("Date") or None,
        "operator": operator or None,
        "kit_type": params.get("KitType") or None,
        "panel_name": panel.get("Name") or None,
        "run_folder": params.get("RunFolderName") or Path(run_root).name,
    })
    return info


def _overview_metrics(ranking: pd.DataFrame, best: list) -> dict:
    has_transcripts = TRANSCRIPT_METRIC in ranking.columns
    if len(best) != 1:
        return {"cells": "", "area": "", "nucleus": "", "nuclei_outside": "", "transcripts": "",
                "has_transcripts": has_transcripts}
    row = ranking.loc[ranking["model"] == best[0]].iloc[0]
    transcripts = _finite(row[TRANSCRIPT_METRIC]) if has_transcripts else None
    return {
        "cells": RANKED_SUMMARY_COLUMNS["num_cells"](row["num_cells"]),
        "area": f"{row['mean_cell_area_um2']:,.1f}",
        "nucleus": f"{row['frac_cells_with_nucleus'] * PERCENT_SCALE:.1f}%",
        "nuclei_outside": f"{row['frac_nuclei_outside_cells'] * PERCENT_SCALE:.1f}%",
        "transcripts": f"{transcripts * PERCENT_SCALE:.1f}%" if transcripts is not None else "",
        "has_transcripts": has_transcripts,
    }


def generate_html_report(run_dir: Path, run_name: str, crop_note: str = None, well_by_tile: dict = None,
                         well_cell_types: dict = None, run_root: Path = None, is_tissue: bool = False) -> Path:
    """Write outputs/<run_name>/{runName}-segmentation-model-evaluation.html.

    Run Overview lists the suggested model per well or tissue section. Section details keeps each group's
    suggestion, ranking, region views and Plotly charts. Per-tile outputs are not in the report: they go to
    <run_name>_per_tile_outputs.zip (write_per_tile_zip). Matplotlib PNGs stay on disk.
    """
    del well_by_tile  # group membership is already encoded in the well folder names
    global _REPORT_IS_TISSUE
    _REPORT_IS_TISSUE = bool(is_tissue)
    well_cell_types = well_cell_types or {}
    well_labels, section_names = read_manifest_names(run_root) if run_root is not None else ({}, {})
    wells_root = run_dir / WELLS_DIR_NAME
    groups = []
    well_dirs = sorted(path for path in wells_root.iterdir() if path.is_dir()) if wells_root.is_dir() else []
    # One color per model row across every plot of the report: register the models of all groups together.
    all_labels = set()
    for well_dir in well_dirs:
        if (well_dir / "model_ranking.csv").exists():
            all_labels.update(pd.read_csv(well_dir / "model_ranking.csv", usecols=["model"])["model"].astype(str))
    set_model_colors(all_labels)
    for well_dir in well_dirs:
        well = well_dir.name.removeprefix("Well")
        ranking_path = well_dir / "model_ranking.csv"
        if not ranking_path.exists():
            continue
        ranking = pd.read_csv(ranking_path)
        metrics_path = well_dir / "well_tiles_metrics.csv"
        metrics_df = pd.read_csv(metrics_path) if metrics_path.exists() else None
        area_path = well_dir / "well_tiles_areas.csv"
        area_df = pd.read_csv(area_path) if area_path.exists() else None
        tile_names = sorted(metrics_df["tile"].unique()) if metrics_df is not None and "tile" in metrics_df.columns else []
        cell_type = _cell_type_text(well_cell_types, well_of_group(well))
        best = _best_models(ranking)
        unit = _unit(well)
        phrase = _plain_group_name(well)
        region_html, region_block_id, _region_models = _region_views_html(well, well_dir, ranking)
        model_order = list(ranking["model"])
        notes = [_plain_note(RANK_NOTE)] + _metric_notes(is_tissue) + _model_notes(ranking, is_tissue) + [_MANIFEST_NOTE_TISSUE if is_tissue else _MANIFEST_NOTE]
        if TRANSCRIPT_METRIC in ranking.columns:
            notes.append(_plain_note(TRANSCRIPT_RANK_NOTE))
        image = None
        if IMAGE_RANK in ranking.columns:
            image = {
                "notes": [_plain_note(IMAGE_RANK_NOTE)] + _image_metric_notes(),
                "ranking": _ranking_payload(ranking.sort_values([IMAGE_RANK, IMAGE_RANK_SUM, "model"], kind="stable"),
                                            IMAGE_TABLE_COLUMNS),
                "charts": _group_charts(metrics_df, None, ranking, model_order, image=True),
            }
        metrics = _overview_metrics(ranking, best)
        groups.append({
            "id": _group_dom_id(well),
            "well": well_of_group(well),
            "section": _section_number(well),
            "title": group_title(well),
            "heading": phrase[:1].upper() + phrase[1:],
            "manifest_name": _other_if_default(section_names.get(_section_number(well), "") if SECTION_SEP in well else well_labels.get(well_of_group(well), "")),
            "cell_type": cell_type,
            "n_tiles": len(tile_names),
            "suggested_html": ", ".join(_model_cell_html(model) for model in best),
            "best": [str(model) for model in best],
            "tied": len(best) > 1,
            "scope": _scope_text(unit),
            "suggestion": _suggestion_payload(well, ranking, len(tile_names), cell_type),
            "notes": notes,
            "ranking": _ranking_payload(ranking),
            "image": image,
            "region_html": region_html,
            "region_id": region_block_id,
            "charts": _group_charts(metrics_df, area_df, ranking, model_order, image=False),
            **metrics,
        })

    unit = "section" if groups and all(SECTION_SEP in path.name.removeprefix("Well") for path in well_dirs if (path / "model_ranking.csv").exists()) else "well"
    if (groups and all(group.get("section") is not None for group in groups)) or is_tissue:
        unit = "section"
    tissue_map = load_tissue_map(Path(run_root), groups) if run_root is not None and unit == "section" else None
    # The layout card shows the section map when there is one, else the wells of the flow cell.
    flowcell = _flowcell_payload(run_root, groups, well_cell_types) if run_root is not None and not tissue_map else None
    distinct = {tuple(sorted(group["best"])) for group in groups}
    for group in groups:
        group.pop("best", None)
    if len(groups) > 1 and len(distinct) > 1:
        agreement = f"The suggested model differs between {unit}s, so these {unit}s need different models."
    elif len(groups) > 1:
        agreement = f"All {unit}s share the same suggested model."
    else:
        agreement = ""
    payload = {
        "info": _report_info(run_root, run_name, is_tissue or unit == "section"),
        "unit": unit,
        "crop_note": crop_note,
        "agreement": agreement,
        "groups": groups,
        "tissue_map": tissue_map,
        "flowcell": flowcell,
        "model_colors": {display_model_label(label): _style_hex(label) for label in sorted(all_labels, key=label_order_key)},
    }
    report_path = run_dir / report_filename(run_name)
    write_html_report(report_path, payload)
    return report_path

# ---------------------------------------------------------------------------
# Stability mode (--stability): how many tiles does the ranking need? The per-tile metrics of a finished run are
# re-ranked on random subsets of its tiles and compared with the ranking of all tiles. No models or GPU are needed.
# ---------------------------------------------------------------------------

STABILITY_DIR_NAME = "stability"
STABILITY_TOP_N = 6  # the ranking depth the default tile count is judged on
STABILITY_MIN_SHARED = 5  # of those models, at least this many must also be in the full ranking's top STABILITY_TOP_N
STABILITY_RUN_STEP = 5  # run-level subset sizes: all tiles, then every 5 fewer


def load_group_tiles(run_dir: Path) -> dict:
    """{group: per-tile metrics table} from the wells/*/well_tiles_metrics.csv files a run already wrote."""
    groups = {}
    for metrics_csv in sorted((run_dir / WELLS_DIR_NAME).glob("Well*/well_tiles_metrics.csv")):
        frame = pd.read_csv(metrics_csv, keep_default_na=False)
        for col in IMAGE_COLUMNS + TRANSCRIPT_COLUMNS:
            if col in frame.columns:
                frame[col] = pd.to_numeric(frame[col], errors="coerce")
        coerce_pool_columns(frame)
        groups[str(frame["well"].iloc[0])] = frame
    if not groups:
        raise RuntimeError(f"No wells/*/well_tiles_metrics.csv under {run_dir}: run the evaluation first.")
    return groups


def _top_models(ranking: pd.DataFrame, count: int) -> set:
    """The `count` best models (ties broken by model name, so the choice is deterministic)."""
    return set(ranking.sort_values(["rank_sum", "model"]).head(count)["model"])


def compare_rankings(subset: pd.DataFrame, full: pd.DataFrame) -> dict:
    """How a subset ranking agrees with the ranking of all tiles."""
    full_best = set(full.loc[full["overall_rank"] == full["overall_rank"].min(), "model"])
    subset_best = set(subset.loc[subset["overall_rank"] == subset["overall_rank"].min(), "model"])
    full_top3 = _top_models(full, 3)
    top_shared = len(_top_models(subset, STABILITY_TOP_N) & _top_models(full, STABILITY_TOP_N))
    spearman = full.set_index("model")["overall_rank"].corr(
        subset.set_index("model")["overall_rank"], method="spearman")
    return {
        "top1_same": float(subset_best == full_best),  # same winner(s) as with all tiles
        "top1_in_full_top3": float(subset_best <= full_top3),  # winner(s) still among the full run's best 3
        "top3_overlap": len(_top_models(subset, 3) & full_top3) / 3,
        "top6_overlap": top_shared / STABILITY_TOP_N,  # share of the full run's best six that the subset's best six hold
        "top6_ok": float(top_shared >= STABILITY_MIN_SHARED),  # no drastic change: at most one of the six replaced
        "spearman": spearman,
    }


def _summarize_draws(rows: list, keys: dict) -> dict:
    frame = pd.DataFrame(rows)
    return {**keys, "draws": len(frame), "tiles_in_group": frame["tiles_in_group"].mean(),
            **{col: frame[col].mean() for col in ("top1_same", "top1_in_full_top3", "top3_overlap", "top6_overlap", "top6_ok", "spearman")}}


def sweet_spot(summary: pd.DataFrame, metric: str, threshold: float):
    """Smallest subset size from which `metric` stays >= threshold at every larger size (None if never reached)."""
    spot = None
    for _, row in summary.sort_values("size", ascending=False).iterrows():
        if row[metric] + 1e-9 < threshold:
            break
        spot = int(row["size"])
    return spot


def run_stability(run_root: Path, output_dir: Path, draws: int = 100, threshold: float = 0.9, seed: int = 0):
    ctx = detect_run_context(run_root)
    run_dir = output_dir / ctx.run_name
    groups = load_group_tiles(run_dir)
    rng = np.random.default_rng(seed)
    stability_dir = run_dir / STABILITY_DIR_NAME
    stability_dir.mkdir(parents=True, exist_ok=True)

    full = {group: rank_group(frame, ctx.is_tissue)[0] for group, frame in groups.items()}
    tiles_of = {group: sorted(frame["tile"].unique()) for group, frame in groups.items()}
    all_tiles = sorted(t for tiles in tiles_of.values() for t in tiles)
    group_of = {t: group for group, tiles in tiles_of.items() for t in tiles}
    print(f"Stability of {ctx.run_name}: {len(all_tiles)} tile(s) in {len(groups)} group(s), {draws} random draw(s) "
          f"per subset size, seed {seed}.")

    # Within a group: k of the group's own n tiles (what a user with a few tiles of one section would have).
    group_rows = []
    for group, frame in groups.items():
        tiles = tiles_of[group]
        for size in range(len(tiles), 0, -1):
            rows = []
            for _ in range(1 if size == len(tiles) else draws):
                sample = rng.choice(tiles, size=size, replace=False)
                # Only the whole group drops the worst-PPV tile; a subset of it never does.
                subset = rank_group(frame[frame["tile"].isin(sample)], ctx.is_tissue,
                                    full_group=None if size == len(tiles) else False)[0]
                rows.append({**compare_rankings(subset, full[group]), "tiles_in_group": size})
            group_rows.append(_summarize_draws(rows, {"group": group, "size": size,
                                                      "fraction": size / len(tiles), "n_tiles": len(tiles)}))
    group_summary = pd.DataFrame(group_rows)

    # Whole run: K tiles drawn at random from all tiles, every group then ranked on the tiles it received.
    run_sizes = sorted({len(all_tiles), *range(len(all_tiles), 0, -STABILITY_RUN_STEP)}, reverse=True)
    run_rows = {group: {size: [] for size in run_sizes} for group in groups}
    examples = {}
    for size in run_sizes:
        for draw in range(1 if size == len(all_tiles) else draws):
            sample = set(rng.choice(all_tiles, size=size, replace=False))
            for group, frame in groups.items():
                chosen = frame[frame["tile"].isin(sample)]
                if chosen.empty:
                    continue
                subset = rank_group(chosen, ctx.is_tissue,
                                    full_group=None if chosen["tile"].nunique() == len(tiles_of[group]) else False)[0]
                run_rows[group][size].append({**compare_rankings(subset, full[group]),
                                              "tiles_in_group": chosen["tile"].nunique()})
                if draw == 0:
                    examples[(size, group)] = (subset, sorted(chosen["tile"].unique()))
    run_summary = pd.DataFrame([
        _summarize_draws(rows, {"group": group, "size": size, "fraction": size / len(all_tiles),
                                "n_tiles": len(all_tiles)})
        for group, by_size in run_rows.items() for size, rows in by_size.items() if rows])

    group_summary.to_csv(stability_dir / "stability_within_group.csv", index=False)
    run_summary.to_csv(stability_dir / "stability_whole_run.csv", index=False)
    for (size, group), (ranking, tiles) in examples.items():
        example_dir = stability_dir / "example_subsets" / f"{size}_tiles"
        example_dir.mkdir(parents=True, exist_ok=True)
        ranking.to_csv(example_dir / f"Well{group}_model_ranking.csv", index=False)
        (example_dir / f"Well{group}_tiles.txt").write_text("\n".join(tiles) + "\n")

    spots = []
    for group in groups:
        within = group_summary[group_summary["group"] == group]
        whole = run_summary[run_summary["group"] == group]
        spots.append({
            "group": group, "tiles": len(tiles_of[group]),
            "top1_within": sweet_spot(within, "top1_same", threshold),
            "top3_within": sweet_spot(within, "top3_overlap", threshold),
            "top1_whole_run": sweet_spot(whole, "top1_same", threshold),
            "top3_whole_run": sweet_spot(whole, "top3_overlap", threshold),
            "top6_within": sweet_spot(within, "top6_ok", threshold),
            "top6_whole_run": sweet_spot(whole, "top6_ok", threshold),
        })
        print(f"{group_title(group)} ({len(tiles_of[group])} tiles): smallest stable subset (>= {threshold:.0%}) "
              f"within the group: top-1 {spots[-1]['top1_within']}, top-3 {spots[-1]['top3_within']} tiles; "
              f"drawn from the whole run: top-1 {spots[-1]['top1_whole_run']}, top-3 {spots[-1]['top3_whole_run']} "
              f"tiles in total; top-{STABILITY_TOP_N} (at most {STABILITY_TOP_N - STABILITY_MIN_SHARED} model replaced) "
              f"within the group: {spots[-1]['top6_within']} tiles.")
    spots = pd.DataFrame(spots)
    reached = spots["top6_within"].dropna()
    if len(reached):
        print(f"Default tiles per {'section' if ctx.is_tissue else 'well'} for a stable top {STABILITY_TOP_N}: "
              f"median {reached.median():.0f}, 90th percentile {reached.quantile(0.9):.0f}, largest {reached.max():.0f} "
              f"({len(reached)} of {len(spots)} groups reached {threshold:.0%}).")
    spots.to_csv(stability_dir / "sweet_spots.csv", index=False)

    plots = {
        "within": _plot_stability(group_summary, groups, threshold, "Tiles used from the group",
                                  stability_dir / "stability_within_group.png"),
        "whole": _plot_stability(run_summary, groups, threshold, "Tiles drawn from the whole run",
                                 stability_dir / "stability_whole_run.png"),
    }
    report_path = stability_dir / "stability_report.html"
    report_path.write_text(_stability_html(ctx.run_name, full, group_summary, run_summary, spots, examples,
                                           run_sizes, plots, draws, threshold, seed), encoding="utf-8")
    print(f"Saved stability report: {report_path}")


def _plot_stability(summary: pd.DataFrame, groups: dict, threshold: float, xlabel: str, path: Path) -> Path:
    columns = min(len(groups), 4)
    rows_needed = -(-len(groups) // columns)
    fig, axes = plt.subplots(rows_needed, columns, figsize=(4.2 * columns, 3.6 * rows_needed), sharey=True,
                             squeeze=False)
    for ax in axes.flat[len(groups):]:
        ax.set_visible(False)
    for ax, group in zip(axes.flat, groups):
        rows = summary[summary["group"] == group].sort_values("size")
        for col, label in (("top1_same", "same top model"), ("top1_in_full_top3", "top model in full top 3"),
                           ("top3_overlap", "top-3 overlap"), ("top6_ok", f"top {STABILITY_TOP_N}: at most "
                           f"{STABILITY_TOP_N - STABILITY_MIN_SHARED} model changed")):
            ax.plot(rows["size"], rows[col] * PERCENT_SCALE, marker="o", markersize=3, label=label)
        ax.axhline(threshold * PERCENT_SCALE, color="grey", linestyle="--", linewidth=1)
        ax.set_title(group_title(group), fontsize=10)
        ax.set_xlabel(xlabel, fontsize=9)
        ax.set_ylim(0, 102)
    for ax in axes[:, 0]:
        ax.set_ylabel("Agreement with all tiles (%)")
    axes[0][0].legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def _stability_html(run_name, full, group_summary, run_summary, spots, examples, run_sizes, plots, draws,
                    threshold, seed) -> str:
    def pct(frame, cols):
        frame = frame.copy()
        for col in cols:
            frame[col] = (frame[col] * PERCENT_SCALE).round(0).astype(int).astype(str) + "%"
        return frame

    cols = ["top1_same", "top1_in_full_top3", "top3_overlap", "top6_overlap", "top6_ok"]
    renames = {"size": "tiles", "tiles_in_group": "avg tiles in group", "top1_same": "same top model",
               "top1_in_full_top3": "top model in full top 3", "top3_overlap": "top-3 overlap",
               "top6_overlap": f"top-{STABILITY_TOP_N} overlap",
               "top6_ok": f"draws with at most {STABILITY_TOP_N - STABILITY_MIN_SHARED} of top {STABILITY_TOP_N} changed",
               "spearman": "rank correlation"}

    def table(frame):
        frame = pct(frame, cols).drop(columns=["fraction", "n_tiles"], errors="ignore")
        frame["tiles_in_group"] = frame["tiles_in_group"].round(1)
        frame["spearman"] = frame["spearman"].round(2)
        return frame.rename(columns=renames).to_html(index=False, border=0, classes="t")

    spot_table = spots.fillna("not reached").rename(columns={
        "group": "group", "tiles": "tiles in group", "top1_within": "top-1 stable from (tiles of the group)",
        "top3_within": "top-3 stable from (tiles of the group)",
        "top1_whole_run": "top-1 stable from (tiles in the whole run)",
        "top3_whole_run": "top-3 stable from (tiles in the whole run)",
        "top6_within": f"top-{STABILITY_TOP_N} stable from (tiles of the group)",
        "top6_whole_run": f"top-{STABILITY_TOP_N} stable from (tiles in the whole run)"})
    spot_table["group"] = spot_table["group"].map(group_title)

    example_rows = []
    for size in run_sizes:
        row = {"tiles drawn from the whole run": size}
        for group in full:
            if (size, group) in examples:
                ranking = examples[(size, group)][0]
                best = ranking.loc[ranking["overall_rank"] == ranking["overall_rank"].min(), "model"]
                row[group_title(group)] = ", ".join(best) + f" ({len(examples[(size, group)][1])} tiles)"
            else:
                row[group_title(group)] = "no tile drawn"
        example_rows.append(row)
    full_row = {"tiles drawn from the whole run": "full ranking"}
    for group, ranking in full.items():
        full_row[group_title(group)] = ", ".join(ranking.loc[ranking["overall_rank"] == ranking["overall_rank"].min(), "model"])
    example_table = pd.DataFrame([full_row] + example_rows).to_html(index=False, border=0, classes="t")

    parts = [
        f"<h1>{run_name}: how many tiles does the ranking need?</h1>",
        f"<p>The per-tile results of the full run are re-ranked on random subsets of its tiles ({draws} random draws "
        f"per size, seed {seed}) and compared with the ranking of all tiles. Rankings use the same rank-sum "
        "as the report. <b>Same top model</b>: the subset picks the same best model(s) as all tiles. "
        "<b>Top model in full top 3</b>: its best model is at least one of the best three with all tiles. "
        "<b>Top-3 overlap</b>: share of the full run's best three models that the subset's best three contain. "
        f"A size is called stable when the measure is at least {threshold:.0%} at that size and at every larger one.</p>",
        "<h2>Smallest stable number of tiles</h2>", spot_table.to_html(index=False, border=0, classes="t"),
        "<h2>Within a group: tiles used from that group</h2>", f'<img src="data:image/png;base64,{_b64_image(plots["within"])}" />',
        "<h2>Whole run: tiles drawn at random from all tiles</h2>",
        "<p>Each section is ranked on the tiles that landed in it, as in the real report.</p>",
        f'<img src="data:image/png;base64,{_b64_image(plots["whole"])}" />',
        "<h2>Top model by subset size (first random draw of each size)</h2>", example_table,
    ]
    for group in full:
        parts.append(f"<details><summary>{group_title(group)}: within-group numbers</summary>"
                     f"{table(group_summary[group_summary['group'] == group].drop(columns='group'))}</details>")
        parts.append(f"<details><summary>{group_title(group)}: whole-run numbers</summary>"
                     f"{table(run_summary[run_summary['group'] == group].drop(columns='group'))}</details>")
    style = ("body{font-family:sans-serif;max-width:1100px;margin:2em auto;padding:0 1em}"
             "table.t{border-collapse:collapse;margin:.6em 0;font-size:13px}"
             "table.t th,table.t td{border:1px solid #ccc;padding:3px 8px;text-align:right}"
             "img{max-width:100%}")
    return f"<!doctype html><html><head><meta charset='utf-8'><title>{run_name} stability</title><style>{style}</style></head><body>{''.join(parts)}</body></html>"


def run_with_auto_resume(args):
    """--auto_resume: run this script again as a child process until every tile of the run has its results."""
    run_root = Path(args.run_dir)
    ctx = detect_run_context(run_root)
    wanted = resolve_tile_names(run_root, ctx, args.tile_names, transcripts=not args.skip_transcripts, wells=args.wells)
    complete = sorted(discover_run_tiles(run_root, ctx, set(wanted)))
    run_dir = Path(args.output_dir) / ctx.run_name

    def unfinished():
        restore_results_zip(run_dir)
        return [t for t in complete if not (run_dir / t / f"{t}_metrics.csv").exists()]

    # The child gets this command line without the tile list and the auto-resume switches.
    child_args, skip_values = [], False
    for token in sys.argv[1:]:
        if token == "--auto_resume":
            continue
        if token in ("--tile_names", "--auto_resume_attempts"):
            skip_values = True
            continue
        if skip_values and not token.startswith("--"):
            continue
        skip_values = False
        child_args.append(token)

    todo = unfinished()
    if not todo:
        print(f"Auto-resume: all {len(complete)} tile(s) of {ctx.run_name} already have results in {run_dir}.")
        return
    restarts = stalled = 0
    while True:
        print(f"Auto-resume: running {len(todo)} of {len(complete)} tile(s) (restart {restarts}).", flush=True)
        code = subprocess.run([sys.executable, "-u", os.path.abspath(__file__), *child_args, "--tile_names", *todo]).returncode
        if code == 0:
            print(f"Auto-resume: finished after {restarts} restart(s).")
            return
        remaining = unfinished()
        stalled = stalled + 1 if len(remaining) >= len(todo) else 0
        restarts += 1
        print(f"Auto-resume: the run exited with code {code}; {len(remaining)} tile(s) left.", flush=True)
        if not remaining or stalled >= 2 or restarts > args.auto_resume_attempts:
            print("Auto-resume: giving up.")
            raise SystemExit(code)
        todo = remaining
        time.sleep(30)


def main():
    parser = argparse.ArgumentParser(
        description="Evaluate cellpose segmentation models (tissue or cell, auto-detected per run) on the given tiles of a run."
    )
    parser.add_argument(
        "--run_dir",
        required=True,
        help="The run folder: contains RunParameters.json, Panel.json, and a Projection/ folder with one "
        "Well<location>/ subfolder per well. Run name, modality, channel count, and each tile's well are "
        "read from RunParameters.json/Panel.json.",
    )
    parser.add_argument(
        "--wells",
        nargs="+",
        default=None,
        help="Well locations to evaluate (e.g. A1 B2, or A1,B2). Applied before tile selection. Default: every "
        "well in the run. With no --tile_names, 8 tiles per selected well / tissue section are used.",
    )
    parser.add_argument(
        "--tile_names",
        nargs="+",
        default=None,
        help="Tile position ids to process (e.g. L1R11C09S1 L1R11C10S1), or one of the keywords "
        "ALL (every tile of the selected wells), RANDOM (one random complete tile per well on cell runs / per "
        "tissue section on tissue runs) or SINGLE_TILE (one random complete tile in total). Each tile's well is "
        "looked up in RunParameters.json, so tiles from different wells can be mixed (they must be in --wells "
        "when that is given). Default: 8 random tiles per well (cell runs) or tissue section (tissue runs), or all "
        "of a group's tiles when it has fewer (--random_seed changes the draw).",
    )
    parser.add_argument(
        "--output_dir",
        default=str(Path(__file__).parent / "outputs"),
        help="Root directory to write run folders into (default: ./outputs).",
    )
    parser.add_argument(
        "--models_dir",
        default=None,
        help="Folder containing the Cellpose model files (overrides CELLPOSE_MODELS_DIR / MODELS_ROOT).",
    )
    parser.add_argument(
        "--random_seed",
        type=int,
        default=None,
        help="Seed for the default tile selection and for --tile_names RANDOM / SINGLE_TILE, so the same tiles are picked on every run (default: the default selection uses seed 0, RANDOM / SINGLE_TILE are unseeded).",
    )
    parser.add_argument(
        "--gpu",
        choices=["auto", "true", "false"],
        default="auto",
        help="Whether to use GPU (auto = use CUDA if available).",
    )
    for field, kind, nchan in CUSTOM_MODEL_FIELDS:
        what = {"custom_cpsam": "Cellpose-SAM", "custom_cp3_3ch": "Cellpose v3 3-channel",
                "custom_cp3_2ch": "Cellpose v3 2-channel"}[field]
        parser.add_argument(
            f"--{field}_path",
            default=None,
            help=f"Optional {what} custom model to compare alongside the built-in models (an extra candidate, not "
            "a replacement). The architecture is detected from the weights and must match.",
        )
        parser.add_argument(
            f"--{field}_name",
            default=None,
            help=f"Label of the {what} custom model in CSVs/ranking/plots (default: its file name). Must be unique.",
        )
        parser.add_argument(
            f"--{field}_diameter",
            type=float,
            default=None,
            help=f"Diameter (pixels) to also evaluate the {what} custom model at, as an extra row next to its "
            "auto-diameter row." + (" Not allowed for Cellpose-SAM models." if kind == "cpsam" else ""),
        )
    parser.add_argument(
        "--models",
        default=None,
        help="Run only these models (comma separated), e.g. BREAST,LUNG,Other,CPSAM. Default: all models. "
        "Custom models, if given, are always included.",
    )
    parser.add_argument(
        "--run_type",
        choices=["cells", "tissue"],
        default=None,
        help="Optional check: stop with an error when this does not match the run's detected type (cell or tissue).",
    )
    parser.add_argument(
        "--diameter_nchan",
        type=int,
        choices=[2, 3],
        default=None,
        help="Apply the --diameter rows of the Other model to this channel version only (default: every channel "
        "version the Other model runs in).",
    )
    parser.add_argument(
        "--crop_mode",
        choices=["full", "crop"],
        default="full",
        help="'full' (default) analyzes the entire tile. 'crop' analyzes only a "
        "--crop_size x --crop_size center crop of each tile, for faster/quicker processing.",
    )
    parser.add_argument(
        "--crop_size",
        type=int,
        default=1024,
        help="Crop size in pixels (square), only used when --crop_mode crop (default: 1024).",
    )
    parser.add_argument(
        "--region_size",
        type=int,
        default=NORMALIZE_REGION_SIZE,
        help=f"Region size in pixels for normalize_image() (default: {NORMALIZE_REGION_SIZE}). Only "
        "changeable together with a custom model; it applies to every model in the run, and only "
        "to cell runs (tissue runs use Cellpose's own normalization).",
    )
    parser.add_argument(
        "--diameter",
        nargs="+",
        default=None,
        metavar="Other,DIAMETER",
        help="Optional Cellpose diameter(s) of the Other model, extra to its pipeline-diameter row (see "
        "--default_cell_diameter). Each value is "
        'Other,DIAMETER, e.g. --diameter "Other,70" "Other,40". Only the Other model is allowed; a custom '
        "model's diameter is set with its own --custom_*_diameter. Each pair adds an extra row labeled e.g. "
        "'Other, diam=70'; the regular auto-diameter rows stay.",
    )
    parser.add_argument(
        "--default_cell_diameter",
        type=float,
        default=PIPELINE_DEFAULT_CELL_DIAMETER,
        help="Cell diameter the Other (general cell) model's regular row runs with (default 75, the pipeline's "
        "default). Cell runs only; tissue runs and every other model run with diameter=None.",
    )
    parser.add_argument(
        "--masks_dir",
        default=None,
        help="Folder with the well masks <WellLayout>/mask_<orientation>.bin.gz cells2stats uses to tell "
        "which pixels of a tile are inside the well (cell runs' image metrics). Default: the copies bundled next to "
        "this script (bin/masks) or the WELL_MASKS_DIR environment variable.",
    )
    parser.add_argument(
        "--staged_tiles_only",
        action="store_true",
        help="The run folder holds only the images of the requested tiles (as the Nextflow pipeline stages an explicit "
        "--tile_names list), so a well counts as full (worst-PPV tile dropped) only when every tile RunParameters.json "
        "lists for it is evaluated.",
    )
    parser.add_argument(
        "--skip_transcripts",
        action="store_true",
        help="Do not read the per-tile transcript parquet files (Cytoprofiling/Instrument/Wells/...): skips the "
        "'on-target transcripts in cell' metric and its ranking criterion. Without this switch the metric is "
        "computed for every tile that has a transcript file.",
    )
    parser.add_argument(
        "--nuclear_outlines",
        action="store_true",
        help="Also draw the nuclear segmentation outlines (cyan) on the segmentation overlays and the "
        "comparison grids. Cell outlines stay white. Off by default.",
    )
    parser.add_argument(
        "--save_overlays",
        action="store_true",
        help="Also write the per-model segmentation overlay TIFFs (<tile>/overlays/). Off by default: they are about "
        "99%% of the output size (roughly 1.5 GB per tile with all models) and nothing else reads them; metrics, "
        "rankings, plots, comparison grids and the report are the same either way.",
    )
    parser.add_argument(
        "--skip_region_views",
        action="store_true",
        help="Do not build the 'top models in a representative region' views of the report. They need one extra "
        "run of the top models on one tile per well/section.",
    )
    parser.add_argument(
        "--skip_tile_views",
        action="store_true",
        help="Do not save the per-tile segmentation window (<tile>/<tile>_window.npz, a few MB) that the report's "
        "per-tile outline / mask / difference toggle is built from; the per-tile detail then shows only the static "
        "comparison picture.",
    )
    parser.add_argument(
        "--view_top_n",
        type=int,
        default=6,
        help="How many of a group's best models the representative-region views show (default: 6).",
    )
    parser.add_argument(
        "--view_crop_size",
        type=int,
        default=768,
        help="Side, in pixels, of the square window of the representative-region views (default: 768).",
    )
    parser.add_argument(
        "--skip_finished_tiles",
        action="store_true",
        help="Do not re-run a requested tile whose <tile>/<tile>_metrics.csv is already in the output folder; "
        "its saved results are used. With every requested tile already done, this only rebuilds the per-group "
        "rankings, plots and report.",
    )
    parser.add_argument(
        "--skip_2ch",
        action="store_true",
        help="3-channel runs normally also run every model's 2-channel (membrane + nucleus) version, as extra "
        "rows tagged (2ch), next to the (3ch) rows in one ranking. This switch turns that off to save time "
        "(it roughly halves the run time). Has no effect on runs that are natively 2-channel.",
    )
    parser.add_argument(
        "--cpsam_only",
        action="store_true",
        help="Add Cellpose-SAM to tiles that already have results in the output folder (or in its "
        "<run>_results.zip): only CPSAM (and the nuclear model) runs, its rows are added to each tile's saved "
        "metrics and segmentation window, and the rankings and report are rebuilt. Tiles without saved results "
        "are skipped.",
    )
    parser.add_argument(
        "--skip_cpsam",
        action="store_true",
        help=f"Cellpose-SAM ({CPSAM_MODEL_FILE}, Cellpose v4) is compared as one extra model whenever its weights file "
        "is in the models folder. It runs in its own Python environment (CPSAM_PYTHON). This switch leaves it out.",
    )
    parser.add_argument(
        "--stability",
        action="store_true",
        help="Instead of segmenting: using the per-tile results already in --output_dir for this run, re-rank the "
        "models on random subsets of the tiles and report how the ranking changes as tiles are removed "
        "(<run>/stability/stability_report.html). Needs no models or GPU; --tile_names is not used.",
    )
    parser.add_argument(
        "--stability_draws",
        type=int,
        default=100,
        help="Random subsets drawn per subset size with --stability (default: 100). --random_seed sets the seed.",
    )
    parser.add_argument(
        "--stability_threshold",
        type=float,
        default=0.9,
        help="Agreement with the all-tile ranking that counts as stable with --stability (default: 0.9).",
    )
    parser.add_argument(
        "--auto_resume",
        action="store_true",
        help="Run the evaluation in a child process and, if it crashes (e.g. a network-drive read error or GPU "
        "out-of-memory), start it again on just the tiles whose results are not on disk yet. Stops after "
        "--auto_resume_attempts crashes, or when two restarts in a row finish no new tile.",
    )
    parser.add_argument(
        "--auto_resume_attempts",
        type=int,
        default=10,
        help="Most restarts with --auto_resume (default: 10).",
    )
    args = parser.parse_args()

    if args.auto_resume:
        run_with_auto_resume(args)
        return
    if args.stability:
        stability_run_dir = Path(args.output_dir) / detect_run_context(Path(args.run_dir)).run_name
        restore_results_zip(stability_run_dir)
        run_stability(Path(args.run_dir), Path(args.output_dir), draws=args.stability_draws,
                      threshold=args.stability_threshold, seed=args.random_seed or 0)
        package_results(stability_run_dir)
        return

    if args.models_dir:
        global MODELS_ROOT
        MODELS_ROOT = Path(args.models_dir)
    global WELL_MASKS_DIR, STAGED_TILES_ONLY
    STAGED_TILES_ONLY = args.staged_tiles_only
    if args.masks_dir:
        WELL_MASKS_DIR = Path(args.masks_dir)
    if args.random_seed is not None:
        random.seed(args.random_seed)
        global DEFAULT_TILE_SEED, USER_SEED
        DEFAULT_TILE_SEED = USER_SEED = args.random_seed

    if args.gpu == "auto":
        gpu = torch.cuda.is_available()
    else:
        gpu = args.gpu == "true"
    print(f"GPU enabled: {gpu}")

    run_evaluation(
        Path(args.run_dir),
        Path(args.output_dir),
        gpu=gpu,
        tile_names=args.tile_names,
        wells=args.wells,
        custom_models=collect_custom_models(vars(args)),
        models_subset=args.models,
        crop_mode=args.crop_mode,
        crop_size=args.crop_size,
        region_size=args.region_size,
        diameters=args.diameter,
        compare_2ch=not args.skip_2ch,
        include_cpsam=not args.skip_cpsam,
        cpsam_only=args.cpsam_only,
        diameter_nchan=args.diameter_nchan,
        run_type=args.run_type,
        nuclear_outlines=args.nuclear_outlines,
        transcripts=not args.skip_transcripts,
        save_overlays=args.save_overlays,
        skip_finished_tiles=args.skip_finished_tiles,
        region_views=not args.skip_region_views,
        save_tile_views=not args.skip_tile_views,
        view_crop_size=args.view_crop_size,
        view_top_n=args.view_top_n,
        default_cell_diameter=args.default_cell_diameter,
    )


if __name__ == "__main__":
    main()
