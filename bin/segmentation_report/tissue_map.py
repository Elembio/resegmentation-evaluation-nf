"""Tissue-section map images, using the same run-folder files as the Cells2Stats tissue report.

The base image is the full stitched well (``TissueSegmentation/Well<id>/stitched.tif``). Section
color comes from ``group_mask.tif`` when ``groups.png`` is not in the run folder: the same files
Cells2Stats reads, drawn as a full-width image with a Show sections overlay.
"""

from __future__ import annotations

import base64
import io
from pathlib import Path

# Same hue steps as the Cells2Stats groups image (section 1 red, then around the wheel).
_SECTION_COLORS = (
    "#731919",
    "#647319",
    "#19733A",
    "#194073",
    "#5E1973",
    "#735019",
    "#197373",
    "#731950",
)


def load_tissue_map(run_root: Path, groups: list[dict]) -> dict | None:
    """Stitched well image, section overlay, and numbered markers for each well that has them.

    Returns None when the run folder has no stitched image, thumbnail, or groups image. Marker
    clicks use ``group_id`` so the report can open that section.
    """
    if run_root is None or not groups:
        return None
    try:
        import numpy as np
        from PIL import Image
    except ImportError:
        return None

    by_well: dict[str, list[dict]] = {}
    for group in groups:
        well = group.get("well")
        if well:
            by_well.setdefault(well, []).append(group)

    wells = []
    for well, well_groups in by_well.items():
        rendered = _render_well(run_root, well, well_groups, np, Image)
        if rendered is not None:
            wells.append(rendered)
    if not wells:
        return None
    return {"wells": wells}


def _render_well(run_root: Path, well: str, well_groups: list[dict], np, image_cls) -> dict | None:
    seg = run_root / "TissueSegmentation" / f"Well{well}"
    stitch = _stitched_file(run_root, well)
    mask_path = seg / "group_mask.tif"
    groups_png = seg / "groups.png"
    thumb = _thumbnail_file(run_root, well)

    thumbnail = None
    border = None
    colors: dict[str, str] = {}
    raw_markers: list[dict] = []
    if stitch is not None and mask_path.is_file():
        thumbnail, border, colors, raw_markers = _from_stitch_and_mask(stitch, mask_path, np, image_cls)
    elif groups_png.is_file() or thumb is not None:
        colors, raw_markers = _section_appearance(run_root, well, np, image_cls)
        thumbnail = _data_uri(thumb, image_cls) if thumb is not None else None
        border = _data_uri(groups_png, image_cls) if groups_png.is_file() else None
    if thumbnail is None and border is None:
        return None

    group_by_section = {}
    for group in well_groups:
        if group.get("section") is not None:
            group_by_section[int(group["section"])] = group
    legend = []
    placed = []
    for marker in raw_markers:
        group = group_by_section.get(int(marker["section"]))
        if group is None:
            continue
        color = colors.get(str(marker["section"]), _section_color(int(marker["section"])))
        placed.append({
            "section": int(marker["section"]),
            "x": marker["x"],
            "y": marker["y"],
            "color": color,
            "group_id": group["id"],
            "label": group.get("title") or f"Section {marker['section']}",
        })
        legend.append({"label": group.get("title") or f"Section {marker['section']}", "color": color})
    return {
        "well": well,
        "thumbnail": thumbnail,
        "border": border,
        "markers": placed,
        "legend": legend,
    }


def _from_stitch_and_mask(stitch_path: Path, mask_path: Path, np, image_cls):
    """Full-width grayscale stitch plus a color wash of each section, aligned to the same pixels."""
    stitch = np.asarray(image_cls.open(stitch_path))
    if stitch.ndim == 3:
        stitch = stitch[..., 0]
    mask = np.asarray(image_cls.open(mask_path))
    if mask.ndim == 3:
        mask = mask[..., 0]
    height, width = stitch.shape[:2]
    mask_img = image_cls.fromarray(mask.astype(np.int32), mode="I")
    mask = np.asarray(mask_img.resize((width, height), image_cls.Resampling.NEAREST))
    gray = _stretch(stitch, np)
    rgb = np.stack([gray, gray, gray], axis=-1)
    tinted = rgb.astype(np.float32)
    norm = gray.astype(np.float32) / 255.0
    colors = {}
    markers = []
    for section_id in sorted(int(value) for value in np.unique(mask) if int(value) > 0):
        selected = mask == section_id
        if not np.any(selected):
            continue
        color = _section_color(section_id)
        colors[str(section_id)] = color
        red, green, blue = _hex_rgb(color)
        tone = np.array([red, green, blue], dtype=np.float32)
        level = norm[selected][:, None]
        tinted[selected] = tone * (1.0 - level) + 255.0 * level
        ys, xs = np.nonzero(selected)
        markers.append({
            "section": section_id,
            "x": round(100.0 * float(xs.mean()) / width, 2),
            "y": round(100.0 * float(ys.mean()) / height, 2),
        })
    return _png_uri(rgb, image_cls), _png_uri(tinted.astype(np.uint8), image_cls), colors, markers


def _stretch(image, np):
    values = image.astype(np.float32)
    nonzero = values[values > 0]
    sample = nonzero if nonzero.size else values.ravel()
    low, high = np.percentile(sample, [1.0, 99.5])
    if high <= low:
        high = low + 1.0
    scaled = np.clip((values - low) / (high - low), 0.0, 1.0)
    return (scaled * 255.0).astype(np.uint8)


def _section_color(section_id: int) -> str:
    return _SECTION_COLORS[(max(section_id, 1) - 1) % len(_SECTION_COLORS)]


def _hex_rgb(value: str) -> tuple[int, int, int]:
    text = value.lstrip("#")
    return tuple(int(text[index:index + 2], 16) for index in (0, 2, 4))


def _stitched_file(run_root: Path, well: str) -> Path | None:
    folder = run_root / "TissueSegmentation" / f"Well{well}"
    for name in ("stitched.tif", "stitched.tiff", "stitched.png"):
        path = folder / name
        if path.is_file():
            return path
    return None


def _png_uri(array, image_cls) -> str:
    buffer = io.BytesIO()
    image_cls.fromarray(array).save(buffer, format="PNG", optimize=True)
    encoded = base64.b64encode(buffer.getvalue()).decode("ascii")
    return f"data:image/png;base64,{encoded}"


def _thumbnail_file(run_root: Path, well: str) -> Path | None:
    candidates = [
        run_root / "Thumbnails" / f"Well{well}_Thumbnail.png",
        run_root / "TissueSegmentation" / f"Well{well}" / "stitched.png",
        run_root / "TissueSegmentation" / f"Well{well}" / "stitched.tif",
        run_root / "TissueSegmentation" / f"Well{well}" / "stitched.tiff",
    ]
    for path in candidates:
        if path.is_file():
            return path
    return None


def _data_uri(path: Path, image_cls) -> str:
    raw = path.read_bytes()
    if path.suffix.lower() in {".tif", ".tiff"}:
        buffer = io.BytesIO()
        with image_cls.open(io.BytesIO(raw)) as image:
            image.convert("RGB").save(buffer, format="PNG")
        raw = buffer.getvalue()
    encoded = base64.b64encode(raw).decode("ascii")
    mime = "image/png" if path.suffix.lower() in {".png", ".tif", ".tiff"} else "image/jpeg"
    if path.suffix.lower() in {".jpg", ".jpeg"}:
        mime = "image/jpeg"
    return f"data:{mime};base64,{encoded}"


def _section_appearance(run_root: Path, well: str, np, image_cls) -> tuple[dict, list]:
    mask_path = run_root / "TissueSegmentation" / f"Well{well}" / "group_mask.tif"
    image_path = run_root / "TissueSegmentation" / f"Well{well}" / "groups.png"
    if not mask_path.is_file() or not image_path.is_file():
        return {}, []
    mask = np.asarray(image_cls.open(mask_path))
    image = np.asarray(image_cls.open(image_path).convert("RGB"))
    height, width = mask.shape[:2]
    if image.shape[0] != height or image.shape[1] < width:
        return {}, []
    tissue = image[:, :width]
    colors = {}
    markers = []
    for section_id in sorted(int(value) for value in np.unique(mask) if int(value) > 0):
        ys, xs = np.nonzero(mask == section_id)
        if len(xs) == 0:
            continue
        pixels = tissue[ys, xs]
        bright = pixels[pixels.max(axis=1) > 30]
        sample = bright if len(bright) else pixels
        values, counts = np.unique(sample.reshape(-1, 3), axis=0, return_counts=True)
        red, green, blue = (int(channel) for channel in values[int(np.argmax(counts))])
        colors[str(section_id)] = f"#{red:02X}{green:02X}{blue:02X}"
        markers.append({
            "section": section_id,
            "x": round(100.0 * float(xs.mean()) / image.shape[1], 2),
            "y": round(100.0 * float(ys.mean()) / image.shape[0], 2),
        })
    return colors, markers
