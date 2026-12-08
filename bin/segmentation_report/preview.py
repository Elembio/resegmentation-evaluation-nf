"""Write a sample report so the layout can be reviewed without a segmentation run.

    python3 -m segmentation_report.preview
"""

from __future__ import annotations

import math
from pathlib import Path
from urllib.parse import quote

from segmentation_report.render import report_filename, write

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "preview"


def _svg(body: str, width: int = 640, height: int = 360) -> str:
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">'
        f'<rect width="100%" height="100%" fill="#1c1f24"/>{body}</svg>'
    )
    return "data:image/svg+xml," + quote(svg)


def _panel(model: str, rank: str, color: str) -> str:
    views = {
        "outline": _svg(f'<circle cx="320" cy="180" r="90" fill="none" stroke="{color}" stroke-width="8"/>'),
        "instance": _svg(f'<circle cx="240" cy="160" r="50" fill="{color}"/><circle cx="400" cy="200" r="40" fill="#81CBFF"/>'),
        "flat": _svg('<circle cx="320" cy="180" r="90" fill="#ebebeb"/>'),
        "maskdiff": _svg(f'<circle cx="300" cy="180" r="80" fill="#969696"/><circle cx="360" cy="180" r="50" fill="{color}"/>'),
        "outlinediff": _svg(f'<circle cx="300" cy="180" r="80" fill="none" stroke="#4C78A8" stroke-width="6"/>'
                            f'<circle cx="340" cy="180" r="80" fill="none" stroke="{color}" stroke-width="6"/>'),
    }
    images = "".join(
        f'<img data-view="{view}" alt="{model} {view}" src="{src}" />' for view, src in views.items()
    )
    return (
        f'<figure class="rv-panel" data-model="{model}"><figcaption>'
        f'<span class="rv-rank">{rank}</span> {model}</figcaption>{images}</figure>'
    )


def _region(block_id: str, models: list[tuple[str, str, str]]) -> str:
    radios = "".join(
        f'<label><input type="radio" name="{block_id}" value="{view}"{" checked" if view == "outline" else ""}> {label}</label>'
        for view, label in (
            ("outline", "Outlines"),
            ("instance", "Mask: one colour per cell"),
            ("flat", "Mask: flat foreground"),
            ("maskdiff", "Mask differences vs #1"),
            ("outlinediff", "Outline differences vs #1"),
        )
    )
    panels = "".join(_panel(model, rank, color) for model, rank, color in models)
    return (
        f'<h3>Top models in a representative region</h3>'
        f'<p class="note">Sample window for review. Models are numbered by group rank.</p>'
        f'<div class="rv" id="{block_id}" data-active="outline">'
        f'<div class="rv-toggle">{radios}</div>'
        f'<div class="rv-legend"><span data-view="outline">White lines are the cell outlines of each model.</span></div>'
        f'<div class="rv-grid">{panels}</div></div>'
    )


def _row(model_html: str, cells: str, area: str, nucleus: str, outside: str, transcript: str, rank: int, ranks: list[int]) -> dict:
    texts = [cells, area, nucleus, outside, transcript, str(rank)]
    cells_out = [{"html": model_html}]
    for text, metric_rank in zip(texts, ranks):
        cells_out.append({"text": text, "rank": metric_rank})
    cells_out[-1] = {"text": str(rank)}
    return {"cells": cells_out}


def _group(group_id: str, title: str, heading: str, section: int, model: str, color: str, other: str, other_color: str) -> dict:
    headers = ["Model", "Cells", "Mean cell area (µm²)", "Cells with nucleus (%)", "Nuclei outside cells (%)", "On-target transcripts in cell (%)", "Overall rank"]
    ranking = {
        "headers": headers,
        "rows": [
            _row(f'{model} <span class="ch ch3">3ch</span>', "1,240", "186.4", "91.2%", "4.1%", "78.0%", 1, [1, 2, 1, 1, 2]),
            _row(f'{other} <span class="ch ch3">3ch</span>', "980", "240.2", "88.4%", "6.8%", "81.5%", 2, [2, 1, 2, 2, 1]),
        ],
    }
    centers = [20 + i * 12 for i in range(12)]
    def density(shift):
        return [round(math.exp(-((x - (160 + shift)) ** 2) / 4000), 4) for x in centers]
    return {
        "id": group_id,
        "well": "A1",
        "section": section,
        "title": title,
        "heading": heading,
        "cell_type": "Tumor",
        "manifest_name": "Tumor A",
        "n_tiles": 8,
        "suggested_html": f'{model} <span class="ch ch3">3ch</span>',
        "tied": False,
        "cells": "1,240",
        "area": "186.4",
        "nucleus": "91.2%",
        "nuclei_outside": "4.1%",
        "scope": "Scope: this section only. Models are compared using only the tiles of this section.",
        "suggestion": {
            "heading_html": f'Suggested model for {title}: {model} <span class="ch ch3">3ch</span>',
            "paragraphs": [
                "Assigned cell type: Tumor. It ranked best for this section by the rank-sum method "
                "(summed rank 12; 2 models compared across 8 tiles). Averaged per tile it found 1,240 cells "
                "with a mean area of 186.4 µm², 91.2% of cells containing a nucleus, and 4.1% of nuclei outside any cell."
            ],
        },
        "notes": ["(#n) next to a value is the model's rank for that metric (#1 = best)."],
        "ranking": ranking,
        "image": None,
        "region_html": _region(f"rv-{group_id}", [(model, "#1", color), (other, "#2", other_color)]),
        "region_id": f"rv-{group_id}",
        "charts": [
            {
                "kind": "scatter",
                "title": "Cell Count vs Mean Cell Area (µm²)",
                "note": "Each point is one model. Hover a point to open that model in the representative region.",
                "points": [
                    {"model": model, "x": 1240, "y": 186.4, "rank": 1, "top": True, "ch2": False, "color": color,
                     "cells": "1,240", "area": "186.4", "why": "Compared with the typical model it sits close to the middle of this sample."},
                    {"model": other, "x": 980, "y": 240.2, "rank": 2, "top": False, "ch2": False, "color": other_color,
                     "cells": "980", "area": "240.2", "why": "Fewer, larger cells than the suggested model."},
                ],
            },
            {
                "kind": "bar",
                "title": "Cell Count",
                "ylabel": "Cell Count",
                "models": [model, other],
                "means": [1240, 980],
                "sds": [80, 60],
                "colors": [color, other_color],
                "tiles": [
                    {"model": model, "value": 1180},
                    {"model": model, "value": 1310},
                    {"model": other, "value": 940},
                    {"model": other, "value": 1020},
                ],
            },
            {
                "kind": "hist",
                "title": "Cell Area Distribution (µm²)",
                "note": "Dashed line is the mean and the solid line is the median.",
                "models": [model, other],
                "centers": centers,
                "densities": [density(0), density(40)],
                "means": [186.4, 240.2],
                "medians": [170.0, 230.0],
                "colors": [color, other_color],
                "x_min": centers[0],
                "x_max": centers[-1],
            },
        ],
    }


def main() -> None:
    cyto = "#1E66DC"
    coral = "#EF6B51"
    groups = [
        _group("group-A1-Section1", "A1 · Section 1", "A1 · Section 1", 1, "cyto3", cyto, "nuclei", "#0A7537"),
        _group("group-A1-Section2", "A1 · Section 2", "A1 · Section 2", 2, "nuclei", "#0A7537", "cyto3", cyto),
    ]
    groups[1]["suggested_html"] = 'nuclei <span class="ch ch3">3ch</span>'
    groups[1]["cells"] = "980"
    groups[1]["area"] = "240.2"
    payload = {
        "info": {
            "name": "BAL-4461",
            "type": "Spatial Profiling",
            "description": "Sample report for layout review",
            "instrument_name": "AV240703",
            "instrument_type": "AVITI 24",
            "side": "SideB",
            "date": "2026-10-16T01:24:24.667Z",
            "operator": "Review",
            "kit_type": "KitTypeTissue",
            "panel_name": "ORBIT_CANCERMT",
            "run_folder": "20261015_AV240703_BAL-4461",
        },
        "unit": "section",
        "crop_note": None,
        "agreement": "The suggested model differs between sections, so these sections need different models.",
        "groups": groups,
        "tissue_map": {
            "wells": [{
                "well": "A1",
                "thumbnail": _svg(
                    '<ellipse cx="230" cy="180" rx="120" ry="80" fill="#3d4a3a"/>'
                    '<ellipse cx="420" cy="190" rx="100" ry="70" fill="#4a3d3a"/>'
                ),
                "border": _svg(
                    '<ellipse cx="230" cy="180" rx="120" ry="80" fill="none" stroke="#E45756" stroke-width="6"/>'
                    '<ellipse cx="420" cy="190" rx="100" ry="70" fill="none" stroke="#4C78A8" stroke-width="6"/>'
                ),
                "markers": [
                    {"section": 1, "x": 36, "y": 50, "color": "#E45756", "group_id": "group-A1-Section1", "label": "A1 · Section 1"},
                    {"section": 2, "x": 66, "y": 53, "color": "#4C78A8", "group_id": "group-A1-Section2", "label": "A1 · Section 2"},
                ],
                "legend": [
                    {"label": "A1 · Section 1", "color": "#E45756"},
                    {"label": "A1 · Section 2", "color": "#4C78A8"},
                ],
            }],
        },
    }
    path = OUT / report_filename(payload["info"]["name"])
    write(path, payload)
    print(path)


if __name__ == "__main__":
    main()
