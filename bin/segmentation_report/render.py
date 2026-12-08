"""Bundle the payload, JS/CSS assets, and template into one offline HTML file."""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path
from typing import Any

_ASSETS = Path(__file__).resolve().parent / "assets"


def report_filename(run_name: str) -> str:
    """{runName}-segmentation-model-evaluation.html, with path separators removed."""
    safe = str(run_name or "run").replace("\\", "-").replace("/", "-").strip() or "run"
    return f"{safe}-segmentation-model-evaluation.html"


def _load_asset(name: str) -> str:
    return (_ASSETS / name).read_text(encoding="utf-8")


def _load_asset_data_uri(name: str, mime: str) -> str:
    raw = (_ASSETS / name).read_bytes()
    return f"data:{mime};base64,{base64.b64encode(raw).decode('ascii')}"


def _payload_to_json(payload: Any) -> str:
    raw = json.dumps(payload, ensure_ascii=False, default=str, allow_nan=False)
    return raw.replace("</", "<\\/")


def render(payload: dict, *, title: str | None = None) -> str:
    template = _load_asset("template.html")
    css = _load_asset("styles.css") + "\n" + _load_asset("extra.css")
    plotly = _load_asset("plotly.min.js")
    app = _load_asset("app.js")
    logo_svg = _load_asset("element-biosciences-logo.svg").strip()
    icon_moon_svg = _load_asset("icon-theme-moon.svg").strip()
    icon_sun = _load_asset_data_uri("icon-theme-sun.png", "image/png")

    info = payload.get("info") or {}
    final_title = title or f"{info.get('name') or 'Run'} — Segmentation Model Evaluation"
    app_js = (
        app.replace("__LOGO_SVG__", json.dumps(logo_svg))
        .replace("__THEME_ICON_MOON_SVG__", json.dumps(icon_moon_svg))
        .replace("__THEME_ICON_SUN__", json.dumps(icon_sun))
    )

    out = template
    out = out.replace("__TITLE__", html.escape(final_title))
    out = out.replace("__STYLE_CSS__", css)
    out = out.replace("__PAYLOAD_JSON__", _payload_to_json(payload))
    out = out.replace("__PLOTLY_JS__", plotly)
    out = out.replace("__APP_JS__", app_js)
    return out


def write(path: str | Path, payload: dict, *, title: str | None = None) -> Path:
    out = render(payload, title=title)
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(out, encoding="utf-8")
    return destination
