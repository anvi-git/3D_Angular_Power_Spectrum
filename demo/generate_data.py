#!/usr/bin/env python3
"""Export the selected original run figures as color web assets."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from PIL import Image


DEMO_DIR = Path(__file__).resolve().parent
REPO_DIR = DEMO_DIR.parent
DEFAULT_RUN = REPO_DIR / "notebooks/out/runs/run_2026_12_03_121530"
FIGURES = [
    {
        "file": "heatmap-log.png",
        "title": "Sℓ heatmap — logarithmic scale",
        "alt": "Original S ell heatmap with logarithmic axes",
        "caption": "Original Sℓ heatmap with logarithmic axes.",
        "source": "plots/Sl_plots/heatmaps/heatmap_k_k1_log.png",
        "max_width": 1600,
    },
    {
        "file": "ell-evolution.png",
        "title": "Diagonal Sℓ evolution",
        "alt": "Original normalized diagonal S ell evolution figure",
        "caption": "Original normalized diagonal Sℓ evolution figure.",
        "source": "plots/Sl_plots/Sl_diagonal_ell_evolution_normalized.png",
        "max_width": 1800,
    },
    {
        "file": "w-kernel.png",
        "title": "W(z) kernel",
        "alt": "Original W of z kernel figure",
        "caption": "Original W(z) kernel figure.",
        "source": "plots/W/Wz.png",
        "max_width": 1200,
    },
]


def save_figure(run_dir: Path, figure: dict[str, str | int]) -> None:
    source_path = run_dir / str(figure["source"])
    if not source_path.is_file():
        raise FileNotFoundError(f"Missing source figure: {source_path}")

    output_path = DEMO_DIR / "assets" / str(figure["file"])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with Image.open(source_path) as source:
        image = source.convert("RGB")
        if image.width > int(figure["max_width"]):
            height = round(image.height * int(figure["max_width"]) / image.width)
            image = image.resize((int(figure["max_width"]), height), Image.Resampling.LANCZOS)
        image.save(output_path, format="PNG", optimize=True)


def export(run_dir: Path) -> None:
    for figure in FIGURES:
        save_figure(run_dir, figure)

    data_dir = DEMO_DIR / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    manifest = [
        {key: value for key, value in figure.items() if key != "source" and key != "max_width"}
        for figure in FIGURES
    ]
    (data_dir / "figures.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Exported {len(FIGURES)} color figures to {DEMO_DIR / 'assets'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, default=DEFAULT_RUN, help="Run directory (default: selected project run)")
    args = parser.parse_args()
    export(args.run.expanduser().resolve())


if __name__ == "__main__":
    main()
