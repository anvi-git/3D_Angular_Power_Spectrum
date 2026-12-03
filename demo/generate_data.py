#!/usr/bin/env python3
"""Export the small, precomputed data subset used by the static demo."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
from PIL import Image


DEMO_DIR = Path(__file__).resolve().parent
REPO_DIR = DEMO_DIR.parent
DEFAULT_RUN = REPO_DIR / "notebooks/out/runs/run_2026_12_03_121530"
ELL_INDICES = [0, 19, 39, 59, 79, 99]
FIGURES = {
    "heatmap-log.png": ("plots/Sl_plots/heatmaps/heatmap_k_k1_log.png", 1600),
    "heatmap-linear.png": ("plots/Sl_plots/heatmaps/heatmap_k_k1.png", 1600),
    "ell-evolution.png": ("plots/Sl_plots/Sl_diagonal_ell_evolution_normalized.png", 1800),
    "w-kernel.png": ("plots/W/Wz.png", 1200),
}


def parse_parameters(info_path: Path) -> dict[str, float | int]:
    text = info_path.read_text(encoding="utf-8")
    keys = {
        "N": r"number of points for the integration of the integrals of W, N\s*=>\s*(\d+)",
        "n_cheb": r"number of Chebyshev nodes n_cheb\s*=>\s*(\d+)",
        "ell_count": r"number of ℓ values\s*=>\s*(\d+)",
        "Nk": r"number of k points Nk\s*=>\s*(\d+)",
        "Nkp": r"number of kp points Nkp\s*=>\s*(\d+)",
        "Nkpp": r"number of kpp points Nkpp\s*=>\s*(\d+)",
        "xmin": r"minimum comoving distance xmin\s*=>\s*([0-9.eE+-]+)",
        "xmax": r"maximum comoving distance xmax\s*=>\s*([0-9.eE+-]+)",
        "kmin": r"minimum wavenumber kmin\s*=>\s*([0-9.eE+-]+)",
        "kmax": r"maximum wavenumber kmax\s*=>\s*([0-9.eE+-]+)",
    }
    values: dict[str, float | int] = {}
    for key, pattern in keys.items():
        match = re.search(pattern, text)
        if match is None:
            raise ValueError(f"Parametro {key} non trovato in {info_path}")
        raw = match.group(1)
        values[key] = int(raw) if raw.isdigit() else float(raw)
    return values


def rounded(value: float) -> float:
    return float(f"{value:.8g}")


def save_figure(run_dir: Path, filename: str, source: str, max_width: int) -> None:
    source_path = run_dir / source
    if not source_path.is_file():
        raise FileNotFoundError(f"Figura sorgente mancante: {source_path}")
    output_path = DEMO_DIR / "assets" / filename
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with Image.open(source_path) as image:
        image = image.convert("RGB")
        if image.width > max_width:
            height = round(image.height * max_width / image.width)
            image = image.resize((max_width, height), Image.Resampling.LANCZOS)
        image.save(output_path, format="PNG", optimize=True)


def export(run_dir: Path) -> None:
    metadata = parse_parameters(run_dir / "output_info.txt")
    array_path = run_dir / "quantities/Sl/S_lkk_gg.npy"
    values = np.load(array_path, mmap_mode="r")
    expected_shape = (metadata["Nk"], metadata["Nkp"], metadata["ell_count"])
    if values.shape != expected_shape:
        raise ValueError(f"Forma inattesa in {array_path}: {values.shape} (attesa {expected_shape})")

    k_grid = np.geomspace(metadata["kmin"], metadata["kmax"], metadata["Nk"])
    ell = np.linspace(2, 200, metadata["ell_count"])
    heatmaps = []
    for index in ELL_INDICES:
        plane = np.asarray(values[:, :, index])
        maximum = float(np.max(np.abs(plane)))
        heatmaps.append({
            "index": index,
            "ell": rounded(float(ell[index])),
            "max_abs": maximum,
            "values": [[rounded(float(value)) for value in row] for row in plane.T],
        })

    diagonal_evolution = [
        {
            "k_index": index,
            "values": [rounded(float(value)) for value in values[index, index, :]],
        }
        for index in range(metadata["Nk"])
    ]
    document = {
        "metadata": metadata,
        "k_grid": [rounded(float(value)) for value in k_grid],
        "ell": [rounded(float(value)) for value in ell],
        "heatmaps": heatmaps,
        "diagonal_evolution": diagonal_evolution,
    }
    output_dir = DEMO_DIR / "data"
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "slices.json").write_text(
        json.dumps(document, separators=(",", ":"), allow_nan=False) + "\n",
        encoding="utf-8",
    )

    for filename, (source, max_width) in FIGURES.items():
        save_figure(run_dir, filename, source, max_width)

    print(f"Dati demo esportati: {output_dir / 'slices.json'}")
    print(f"Matrice sorgente: {values.shape}, {values.nbytes:,} byte; slice esportate: {len(heatmaps)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, default=DEFAULT_RUN, help="Cartella della run (default: run selezionata nel progetto)")
    args = parser.parse_args()
    export(args.run.expanduser().resolve())


if __name__ == "__main__":
    main()
