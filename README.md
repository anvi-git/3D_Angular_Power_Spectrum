# Beyond-BLAST

This project extends the [BLAST code](https://github.com/sofiachiarenza/blast_paper) to compute the 3D angular power spectrum. Some of the modules are taken from the original BLAST work: [Chiarenza et al. (2024)](https://arxiv.org/abs/2410.03632).

## What this code does, in theory

The code computes the galaxy-clustering 3D angular power spectrum, $S_\ell(k,k')$, which describes how density modes with radial wavenumbers $k$ and $k'$ correlate at angular multipole $\ell$. It projects the matter power spectrum through spherical Bessel functions and a radial galaxy kernel that accounts for the redshift distribution, galaxy bias, growth of structure, and expansion history. Retaining both $k$ and $k'$, rather than only a projected $C_\ell$, preserves information about radial scales.

## What this code does, in code

The Julia notebook constructs the cosmological distance and wavenumber grids, calculates the redshift-dependent galaxy kernel, and approximates it on Chebyshev nodes using FFT-based coefficients. It precomputes the spherical-Bessel integrals, combines them with the matter power spectrum and numerical integration weights, then assembles $S_\ell(k,k')$. In the selected run this yields $100$ multipoles on a ($150 \times 150$) wavenumber-pair grid, with $32,769$ integration points and $100$ Chebyshev nodes; the results and plots are saved as run outputs.

## Interactive demo

[Open the live demo](https://anvi-git.github.io/3D_Angular_Power_Spectrum/demo/) to view the precomputed figures.

## How to run the notebook

The workflow is in [`notebooks/main_nb.ipynb`](notebooks/main_nb.ipynb), in Julia.

From the repository root, install the project dependencies:

```bash
julia --project=notebooks/bb_code -e 'using Pkg; Pkg.instantiate()'
```

Open the notebook with a Julia kernel. Its setup searches upward from the kernel's working directory for the repository, so start Jupyter from the repository or one of its subdirectories.

By default, `reuse = false` computes `W_tilde` from scratch. Setting it to `true` requires `notebooks/bb_code/data/precomputed/W_tilde.npy`. Run outputs are written under `out/runs/` relative to the notebook kernel's working directory.

## Project files

- `notebooks/bb_code/src/`: Julia implementation; `bb.jl` loads the modules used by the notebook.
- `notebooks/bb_code/data/background/`: packaged input arrays and matter power spectrum.
- `notebooks/bb_code/Project.toml` and `Manifest.toml`: Julia environment and locked package versions.
- `notebooks/main_nb_tree.md`: compact source and data map.

## Project Structure

```mermaid
flowchart TD
    repo["3D_Angular_Power_Spectrum/"]
    repo --> config[".devcontainer/ — Julia and Codespaces setup"]
    repo --> demo["demo/ — static demo with precomputed figures"]
    repo --> notebooks["notebooks/"]
    notebooks --> main["main_nb.ipynb — main Julia workflow"]
    notebooks --> tree["main_nb_tree.md — compact file map"]
    notebooks --> code["bb_code/"]
    code --> env["Project.toml · Manifest.toml · Artifacts.toml"]
    code --> data["data/background/ — cosmological inputs"]
    code --> src["src/ — Julia modules; bb.jl entry point"]
    repo --> pdf["pdf/ — project report"]
    repo --> pptx["pptx/ — presentation PDF"]
```

Run outputs are written under `out/runs/`, relative to the notebook kernel's working directory.

## Documents

- [Beyond-BLAST presentation (PDF export)](pptx/Beyond_BLAST.pdf).
- [Project report (PDF)](pdf/Report_MPMSSIA_Antonio_Viscusi.pdf).
