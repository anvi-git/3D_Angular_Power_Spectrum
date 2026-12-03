# Beyond-BLAST

This project extends the [BLAST code](https://github.com/sofiachiarenza/blast_paper) to compute the 3D angular power spectrum. Background on the original BLAST work: [Chiarenza et al. (2024)](https://arxiv.org/abs/2410.03632).

## Interactive demo

[Open the live demo](https://anvi-git.github.io/3D_Angular_Power_Spectrum/demo/) to view the precomputed figures. It is a static page and does not require Julia.

## Run the notebook

The workflow is in [`notebooks/main_nb.ipynb`](notebooks/main_nb.ipynb). It uses Julia; the committed manifest was generated with Julia 1.10.11.

From the repository root, install the project dependencies:

```bash
julia --project=notebooks/bb_code -e 'using Pkg; Pkg.instantiate()'
```

Open the notebook with a Julia kernel. Its setup searches upward from the kernel's working directory for the repository, so start Jupyter from the repository or one of its subdirectories.

By default, `reuse = false` computes `W_tilde` from scratch. Setting it to `true` requires `notebooks/bb_code/data/precomputed/W_tilde.npy`. Run outputs are written under `out/runs/` relative to the notebook kernel's working directory.

## Run without local Julia

Use GitHub Codespaces: open the repository on GitHub, choose **Code → Codespaces → Create codespace**, then open `notebooks/main_nb.ipynb`. The Dev Container installs Julia 1.10, instantiates the project, and registers the `Julia (Beyond-BLAST)` notebook kernel. Select that kernel to run the notebook. The initial setup downloads packages and may take several minutes; full calculations can require substantial memory.

## Project files

- `notebooks/bb_code/src/`: Julia implementation; `bb.jl` loads the modules used by the notebook.
- `notebooks/bb_code/data/background/`: packaged input arrays and matter power spectrum.
- `notebooks/bb_code/Project.toml` and `Manifest.toml`: Julia environment and locked package versions.
- `notebooks/main_nb_tree.md`: compact source and data map.

## Documents

- [Beyond-BLAST presentation (PDF export)](pptx/Beyond_BLAST.pdf).
- [Project report (PDF)](pdf/Report_MPMSSIA_Antonio_Viscusi.pdf).
