# Notebook file tree

Paths are relative to the repository root.

```text
.
├── README.md
├── .devcontainer/
├── pdf/
│   └── Report_MPMSSIA_Antonio_Viscusi.pdf
├── pptx/
│   └── Beyond_BLAST.pdf              # Presentation PDF export
├── out/runs/                         # Generated relative to kernel working directory
└── notebooks/
    ├── main_nb.ipynb                 # Main workflow
    ├── main_nb_tree.md
    ├── bb_code/
    │   ├── Project.toml
    │   ├── Manifest.toml
    │   ├── Artifacts.toml
    │   ├── data/background/
    │   │   ├── z.npy
    │   │   ├── chi.npy
    │   │   ├── dNdzs_fullwidth.npz
    │   │   └── pk.npz
    │   └── src/
    │       ├── bb.jl                 # Notebook entry point
    │       ├── config.jl             # Loads input data
    │       ├── paths.jl              # Creates run output directories
    │       └── other Julia modules
```

`main_nb.ipynb` activates the `bb_code` Julia environment, loads `src/bb.jl`, reads the packaged background data, and writes plots and computed arrays to a timestamped run directory.
