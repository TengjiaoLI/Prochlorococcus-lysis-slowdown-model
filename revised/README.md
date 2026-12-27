# Revision Validation Pipeline

Standalone validation scripts and numerical outputs supporting **Supplementary Figs. S1-S2**, **Table 1**, and **Source Data 3** in the revised manuscript.

## Contents
- run_revision_validation.jl: Multi-threaded Julia (>=1.11) script reproducing all 5 ODE models against ../PSSP7_ZT145.xlsx (30,000-draw convergence, 5x10,000 seed replicates, 30-start bounded optimization via Nelder-Mead + Fminbox(LBFGS), and Ext3A/Ext3B bound sensitivity).
- plot_revision_figures.py: Python script generating Supplementary Figs. S1 and S2.
- Project.toml: Julia package dependencies.
- SourceData3.xlsx: Complete 5-sheet numerical validation workbook.

## Reproducing
Run from the repository root:
1. julia --project=revised -e 'using Pkg; Pkg.instantiate()'
2. julia -t auto --project=revised revised/run_revision_validation.jl
3. python revised/plot_revision_figures.py

