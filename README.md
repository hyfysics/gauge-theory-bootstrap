# Gauge Theory Bootstrap (QCD)

<p align="center">
  <img src="theories/qcd/docs/figures/GTBscope.png" alt="Workflow" width="200"/>
</p>


This repository contains the **Gauge Theory Bootstrap** code applied to **QCD**.  
The workflow combines **Mathematica** and **Jupyter Notebook**: Mathematica generates numerical kernels, Jupyter Notebook runs the optimization, and Mathematica plots the results.

---

## Quickstart

Reproduce the basic GTB_QCD pipeline in three steps:

1. **Generate matrices (Mathematica)**  
   - Open `theories/qcd/GTB_program/gtb_generate_matrices.nb` in Mathematica.  
   - Evaluate the notebook.  
   - Output: matrices are written into  
     `theories/qcd/GTB_program/data/matrices/`.

2. **Run optimization (Jupyter notebook)**  
   - Open `theories/qcd/GTB_program/gtb.ipynb` in Jupyter notebook and run 
   - Output: results are saved into  
     `theories/qcd/GTB_program/data/results/` (in `.json` formats).

3. **Plot results (Mathematica)**  
   - Open `theories/qcd/GTB_program/mathematica/gtb_results_plot.nb`.  
   - Evaluate the notebook to plot results.

---

## Repository layout

```text
gauge-theory-bootstrap/
├── README.md
└── theories/
    └── qcd/
        ├── GTB_program/
        │   ├── gtb_generate_matrices.nb
        │   ├── gtb.ipynb
        │   ├── gtb_results_plot.nb
        │   ├── data/
        │   │   ├── matrices/
        │   │   └── results/
        │   └── Phi_compute/
        │
        └── papers/          ← snapshots associated with previous papers
            ├── arxiv-2403.10772/
            └── arxiv-2505.19332/

```

---

## Requirements

- **Mathematica** 
- **Jupyter Notebook**   
  - need Mosek Fusion [MOSEK license](https://www.mosek.com/products/academic-licenses/)   

---

## Note

The gtb.ipynb in GTB_program was translated by Claude (in April 2026) into Jupyter Notebook from earlier human-written Matlab programs. This made possible to use Mosek Fusion for Python for fast numerical runs.
