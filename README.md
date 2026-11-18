# Gauge Theory Bootstrap (QCD)

<p align="center">
  <img src="theories/qcd/docs/figures/GTBscope.png" alt="Workflow" width="200"/>
</p>


This repository contains the **Gauge Theory Bootstrap** code applied to **QCD**.  
The workflow combines **Mathematica** and **Python**: Mathematica generates numerical kernels, Python runs the optimization, and Mathematica plots the results.

---

## Quickstart

Reproduce the basic GTB_QCD pipeline in three steps:

1. **Generate matrices (Mathematica)**  
   - Open `theories/qcd/GTB_program/gtb_generate_matrices.nb` in Mathematica.  
   - Evaluate the notebook.  
   - Output: matrices and kernels are written into  
     `theories/qcd/GTB_program/data/matrices/`.

2. **Run optimization (Python)**  
   - Open 'theories/qcd/GTB_program/gtb.ipynb' in Jupyter notebook and run 
   - Output: optimization results are saved into  
     `theories/qcd/GTB_program/data/results/` (in `.json` formats).

3. **Plot results (Mathematica)**  
   - Open `theories/qcd/GTB_program/mathematica/gtb_results_plot.nb`.  
   - Evaluate the notebook.  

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
- **Python**   
  - need mosek fusion [MOSEK license](https://www.mosek.com/products/academic-licenses/)   
