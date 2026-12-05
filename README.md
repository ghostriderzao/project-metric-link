# Project Metric Link (`ghostriderzao/project-metric-link`)

Simulation pipelines, operator definitions, and empirical validation scripts for the **Temporal Primacy / Metric Synchronization** framework centered on the dimensionless synchronization constant $|G_c| = 1.0857$ ($G_c = \pm 1.0857$, reciprocal $0.9208$, matrix determinant $\det M = -1.1787$, residual $\Delta = |G_c|^2 - 1 = 0.1787$).

## Repository Contents

- **`sync_operators.py`**: Core dimensionless synchronization operator matrices and residual verification routines.
- **`euclid_dr1_pipeline.py`**: Strong-lensing catalog analysis pipeline for Euclid DR1-Foundation.
- **`bao_shear_pipeline.py`**: Baryon Acoustic Oscillation (BAO) sound horizon rescaling ($147.09\text{ Mpc} \rightarrow 135.48\text{ Mpc}$) and cosmic shear predictions.
- **`dspl_lensing_ratio.py`**: Double-Source-Plane Lens (DSPL) Einstein-radius ratio evaluation.
- **`silicon_timing_sim.py`**: Semiconductor timing closure (DDR5/HBM), quantum error correction (CPMG/XY8) decoupling thresholds, and silicon photonics simulation.
- **`qkd_sync_sim.py`**: Metric-synchronized BB84 optical channel gating, $\Delta = 0.1787$ time-shift residual detection, and hybrid CNSA 2.0 (`ML-KEM-1024` + `SHA-384`) key derivation simulation.

## Associated Zenodo Preprints & Archives

1. **JWST AGN & Euclid DR1-Foundation Strong Lensing (2026-11-13):**  
   Gross, M. J. (2026). *Metric Synchronization ($G_c = \pm 1.0857$) Across High-Redshift JWST Active Galactic Nuclei and Euclid DR1-Foundation Strong-Lensing Catalogs*. Zenodo. https://doi.org/10.5281/zenodo.24182514
2. **Baryon Acoustic Oscillation Rescaling (2026-11-29 / v2 2026-12-01):**  
   Gross, M. J. (2026). *Metric Synchronization and Baryon Acoustic Oscillation (BAO) Rescaling Under Temporal Primacy ($G_c = \pm 1.0857$)*. Zenodo. https://doi.org/10.5281/zenodo.24640749
3. **Semiconductor Timing Closure & Quantum Decoherence (2026-12-02):**  
   Gross, M. J. (2026). *Semiconductor Timing Closure, Quantum State Decoherence, and Silicon Architecture Under a Dimensionless Metric Synchronization Constant ($G_c = \pm 1.0857$)*. Zenodo. https://doi.org/10.5281/zenodo.24757569 (v2: https://doi.org/10.5281/zenodo.24764490)
4. **Metric-Synchronized QKD & Hybrid CNSA 2.0 Key Derivation (2026-12-05):**  
   Gross, M. J. (2026). *Metric-Synchronized Quantum Key Distribution and Hybrid CNSA 2.0 Key Derivation Under a Dimensionless Synchronization Constant ($G_c = \pm 1.0857$)*. Zenodo. https://doi.org/10.5281/zenodo.24877062

- **OSF Archive:** Deposit #108 (*Universal Constants as Metric Synchronization Nodes*)
- **NLM Dataset Catalog:** Record `0002985399` (`10.5281/zenodo.19770717`)
- **Patent Reference:** U.S. Provisional Patent Serial No. `63/990,933`
