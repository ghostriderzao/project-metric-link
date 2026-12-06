# Project Metric Link (`ghostriderzao/project-metric-link`)

**Author:** Michael James Gross (`ghostriderzao`)  
**U.S. Provisional Patent:** Serial No. `63/990,933`  
**OSF Archive:** Deposit `#108` (*Universal Constants as Metric Synchronization Nodes*)  
**NLM Dataset Catalog:** Record `0002985399` (`10.5281/zenodo.19770717`)

---

## Core Framework Constants
* **Dimensionless Synchronization Constant:** $G_c = \pm 1.0857$
* **Reciprocal Contraction Factor:** $G_c^{-1} \approx 0.9211$ (discrete LUT approximation: $0.9208$)
* **Frame Determinant:** $|\det M| = G_c^2 \approx 1.1787$
* **Round-Trip Projection Residual:** $\Delta = G_c^2 - 1 \approx 0.1787$

---

## Repository Modules & Linked Zenodo Preprints

| Script | Domain | Linked Zenodo Deposit | Summary of Verification Routine |
| :--- | :--- | :--- | :--- |
| `sync_operators.py` | Core Mathematical Operators | `10.5281/zenodo.24182514` (Concept) | Core matrix operators, determinant invariants ($|\det M| = 1.1787$), and reciprocal scaling transforms. |
| `euclid_dr1_pipeline.py` | High-$z$ AGN & Strong Lensing | `10.5281/zenodo.24182514` (Concept)<br>`10.5281/zenodo.24182515` (v1) | Evaluates $G_c$ scaling ratios across JWST AGN catalogs and Euclid DR1-Foundation strong-lensing systems. |
| `bao_shear_pipeline.py` | Baryon Acoustic Oscillations | `10.5281/zenodo.24640749` (Concept)<br>`10.5281/zenodo.24640750` (v1) | Tests sound-horizon rescaling ($r_d = 147.09 \times 0.9211 \approx 135.48\text{ Mpc}$) and cosmic shear alignment. |
| `dspl_lensing_ratio.py` | Double-Source-Plane Lensing | `10.5281/zenodo.24182514` (Concept) | Computes cosmological lens-plane distance ratios ($\beta$) under $G_c = \pm 1.0857$. |
| `silicon_timing_sim.py` | Semiconductor & QEC Hardware | `10.5281/zenodo.24757569` (Concept)<br>`10.5281/zenodo.24764490` (v2) | Models CMOS clock skew, DDR5 round-trip `DQS` strobe drift ($\Delta = 0.1787$), QEC surface-code CPMG refocusing, and $2.5/\ln(10)$ alignment. |
| `qkd_sync_sim.py` | Mid-Channel QKD & CNSA 2.0 | `10.5281/zenodo.24877062` | Models fiber/free-space optical phase drift ($0.0857\text{ rad}$), time-of-flight gates, and hybrid ML-KEM-1024 / HKDF-SHA384 key derivation. |
| `source_qkd_sim.py` | Source-Side QKD ("Beginning") | Linked to `10.5281/zenodo.24877062` (Dec 2026 Deposit) | Models $G_c^{-1}$ basis launch pre-distortion, decoy-state intensity locking ($\nu/\mu = \Delta = 0.1787$) against PNS attacks, and $\Delta$-bounded QRNG Toeplitz extraction. |

---

## Quick Start
All verification modules require standard Python 3.9+ and `numpy`:

```bash
pip install numpy
python silicon_timing_sim.py
python qkd_sync_sim.py
python source_qkd_sim.py
