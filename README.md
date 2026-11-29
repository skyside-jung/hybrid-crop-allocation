# Hybrid Agent-Based Crop Allocation and Spatial Refinement under Target-Area Constraints

Version 1.0.0 (proposed archival release) — public GitHub review snapshot; publication pending rights and final release checks. Numerical replication package for Paper 1; no Paper 2 API modules or credentials. Includes frozen empirical inputs, readable CSV exports, archived simulation results, scripts, and non-map Figures 3 and 7. Original workbook and income spreadsheets remain in the private archive. The spatial add-on is separately gated pending reuse permission.

## Run (Windows, Python 3.12)
```cmd
py -3.12 -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python verify.py
```
On Linux/macOS use `python3` and `.venv/bin/python`. `verify.py` replays the archived 400 × 110 trajectory using frozen arrays, and independently recomputes metrics of the 100 archived paired allocations. It does not re-extract the original workbook or rerun every experiment.

## Full rerun (use a disposable copy)
From the repository root, with the virtual environment activated:
```text
python reproduction/analyze.py
python reproduction/main_experiment.py
python reproduction/followup.py
python reproduction/confirmation.py
python reproduction/economics_experiment.py
python spatial_extra/spatial_benchmark.py reproduction
python spatial_extra/paired_refinement.py reproduction
python verify.py
```
Scripts overwrite archived outputs. The 2,800 ABM runs include repeated conditions; 100 paired refinement runs are additional. Exploratory runs and MILP calls are separate. Solver/time-limit variation is expected. Spatial MILP is limited to 5 s; local search results are not certified global optima. Historical workbook extraction and raw income audit require the original private sources; not necessary to replay the distributed numerical experiment. The frozen NPZ retains the historical filename `private_inputs.npz` for compatibility. CSV exports are readable copies; model uses the NPZ. Areas in are (100 m²), reported errors in hectares; crop codes and agent IDs one-based. 2025 economic scenarios include crop proxies; see historical audit and scenario table. Exact original distances are not included; connectivity is the actual model input.

## Maps
Only after spatial reuse approval, copy the two GeoPackages from the spatial add-on into the repository root, and its figures into `figures/`. Run `python generate_maps.py` and `python generate_extra_figures.py`. Figure 6 regeneration may differ in layout. Figure 7 can be regenerated independently without geometry: `python generate_figure7.py`. Source parcel IDs are omitted, but geometry is not anonymous.

## Publication
See DATA_LICENSE.md and RELEASE_CHECKLIST.md. Author-owned original code is licensed under MIT and author-owned original research data under CC BY 4.0. External and jointly owned material is excluded from these grants; see DATA_LICENSE.md. DOI and author metadata remain provisional. The checksum manifest covers all tracked files except itself. All 69 listed files matched SHA-256 at commit `668020f47e0a5b7254036041add433adf0252aa1` on 2026-11-29; subsequent documentation edits are reflected in the updated manifest. This integrity check is not an independent simulation rerun. Public GitHub review repository: https://github.com/skyside-jung/hybrid-crop-allocation . No tagged archival release or Zenodo DOI has been assigned. Do not interpret public availability as permission to redistribute third-party material.
