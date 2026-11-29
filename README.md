# Hybrid Agent-Based Crop Allocation and Spatial Refinement under Target-Area Constraints

Private review repository for Paper 1. Version 0.9.2-review (not a public release).

The research package contains frozen numerical inputs, Python source code, archived simulation results, verification scripts, and non-map Figures 3 and 7. The spatial add-on and original source documents are held separately pending reuse and rights confirmation.

## Reproduction

After the research files have been uploaded, install the dependencies listed in `requirements.txt` and run `python verify.py` from the repository root. This replays the historical 400 × 110 trajectory and independently recomputes metrics for 100 archived paired allocations. It is not a full independent rerun of all 2,800 ABM experiments.

Figure 7 compares adjusted connectivity, land suitability, and target-area error across the 100 paired runs. The numerical results are unchanged from the manuscript.

## Release status

Code and data licensing, author metadata, external data reuse rights, and the final reproducibility audit remain subject to confirmation. No DOI or public release has been assigned. See the accompanying release checklist and data attribution document once uploaded.
