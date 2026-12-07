# Living manuscript (EML special issue, VSI: AI & CM)

- `main.tex`, `refs.bib`, `main.pdf`: current draft. Gaps the work does not yet fill are printed in red.
- `figures/make_figures.py`: draws every figure from `data/verification/` and `analysis/network_exponents.py`
  (run from the repo root: `python manuscript/figures/make_figures.py`). Requires a LaTeX install (text.usetex).
- Build: `cd manuscript && latexmk -pdf main.tex`.

Rule: the manuscript states only results that have passed the physics review gate (`reviews/`). Each revision of the
draft is itself reviewed before it is merged to `main`.
