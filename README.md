# qcataws

Degenerate Perturbation Theory for the Steady States of Dissipative Cat Qubits: A Liouvillian-Gap Approach

This repository accompanies a short manuscript (formatted for *Results in
Physics*, using the `elsarticle` LaTeX class) that extends the steady-state
perturbation theory of Gómez, Castaño-Yepes & Thirumuruganandham (*Results in
Physics* 10, 353, 2018) to the degenerate dark-subspace setting of dissipative
cat qubits, using the Liouvillian spectral gap. All numerical results are
reproducible from the code in `code/`.

## Repository structure

```
qcataws/
├── paper/
│   ├── manuscript.tex        # LaTeX source (elsarticle class, Results in Physics style)
│   └── manuscript.pdf        # Compiled PDF
├── code/
│   ├── cat_qec_final.py      # Core simulation: Liouvillian-gap + mesolve rate extraction
│   ├── make_figures.py       # Generates the two figures from results_final.json
│   └── results_final.json    # Raw numerical output (all rates, both parameter scans)
├── figures/
│   ├── fig1_alpha_scan.png   # Bit-flip/phase-flip scaling vs. alpha^2
│   └── fig2_kappa1_scan.png  # Bit-flip/phase-flip scaling vs. kappa1
└── README.md
```

## Reproduce the results

```bash
pip install qutip --break-system-packages
cd code
python3 cat_qec_final.py      # writes results_final.json, prints the rate table
python3 make_figures.py       # writes fig1_alpha_scan.png, fig2_kappa1_scan.png
```

## Recompile the paper

```bash
cd paper
pdflatex manuscript.tex
pdflatex manuscript.tex   # second pass, resolves citations and cross-references
```

Requires a TeX distribution with `elsarticle.cls` and the
`algorithm`/`algorithmic` packages (on Ubuntu/Debian:
`apt-get install texlive-publishers`).

## Headline results

- Bit-flip rate suppression: `Gamma_x ~ exp(-2.44 * alpha^2)` (naive leading-order theory: `exp(-2*alpha^2)`)
- Phase-flip rate: `Gamma_z -> 2*kappa1*alpha^2` to within 5% for `alpha^2 >~ 2`
- `Gamma_x` scales as `kappa1^1.76` (supralinear — naive theory predicts linear, `kappa1^1`)
- `Gamma_z` scales as `kappa1^0.97` (linear, as expected)

These two quantitative discrepancies from naive theory are independently
corroborated by Dubovitskii (arXiv:2407.17299, second-order analytic
perturbation theory) and Ferrari, Cohen, Savona & Minganti (arXiv:2605.24100,
Liouvillian spectral analysis of bit-flip saturation) — see the manuscript's
Discussion section for details.

## Before you use this for your own work

The `\author`/`\address` fields in `paper/manuscript.tex` contain placeholder
text (`[Author Name]`, etc.) — fill these in with your own details before
submission.
