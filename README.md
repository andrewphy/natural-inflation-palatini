# Natural Inflation with non-minimal couplings: metric vs. Palatini

Code and data for

> A. F. Suárez Reyes and J. P. Beltrán Almeida, *A general criterion to compare metric
> and Palatini formulations with arbitrary non-minimal couplings: the case of Natural
> Inflation*, [arXiv:2610.28662](https://arxiv.org/abs/2610.28662).

For each non-minimal coupling γ²(φ) the code computes the spectral index n_s and the
tensor-to-scalar ratio r in both formalisms, and draws every figure of Section 4.

| Coupling | γ²(φ), with M_pl = 1 | Figures |
|---|---|---|
| A, cosine | 1 + α [1 + cos(φ/f)] | 1, 2 |
| B, sine | 1 + α sin(φ/f) | 3, 4, 5 |
| C, linear | 1 + α φ | 6, 7, 8 |
| D, quadratic | 1 + α φ² | 9, 10 |
| E, inverse quadratic | 1 + α / φ² | 11, 12 |

## Reproducing the results

Tested with Python 3.14 on Windows 11; package versions are pinned in `requirements.txt`.

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python -m pytest                   # tests, ~10 s
python make_figures.py             # all figures from the stored data, < 1 min
python run_scan.py                 # recompute the data, ~8 min on 12 cores
```

`run_scan.py` overwrites `data/scans/`. For a quick check that leaves the stored data
untouched, use `python run_scan.py --n-f 30 --out quick_scan` (under a minute).
Both scripts accept a selection: `python run_scan.py A D`, `python make_figures.py 2 7b`.

## Contents

```
natinf/couplings.py   γ² and its derivatives; add new couplings here
natinf/model.py       U, K, ε, η, end of inflation, e-folds, (n_s, r)
natinf/config.py      all α values, f ranges and plot limits
run_scan.py           parameter scan  -> data/scans/<coupling>.csv
make_figures.py       figures         -> figures/
data/scans/           columns: alpha, f, formalism, N, ns, r
data/contours/        observational contours
tests/                unit tests and comparison with the original data
```

## Method

The potential is V = Λ⁴[1 + cos(φ/f)], in units M_pl = 1.

1. U = V/γ⁴, K_P = 1/γ² and K_M = (1 + 6γ'²)/γ². ε is evaluated in closed form.
2. The inflationary branch starts at the maximum of U, or at the edge of the field domain
   if there is none. φ_end is the first crossing of ε = 1 from below (Brent's method).
3. φ_* solves N(φ_*) = N for N = 50, 60, 65 (adaptive quadrature and Brent's method,
   tolerance 10⁻¹²).
4. r = 16ε and n_s = 1 − 6ε + 2η at φ_*. By default η comes from centred differences on
   10⁵ points; `run_scan.py --eta analytic` uses the closed form instead.

Points with fewer than N e-folds, or where γ² vanishes before the minimum of V, are omitted.

## Validation

`tests/` checks ε against the expressions printed in the paper, J = K_M/K_P − 1 against
Table 1, the α = 0 limit against the closed-form Natural Inflation result, finite-difference
η against closed-form η, and (n_s, r) against 372 points from the code originally used for
the paper (tolerance 10⁻⁵).

## Figures 7 and 7b

`fig07` shows α > 0 only for f ≥ 50, the range used in the published figure;
`fig07b` shows 3 < f < 80.

## Observational data and third-party material

- `data/contours/planck2018.csv` is an unmodified copy of `PLANCK Data.csv` by **kdemirel**, from
  [kdemirel/Planck-constraints-r-vs-ns-plot](https://github.com/kdemirel/Planck-constraints-r-vs-ns-plot),
  whose README states that it is released under the MIT License. It was digitised there from
  the figure in Planck Collaboration, *Planck 2018 results. X. Constraints on inflation*,
  [arXiv:1807.06211](https://arxiv.org/abs/1807.06211).
- `data/contours/act_inner.csv` and `act_outer.csv` were digitised by hand by A. F. Suárez
  Reyes from the ACT-LB-BK18 contours in E. Calabrese et al. (ACT Collaboration), *The Atacama
  Cosmology Telescope: DR6 Constraints on Extended Cosmological Models*,
  [arXiv:2503.14454](https://arxiv.org/abs/2503.14454), licensed under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  They are approximate and are not an official ACT data product.

If you use these contours, please cite the original collaborations.

## Using the model directly

```python
from natinf import Model

ns, r = Model("A", alpha=0.5, f=10.0, formalism="palatini").observables(N=60)
```

## License

The code is released under the [MIT License](LICENSE). The files in `data/contours/` come from
third parties and keep the terms described above.
