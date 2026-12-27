# Eigendecomposition and the SVD in q/KDB+

**Read the paper:** [rohanshiloh.github.io/eigen-svd-q](https://rohanshiloh.github.io/eigen-svd-q/) · source: [`index.html`](index.html)

The eigendecomposition and the SVD are one idea. Take the SVD of a centred table of returns, and principal
components, statistical factor models, random-matrix cleaning and the pseudo-inverse all follow, without ever
forming the covariance matrix. Built from a Householder reflection and a Givens rotation, and kept live on a
tickerplant in one small triangle.

rohanshiloh@outlook.com

## Files

| File | What it is |
|---|---|
| `index.html` | The paper |
| `eig.q` | Power iteration, Jacobi, SVD, PCA, pseudo-inverse, Marchenko–Pastur cleaning, streaming PCA (`.eig`), and the lab data (`.lab`) |
| `dump.q` | The tests, PASS or FAIL, the paper's tables, then timings; writes `dumpResults.txt` |
| `real.q` | The noise band and the minimum-variance backtest on real daily returns, 1995 to 2026; writes `realResults.txt` |
| `mirror.py` | `eig.q` in NumPy, checked against LAPACK; needs no q. `python3 mirror.py real` repeats `real.q` |
| `hh.q` | Unchanged from [householder-q](https://github.com/rohanshiloh/householder-q) |
| `givens.q` | Unchanged from [givens-rotation](https://github.com/rohanshiloh/givens-rotation) |

## Run

```sh
cd ~/Code/eigen-svd-q
q dump.q
```

```sh
cd ~/Code/eigen-svd-q
python3 mirror.py
```

## Real returns

`real.q` uses daily portfolio returns from
[Kenneth French's data library](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html).
The files are not in the repo, because his site does not allow them to be redistributed. Download your own copy:

```sh
cd ~/Code/eigen-svd-q && mkdir -p data/raw && cd data/raw && for f in 49_Industry_Portfolios_daily 100_Portfolios_10x10_Daily; do curl -fLO https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/${f}_CSV.zip; done
```

```sh
cd ~/Code/eigen-svd-q
q real.q -s 8
```

If `~/Code/bayes-hmm/data/raw` already holds the files, `real.q` finds them there. The published numbers use the
October 2026 files.

Requires kdb+ 4.0 or later, or KDB-X. Pure q, no libraries.
