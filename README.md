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
| `mirror.py` | `eig.q` in NumPy, checked against LAPACK; needs no q |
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

Requires kdb+ 4.0 or later, or KDB-X. Pure q, no libraries.
