# Weights with Error Bars

**Bayesian Portfolios in q/KDB+**, a companion to [Weights in Motion](https://rohanshiloh.github.io/port-opt-stack/).

*Weights in Motion* takes the expected returns μ and the covariance Σ as known and has OSQP return one set of
weights. Here both are estimated, the uncertainty is carried through to the weights, and every position gets an error bar.

**Read it:** <https://rohanshiloh.github.io/bayes-portfolio/>

## Run it

```
cd ~/Code/bayes-portfolio && q dump.q                   # every lab, checked against bench/expected.csv
cd ~/Code/bayes-portfolio && python3 bayes_check.py     # against PyMC, PyPortfolioOpt, cvxpy, scikit-learn
cd ~/Code/bayes-portfolio && python3 build.py           # redraw index.html from the CSVs q wrote
```

`bayes.q` loads the OSQP shim from `~/Code/port-opt-stack/c/qosqp.so`, built by that repo's `setup.sh`.
Set `QOSQP=/path/to/qosqp` (no extension) to use another. `bayes_check.py --no-q` runs the Python half without q.

## Files

| File | What it is |
|---|---|
| `index.html` | The paper, written by `build.py` from `doc/` and `bench/` |
| `bayes.q` | The library, `.bp` |
| `hdb.q` | Trades in an HDB → daily bars → a returns matrix |
| `dump.q` | Every lab: `bench/*.csv`, `bayesData.txt`, PASS or FAIL against the mirror |
| `mirror.py` | `bayes.q` in NumPy, on the same random stream. Writes `bench/expected.csv` |
| `bayes_check.py` | The cross-checks, through PyKX |
| `qp.q`, `mcmc.q` | From port-opt-stack and mcmc-metropolis-hastings, unchanged |

## Labs

| Lab | Question |
|---|---|
| A1 | How fast do data overrule a prior? |
| A2 | The normal–inverse-Wishart posterior and Bartlett's draws |
| A3 | 1,000 draws, 1,000 solves: a band for every weight |
| B1 | Black–Litterman: the market as prior, two views as data |
| B2 | Plug-in, robust, Michaud and equal weights over 100 worlds |
| B3 | A Student-t likelihood, sampled with `.mc.am` |
| C1 | Ledoit–Wolf as an empirical-Bayes prior |
| C2 | Trade only when the target leaves the band |

https://rohanshiloh.github.io/bayes-portfolio/
