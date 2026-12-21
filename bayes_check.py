"""bayes_check.py - the q results against independent libraries. Every line ends PASS or FAIL.

    cd ~/Code/bayes-portfolio && python3 bayes_check.py          q through PyKX (needs a licensed PyKX)
    cd ~/Code/bayes-portfolio && python3 bayes_check.py --no-q   the NumPy mirror in q's place

1. the conjugate posterior       against PyMC: the same prior and 500 days, sampled by NUTS
2. the Black-Litterman posterior against PyPortfolioOpt's BlackLittermanModel
3. OSQP's per-draw weights       against cvxpy with CLARABEL
4. Ledoit-Wolf                   against scikit-learn's
Needs: numpy pymc cvxpy PyPortfolioOpt scikit-learn, and pykx for the q side.
"""
import sys, os
import numpy as np
np.seterr(all="ignore")                                   # macOS Accelerate's matmul warns spuriously
os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ".")
import mirror as m

NOQ = "--no-q" in sys.argv; bad = 0
def line(what, err, tol):
    global bad; ok = bool(err <= tol); bad += not ok
    print(f"{'PASS' if ok else 'FAIL'}  {what:62s} {err:.3g}  (tolerance {tol:g})")

P = np.zeros((2, 10)); P[0, 0], P[0, 1], P[1, 2] = 1, -1, 1; Q = np.array([.02, .05]); conf = np.array([.5, .65])
if NOQ:
    r = m.sim(m.Rng(7), 500); p = m.niw(r, *m.prior()); mn, V = p["m"], m.esig(p); kn, nun = p["k"], p["nu"]
    d = m.push(p, m.std(m.Rng(8), 100, nun, 10)); mus, Sigs, W = d[0], d[1], m.wts(d)
    b = m.bl(252 * V, m.WM, 3., .05, P, Q, conf); blmu, blM = b["mu"], b["M"]; lwS = m.lw(r)[3]
else:
    import pykx as kx
    g = lambda e: np.array(kx.q(e).py(), dtype=float)
    kx.q('system"l bayes.q"'); kx.q(".bp.s:7; R:.bp.sim 500; p:.bp.fit R; o:.bp.open 10; .bp.s:8; D:.bp.draw[p;100]; W:.bp.wts[o;.bp.DEL;D]")
    r, mn, V, mus, Sigs, W, lwS = (g(e) for e in ("R", "p`m", ".bp.esig p", "D`mu", "D`Sig", "W", "(.bp.lw R)`Sig"))
    kn, nun = float(g("p`k")), float(g("p`nu"))
    kx.q("b:.bp.bl[252*.bp.esig p;.bp.WM;.bp.DEL;0.05;(1 -1f,8#0f;0 0 1f,7#0f);0.02 0.05;0.5 0.65]"); blmu, blM = g("b`mu"), g("b`M")
    line("q's returns are the mirror's", np.abs(r - m.sim(m.Rng(7), 500)).max(), 1e-12)

# 1 ---- PyMC has no inverse-Wishart it can sample well, so Sigma = C inv(A A') C' is built from Bartlett's
#        factor of the prior, and the data enter through the ordinary normal likelihood. In percent units.
import pymc as pm, pytensor.tensor as pt
m0, k0, nu0, S0 = m.prior(); R, m0, S0 = 100 * r, 100 * m0, 1e4 * S0; C = np.linalg.cholesky(S0); n = 10
with pm.Model():
    c = pm.ChiSquared("c", nu=nu0 - np.arange(n), shape=n); z = pm.Normal("z", 0, 1, shape=n * (n - 1) // 2)
    A = pt.set_subtensor(pt.diag(pt.sqrt(c))[np.tril_indices(n, -1)], z)
    H = pt.dot(A.T, np.linalg.inv(C))                                             # H'H = inv(Sigma)
    Om = pt.dot(H.T, H); ld = 2 * (pt.sum(pt.log(pt.diag(A))) - np.log(np.diag(C)).sum())
    mu = pm.Flat("mu", shape=n); T = len(R); rb = R.mean(0); SS = (R - rb).T @ (R - rb)
    pm.Potential("prior_mu", .5 * ld - .5 * k0 * pt.dot(mu - m0, pt.dot(Om, mu - m0)))
    pm.Potential("lik", .5 * T * ld - .5 * pt.sum(Om * SS) - .5 * T * pt.dot(mu - rb, pt.dot(Om, mu - rb)))
    pm.Deterministic("Sigma", pt.linalg.matrix_inverse(Om))
    tr = pm.sample(2000, tune=2000, chains=4, random_seed=42, target_accept=.9, progressbar=False)
import arviz as az
pmu = tr.posterior["mu"].values.reshape(-1, n); pS = tr.posterior["Sigma"].values.reshape(-1, n, n)
em = np.array([float(az.ess(tr.posterior["mu"].values[:, :, i])) for i in range(n)])
eS = np.array([float(az.ess(tr.posterior["Sigma"].values[:, :, i, i])) for i in range(n)])
line("posterior mean of mu, in Monte Carlo standard errors (max of 10)", np.abs((pmu.mean(0) - 100 * mn) / (pmu.std(0) / np.sqrt(em))).max(), 4)
line("E[Sigma]'s diagonal, in Monte Carlo standard errors (max)", np.abs((np.einsum("dii->i", pS) / len(pS) - 1e4 * np.diag(V)) / (np.array([pS[:, i, i].std() for i in range(n)]) / np.sqrt(eS))).max(), 4)
line("posterior sd of mu, relative", np.abs(pmu.std(0) / np.sqrt(1e4 * np.diag(V) / kn) - 1).max(), .05)

# 2 ---- PyPortfolioOpt
import pandas as pd
from pypfopt import BlackLittermanModel
nm = m.NAMES; S = pd.DataFrame(252 * V, nm, nm)
om = np.diag((1 - conf) / conf * np.diag(P @ (.05 * 252 * V) @ P.T))
bm = BlackLittermanModel(S, pi=pd.Series(3 * 252 * V @ m.WM, nm), Q=Q, P=P, omega=om, tau=.05)
line("Black-Litterman posterior returns, largest difference", np.abs(bm.bl_returns().values - blmu).max(), 1e-10)
line("Black-Litterman covariance, Sigma + M", np.abs(bm.bl_cov().values - (252 * V + blM)).max(), 1e-10)

# 3 ---- cvxpy
import cvxpy as cp
e = 0.
for mu_, S_, w_ in zip(mus, Sigs, W):
    x = cp.Variable(n); G = np.linalg.cholesky(252 * S_).T
    cp.Problem(cp.Maximize(252 * mu_ @ x - 1.5 * cp.sum_squares(G @ x)), [cp.sum(x) == 1, x >= 0]).solve(solver=cp.CLARABEL)
    e = max(e, np.abs(x.value - w_).max())
line("100 draws' weights, largest difference in any weight", e, 1e-5)

# 4 ---- scikit-learn
from sklearn.covariance import ledoit_wolf
line("Ledoit-Wolf covariance, relative", np.abs(ledoit_wolf(r)[0] / lwS - 1).max(), 1e-9)
print("every line PASS" if not bad else f"{bad} FAILED"); sys.exit(bool(bad))
