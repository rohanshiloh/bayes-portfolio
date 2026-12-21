"""mirror.py - bayes.q in NumPy, function for function, on the same random stream.

Every number in the paper can be produced by either engine:
    python3 mirror.py        writes bench/*.csv and bench/expected.csv
    q dump.q                 writes the same bench/*.csv from q and compares with expected.csv
The two share a generator (Park-Miller, below), so all labs but B3 agree to solver tolerance. B3 runs
.mc.am, which draws from q's own generator, so there the agreement is statistical.
Needs numpy only.
"""
import math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "bench")

# ---------- the shared random stream: x -> 16807 x mod 2^31-1 ------------------
M31, A0, BLK = 2147483647, 16807, 4096
PW = np.empty(BLK, dtype=np.int64); _x = 1
for _i in range(BLK): _x = _x * A0 % M31; PW[_i] = _x
AB = int(PW[-1])

class Rng:
    def __init__(s, seed): s.s = seed
    def u(s, n):
        k = -(-n // BLK); out = np.empty((k, BLK), dtype=np.int64)
        out[0] = s.s * PW % M31
        for i in range(1, k): out[i] = out[i - 1] * AB % M31
        r = out.ravel()[:n]; s.s = int(r[-1]); return r / M31
    def nrm(s, n):
        h = -(-n // 2); u = s.u(h); v = s.u(h); r = np.sqrt(-2 * np.log(u)); t = 2 * np.pi * v
        return np.r_[r * np.cos(t), r * np.sin(t)][:n]
    def chi2(s, n, v):
        h = v // 2; r = -2 * np.log(s.u(n * h)).reshape(n, h).sum(1)
        return r + s.nrm(n) ** 2 if v % 2 else r

# ---------- the known truth ----------------------------------------------------
NAMES = list("ABCDEFGHIJ"); N = 10; YR = 252; DEL = 3.0
LOAD = np.array([[1.10, .6, -.2], [.95, .5, .3], [1.25, -.4, .5], [.80, -.3, -.6], [1.00, .2, .8],
                 [.70, -.7, .1], [1.30, .8, .4], [.90, .1, -.7], [1.05, -.6, -.3], [.75, .3, .2]])
FVOL = np.array([.16, .06, .05]); PREM = np.array([.05, .015, .010])
SVOL = np.array([.18, .20, .26, .15, .22, .16, .30, .17, .24, .14])
CAP = np.array([900, 750, 600, 400, 350, 250, 200, 150, 100, 60.])       # $bn
MU = LOAD @ PREM
SIG = (LOAD * FVOL ** 2) @ LOAD.T + np.diag(SVOL ** 2)
WM = CAP / CAP.sum()

def sim(g, T):
    with np.errstate(all="ignore"): return _sim(g, T)       # macOS Accelerate's matmul warns spuriously
def _sim(g, T):
    f = g.nrm(T * 3).reshape(T, 3); e = g.nrm(T * N).reshape(T, N)
    return MU / YR + (f * FVOL / YR ** .5) @ LOAD.T + e * SVOL / YR ** .5

def sim_t(g, T, v, ix):
    """the same means and covariance on assets ix, with multivariate Student-t shocks"""
    n = len(ix); z = g.nrm(T * n).reshape(T, n); c = g.chi2(T, v)
    L = np.linalg.cholesky(SIG[np.ix_(ix, ix)] / YR)
    return MU[ix] / YR + (z @ L.T) * np.sqrt((v - 2) / c)[:, None]

# ---------- normal-inverse-Wishart ----------------------------------------------
def prior(n=N):
    """6% a year for every name, worth 125 days; 25% vol, correlation 0.3, worth 10 days"""
    C0 = (.25 ** 2 / YR) * (.3 + .7 * np.eye(n)); return np.full(n, .06 / YR), 125, n + 11, 10 * C0

def niw(r, m0, k0, nu0, S0):
    n = len(r); rb = r.mean(0); d = r - rb; e = rb - m0; kn = k0 + n
    return dict(m=(k0 * m0 + n * rb) / kn, k=kn, nu=nu0 + n, S=S0 + d.T @ d + k0 * n / kn * np.outer(e, e), n=n, rb=rb)
def esig(p): return p["S"] / (p["nu"] - 1 - len(p["m"]))
def pred(p, H): return H * p["m"], H * (1 + H / p["k"]) * esig(p)

def std(g, D, nu, n):
    """standard draws: Bartlett's A, kept as inv(A)', and a normal vector for the mean"""
    dg = np.sqrt(np.array([g.chi2(D, nu - i) for i in range(n)]).T); q = n * (n - 1) // 2
    lw = g.nrm(D * q).reshape(D, q); A = np.zeros((D, n, n)); il = np.tril_indices(n, -1)
    A[:, il[0], il[1]] = lw; A[:, range(n), range(n)] = dg
    return np.linalg.inv(A).transpose(0, 2, 1), g.nrm(D * n).reshape(D, n)
def push(p, s):
    Z = np.linalg.cholesky(p["S"]) @ s[0]
    return p["m"] + np.einsum("dij,dj->di", Z, s[1]) / p["k"] ** .5, Z @ Z.transpose(0, 2, 1)

# ---------- the long-only, fully invested QP, solved exactly in batch ------------
def qp(del_, mu, Sig):
    """max w'mu - del/2 w'Sig w, 1'w = 1, w >= 0, by pivoting on which names are held.
    The q side asks OSQP the same question. Every answer is checked against the KKT conditions."""
    mu = np.atleast_2d(mu); D, n = mu.shape; Q = del_ * np.broadcast_to(Sig, (D, n, n))
    act = np.ones((D, n), bool); W = np.zeros((D, n)); todo = np.arange(D)
    best = np.full(D, n + 1); tries = np.full(D, 3)
    for it in range(400):
        a = act[todo]; K = np.zeros((len(todo), n + 1, n + 1))
        K[:, :n, :n] = Q[todo] * (a[:, :, None] & a[:, None, :]); ii = np.arange(n)
        K[:, ii, ii] += ~a; K[:, :n, n] = a; K[:, n, :n] = a
        b = np.c_[mu[todo] * a, np.ones(len(todo))]
        x = np.linalg.solve(K, b[..., None])[..., 0]; w, lam = x[:, :n] * a, x[:, n]
        red = np.einsum("dij,dj->di", Q[todo], w) - mu[todo] + lam[:, None]     # >= 0 on names not held
        bad = (a & (w < -1e-12)) | (~a & (red < -1e-12)); nb = bad.sum(1); ok = nb == 0
        W[todo[ok]] = w[ok]; keep = ~ok
        if not keep.any(): break
        t, bad, nb, a = todo[keep], bad[keep], nb[keep], a[keep]
        imp = nb < best[t]; best[t] = np.where(imp, nb, best[t]); tries[t] = np.where(imp, 3, tries[t] - 1)
        one = np.zeros_like(bad); one[np.arange(len(t)), n - 1 - bad[:, ::-1].argmax(1)] = True
        act[t] = a ^ np.where((tries[t] >= 0)[:, None], bad, one); todo = t
    else: raise RuntimeError("qp: pivoting did not finish")
    return W
def qt(p, x): return np.sort(x, 0)[np.floor(np.atleast_1d(p) * len(x)).astype(int)]
def wts(d, del_=DEL): return qp(del_, YR * d[0], YR * d[1])

# ---------- Black-Litterman ------------------------------------------------------
def bl(Sig, wm, del_, tau, P, Q, conf):
    pi = del_ * Sig @ wm; tS = tau * Sig; A = P @ tS @ P.T; Om = np.diag((1 - conf) / conf * np.diag(A))
    K = tS @ P.T @ np.linalg.inv(A + Om)
    return dict(pi=pi, mu=pi + K @ (Q - P @ pi), M=tS - K @ P @ tS, Om=Om, A=A)

# ---------- Ledoit-Wolf (2004), scaled-identity target ---------------------------
def lw(r):
    n, p = r.shape; X = r - r.mean(0); S = X.T @ X / n; m = np.trace(S) / p
    d2 = ((S - m * np.eye(p)) ** 2).sum(); b2 = (((X * X).sum(1) ** 2).sum() - n * (S ** 2).sum()) / n ** 2
    psi = min(b2, d2) / d2; return psi, m, S, psi * m * np.eye(p) + (1 - psi) * S

# ---------- Student-t likelihood, NIW prior on (mu, covariance) -------------------
def tpost(r, m0, k0, nu0, S0):
    T, n = r.shape; il = np.tril_indices(n); C0 = np.linalg.cholesky(S0); rT = r.T; jac = n + 1. - np.arange(n)
    dgi = [i * (i + 3) // 2 for i in range(n)]
    def lp(th):
        mu = th[:n]; l = th[n:-1]; ldg = l[dgi]; nu = 2 + math.exp(min(th[-1], 50))
        L = np.zeros((n, n)); L[il] = l; L[range(n), range(n)] = np.exp(ldg); Li = np.linalg.inv(L); ld = ldg.sum()
        y = Li @ (rT - mu[:, None]); e = Li @ (mu - m0); Z = Li @ C0
        ll = T * (math.lgamma((nu + n) / 2) - math.lgamma(nu / 2) - n / 2 * math.log(math.pi * (nu - 2)) - ld) \
             - (nu + n) / 2 * np.log(1 + (y * y).sum(0) / (nu - 2)).sum()
        return ll - (nu0 + n + 2) * ld - .5 * k0 * (e @ e) - .5 * (Z * Z).sum() + jac @ ldg - .1 * (nu - 2) + th[-1]
    return lp
def unpack(th, n):
    L = np.zeros((n, n)); L[np.tril_indices(n)] = th[n:-1]; L[range(n), range(n)] = np.exp(np.diag(L))
    return th[:n], L @ L.T, 2 + math.exp(th[-1])
def brw(rg, lp, th, L, n):
    k = len(th); Z = rg.standard_normal((n, k)) @ L.T; lu = np.log(1 - rg.random(n)); cur = lp(th); out = np.empty((n, k)); acc = 0
    for i in range(n):
        p = th + Z[i]; l = lp(p)
        if lu[i] < l - cur: th, cur = p, l; acc += 1
        out[i] = th
    return out, acc / n
def am(rg, lp, th0, sc0, B, nb, n):
    """.mc.am: learn the proposal covariance from the later half of the history, then freeze it"""
    k = len(th0); L = sc0 * np.eye(k); h = np.empty((0, k)); th = th0
    for _ in range(nb):
        o, _a = brw(rg, lp, th, L, B); h = np.r_[h, o]; th = o[-1]
        L = np.linalg.cholesky(1e-10 * np.eye(k) + 2.38 ** 2 / k * np.cov(h[len(h) // 2:].T))
    return brw(rg, lp, th, L, n)
def ess(x):
    n = len(x); x = x - x.mean(); v = x @ x; s = 0.
    for k in range(1, 2000):
        c = x[k:] @ x[:-k] / v
        if c <= 0: break
        s += c
    return n / (1 + 2 * s)

# ---------- holding, rebalancing, cost --------------------------------------------
def hold(w, r):
    G = np.cumprod(1 + r, 0); v = G @ w; return v / np.r_[1, v[:-1]] - 1, w * G[-1] / v[-1]
def sharpe(x): return YR ** .5 * x.mean() / x.std()
def true_sr(w): return w @ MU / math.sqrt(w @ SIG @ w)
NAV = 250e6; ADV = CAP * 1e9 * .002                                          # 0.2% of cap a day
def cost(dw, sd): q = np.abs(dw); return (q * sd * np.sqrt(NAV * q / ADV)).sum()   # fraction of NAV, C = 1

RULES = ["sample", "postmean", "robust", "michaud", "equal"]
def targets(r, s):
    p = niw(r, *prior()); d = push(p, s); X = r - r.mean(0)
    mu = np.array([YR * r.mean(0), YR * p["m"], pred(p, YR)[0]])
    Sg = np.array([YR * X.T @ X / (len(r) - 1), YR * esig(p), pred(p, YR)[1]])
    W = qp(DEL, np.r_[mu, YR * d[0]], np.r_[Sg, YR * d[1]])
    return np.array([W[0], W[1], W[2], W[3:].mean(0), np.full(N, 1 / N)])
def backtest(r, s, win=500, step=21):
    w = None; rets = [[] for _ in RULES]; to = np.zeros(len(RULES)); first = None
    for t in range(win, len(r), step):
        tg = targets(r[t - win:t], s)
        if w is None: first = tg
        else: to += np.abs(tg - w).sum(1)
        out = [hold(tg[i], r[t:t + step]) for i in range(len(RULES))]
        w = np.array([o[1] for o in out]); [rets[i].append(out[i][0]) for i in range(len(RULES))]
    R = [np.concatenate(x) for x in rets]
    return np.array([sharpe(x) for x in R]), to * YR / (len(r) - win), np.array([true_sr(x) for x in first])

POL = ["weekly", "band", "hold"]
def rebal(r, s, win=500, step=5):
    """weekly, trade always / only names whose target left their band / never again"""
    st = [dict(w=None, lo=None, hi=None, ret=[], gr=[], to=0., c=0., n=0) for _ in POL]; path = []
    for t in range(win, len(r), step):
        p = niw(r[t - win:t], *prior()); d = push(p, s)
        W = qp(DEL, np.r_[[YR * p["m"]], YR * d[0]], np.r_[[YR * esig(p)], YR * d[1]]); tg = W[0]
        lo, hi = qt([.05, .95], W[1:]); sd = np.sqrt(np.diag(esig(p)))
        for k, q in enumerate(st):
            if q["w"] is None: nw, c = tg, 0.; q["lo"], q["hi"] = lo, hi
            else:
                w = q["w"]; fl = np.ones(N, bool) if k == 0 else np.zeros(N, bool) if k == 2 else (tg < q["lo"] - 1e-6) | (tg > q["hi"] + 1e-6)
                rest = w[~fl].sum()
                if not fl.any(): nw = w
                elif rest < 1e-9 or tg[fl].sum() > 1: nw = tg; fl = np.ones(N, bool)
                else: nw = np.where(fl, tg, w * (1 - tg[fl].sum()) / rest)
                q["lo"] = np.where(fl, lo, q["lo"]); q["hi"] = np.where(fl, hi, q["hi"])
                c = cost(nw - w, sd); q["to"] += np.abs(nw - w).sum(); q["c"] += c; q["n"] += fl.any()
            o, e = hold(nw, r[t:t + step]); o = o.copy(); o[0] -= c; q["ret"].append(o); q["gr"].append(o + c * (np.arange(len(o)) == 0)); q["w"] = e
            if k == 1: path.append((t, tg, nw, q["lo"], q["hi"]))
    y = (len(r) - win) / YR; nreb = len(range(win, len(r), step)) - 1
    net = [np.concatenate(q["ret"]) for q in st]
    return np.array([[sharpe(x), q["to"] / y, 1e4 * q["c"] / y, q["n"] / nreb, sharpe(np.concatenate(q["gr"]))] for x, q in zip(net, st)]), path

# ---------- output ------------------------------------------------------------------
def csv(name, cols, rows):
    with open(os.path.join(BENCH, name + ".csv"), "w") as f:
        f.write(",".join(cols) + "\n")
        for r in rows: f.write(",".join(x if isinstance(x, str) else repr(float(x)) if isinstance(x, (float, np.floating)) else str(int(x)) for x in r) + "\n")

def main(bdir=None):
    os.makedirs(BENCH, exist_ok=True); E = []
    def put(k, v, tol): E.append((k, float(v) + 0., float(tol)))
    # ---- slow section: two assets, 20% vol, correlation 0.5, weight of the first = 1/2 + gap x slope
    sl = 1 / (2 * DEL * .04 * .5); gs = math.sqrt(.04 / 2); put("s.slope", sl, 1e-9); put("s.gapSd", gs, 1e-9); put("s.wSd", sl * gs, 1e-9)
    put("s.years", .04 / (.1 / sl) ** 2, 1e-6)
    # ---- A1 one asset
    g = Rng(42); sd = .20 / YR ** .5; m0, s0 = .06, .05; mt = .09
    r = mt / YR + sd * g.nrm(25200); days = [0, 1, 5, 21, 63, 126, 252, 504, 1260, 2520, 4032, 5040, 10080, 25200]; rows = []
    for n in days:
        pp = YR ** 2 / s0 ** 2 / YR ** 2; pd = n / (sd * YR) ** 2                     # precisions, annual units
        rb = YR * r[:n].mean() if n else 0.; pm = (pp * m0 + pd * rb) / (pp + pd)
        rows.append((n, rb, pm, (pp + pd) ** -.5, pp / (pp + pd), .2 * math.sqrt(YR / n) if n else float("nan")))
    csv("a1_posterior", ["days", "sample", "postMean", "postSd", "priorWeight", "sampleSe"], rows)
    put("a1.nstar", (sd * YR) ** 2 / s0 ** 2, 1e-6)
    for n in (252, 504, 2520, 25200):
        R = rows[days.index(n)]; put(f"a1.mean{n}", R[2], 1e-9); put(f"a1.sd{n}", R[3], 1e-9); put(f"a1.pw{n}", R[4], 1e-9); put(f"a1.samp{n}", R[1], 1e-9)
    # ---- A2 NIW
    g = Rng(7); r = sim(g, 500); p = niw(r, *prior()); s = std(g, 1000, p["nu"], N); d = push(p, s)
    csv("a0_returns", ["day"] + NAMES, [(i, *x) for i, x in enumerate(r)])
    csv("a2_posterior", ["name", "trueMu", "sample", "postMean", "postSd", "drawMean", "drawSd", "trueVol", "postVol"],
        [(NAMES[i], MU[i], YR * p["rb"][i], YR * p["m"][i], YR * math.sqrt(esig(p)[i, i] / p["k"]), YR * d[0][:, i].mean(), YR * d[0][:, i].std(),
          math.sqrt(SIG[i, i]), math.sqrt(YR * esig(p)[i, i])) for i in range(N)])
    put("a2.kn", p["k"], 0); put("a2.nun", p["nu"], 0)
    put("a2.muA", YR * p["m"][0], 1e-9); put("a2.sampA", YR * p["rb"][0], 1e-9); put("a2.sdA", YR * math.sqrt(esig(p)[0, 0] / p["k"]), 1e-9)
    put("a2.muErrMax", np.abs((d[0].mean(0) - p["m"]) / np.sqrt(np.diag(esig(p)) / p["k"] / 1000)).max(), 1e-6)
    put("a2.sigErrPct", 100 * np.abs(d[1].mean(0) / esig(p) - 1).max(), 1e-6)
    put("a2.relErrMu", np.mean(YR * np.sqrt(np.diag(esig(p)) / p["k"]) / MU), 1e-8)
    vd = np.sqrt(np.array([np.diag(x) for x in d[1]])); put("a2.relErrVol", np.mean(vd.std(0) / vd.mean(0)), 1e-8)
    put("a2.tdf", p["nu"] - N + 1, 0)
    # ---- A3 error bars
    W = wts(d); pt = qp(DEL, YR * p["m"], YR * esig(p))[0]; X = r - r.mean(0); sw = qp(DEL, YR * r.mean(0), YR * X.T @ X / 499)[0]
    tw = qp(DEL, MU, SIG)[0]; lo, hi = qt([.05, .95], W); held = (W > .001).mean(0)
    csv("a3_bands", ["name", "truth", "sample", "postMean", "meanDraw", "lo", "hi", "held"], [(NAMES[i], tw[i], sw[i], pt[i], W[:, i].mean(), lo[i], hi[i], held[i]) for i in range(N)])
    csv("a3_weights", NAMES, W)
    put("a3.names", (W > .001).sum(1).mean(), 2e-2); put("a3.maxHeld", held.max(), 5e-3); put("a3.minHeld", held.min(), 5e-3)
    put("a3.width", (hi - lo).mean(), 1e-3); put("a3.ptNames", (pt > .001).sum(), 0); put("a3.swNames", (sw > .001).sum(), 0)
    put("a3.zeroLo", (lo < .001).sum(), 0); put("a3.always", (held >= .95).sum(), 0)
    put("a3.srTruth", true_sr(tw), 1e-4); put("a3.srSample", true_sr(sw), 1e-4); put("a3.srPost", true_sr(pt), 1e-4); put("a3.srClaim", YR * r.mean(0) @ sw / math.sqrt(YR * sw @ (X.T @ X / 499) @ sw), 1e-4)
    dd = np.abs(W - pt).sum(1) / 2; put("a3.dist", dd.mean(), 1e-3)
    for i in range(N): put(f"a3.held{NAMES[i]}", held[i], 5e-3); put(f"a3.pt{NAMES[i]}", pt[i], 1e-4); put(f"a3.lo{NAMES[i]}", lo[i], 2e-3); put(f"a3.hi{NAMES[i]}", hi[i], 2e-3)
    # which input is to blame: draw only mu, or only Sigma
    Wm = qp(DEL, YR * d[0], YR * esig(p)); Ws = qp(DEL, np.broadcast_to(YR * p["m"], (1000, N)), YR * d[1])
    put("a3.distMu", (np.abs(Wm - pt).sum(1) / 2).mean(), 1e-3); put("a3.distSig", (np.abs(Ws - pt).sum(1) / 2).mean(), 1e-3)
    # the frontier, one per draw, and the truth
    dls = np.array([1.5, 2, 3, 4, 6, 9, 14, 25, 60, 400.]); rows = []
    def fr(tag, mu, S):
        for q in dls: w = qp(q, mu, S)[0]; rows.append((tag, q, math.sqrt(w @ S @ w), w @ mu))
    for j in range(80): fr(str(j), YR * d[0][j], YR * d[1][j])
    fr("truth", MU, SIG); fr("postmean", YR * p["m"], YR * esig(p)); csv("a3_frontier", ["draw", "delta", "vol", "ret"], rows)
    f3 = [x[3] for x in rows if x[1] == 3 and x[0].isdigit()]; put("a3.frLo", min(f3), 1e-4); put("a3.frHi", max(f3), 1e-4)
    # ---- B1 Black-Litterman
    S = YR * esig(p); P = np.zeros((2, N)); P[0, 0], P[0, 1], P[1, 2] = 1, -1, 1; Q = np.array([.02, .05]); conf = np.array([.5, .65]); tau = .05
    b = bl(S, WM, DEL, tau, P, Q, conf); w0 = qp(DEL, b["pi"], S)[0]; wb = qp(DEL, b["mu"], S)[0]; wi = qp(DEL, b["mu"], S + b["M"])[0]
    csv("b1_bl", ["name", "cap", "mkt", "pi", "post", "sample", "wBL", "wSample"], [(NAMES[i], CAP[i], WM[i], b["pi"][i], b["mu"][i], YR * r.mean(0)[i], wb[i], sw[i]) for i in range(N)])
    put("b1.mktErr", np.abs(w0 - WM).max(), 1e-6)
    pv, po = P @ b["pi"], P @ b["mu"]; vp = np.sqrt(np.diag(b["A"])); vo = np.sqrt(np.diag(b["Om"])); vq = np.sqrt(np.diag(P @ b["M"] @ P.T))
    csv("b1_views", ["view", "prior", "priorSd", "stated", "statedSd", "post", "postSd"], [(["AB", "C"][i], pv[i], vp[i], Q[i], vo[i], po[i], vq[i]) for i in range(2)])
    for i, k in enumerate(["AB", "C"]): put(f"b1.prior{k}", pv[i], 1e-9); put(f"b1.post{k}", po[i], 1e-9); put(f"b1.psd{k}", vp[i], 1e-9); put(f"b1.osd{k}", vo[i], 1e-9); put(f"b1.qsd{k}", vq[i], 1e-9)
    for n in "ABCDG": i = NAMES.index(n); put(f"b1.w{n}", wb[i], 1e-4); put(f"b1.m{n}", WM[i], 1e-9); put(f"b1.pi{n}", b["pi"][i], 1e-9); put(f"b1.mu{n}", b["mu"][i], 1e-9)
    put("b1.act", np.abs(wb - WM).sum() / 2, 1e-4); put("b1.actSample", np.abs(sw - WM).sum() / 2, 1e-4); put("b1.names", (wb > .001).sum(), 0)
    put("b1.maxSample", sw.max(), 1e-4); put("b1.withM", np.abs(wi - wb).max(), 1e-4)
    # ---- B2 rules, one window then 100 worlds
    g = Rng(11); s2 = std(g, 200, p["nu"], N); res = []
    for w in range(100): g = Rng(1000 + w); res.append(backtest(sim(g, 752), s2))
    sr = np.array([x[0] for x in res]); to = np.array([x[1] for x in res]); ts = np.array([x[2] for x in res])
    csv("b2_worlds", ["world", "rule", "oos", "turnover", "trueSr"], [(w, RULES[k], sr[w, k], to[w, k], ts[w, k]) for w in range(100) for k in range(5)])
    for k, n in enumerate(RULES):
        put(f"b2.sr.{n}", sr[:, k].mean(), 5e-3); put(f"b2.to.{n}", to[:, k].mean(), 1e-2); put(f"b2.true.{n}", ts[:, k].mean(), 1e-3)
        put(f"b2.one.{n}", sr[0, k], 5e-3); put(f"b2.oneTo.{n}", to[0, k], 1e-2)
        q = sr[:, k] - sr[:, 0]; put(f"b2.d.{n}", q.mean(), 5e-3); put(f"b2.se.{n}", q.std(ddof=1) / 10, 2e-3); put(f"b2.win.{n}", (q > 0).mean(), .03)
        q = ts[:, k] - ts[:, 0]; put(f"b2.dt.{n}", q.mean(), 2e-3); put(f"b2.set.{n}", q.std(ddof=1) / 10, 1e-3)
    put("b2.srsd", sr[:, 0].std(ddof=1), 5e-3); put("b2.oracle", true_sr(tw), 1e-4)
    put("b2.scale", 1 + YR / p["k"], 1e-12)
    chk = qp(DEL * (1 + YR / p["k"]), YR * p["m"], YR * esig(p))[0]; rb = qp(DEL, *pred(p, YR))[0]; put("b2.sameAsDelta", np.abs(chk - rb).max(), 1e-5)
    # ---- B3 fat tails
    g = Rng(5); ix = [0, 1, 2, 3]; R = 100 * sim_t(g, 500, 4, ix); m0, k0, nu0, S0 = prior(4); m0 = 100 * m0; S0 = 1e4 * S0
    csv("b3_returns", [NAMES[i] for i in ix], R)
    pn = niw(R, m0, k0, nu0, S0); lp = tpost(R, m0, k0, nu0, S0); Le = np.linalg.cholesky(esig(pn)); l = Le.copy(); l[range(4), range(4)] = np.log(np.diag(Le))
    th0 = np.r_[pn["m"], l[np.tril_indices(4)], math.log(6.)]; sc = np.r_[np.full(4, .02), np.full(10, .01), .05]
    dr, acc = am(np.random.default_rng(42), lp, th0, sc, 1000, 30, 60000); th = dr[::30]; U = [unpack(x, 4) for x in th]
    nu = np.array([2 + math.exp(min(x, 50)) for x in dr[:, -1]]); mt_, St = np.array([u[0] for u in U]), np.array([u[1] for u in U])
    sn = std(Rng(6), 2000, pn["nu"], 4); dn = push(pn, sn)
    def ann(m, S): return YR * m / 100, YR * S / 1e4
    Wn = qp(DEL, *ann(*dn)); Wt = qp(DEL, *ann(mt_, St)); ptn = qp(DEL, *ann(pn["m"], esig(pn)))[0]; ptt = qp(DEL, *ann(mt_.mean(0), St.mean(0)))[0]
    ln, hn = qt([.05, .95], Wn); lt, ht = qt([.05, .95], Wt)
    trt = qp(DEL, MU[ix], SIG[np.ix_(ix, ix)])[0]
    csv("b3_weights", ["name", "truth", "normal", "nLo", "nHi", "student", "tLo", "tHi", "muN", "muNsd", "muT", "muTsd"],
        [(NAMES[i], trt[i], ptn[i], ln[i], hn[i], ptt[i], lt[i], ht[i], YR * pn["m"][i] / 100, YR * dn[0][:, i].std() / 100, YR * mt_[:, i].mean() / 100, YR * mt_[:, i].std() / 100) for i in range(4)])
    h, e = np.histogram(nu, bins=np.arange(2, 8.01, .1)); csv("b3_nu", ["nu", "density"], [(e[i] + .05, h[i] / len(nu) / .1) for i in range(len(h))])
    q = qt([.05, .5, .95], nu); put("b3.nu05", q[0], .25); put("b3.nu50", q[1], .25); put("b3.nu95", q[2], .5); put("b3.acc", acc, .08); put("b3.ess", ess(nu), 1e4)
    put("b3.essMu", min(ess(dr[:, i]) for i in range(4)), 1e4)
    put("b3.shift", np.abs(ptt - ptn).sum() / 2, .03); put("b3.sdRatio", np.mean(mt_.std(0) / dn[0].std(0)), .05)
    put("b3.volRatio", np.mean(np.sqrt(np.diag(St.mean(0)) / np.diag(esig(pn)))), .05); put("b3.maxabs", np.abs(R).max(), 1e-6)
    put("b3.wN", np.mean(hn - ln), .03); put("b3.wT", np.mean(ht - lt), .03)
    put("b3.dN", np.abs(ptn - trt).sum() / 2, .002); put("b3.dT", np.abs(ptt - trt).sum() / 2, .03)
    # ---- C1 shrinkage
    rows = []; g = Rng(21); big = [sim(g, 1000) for _ in range(40)]; mI = None
    for n in (30, 60, 125, 250, 500, 1000):
        acc_ = []
        for R_ in big:
            x = R_[:n]; psi, m, S, L = lw(x); ps = 10 / (10 + n); Tc = np.trace(S) / N
            I = ps * Tc * np.eye(N) + (1 - ps) * S; pp = esig(niw(x, *prior())); F = lambda V: ((YR * V - SIG) ** 2).sum() / (SIG ** 2).sum()
            acc_.append((psi, N + 1 + n * psi / (1 - psi), F(S), F(L), F(I), F(pp)))
        a = np.mean(acc_, 0); a[2:] = 100 * np.sqrt(a[2:]); rows.append((n, a[0], a[1] - N - 1, 10 / (10 + n), *a[2:])); put(f"c1.psi{n}", a[0], 1e-9); put(f"c1.days{n}", a[1] - N - 1, 1e-6)
        for j, nm in enumerate(["S", "LW", "IW", "CC"]): put(f"c1.{nm}{n}", a[2 + j], 1e-6)
    csv("c1_shrink", ["days", "psi", "impliedDays", "iwPsi", "errSample", "errLW", "errIW", "errPrior"], rows)
    # ---- C2 rebalance or not
    out = []; path0 = None
    for w in range(40):
        g = Rng(5000 + w); a, path = rebal(sim(g, 500 + 756), s2); out.append(a); path0 = path if w == 2 else path0
    O = np.array(out); csv("c2_worlds", ["world", "policy", "net", "turnover", "costBps", "tradeShare", "gross"], [(w, POL[k], *O[w, k]) for w in range(40) for k in range(3)])
    csv("c2_path", ["day", "target", "weight", "lo", "hi"], [(t - 500, tg[7], nw[7], lo_[7], hi_[7]) for t, tg, nw, lo_, hi_ in path0])
    for k, n in enumerate(POL):
        for j, c in enumerate(["net", "to", "cost", "share", "gross"]): put(f"c2.{c}.{n}", O[:, k, j].mean(), [5e-3, 2e-2, .6, .02, 5e-3][j])
    q = O[:, 1, 0] - O[:, 0, 0]; put("c2.d", q.mean(), 5e-3); put("c2.se", q.std(ddof=1) / 40 ** .5, 2e-3)
    q = O[:, 2, 0] - O[:, 0, 0]; put("c2.dHold", q.mean(), 5e-3); put("c2.seHold", q.std(ddof=1) / 40 ** .5, 2e-3)
    q = O[:, 1, 0] - O[:, 2, 0]; put("c2.dBH", q.mean(), 5e-3); put("c2.seBH", q.std(ddof=1) / 40 ** .5, 2e-3)
    csv("expected", ["name", "val", "tol"], E); csv("numbers", ["name", "val"], [x[:2] for x in E])
    open(os.path.join(BENCH, "engine.txt"), "w").write("mirror.py (NumPy)\n")
    return E

if __name__ == "__main__":
    import time; t = time.time(); E = main()
    for k, v, _ in E: print(f"{k:18s} {v:.6g}")
    print(f"{time.time() - t:.0f}s")
