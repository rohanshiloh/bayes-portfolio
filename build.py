"""build.py - bench/*.csv + doc/*.html -> index.html. Standard library only.

    cd ~/Code/bayes-portfolio && python3 build.py

doc/body.html holds the text. {{name fmt}} is a number from bench/numbers.csv; <!--FIG x--> a chart drawn here;
<!--FN ...--> a footnote, numbered through the paper and set at the foot of its page. After q dump.q has
rewritten the CSVs, this redraws every chart and number from q's run."""
import csv, html, math, os, re
os.chdir(os.path.dirname(os.path.abspath(__file__)))
def rd(n):
    def v(x):
        try: return float(x)
        except ValueError: return x
    with open(f"bench/{n}.csv") as f: return [{k: v(x) for k, x in r.items()} for r in csv.DictReader(f)]
NUM = {r["name"]: r["val"] for r in rd("numbers")}
_gap = [r["name"] for r in rd("expected") if r["name"] not in NUM]
if _gap: print(f"warning: {len(_gap)} numbers missing from bench/numbers.csv (a lab failed in q?); using the mirror's for: {', '.join(_gap[:6])}{' ...' if len(_gap) > 6 else ''}")
NUM.update({r["name"]: r["val"] for r in rd("expected") if r["name"] not in NUM})
minus = lambda s: "0" + s[2:] if re.fullmatch(r"-0(\.0+)?", s) else s.replace("-", "−")
def fmt(v, f):
    if f == "d": return f"{v:.0f}"
    if f == "c0": return f"{v:,.0f}"
    if f == "x0": return f"{100 * (v - 1):.0f}"
    if f == "p1x": return f"{v:.1f}"
    if f == "e":
        if v == 0: return "the last digit"
        e = math.floor(math.log10(v)); return f"{v / 10 ** e:.0f} × 10<sup>{minus(str(e))}</sup>"
    if f[0] in "pP": return minus(f"{100 * v:.{f[1]}f}")
    return minus(f"{v:.{f[1]}f}")

# ---------- a small SVG kit: colours are the page's variables, so both themes work -----------
class Svg:
    def __init__(s, w, h, label): s.w, s.h, s.o, s.l = w, h, [], label
    def line(s, x1, y1, x2, y2, c="line", w=1, d="", o=1): s.o.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="var(--{c})" stroke-width="{w}"{f" stroke-dasharray={chr(34)}{d}{chr(34)}" if d else ""} opacity="{o}" stroke-linecap="round"/>')
    def text(s, x, y, t, a="start", k=""): s.o.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{a}"{f" class={chr(34)}{k}{chr(34)}" if k else ""}>{t}</text>')
    def path(s, p, c="s0", w=2, d="", o=1): s.o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y in p) + f'" fill="none" stroke="var(--{c})" stroke-width="{w}" stroke-linejoin="round"{f" stroke-dasharray={chr(34)}{d}{chr(34)}" if d else ""} opacity="{o}"/>')
    def area(s, p, c="s0", o=.15): s.o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y in p) + f'Z" fill="var(--{c})" opacity="{o}"/>')
    def rect(s, x, y, w, h, c="s0", o=1, r=0, t="", st=""): s.o.append(f'<rect class="hit" x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{r}" fill="var(--{c})" opacity="{o}"{f" stroke={chr(34)}var(--{st}){chr(34)}" if st else ""}>{f"<title>{t}</title>" if t else ""}</rect>')
    def dot(s, x, y, r=4.5, c="s0", t="", o=1, hollow=False):
        f = f'fill="var(--sheet)" stroke="var(--{c})" stroke-width="2"' if hollow else f'fill="var(--{c})" stroke="var(--sheet)" stroke-width="{2 if r > 3 else 0}"'
        s.o.append(f'<circle class="{"hit" if t else ""}" cx="{x:.1f}" cy="{y:.1f}" r="{r}" {f} opacity="{o}">{f"<title>{t}</title>" if t else ""}</circle>')
    def out(s): return f'<svg viewBox="0 0 {s.w} {s.h}" role="img" aria-label="{html.escape(s.l)}">' + "".join(s.o) + "</svg>"
def sc(a, b, c, d, log=False):
    if log: a, b = math.log(a), math.log(b)
    return lambda v: c + ((math.log(v) if log else v) - a) / (b - a) * (d - c)
def yax(g, y, ticks, x0, x1, f): [(g.line(x0, y(t), x1, y(t)), g.text(x0 - 8, y(t) + 4, f(t), "end")) for t in ticks]
def xax(g, x, ticks, y0, f): [g.text(x(t), y0 + 18, f(t), "middle") for t in ticks]
pct = lambda t: minus(f"{100 * t:.0f}%")
F = {}; cap = {}

def slow():
    g = Svg(960, 300, "The 90% band of a two-asset weight against years of data, from far outside 0 to 100% towards 50%")
    x, y = sc(1.1, 1000, 70, 900, True), sc(-2.2, 3.2, 250, 20); yr = [1.1 * (1000 / 1.1) ** (i / 80) for i in range(81)]
    hw = lambda t: 1.645 * NUM["s.slope"] * .2 / math.sqrt(t)
    g.rect(70, y(1), 830, y(0) - y(1), "s0-bg"); yax(g, y, [-2, -1, 0, 1, 2, 3], 70, 900, pct)
    up = [(x(t), max(y(.5 + hw(t)), 20)) for t in yr]; lo = [(x(t), min(y(.5 - hw(t)), 250)) for t in yr]
    g.area(up + lo[::-1], "s0", .18); g.path(up); g.path(lo); g.line(70, y(.5), 900, y(.5), "fg", 1.5, "4 4")
    xax(g, x, [2, 5, 10, 30, 100, 300, 1000], 250, lambda t: f"{t:,}"); g.text(485, 292, "years of data", "middle")
    g.line(x(2), 20, x(2), 250, "sig", 1.5); g.text(x(2) + 60, 42, "two years: 50% ± 194 points", k="f"); g.text(892, y(1) - 8, "0 to 100%: what a long-only book allows", "end")
    return g.out()
def flow():
    g = Svg(960, 172, "Flow: prior and data give a posterior; draws from it go through OSQP one at a time and come out as a distribution of weights")
    def box(x, y, w, h, a, b, c="s0"): g.rect(x, y, w, h, "s1-bg" if c == "s1" else "s0-bg", 1, 4, "", c); g.text(x + w / 2, y + h / 2 - 3, a, "middle", "h"); g.text(x + w / 2, y + h / 2 + 15, b, "middle")
    def arr(x1, y1, x2, y2):
        g.line(x1, y1, x2, y2, "muted", 1.5); a = math.atan2(y2 - y1, x2 - x1)
        for s_ in (.45, -.45): g.line(x2, y2, x2 - 8 * math.cos(a + s_), y2 - 8 * math.sin(a + s_), "muted", 1.5)
    box(4, 10, 168, 62, "Prior", "m₀ k₀ ν₀ S₀"); box(4, 98, 168, 62, "Data", "n days of returns")
    box(222, 54, 160, 62, "Posterior", "mₙ kₙ νₙ Sₙ"); box(432, 54, 152, 62, "Draws", "(μ, Σ) × 1,000"); box(634, 54, 130, 62, "OSQP", "one QP a draw", "s1"); box(814, 54, 142, 62, "Weights", "with bands", "s1")
    arr(174, 46, 218, 74); arr(174, 124, 218, 98); arr(384, 85, 428, 85); arr(586, 85, 630, 85); arr(766, 85, 810, 85)
    return g.out()
def a1():
    R = [r for r in rd("a1_posterior") if r["days"] > 0]; g = Svg(960, 310, "Posterior standard deviation of the annual mean against days of data, with the sample mean's standard error and the prior's")
    x, y = sc(21, 25200, 70, 800, True), sc(0, .2, 260, 20); yax(g, y, [0, .05, .1, .15, .2], 70, 800, pct); ds = [21 * 1200 ** (i / 80) for i in range(81)]
    se = [(d, .2 * math.sqrt(252 / d)) for d in ds]; g.path([(x(d), y(v)) for d, v in se if v <= .2], "sig"); g.line(70, y(.05), 800, y(.05), "muted", 1.5, "5 4")
    ps = lambda d: (400 + d / (252 * .04)) ** -.5; g.path([(x(d), y(ps(d))) for d in ds], "s0", 2.5)
    for r in R:
        if r["days"] >= 21: g.dot(x(r["days"]), y(r["postSd"]), t=f"{r['days']:.0f} days: posterior sd {pct(r['postSd'])}, prior's weight {pct(r['priorWeight'])}")
    n = NUM["a1.nstar"]; g.line(x(n), y(.135), x(n), 260, "muted", 1, "3 3"); g.text(x(n) + 7, y(.125), f"{n:,.0f} days: equal say", k="f")
    g.text(x(400), y(.165), "sample mean's error", k="f"); g.text(808, y(.05) + 4, "prior sd 5%"); g.text(808, y(ps(25200)) + 16, "posterior", k="f")
    xax(g, x, [21, 63, 252, 1260, 2520, 5040, 25200], 260, lambda d: {21: "1 month", 63: "3 m", 252: "1 year", 1260: "5 y", 2520: "10 y", 5040: "20 y", 25200: "100 y"}[d]); g.text(435, 304, "length of the sample", "middle")
    return g.out()
def bands():
    R = rd("a3_bands"); g = Svg(960, 372, "Each name's 90% band of weights, point solution, true optimal weight, and share of draws holding it")
    x = sc(0, 1, 60, 760); [(g.line(x(t), 34, x(t), 340), g.text(x(t), 360, pct(t), "middle")) for t in (0, .25, .5, .75, 1)]
    g.dot(66, 14); g.text(78, 18, "point solution"); g.dot(212, 14, c="s1", hollow=True); g.text(224, 18, "true optimum"); g.rect(350, 9, 30, 9, "s0", .3, 4); g.text(388, 18, "90% of the draws"); g.text(860, 18, "draws holding it", "middle")
    for i, r in enumerate(R):
        yy = 52 + i * 30; g.text(38, yy + 5, r["name"], "middle", "h"); tip = f"{r['name']}: point {pct(r['postMean'])}, band {pct(r['lo'])} to {pct(r['hi'])}, held in {pct(r['held'])} of draws"
        g.rect(x(r["lo"]), yy - 5, max(x(r["hi"]) - x(r["lo"]), 3), 10, "s0", .3, 4, tip); g.dot(x(r["truth"]), yy, 4.5, "s1", f"{r['name']}: true optimum {pct(r['truth'])}", hollow=True); g.dot(x(r["postMean"]), yy, 5, "s0", tip)
        g.rect(800, yy - 6, 100, 12, "line", .8, 3); g.rect(800, yy - 6, max(100 * r["held"], 2), 12, "s0", .8, 3, tip); g.text(944, yy + 4, pct(r["held"]), "end", "f")
    return g.out()
def frontier():
    R = rd("a3_frontier"); g = Svg(960, 400, "Eighty efficient frontiers, one per posterior draw, fanning out around the true frontier"); D = {}
    for r in R: D.setdefault(str(r["draw"]).replace(".0", ""), []).append(r)
    x, y = sc(.10, .42, 70, 800), sc(-.3, .9, 350, 20); yax(g, y, [-.3, 0, .3, .6, .9], 70, 800, pct); xax(g, x, [.1, .2, .3, .4], 350, pct); g.text(435, 392, "volatility, a year", "middle")
    P = lambda k: [(x(r["vol"]), y(r["ret"])) for r in D[k][::-1]]
    for k in D:
        if k not in ("truth", "postmean"): g.path(P(k), "s0", 1.2, o=.28); r3 = [r for r in D[k] if r["delta"] == 3][0]; g.dot(x(r3["vol"]), y(r3["ret"]), 2.6, "s0", o=.75)
    g.path(P("postmean"), "sig", 3); g.path(P("truth"), "s1", 3)
    e = P("truth")[-1]; g.text(808, y(.06), "the truth", k="f"); g.line(e[0] + 5, e[1], 803, y(.06) - 4, "muted"); e = P("postmean")[-1]; g.text(808, y(.22), "posterior mean", k="f"); g.line(e[0] + 5, e[1], 803, y(.22) - 4, "muted")
    g.text(808, y(.6), "80 draws;"); g.text(808, y(.6) + 17, "dots: δ = 3")
    return g.out()
def blend():
    V = rd("b1_views"); g = Svg(960, 292, "Prior, view and posterior densities for the two Black-Litterman views")
    for j, (r, t) in enumerate(zip(V, ["A − B: the view says 2%", "C: the view says 5%"])):
        x0 = 20 + j * 480; x = sc(-.2, .3, x0, x0 + 440) if j == 0 else sc(-.13, .37, x0, x0 + 440); top = 1 / (min(r["priorSd"], r["statedSd"], r["postSd"]) * 2.5066); y = sc(0, top, 238, 58)
        g.text(x0, 18, t, k="h"); g.line(x0, 238, x0 + 440, 238, "muted"); lim = (-.2, .3) if j == 0 else (-.13, .37)
        for m, s_, c, d, n in ((r["prior"], r["priorSd"], "s0", "", "market"), (r["stated"], r["statedSd"], "sig", "6 4", "view"), (r["post"], r["postSd"], "s1", "", "posterior")):
            p = [(x(u), y(math.exp(-.5 * ((u - m) / s_) ** 2) / s_ / 2.5066)) for u in [lim[0] + (lim[1] - lim[0]) * i / 120 for i in range(121)]]
            if c == "s1": g.area(p + [(x0 + 440, 238), (x0, 238)], c, .14)
            g.path(p, c, 2.2, d)
        g.text(x(r["post"]), 50, "posterior " + minus("%.1f" % (100 * r["post"])) + "%", "middle", "f")
        xax(g, x, [-.1, 0, .1, .2] if j == 0 else [-.1, 0, .1, .2, .3], 238, pct)
    for i, (c, d, n) in enumerate((("s0", "", "implied by the market"), ("sig", "6 4", "stated view"), ("s1", "", "posterior"))): X = (210, 450, 630)[i]; g.line(X, 284, X + 26, 284, c, 2.5, d); g.text(X + 33, 288, n)
    return g.out()
RN = dict(sample="Sample", postmean="Posterior mean", robust="Robust", michaud="Michaud", equal="Equal")
def scatter():
    R = rd("b2_worlds"); g = Svg(960, 372, "Turnover against Sharpe ratio for five rules: held-out, which is noise, and true")
    for j, (c, t, lo, hi, tk) in enumerate((("oos", "Held-out year", -2, 2.6, [-2, -1, 0, 1, 2]), ("trueSr", "Against the known truth", .12, .34, [.15, .2, .25, .3]))):
        x0 = 58 + j * 480; x, y = sc(0, 8.5, x0, x0 + 405), sc(lo, hi, 310, 40); g.text(x0, 18, t, k="h"); yax(g, y, tk, x0, x0 + 405, lambda v: minus(f"{v:.0f}" if j == 0 else f"{v:.2f}"))
        if j: g.line(x0, y(NUM["b2.oracle"]), x0 + 405, y(NUM["b2.oracle"]), "s1", 1.5, "5 4"); g.text(x0 + 405, y(NUM["b2.oracle"]) - 7, "best possible", "end")
        for r in R:
            if lo < r[c] < hi: g.dot(x(min(r["turnover"], 8.5)), y(r[c]), 2, "faint", o=.75)
        pts = []
        for k in RN:
            q = [r for r in R if r["rule"] == k]; m = sum(r[c] for r in q) / len(q); s_ = math.sqrt(sum((r[c] - m) ** 2 for r in q) / (len(q) - 1) / len(q)); pts.append((x(sum(r["turnover"] for r in q) / len(q)), m, s_, k))
        g.path([(p[0], y(p[1])) for p in pts], "s0", 1, "2 4")
        for X, m, s_, k in pts:
            g.line(X, y(m - 1.96 * s_), X, y(m + 1.96 * s_), "s0", 2); g.dot(X, y(m), 5, "s0", f"{RN[k]}: {m:.3f} ± {s_:.3f} (one standard error)")
        if j:
            for X, m, s_, k in pts:
                X2, dy = dict(sample=(pts[0][0] + 14, 24), postmean=(pts[0][0] + 14, 4), robust=(pts[0][0] + 14, -10), michaud=(X + 12, 0), equal=(X + 12, 2))[k]; g.text(X2, y(m) + dy, RN[k], k="f")
        else: g.text(x(.65), y(NUM["b2.sr.equal"]) - 44, "Equal", "middle", "f"); g.text(x(5), y(NUM["b2.sr.sample"]) + 46, "Sample", "middle", "f")
        xax(g, x, [0, 2, 4, 6, 8], 310, str); g.text(x0 + 202, 352, "turnover, times a year", "middle")
    return g.out()
def b3():
    g = Svg(960, 300, "Posterior of the tail parameter nu, and weight bands under the normal and Student-t models"); H = rd("b3_nu"); x = sc(2, 8, 40, 400); mx = max(r["density"] for r in H); y = sc(0, mx, 240, 46)
    g.text(40, 18, "Posterior of ν", k="h")
    for r in H: g.rect(x(r["nu"] - .05) + .6, y(r["density"]), x(.1 + 2) - x(2) - 1.2, 240 - y(r["density"]), "s0", .75, 0, f"ν near {r['nu']:.2f}")
    g.line(40, 240, 400, 240, "muted"); g.line(x(4), 40, x(4), 240, "s1", 2); g.text(x(4) - 7, 52, "truth: 4", "end", "f"); xax(g, x, [2, 3, 4, 5, 6, 7, 8], 240, str); g.text(220, 282, "degrees of freedom", "middle")
    W = rd("b3_weights"); X = sc(0, 1, 520, 930); g.text(520, 18, "Weights, 90% bands", k="h"); [(g.line(X(t), 36, X(t), 244), g.text(X(t), 262, pct(t), "middle")) for t in (0, .25, .5, .75, 1)]
    for i, r in enumerate(W):
        yy = 62 + i * 50; g.text(498, yy + 5, r["name"], "middle", "h")
        for k, c, l, h, d, n in (("normal", "s0", "nLo", "nHi", -9, "normal"), ("student", "sig", "tLo", "tHi", 9, "Student-t")):
            t = f"{r['name']}, {n}: {pct(r[k])}, band {pct(r[l])} to {pct(r[h])}"; g.rect(X(r[l]), yy + d - 4, max(X(r[h]) - X(r[l]), 3), 8, c, .3, 4, t); g.dot(X(r[k]), yy + d, 4.5, c, t)
        g.line(X(r["truth"]), yy - 17, X(r["truth"]), yy + 17, "s1", 2)
    g.dot(526, 288); g.text(537, 292, "normal"); g.dot(626, 288, c="sig"); g.text(637, 292, "Student-t"); g.line(752, 281, 752, 295, "s1", 2); g.text(760, 292, "true optimum")
    return g.out()
def c1():
    R = rd("c1_shrink"); g = Svg(960, 290, "Shrinkage weight against days of data: Ledoit-Wolf and a ten-day inverse-Wishart prior"); x, y = sc(30, 1000, 70, 780, True), sc(0, .3, 240, 20); yax(g, y, [0, .1, .2, .3], 70, 780, pct)
    g.path([(x(r["days"]), y(r["iwPsi"])) for r in R], "sig", 2.2, "6 4"); g.path([(x(r["days"]), y(r["psi"])) for r in R], "s0", 2.2)
    for r in R: g.dot(x(r["days"]), y(r["iwPsi"]), 4.5, "sig", f"{r['days']:.0f} days: 10-day prior {100 * r['iwPsi']:.1f}%"); g.dot(x(r["days"]), y(r["psi"]), 4.5, "s0", f"{r['days']:.0f} days: Ledoit–Wolf {100 * r['psi']:.1f}%, a prior worth {r['impliedDays']:.1f} days")
    g.dot(560, 40); g.text(572, 44, "Ledoit–Wolf", k="f"); g.dot(560, 62, c="sig"); g.text(572, 66, "inverse-Wishart, 10 days", k="f")
    xax(g, x, [30, 60, 125, 250, 500, 1000], 240, str); g.text(425, 282, "days of returns", "middle"); return g.out()
def c2():
    R = rd("c2_path"); g = Svg(960, 320, "One name over three years: the weekly target, the weight held under the band rule, and the stored band"); x, y = sc(0, 756, 70, 930), sc(0, 1, 260, 40); yax(g, y, [0, .25, .5, .75, 1], 70, 930, pct)
    st = lambda k: [p for i, r in enumerate(R) for p in ((x(r["day"]), y(r[k])), (x(R[i + 1]["day"] if i + 1 < len(R) else 756), y(r[k])))]
    g.area(st("hi") + st("lo")[::-1], "s0", .14); g.path(st("target"), "sig", 1.5); g.path([(x(r["day"]), y(r["weight"])) for r in R], "s0", 2.5)
    g.line(76, 16, 100, 16, "sig", 2); g.text(107, 20, "target, every week"); g.line(290, 16, 314, 16, "s0", 3); g.text(321, 20, "weight held"); g.rect(450, 10, 24, 12, "s0", .2); g.text(481, 20, "stored 90% band")
    xax(g, x, [0, 252, 504, 756], 260, lambda d: f"year {d // 252}" if d else "start"); return g.out()

CAP = dict(
 slow="<b>Two years of data do not pin down a weight.</b> The 90% band for the best weight in the first of two similar stocks, before any long-only limit, against the length of the sample.",
 flow="<b>The whole procedure.</b> <i>Weights in Motion</i> is the violet half, run once. Here it runs once per draw.",
 a1="<b>Measured · Lab A1.</b> What is known about the mean of one asset with 20% volatility. The dots are the days the lab prints. Data: <code>a1_posterior.csv</code>.",
 bands="<b>Measured · Lab A3.</b> Every band touches zero. The true optimum spreads the book over names that the point solution leaves out. Data: <code>a3_bands.csv</code>.",
 frontier="<b>Measured · Lab A3.</b> The efficient frontier is a fan. Each blue line is the frontier of one posterior draw, scored with that draw's own μ and Σ, and its dot is the δ = 3 portfolio. The expected returns at those dots run from {{a3.frLo p0}}% to {{a3.frHi p0}}%. Data: <code>a3_frontier.csv</code>.",
 blend="<b>Measured · Lab B1.</b> A view is blended with the market, not substituted for it. Left: a view at confidence 0.5 moves the spread halfway. Right: the market implies {{b1.piC p1}}% for C, so a view of 5% pulls it down to {{b1.postC p1}}%. Data: <code>b1_views.csv</code>.",
 scatter="<b>Measured · Lab B2.</b> Grey: one dot per rule per world. Blue: the mean of 100 worlds with a 95% interval. Left, what a backtest sees. Right, what is true. Data: <code>b2_worlds.csv</code>.",
 b3="<b>Measured · Lab B3.</b> 500 days settle the tails well and the weights hardly at all. Data: <code>b3_nu.csv</code>, <code>b3_weights.csv</code>.",
 c1="<b>Measured · Lab C1.</b> The two weights fall together as data arrive. Average of 40 samples. Data: <code>c1_shrink.csv</code>.",
 c2="<b>Measured · Lab C2.</b> Name H in the third world. The weight jumps up when the target leaves H's stored band. It drops later because another name traded and H was scaled down to make room; H's own target had fallen to zero, but zero was inside its band. Data: <code>c2_path.csv</code>.")
figs = dict(slow=slow, flow=flow, a1=a1, bands=bands, frontier=frontier, blend=blend, scatter=scatter, b3=b3, c1=c1, c2=c2)

def tbl(h, rows): return '<div class="scroll"><table class="num"><thead><tr>' + "".join(f"<th>{x}</th>" for x in h) + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows) + "</tbody></table></div>"
p1 = lambda v: fmt(v, "p1"); p0 = lambda v: fmt(v, "p0"); N = lambda k, f: fmt(NUM[k], f); pm = lambda a, b, d=3: f"{minus(f'{NUM[a]:+.{d}f}')} ± {NUM[b]:.{d}f}"
tables = dict(
 a2=lambda: tbl(["Name", "True μ, %", "Sample mean, %", "Posterior mean, %", "Posterior sd, %", "True vol, %", "Posterior vol, %"], [[r["name"], p1(r["trueMu"]), p1(r["sample"]), p1(r["postMean"]), p1(r["postSd"]), p1(r["trueVol"]), p1(r["postVol"])] for r in rd("a2_posterior")]),
 b1=lambda: tbl(["Name", "Market, %", "Implied return, %", "After views, %", "Sample mean, %", "Weight with views, %", "Weight on sample mean, %"], [[r["name"], p1(r["mkt"]), p1(r["pi"]), p1(r["post"]), p1(r["sample"]), p1(r["wBL"]), p1(r["wSample"])] for r in rd("b1_bl")]),
 b2=lambda: tbl(["Rule", "Held-out Sharpe", "minus Sample (± 1 s.e.)", "True Sharpe", "minus Sample (± 1 s.e.)", "Turnover a year", "First world only"], [[RN[k], N(f"b2.sr.{k}", "f3"), "" if k == "sample" else pm(f"b2.d.{k}", f"b2.se.{k}"), N(f"b2.true.{k}", "f3"), "" if k == "sample" else pm(f"b2.dt.{k}", f"b2.set.{k}", 4), N(f"b2.to.{k}", "f1"), N(f"b2.one.{k}", "f2")] for k in RN]),
 c1=lambda: tbl(["Days", "Ledoit–Wolf ψ, %", "as a prior, days", "Sample error, %", "Ledoit–Wolf error, %", "10-day identity prior, %", "The labs' prior, %"], [[f"{r['days']:.0f}", p1(r["psi"]), f"{r['impliedDays']:.1f}"] + [f"{r[k]:.1f}" for k in ("errSample", "errLW", "errIW", "errPrior")] for r in rd("c1_shrink")]),
 c2=lambda: tbl(["Policy", "Gross Sharpe", "Net Sharpe", "Turnover a year", "Cost, bp a year", "Weeks with a trade, %"], [[n, N(f"c2.gross.{k}", "f2"), N(f"c2.net.{k}", "f2"), N(f"c2.to.{k}", "f1"), N(f"c2.cost.{k}", "f0"), N(f"c2.share.{k}", "p0")] for k, n in (("weekly", "Every week"), ("band", "Only outside the band"), ("hold", "Never again"))]))

SRC = [("bayes.q", "the library", ""), ("dump.q", "every lab, and the comparison", ""), ("hdb.q", "trades to daily returns", ""), ("bayes_check.py", "against PyMC, PyPortfolioOpt, cvxpy, scikit-learn", "py"), ("mirror.py", "the same in NumPy", "py")]
WJ = "{\u2060{"
def main():
    b = open("doc/body.html").read(); no = [0]; fig = [0]
    def f(m): fig[0] += 1; return f'<figure id="fig-{m[1]}"><div class="fig">{figs[m[1]]()}</div><figcaption>{CAP[m[1]].replace("<b>", f"<b>Fig. {fig[0]}. ", 1)}</figcaption></figure>'
    b = re.sub(r"<!--FIG (\w+)-->", f, b); b = re.sub(r"<!--TABLE (\w+)-->", lambda m: tables[m[1]](), b)
    b = b.replace("<!--SRC-->", "<div>" + "".join(f'<details class="srcfile" id="src-{n.split(".")[0]}"><summary>{n}<span>{r}</span></summary><div class="code"><pre{" data-lang=" + chr(34) + l + chr(34) if l else ""}>{html.escape(open(n).read().replace("{{", WJ))}</pre></div></details>' for n, r, l in SRC) + "</div>")
    b = re.sub(r"<!--R ([\w ]+)\|(.*?)-->", lambda m: (no.__setitem__(0, no[0] + 1), f'<div class="refitem"><span class="rtag">[{no[0]}] {m[1]}</span><div>{m[2]}</div></div>')[1], b)
    used = set()
    def num(m): used.add(m[1]); return fmt(NUM[m[1]], m[2])
    b = re.sub(r"\{\{([\w.]+) (\w+)\}\}", num, b).replace("{{engine}}", open("bench/engine.txt").read().strip()).replace("{{nchecks}}", str(len(rd("expected"))))
    k = [0]; out = []
    for i, pg in enumerate(re.split(r'<!--PAGE id="([\w-]+)"-->', b)[1:]):
        if i % 2 == 0: pid = pg; continue
        notes = []
        def fn(m): k[0] += 1; notes.append((k[0], m[1])); return f'<sup class="fn" id="fr{k[0]}"><a href="#fn{k[0]}">{k[0]}</a></sup>'
        pg = re.sub(r"<!--FN (.*?)-->", fn, pg, flags=re.S)
        foot = '<div class="foot" role="note">' + "".join(f'<p id="fn{a}"><sup>{a}</sup>{t} <a href="#fr{a}" aria-label="back to the text">↩</a></p>' for a, t in notes) + "</div>" if notes else ""
        out.append(f'<section class="page" id="{pid}">{pg.strip()}\n{foot}<div class="pn">{i // 2 + 1}</div></section>')
    s = open("doc/head.html").read() + "\n".join(out) + '\n<a class="totop" href="#contents">↑ Contents</a>\n' + open("doc/tail.html").read() + "</body></html>\n"
    assert "{{" not in s.replace("{\u2060{", ""), re.findall(r"\{\{.{0,40}", s)[:3]
    s = s.replace("{\u2060{", "{{"); ids = re.findall(r'\bid="([^"]+)"', s); bad = [h for h in re.findall(r'href="#([^"]+)"', s) if h not in ids]
    assert not bad, bad; assert len(ids) == len(set(ids)), [i for i in ids if ids.count(i) > 1]
    open("index.html", "w").write(s); print(f"index.html: {len(s) // 1024} KB, {len(out)} pages, {k[0]} footnotes, {fig[0]} figures, {len(used)} numbers filled")
if __name__ == "__main__": main()
