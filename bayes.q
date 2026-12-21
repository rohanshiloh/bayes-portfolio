/ bayes.q — portfolios with error bars  (.bp namespace)
/ mu and Sigma are estimates. This file carries their uncertainty through to the weights:
/ a normal-inverse-Wishart posterior, draws from it, one OSQP solve per draw, and what to do next.
/ Load: q bayes.q      Needs mcmc.q (Chapter One's engine) and qp.q (Weights in Motion's OSQP loader),
/ both copied here unchanged, and the shim ~/Code/port-opt-stack/c/qosqp.so, built by its setup.sh.
/ Defined from the root with explicit .bp. names, for KDB-X, like qp.q.

if[not `mc in key `; system"l mcmc.q"];
if[not count getenv`QOSQP; `QOSQP setenv getenv[`HOME],"/Code/port-opt-stack/c/qosqp"];
if[not `qp in key `; system"l qp.q"];

/ ── a random stream Python can follow ──────────────────────────────────────
/ Park-Miller: x -> 16807 x mod 2^31-1, in blocks of 4096. mirror.py runs the same stream, so the labs
/ agree number for number. Products are split at 16 bits, so every one stays below 2^48.
.bp.m31:2147483647;
.bp.mul:{[x;c] h:c div 65536; l:c-65536*h; ((65536*(x*h) mod .bp.m31)+x*l) mod .bp.m31};
.bp.pw:1_{.bp.mul[x;16807]}\[4096;1];                              / 16807^1 .. 16807^4096
.bp.ab:last .bp.pw;
.bp.s:42;                                                        / the state; set it to seed
.bp.u:{[n] k:ceiling n%4096;
  r:n#raze .bp.mul[;.bp.ab]\[k-1;.bp.mul[.bp.pw;.bp.s]];
  .bp.s::last r; r%.bp.m31};
.bp.nrm:{[n] h:ceiling n%2; u:.bp.u h; v:.bp.u h; r:sqrt -2*log u; t:2*.mc.pi*v; n#(r*cos t),r*sin t};
/ n chi-squares, v degrees of freedom: -2 log of a product of v div 2 uniforms, plus a squared normal if v is odd
.bp.chi2:{[n;v] h:v div 2; r:-2*sum each log h cut .bp.u n*h; $[v mod 2; r+g*g:.bp.nrm n; r]};

/ ── the known truth: ten names, three factors, annual units ──────────────────
.bp.NM:`A`B`C`D`E`F`G`H`I`J;
.bp.LOAD:(1.10 0.6 -0.2;0.95 0.5 0.3;1.25 -0.4 0.5;0.80 -0.3 -0.6;1.00 0.2 0.8;
          0.70 -0.7 0.1;1.30 0.8 0.4;0.90 0.1 -0.7;1.05 -0.6 -0.3;0.75 0.3 0.2);
.bp.FV:0.16 0.06 0.05; .bp.PREM:0.05 0.015 0.010;
.bp.SV:0.18 0.20 0.26 0.15 0.22 0.16 0.30 0.17 0.24 0.14;
.bp.CAP:900 750 600 400 350 250 200 150 100 60f;                  / market caps, $bn
.bp.MU:.bp.LOAD mmu .bp.PREM;
.bp.SIG:((.bp.LOAD*\:.bp.FV*.bp.FV) mmu flip .bp.LOAD)+(.bp.SV*.bp.SV)*.mc.eye 10;
.bp.WM:.bp.CAP%sum .bp.CAP;
.bp.DEL:3f;                                                      / risk aversion: maximise w'mu - (DEL/2) w'Sigma w
.bp.NAV:250e6; .bp.ADV:.bp.CAP*2e6;                              / $250m; 0.2% of cap trades in a day

/ T days of returns from the factor model
.bp.sim:{[T] f:(T;3)#.bp.nrm T*3; e:(T;10)#.bp.nrm T*10; q:sqrt 252f;
  (.bp.MU%252)+/:((f*\:.bp.FV%q) mmu flip .bp.LOAD)+e*\:.bp.SV%q};
/ the same means and covariance on names ix, with multivariate Student-t shocks, v df
.bp.simt:{[T;v;ix] n:count ix; z:(T;n)#.bp.nrm T*n; c:.bp.chi2[T;v]; L:.mc.chol .bp.SIG[ix;ix]%252;
  (.bp.MU[ix]%252)+/:(z mmu flip L)*sqrt (v-2)%c};

/ ── the normal-inverse-Wishart posterior ─────────────────────────────────────
/ mu | Sigma ~ N(m0, Sigma/k0),  Sigma ~ IW(nu0, S0).  r: one row a day, one column a name.
.bp.p0:{[n] C:((0.25*0.25)%252)*0.3+0.7*.mc.eye n;                / the labs' prior: 6% a year for every name, worth
  (n#0.06%252;125;n+11;10*C)};                                  / 125 days; 25% vol, correlation 0.3, worth 10 days
.bp.niw:{[r;m0;k0;nu0;S0]
  n:count r; rb:avg r; d:r-\:rb; e:rb-m0; kn:k0+n;
  `m`k`nu`S`n`rb!(((k0*m0)+n*rb)%kn; kn; nu0+n; S0+(flip[d] mmu d)+((k0*n)%kn)*e*\:e; n; rb)};
.bp.fit:{[r] .bp.niw[r] . .bp.p0 count first r};                  / the posterior under the labs' prior
.bp.esig:{[p] p[`S]%p[`nu]-1+count p`m};                          / E[Sigma | data]
/ the predictive mean and covariance of the return over H days
.bp.pred:{[p;H] (H*p`m; (H*1+H%p`k)*.bp.esig p)};

/ standard draws, free of the data: Bartlett's lower-triangular A, kept as inv[A]', and a normal for the mean
.bp.std:{[D;nu;n]
  dg:sqrt flip .bp.chi2[D] each nu-til n;                        / A_ii^2 ~ chi2(nu-i), i from 0
  lw:(D;q)#.bp.nrm D*q:(n*n-1) div 2;                            / A_ij ~ N(0,1) below the diagonal
  ix:(where raze (til n)>\:til n),(n+1)*til n;
  M:{[n;ix;l;d] flip inv n cut @[(n*n)#0f;ix;:;l,d]}[n;ix]'[lw;dg];
  (M;(D;n)#.bp.nrm D*n)};
/ push them through a posterior: Sigma = Z Z', Z = chol[S] inv[A]';  mu = m + Z z / sqrt k
.bp.push:{[p;s] Z:(.mc.chol p`S) mmu/:s 0;
  `mu`Sig!((p`m)+/:(Z mmu' s 1)%sqrt p`k; {x mmu flip x} each Z)};
.bp.draw:{[p;D] .bp.push[p;.bp.std[D;p`nu;count p`m]]};

/ ── weights: long-only, fully invested, through OSQP ─────────────────────────
/ One handle per universe size. The sparsity never changes, so each draw is an update, not a setup.
.bp.S:`eps_abs`eps_rel`polishing`max_iter!(1e-9;1e-9;1;100000);
.bp.open:{[n]
  ix:raze {(til 1+x),\:x} each til n;                            / the upper triangle, column by column
  P:.qp.csc[n;n;ix[;0];ix[;1];`float$ix[;0]=ix[;1]];
  A:.qp.csc[n+1;n;(n#0),1+til n;(til n),til n;(2*n)#1f];        / row 0: the budget; then one row a name
  `h`n`ix!(.qp.setup[P;n#0f;A;1f,n#0f;1f,n#1f;.bp.S];n;ix)};
.bp.retries:0;                                                  / solves that needed the second attempt
.bp.solve:{[o;del;mu;Sig]
  .qp.updmat[o`h;del*Sig ./: o`ix;::]; .qp.update[o`h;neg mu;::;::];
  r:.qp.solve o`h;
  if[not `solved=r`status; r:.bp.retry o];
  if[not `solved=r`status; '"osqp: ",string r`status];
  w:0f|r`x; w*w>1e-7};                                           / OSQP's 1e-10s are zeros: a band edge must not hang on them
/ a few of B2's 240,000 solves stall at eps 1e-9. Start cold, loosen to 1e-7 and let polishing find the exact
/ active set, then put the settings back for the next solve.
.bp.retry:{[o] .bp.retries+:1;
  .qp.warm[o`h;(o`n)#0f;(1+o`n)#0f]; .qp.set[o`h;`eps_abs`eps_rel`max_iter!(1e-7;1e-7;1000000)];
  r:.qp.solve o`h; .qp.set[o`h;`eps_abs`eps_rel`max_iter!(1e-9;1e-9;100000)]; r};
.bp.wts:{[o;del;d] .bp.solve[o;del]'[252*d`mu;252*d`Sig]};        / one solve a draw
.bp.point:{[o;del;p] .bp.solve[o;del;252*p`m;252*.bp.esig p]};      / the posterior mean, plugged in
/ per name: mean, 5% and 95% quantiles, and the share of draws that hold it
.bp.band:{[W] b:.mc.qt[0.05 0.95] each flip W; (avg W;b[;0];b[;1];avg W>0.001)};

/ ── Black-Litterman: the market is the prior, the views are the data ───────────
/ conf in (0,1): Omega = diag((1-c)/c x variance of P mu under the prior), so c = 0.5 weighs view and market equally
.bp.bl:{[Sig;wm;del;tau;P;Q;conf]
  pi0:del*Sig mmu wm; tS:tau*Sig; A:P mmu tS mmu flip P;
  Om:(((1-conf)%conf)*A@'til count A)*.mc.eye count A;
  K:tS mmu flip[P] mmu inv A+Om;
  `pi`mu`M`Om`A!(pi0; pi0+K mmu Q-P mmu pi0; tS-K mmu P mmu tS; Om; A)};

/ ── Ledoit-Wolf (2004): shrink the sample covariance towards a scaled identity ──
.bp.lw:{[r] n:count r; X:r-\:avg r; S:(flip[X] mmu X)%n; N:count S; m:(sum S@'til N)%N; I:.mc.eye N;
  f2:{sum sum x*x}; d2:f2 S-m*I; b2:((sum {x*x} sum each X*X)-n*f2 S)%n*n;
  psi:(b2&d2)%d2; `psi`m`S`Sig!(psi;m;S;(psi*m*I)+(1-psi)*S)};

/ ── fat tails: a Student-t likelihood with the same prior on (mu, covariance) ───
/ theta = (mu; the covariance's Cholesky factor, row by row, with log diagonal; log(nu-2)).  nu-2 ~ Exponential(0.1).
/ The scatter is covariance x (nu-2)/nu, so nu -> infinity gives back the normal model exactly.
.bp.tpost:{[r;m0;k0;nu0;S0] n:count m0; dg:((til n)*3+til n) div 2;
  .bp.tlp[`T`n`il`dg`rT`m0`k0`nu0`C0`jac!(count r;n;where raze (til n)>=\:til n;dg;flip r;m0;k0;nu0;.mc.chol S0;1f+n-til n)]};
.bp.tlp:{[c;th] n:c`n; mu:n#th; l:-1_n _ th; ld:l c`dg; nu:2+exp 50f&last th; s:sum ld;
  Li:inv n cut @[(n*n)#0f;c`il;:;@[l;c`dg;exp]];
  y:Li mmu (c`rT)-mu; e:Li mmu mu-c`m0; Z:Li mmu c`C0;
  ll:((c`T)*(.mc.lgam[0.5*nu+n]-.mc.lgam 0.5*nu)-(0.5*n*log .mc.pi*nu-2)+s)-(0.5*nu+n)*sum log 1+(sum y*y)%nu-2;
  lps:(neg s*2+n+c`nu0)-(0.5*(c`k0)*e wsum e)+0.5*sum sum Z*Z;     / inverse-Wishart and the mean's prior
  ll+lps+((c`jac) wsum ld)+(last th)-0.1*nu-2};                  / the Jacobian, and the prior on nu
.bp.unpack:{[n;th] il:where raze (til n)>=\:til n; dg:((til n)*3+til n) div 2;
  L:n cut @[(n*n)#0f;il;:;@[-1_n _ th;dg;exp]]; (n#th;L mmu flip L;2+exp last th)};

/ ── holding, rebalancing, cost ────────────────────────────────────────────────
.bp.hold:{[w;r] G:prds 1+r; v:G mmu w; (-1+v%1f,-1_v;(w*last G)%last v)};   / (daily returns; drifted weights)
.bp.sr:{(sqrt 252f)*(avg x)%dev x};                               / annualised Sharpe ratio of daily returns
.bp.tsr:{(x wsum .bp.MU)%sqrt x wsum .bp.SIG mmu x};              / the true one, since the truth is known
/ Anatomy of a Fill's square-root impact, sigma sqrt(Q/ADV), as a fraction of NAV
.bp.cost:{[dw;sd] q:abs dw; sum q*sd*sqrt (.bp.NAV*q)%.bp.ADV};

/ Lab B2: five rules for one window of returns, s the standard draws
.bp.RULES:`sample`postmean`robust`michaud`equal;
.bp.targets:{[o;s;r] p:.bp.fit r; X:r-\:avg r; n:count r;
  (.bp.solve[o;.bp.DEL;252*avg r;(252*flip[X] mmu X)%n-1];
   .bp.point[o;.bp.DEL;p];
   .bp.solve[o;.bp.DEL] . .bp.pred[p;252];
   avg .bp.wts[o;.bp.DEL;.bp.push[p;s]];
   (o`n)#1%o`n)};
/ estimate on 500 days, hold 21, roll. State: weights; turnover; returns; the first targets
.bp.bt:{[o;s;r] T:count r; ts:500+21*til ceiling (T-500)%21;
  f:{[o;s;r;x;t] tg:.bp.targets[o;s;r (t-500)+til 500];
    h:.bp.hold[;r t+til 21&count[r]-t] each tg; new:0=count x 0;
    (h[;1]; $[new;x 1;(x 1)+sum each abs tg-x 0]; (x 2),'h[;0]; $[new;tg;x 3])}[o;s;r];
  x:f/[(();5#0f;5#enlist 0#0f;());ts];
  `sr`to`tsr!(.bp.sr each x 2;(x 1)*252%T-500;.bp.tsr each x 3)};

/ Lab C2: trade every week / only the names whose target has left the band set when they last traded / never again
.bp.POL:`weekly`band`hold;
.bp.pol:{[y;q;k] w:q`w; tg:y`tg; new:0=count w; n:count tg;
  fl:$[new|k=0; n#1b; k=2; n#0b; (tg<(q`lo)-1e-6)|tg>1e-6+q`hi];
  if[(any fl)&(1e-9>sum w where not fl)|1<sum tg where fl; fl:n#1b];
  nw:$[not any fl; w; all fl; tg; ?[fl;tg;w*(1-sum tg where fl)%sum w where not fl]];   / the rest scale to fit
  c:$[new;0f;.bp.cost[nw-w;y`sd]]; h:.bp.hold[nw;y`f]; e:h 0;
  `w`lo`hi`gr`ret`to`c`n`nw!(h 1; $[new;y`lo;?[fl;y`lo;q`lo]]; $[new;y`hi;?[fl;y`hi;q`hi]];
    (q`gr),e; (q`ret),@[e;0;-;c]; (q`to)+$[new;0f;sum abs nw-w]; (q`c)+c; (q`n)+(any fl)&not new; nw)};
.bp.rebal:{[o;s;r] T:count r; ts:500+5*til ceiling (T-500)%5;
  q0:`w`lo`hi`gr`ret`to`c`n`nw!(0#0f;0#0f;0#0f;0#0f;0#0f;0f;0f;0;0#0f);
  f:{[o;s;r;x;t] p:.bp.fit r (t-500)+til 500; b:.bp.band .bp.wts[o;.bp.DEL;.bp.push[p;s]]; V:.bp.esig p;
    y:`tg`lo`hi`sd`f!(.bp.point[o;.bp.DEL;p];b 1;b 2;sqrt V@'til count V;r t+til 5&count[r]-t);
    qs:.bp.pol[y]'[x 0;0 1 2]; u:qs 1; (qs;(x 1),enlist (t;y`tg;u`nw;u`lo;u`hi))}[o;s;r];
  x:f/[(3#enlist q0;());ts]; Y:(T-500)%252; m:-1+count ts;
  g:{[Y;m;q] (.bp.sr q`ret;(q`to)%Y;(1e4*q`c)%Y;(q`n)%m;.bp.sr q`gr)}[Y;m];
  (g each x 0;x 1)};

-1("bayes → .bp.niw .bp.draw   the posterior, and draws of (mu, Sigma) from it";
   "        o:.bp.open 10; W:.bp.wts[o;.bp.DEL;.bp.draw[.bp.fit r;1000]]; .bp.band W";
   "        .bp.bl .bp.lw .bp.tpost .bp.bt .bp.rebal   the labs: q dump.q runs them all");
