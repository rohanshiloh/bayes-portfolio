/ dump.q — every lab, on the shared random stream.   Run from the repo root:   q dump.q
/ Writes  bench/*.csv       the data behind the charts (python3 build.py redraws the paper from them)
/         bench/numbers.csv every number the paper quotes
/         bayesData.txt     the run log: each number beside the mirror's, PASS or FAIL
/ expected.csv is the mirror's answer and is only read here. Each lab is trapped, so one failure
/ prints its error and the rest still run. Most of the time goes on B2 (about 240,000 OSQP solves) and C2.
/ B3 samples with .mc.am on q's own generator, so its tolerances are Monte Carlo ones.

system"l bayes.q"; system"P 0"; system"S 42"; system"mkdir -p bench";

.d.E:(); .d.err:();
.d.put:{[k;v] .d.E,:enlist (`$k;`float$v);};
.d.csv:{[f;c;v] (hsym `$"bench/",f,".csv") 0: csv 0: flip c!v;};
.d.run:{[k;f] t0:.z.p; @[f;::;{[k;e] .d.err,:enlist k," '",e; -2 k," '",e;}[k]]; -1 k," · ",string[`long$1e-6*`long$.z.p-t0]," ms";};
.d.nm:{[p;n] p,string n};                                        / "a3.held",`A -> "a3.heldA"
.d.l1:{0.5*sum abs x-y};                                         / the share of the book that differs
.d.se:{(sdev x)%sqrt count x};

/ ── what every lab after A1 shares: 500 days, the posterior, a solver ──────────
.bp.s:7; R:.bp.sim 500; p:.bp.fit R; SD:.bp.std[1000;p`nu;10]; D:.bp.push[p;SD];
o:.bp.open 10; S:252*.bp.esig p; X:R-\:avg R; SS:(252*flip[X] mmu X)%499;
pt:.bp.point[o;.bp.DEL;p]; sw:.bp.solve[o;.bp.DEL;252*avg R;SS]; tw:.bp.solve[o;.bp.DEL;.bp.MU;.bp.SIG];
.bp.s:11; S2:.bp.std[200;p`nu;10];                               / B2 and C2 reuse these 200 draws at every date

.d.slow:{[] sl:1%2*.bp.DEL*0.04*0.5; gs:sqrt 0.04%2;
  .d.put'[("s.slope";"s.gapSd";"s.wSd";"s.years");(sl;gs;sl*gs;0.04%{x*x}0.1%sl)];};

/ ── A1: one asset, vol known ──────────────────────────────────────────────────
.d.a1:{[] .bp.s:42; sd:0.2%sqrt 252f; m0:0.06; s0:0.05; r:(0.09%252)+sd*.bp.nrm 25200;
  n:0 1 5 21 63 126 252 504 1260 2520 4032 5040 10080 25200;
  rb:0f,{[r;n] 252*avg n#r}[r] each 1_n;
  pp:1%s0*s0; pd:n%252*0.2*0.2*1f;                               / precisions: the prior's, and n days of data's
  pm:((pp*m0)+pd*rb)%pp+pd; ps:1%sqrt pp+pd; pw:pp%pp+pd;
  .d.csv["a1_posterior";`days`sample`postMean`postSd`priorWeight`sampleSe;(n;rb;pm;ps;pw;@[0.2*sqrt 252%n;0;:;0n])];
  .d.put["a1.nstar";(252*0.04)%s0*s0];
  {[n;rb;pm;ps;pw;k] i:n?k; .d.put'[("a1.mean";"a1.sd";"a1.pw";"a1.samp"),\:string k;(pm i;ps i;pw i;rb i)]}[n;rb;pm;ps;pw] each 252 504 2520 25200;};

/ ── A2: normal-inverse-Wishart, closed form against draws ──────────────────────
.d.a2:{[] V:.bp.esig p; v:V@'til 10; se:sqrt v%p`k; dm:D`mu;
  .d.csv["a0_returns";`day,.bp.NM;(enlist til 500),flip R];
  .d.csv["a2_posterior";`name`trueMu`sample`postMean`postSd`drawMean`drawSd`trueVol`postVol;
    (.bp.NM;.bp.MU;252*p`rb;252*p`m;252*se;252*avg dm;252*dev each flip dm;sqrt .bp.SIG@'til 10;sqrt 252*v)];
  .d.put'[("a2.kn";"a2.nun";"a2.muA";"a2.sampA";"a2.sdA";"a2.tdf");(p`k;p`nu;252*first p`m;252*first p`rb;252*first se;p[`nu]-9)];
  .d.put["a2.muErrMax";max abs ((avg dm)-p`m)%se%sqrt 1000];
  .d.put["a2.sigErrPct";100*max max abs -1+(avg D`Sig)%V];
  .d.put["a2.relErrMu";avg 252*se%.bp.MU];
  vd:flip {sqrt x@'til 10} each D`Sig; .d.put["a2.relErrVol";avg (dev each vd)%avg each vd];};

/ ── A3: 1,000 draws, 1,000 solves ──────────────────────────────────────────────
.d.a3:{[] W:.bp.wts[o;.bp.DEL;D]; b:.bp.band W; lo:b 1; hi:b 2; hd:b 3;
  .d.csv["a3_bands";`name`truth`sample`postMean`meanDraw`lo`hi`held;(.bp.NM;tw;sw;pt;b 0;lo;hi;hd)];
  .d.csv["a3_weights";.bp.NM;flip W];
  .d.put'[("a3.names";"a3.maxHeld";"a3.minHeld";"a3.width";"a3.ptNames";"a3.swNames";"a3.zeroLo";"a3.always");
    (avg sum each W>0.001;max hd;min hd;avg hi-lo;sum pt>0.001;sum sw>0.001;sum lo<0.001;sum hd>=0.95)];
  .d.put'[("a3.srTruth";"a3.srSample";"a3.srPost";"a3.srClaim";"a3.dist");
    (.bp.tsr tw;.bp.tsr sw;.bp.tsr pt;(252*sw wsum avg R)%sqrt sw wsum SS mmu sw;avg .d.l1[;pt] each W)];
  {[hd;lo;hi;i] .d.put'[.d.nm[;.bp.NM i] each ("a3.held";"a3.pt";"a3.lo";"a3.hi");(hd i;pt i;lo i;hi i)]}[hd;lo;hi] each til 10;
  .d.put["a3.distMu";avg .d.l1[;pt] each .bp.solve[o;.bp.DEL;;S] each 252*D`mu];       / only mu uncertain
  .d.put["a3.distSig";avg .d.l1[;pt] each .bp.solve[o;.bp.DEL;252*p`m] each 252*D`Sig];  / only Sigma
  / the frontier of every one of 80 draws, the truth's, and the posterior mean's
  q:1.5 2 3 4 6 9 14 25 60 400f;
  fr:{[q;g;mu;V] {[g;mu;V;q] w:.bp.solve[o;q;mu;V]; (g;q;sqrt w wsum V mmu w;w wsum mu)}[g;mu;V] each q}[q];
  F:raze fr'[`$string til 80;252*80#D`mu;252*80#D`Sig]; F,:fr[`truth;.bp.MU;.bp.SIG],fr[`postmean;252*p`m;S];
  .d.csv["a3_frontier";`draw`delta`vol`ret;flip F];
  f3:(800#F) where 3=(800#F)[;1]; .d.put["a3.frLo";min f3[;3]]; .d.put["a3.frHi";max f3[;3]];};

/ ── B1: Black-Litterman, two views ─────────────────────────────────────────────
.d.b1:{[] P:(1 -1f,8#0f;0 0 1f,7#0f); Q:0.02 0.05; cf:0.5 0.65;
  b:.bp.bl[S;.bp.WM;.bp.DEL;0.05;P;Q;cf]; f:.bp.solve[o;.bp.DEL];
  w0:f[b`pi;S]; wb:f[b`mu;S]; wi:f[b`mu;S+b`M];
  .d.csv["b1_bl";`name`cap`mkt`pi`post`sample`wBL`wSample;(.bp.NM;.bp.CAP;.bp.WM;b`pi;b`mu;252*avg R;wb;sw)];
  dg:{sqrt x@'til count x}; pv:P mmu b`pi; po:P mmu b`mu; vp:dg b`A; vo:dg b`Om; vq:dg P mmu (b`M) mmu flip P;
  .d.csv["b1_views";`view`prior`priorSd`stated`statedSd`post`postSd;(`AB`C;pv;vp;Q;vo;po;vq)];
  .d.put["b1.mktErr";max abs w0-.bp.WM];
  {[x;k] .d.put'[("b1.prior";"b1.post";"b1.psd";"b1.osd";"b1.qsd"),\:string `AB`C k;x[;k]]}[(pv;po;vp;vo;vq)] each 0 1;
  {[b;wb;n] i:.bp.NM?n; .d.put'[("b1.w";"b1.m";"b1.pi";"b1.mu"),\:string n;(wb i;.bp.WM i;(b`pi) i;(b`mu) i)]}[b;wb] each `A`B`C`D`G;
  .d.put'[("b1.act";"b1.actSample";"b1.names";"b1.maxSample";"b1.withM");
    (.d.l1[wb;.bp.WM];.d.l1[sw;.bp.WM];sum wb>0.001;max sw;max abs wi-wb)];};

/ ── B2: five rules, 100 simulated worlds of 500 + 252 days ──────────────────────
.d.b2:{[] res:{[w] .bp.s:1000+w; .bp.bt[o;S2;.bp.sim 752]} each til 100;
  sr:res`sr; to:res`to; ts:res`tsr;
  .d.csv["b2_worlds";`world`rule`oos`turnover`trueSr;(raze 5#'til 100;500#.bp.RULES;raze sr;raze to;raze ts)];
  {[sr;to;ts;k] n:string .bp.RULES k; q:sr[;k]-sr[;0]; q2:ts[;k]-ts[;0];
    .d.put'[("b2.sr.";"b2.to.";"b2.true.";"b2.one.";"b2.oneTo.";"b2.d.";"b2.se.";"b2.win.";"b2.dt.";"b2.set."),\:n;
      (avg sr[;k];avg to[;k];avg ts[;k];sr[0;k];to[0;k];avg q;.d.se q;avg q>0;avg q2;.d.se q2)]}[sr;to;ts] each til 5;
  .d.put["b2.srsd";sdev sr[;0]]; .d.put["b2.oracle";.bp.tsr tw]; .d.put["b2.scale";1+252%p`k];
  / under this prior the predictive is the plug-in at a higher risk aversion: the same weights
  .d.put["b2.sameAsDelta";max abs .bp.point[o;.bp.DEL*1+252%p`k;p]-.bp.solve[o;.bp.DEL] . .bp.pred[p;252]];};

/ ── B3: Student-t likelihood on four names, .mc.am ──────────────────────────────
.d.b3:{[] ix:0 1 2 3; .bp.s:5; r:100*.bp.simt[500;4;ix];                          / in percent
  a:.bp.p0 4; a:(100*a 0;a 1;a 2;1e4*a 3); pn:.bp.niw[r] . a; lp:.bp.tpost[r] . a;
  .d.csv["b3_returns";.bp.NM ix;flip r];
  L:.mc.chol .bp.esig pn; l:(raze L) where raze (til 4)>=\:til 4; l:@[l;0 2 5 9;log];
  f:.mc.am[lp;(pn`m),l,log 6f;(4#0.02),(10#0.01),0.05;1000;30;60000]; dr:f`draws;
  U:.bp.unpack[4] each dr 30*til 2000; nu:2+exp dr[;14]; m:U[;0]; V:U[;1];
  .bp.s:6; dn:.bp.push[pn;.bp.std[2000;pn`nu;4]]; o4:.bp.open 4;
  g:{[o4;m;V] .bp.solve[o4;.bp.DEL;2.52*m;0.0252*V]}[o4];                          / percent a day -> annual units
  Wn:g'[dn`mu;dn`Sig]; Wt:g'[m;V]; a1:g[pn`m;.bp.esig pn]; a2:g[avg m;avg V]; tr:.bp.solve[o4;.bp.DEL;.bp.MU ix;.bp.SIG[ix;ix]];
  bn:.bp.band Wn; bt:.bp.band Wt; sn:dev each flip dn`mu; st:dev each flip m;
  .d.csv["b3_weights";`name`truth`normal`nLo`nHi`student`tLo`tHi`muN`muNsd`muT`muTsd;
    (.bp.NM ix;tr;a1;bn 1;bn 2;a2;bt 1;bt 2;2.52*pn`m;2.52*sn;2.52*avg m;2.52*st)];
  e:2+0.1*til 60; .d.csv["b3_nu";`nu`density;(0.05+e;10*(sum each (floor 10*nu-2)=/:til 60)%count nu)];
  .d.put'[("b3.nu05";"b3.nu50";"b3.nu95");.mc.qt[0.05 0.5 0.95] nu];
  .d.put'[("b3.acc";"b3.ess";"b3.essMu";"b3.shift";"b3.sdRatio";"b3.volRatio";"b3.maxabs";"b3.wN";"b3.wT";"b3.dN";"b3.dT");
    (f`acc;.mc.ess nu;min .mc.ess each flip dr[;til 4];.d.l1[a2;a1];avg st%sn;avg sqrt ((avg V)@'til 4)%.bp.esig[pn]@'til 4;
     max max abs r;avg bn[2]-bn 1;avg bt[2]-bt 1;.d.l1[a1;tr];.d.l1[a2;tr])]; .qp.free o4`h;};

/ ── C1: Ledoit-Wolf beside the inverse-Wishart ──────────────────────────────────
.d.c1:{[] .bp.s:21; B:{.bp.sim 1000} each til 40; ns:30 60 125 250 500 1000;
  F:{(sum sum {x*x}(252*x)-.bp.SIG)%sum sum .bp.SIG*.bp.SIG};
  g:{[F;n;r] x:n#r; l:.bp.lw x; h:10%10+n; q:l`psi; Sx:l`S;
    (q;n*q%1-q;F Sx;F l`Sig;F (h*(l`m)*.mc.eye 10)+(1-h)*Sx;F .bp.esig .bp.fit x)}[F];
  A:{[g;B;n] avg g[n] each B}[g;B] each ns; A:A[;0 1],'100*sqrt A[;2 3 4 5];
  .d.csv["c1_shrink";`days`psi`impliedDays`iwPsi`errSample`errLW`errIW`errPrior;(ns;A[;0];A[;1];10%10+ns;A[;2];A[;3];A[;4];A[;5])];
  {[n;a] .d.put'[("c1.psi";"c1.days";"c1.S";"c1.LW";"c1.IW";"c1.CC"),\:string n;a]}'[ns;A];};

/ ── C2: rebalance or not, 40 worlds of 500 + 756 days, weekly ────────────────────
.d.c2:{[] res:{[w] .bp.s:5000+w; .bp.rebal[o;S2;.bp.sim 1256]} each til 40;
  O:res[;0]; c:`net`to`cost`share`gross;                          / world x policy x measure
  .d.csv["c2_worlds";`world`policy`net`turnover`costBps`tradeShare`gross;(raze 3#'til 40;120#.bp.POL),flip raze O];
  h:res[2;1]; .d.csv["c2_path";`day`target`weight`lo`hi;(h[;0]-500;h[;1;7];h[;2;7];h[;3;7];h[;4;7])];
  {[O;c;k] .d.put'[("c2.",/:string c),\:".",string .bp.POL k;avg O[;k]]}[O;c] each 0 1 2;
  q:O[;1;0]-O[;0;0]; .d.put["c2.d";avg q]; .d.put["c2.se";.d.se q];
  q:O[;2;0]-O[;0;0]; .d.put["c2.dHold";avg q]; .d.put["c2.seHold";.d.se q];
  q:O[;1;0]-O[;2;0]; .d.put["c2.dBH";avg q]; .d.put["c2.seBH";.d.se q];};

/ ── run, then compare with the mirror ───────────────────────────────────────────
.d.run'[("slow";"A1";"A2";"A3";"B1";"B2";"B3";"C1";"C2");(.d.slow;.d.a1;.d.a2;.d.a3;.d.b1;.d.b2;.d.b3;.d.c1;.d.c2)];
.d.T:([] name:.d.E[;0]; val:.d.E[;1]);
`:bench/numbers.csv 0: csv 0: .d.T;
`:bench/engine.txt 0: enlist "dump.q (KDB-X / kdb+ ",string[.z.K],", OSQP ",.qp.ver[::],")";
.d.X:("SFF";enlist csv) 0: `:bench/expected.csv;
.d.C:update ok:(not null got)&(abs val-got)<=tol+1e-9 from update got:(.d.T[`name]!.d.T`val) name from .d.X;
.d.log:{("FAIL";"PASS")[x`ok],"  ",(16$string x`name),"  q ",(14$.Q.s1 x`got),"  mirror ",(14$.Q.s1 x`val),"  tol ",string x`tol} each .d.C;
`:bayesData.txt 0: (enlist string .z.P),.d.log,(enlist string[sum .d.C`ok]," of ",string[count .d.C]," pass"),.d.err;
if[any not .d.C`ok; -1 .d.log where not .d.C`ok];
-1 "OSQP second attempts: ",string .bp.retries;
-1 string[sum .d.C`ok]," of ",string[count .d.C]," pass; the full log is bayesData.txt";
exit `int$0<count[.d.err]+sum not .d.C`ok;
