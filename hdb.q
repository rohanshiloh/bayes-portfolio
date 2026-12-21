/ hdb.q — real returns for the labs: trades in a date-partitioned HDB -> daily bars -> a returns matrix
/ usage:  q bayes.q          then   \l hdb.q
/   b:.hb.bars[5012; `AAPL`MSFT`JPM`XOM; 2024.11.01 2026.11.30]       ask an HDB process
/   r:.hb.rets[b;([] sym:`$();date:`date$();factor:`float$())]           then  W:.bp.wts[.bp.open count r`syms;.bp.DEL;.bp.draw[.bp.fit r`ret;1000]]
/ Assumes a table trade, partitioned by date, with columns time, sym, price, size. Change .hb.q if yours differ.
/ The close here is the day's last print in the table, not the primary auction's price; filter by condition code if you keep one.

.hb.q:{[s;d] 0!select px:last price, vol:sum size by date, sym from trade where date within d, sym in s};
.hb.bars:{[h;s;d] w:hopen h; r:@[w;(.hb.q;s;d);{[w;e] hclose w; 'e}[w]]; hclose w; r};   / runs on the HDB, one row a name a day

/ splits, table (sym;date;factor): 4-for-1 on its ex-date is factor 4. Prices before the ex-date are divided by it.
/ Without this a split is a -75% day, and one such day moves mu and Sigma for as long as it stays in the window.
.hb.adj:{[b;sp] f:{[sp;s;d] prd 1f,exec factor from sp where sym=s, date>d}[sp]'[b`sym;b`date]; update px:px%f from b};
/ wide, one row a day. A day on which any name has no print is dropped, not filled: a filled price is a zero
/ return that never happened. Dropping it makes the next return span two days.
.hb.rets:{[b;sp] b:.hb.adj[b;sp]; s:asc distinct b`sym;
  g:exec s#sym!px by date from b;
  P:flip (value g)s; k:where not any each null P; P:`float$P k;
  if[21>count P; '"hdb: fewer than 21 complete days"];
  `syms`date`ret!(s;1_(key g) k;-1+(1_P)%-1_P)};

/ caps for Lab B1, from shares outstanding (a dictionary sym -> shares) and the last close
.hb.cap:{[b;sh] px:exec last px by sym from `date xasc b; px*sh key px};
