/ eig.q — the eigendecomposition and the SVD in q: one idea, and what it is good for.
/ A matrix is a list of COLUMNS, as in hh.q and as a kdb+ table already is. Eigenvectors and singular
/ vectors come back as a list of vectors, largest first, each with its largest entry positive.
/ hh.q (reflections) and givens.q (rotations) are unchanged copies from those two articles.
/ Load: q eig.q        Test: q dump.q
system"l hh.q"; system"l givens.q";

/ ======================= small things =======================
.eig.center:{x-avg each x}
.eig.z:{c%sqrt avg each c*c:.eig.center x}                    / mean 0, variance 1, column by column
.eig.sgn:{signum{x first idesc abs x}each x}                  / the sign of each vector's largest entry
.eig.align:{[P;V] V*(-1 1f)0<=sum each P*V}                   / turn V to face the previous vectors P
.eig.turn:{[P;V] f:.eig.svd V mmu flip P; (flip[f`U]mmu f`V)mmu V}  / Procrustes: rotate V's space to face P
.eig.cosines:{[P;V] (.eig.svd V mmu flip P)`S}                / how far apart two spaces are: 1 is not at all
.eig.rebuild:{[d;V] flip[V]mmu d*V}                           / V'DV: a matrix from its spectrum

/ ======================= the top few: power iteration, then deflation =======================
/ One step is v <- X'(Xv), scaled to length 1. X'X itself is never formed.
.eig.pstep:{[C;v] w%sqrt w mmu w:C mmu v mmu C}
.eig.piter:{[C;s] v:.eig.pstep[C;s 0]; (v;max abs v-s 0;1+s 2)}
.eig.top:{[C;tol] j:first idesc sum each C*C; v:C mmu C j;    / start from the longest column
  s:{[tol;s](tol<s 1)&5000>s 2}[tol] .eig.piter[C]/(v%sqrt v mmu v;1f;0);
  u:s[0]mmu C; (sqrt u mmu u;s 0;s 2)}                        / (sigma; v; steps)
.eig.defl:{[C;v] C-v*\:v mmu C}                               / X - (Xv)v': remove that direction
.eig.tops:{[C;k;tol] r:{[tol;s;i] t:.eig.top[s 0;tol]; (.eig.defl[s 0;t 1];s[1],enlist t)}[tol]/[("f"$C;());til k]1;
  v:r[;1]; `S`V`steps!(r[;0];v*.eig.sgn v;r[;2])}

/ ======================= symmetric: Jacobi's rotations, from both sides =======================
.eig.sym:{r:.gv.jacobi x; `val`vec`sweeps!(r 0;r[1]*.eig.sgn r 1;r 2)}

/ ======================= the SVD: Householder to a triangle, then one-sided Jacobi =======================
/ State (W;V;tol;turned). Rotate columns i and j of W until they are perpendicular; V takes the same turns.
.eig.jstep:{[S;p] W:S 0; a:W i:p 0; b:W j:p 1; g:a mmu b; aa:a mmu a; bb:b mmu b;
  if[abs[g]<=S[2]*sqrt aa*bb;:S];                             / already perpendicular
  z:(bb-aa)%2*g; t:$[z<0;-1f;1f]%abs[z]+sqrt 1+z*z;           / the smaller of the two angles
  c:1%sqrt 1+t*t; s:neg t*c;
  (.gv.rot[W;i;j;c;s];.gv.rot[S 1;i;j;c;s];S 2;1+S 3)}
.eig.sweep:{[P;S] .eig.jstep/[(3#S),0;P],1+S 4}
.eig.tri:{[R] n:count R; P:.gv.pairs[n;n];                    / R by rows, as .hh.qr returns it
  S:{(0<x 3)&40>x 4} .eig.sweep[P]/(flip"f"$R;.gv.eye n;n*2.3e-16;1;0);
  s:sqrt sum each S[0]*S 0; o:idesc s; V:S[1]o; g:.eig.sgn V;
  `W`S`V`sweeps!(g*S[0]o;s o;g*V;S 4)}
.eig.svd:{[C] C:"f"$C;
  if[count[C]>count C 0; :`U`S`V`sweeps!.eig.svd[flip C]`V`S`U`sweeps];  / wide: transpose, and swap
  f:.hh.qr C; t:.eig.tri f`R; m:count C 0; n:count C;
  U:.hh.qy[f]each(0f^t[`W]%t`S),\:(m-n)#0f;                   / a zero singular value has no U: zeros
  `U`S`V`sweeps!(U;t`S;t`V;t`sweeps)}

/ ======================= PCA =======================
.eig.pca:{[C] C:.eig.center"f"$C; t:.eig.tri(.hh.qr C)`R; v:s*s:t`S;
  `val`vec`share!(v%count C 0;t`V;v%sum v)}
.eig.score:{[p;C;k] (k#p`vec)mmu .eig.center"f"$C}            / the top k factor series

/ ======================= least squares when the columns are dependent =======================
.eig.keep:{[f;tol] f[`S]>tol*first f`S}
.eig.pinv:{[C;tol] f:.eig.svd C; k:where .eig.keep[f;tol]; flip[f[`V]k]mmu(f[`U]k)%f[`S]k}
.eig.ls:{[C;y;tol] f:.eig.svd C; r:.eig.keep[f;tol]; k:where r;
  `b`rank`cond`free!(flip[f[`V]k]mmu(f[`U;k]mmu"f"$y)%f[`S]k;count k;first[f`S]%last f`S;f[`V]where not r)}

/ one regression, many estimators: g turns the singular values into the weight each direction gets
.eig.ridge:{[lam;s] s%lam+s*s}                                / shrink every direction, the short ones most
.eig.drop:{[k;s] (k>til count s)%s}                           / keep k directions as they are, drop the rest
.eig.fit:{[C;y;g] f:.eig.svd C; flip[f`V]mmu(f[`U]mmu"f"$y)*g f`S}
/ orthogonal regression: y = a + b x with noise in both. The line leaves out the direction of least variance.
.eig.tls:{[x;y] v:last(.eig.pca(x;y))`vec; neg v[0]%v 1}

/ ======================= random matrix theory =======================
.eig.mp:{[q;s2] s2*x*x:1+-1 1*sqrt q}                         / the Marchenko-Pastur band; q is N/T
.eig.clean:{[C] n:count C; T:count C 0; sd:sqrt avg each c*c:.eig.center"f"$C;
  p:.eig.pca C%sd; l:p`val; e:last .eig.mp[n%T;1-first[l]%n]; / the noise is what the market leaves
  k:sum l>e; d:@[l;where l<=e;:;avg l where l<=e];            / flatten the band, keep its total
  R:.eig.rebuild[d;p`vec]; h:sd%sqrt R@'til n;                / and put the diagonal back
  `cov`kept`edge`val!(R*h*\:h;k;e;l)}
.eig.cov:{[C] (c mmu flip c)%count first c:.eig.center"f"$C}
.eig.gmv:{w%sum w:.hh.ls[x;count[x]#1f]}                      / minimum variance, fully invested

/ ======================= streaming: a live PCA from one small triangle =======================
/ Fold (1|X) as hh.q does. The column of ones absorbs the mean; the rest of R is the R of centred X.
.eig.new:{.hh.new 1+x}
.eig.fold:{[lam;R;C] .hh.fold[sqrt[lam]*R;enlist[count[C 0]#1f],C]}
.eig.live:{[R] n:r*r:R[0;0]; t:.eig.tri 1_'1_R; v:t[`S]*t`S;
  `n`mean`val`vec`share!(n;(1_R 0)%r;v%n;t`V;v%sum v)}
/ a tickerplant subscriber: one row per curve or bar, one column per tenor or asset
.eig.cols:`$(); .eig.R:(); .eig.lam:1f; .eig.V:()
.eig.upd:{[x] if[()~.eig.R;.eig.R:.eig.new count .eig.cols];
  .eig.R:.eig.fold[.eig.lam;.eig.R;x .eig.cols];}
.eig.now:{p:.eig.live .eig.R; if[count .eig.V;p[`vec]:.eig.align[.eig.V;p`vec]]; .eig.V:p`vec; p}

/ ======================= lab data: a fixed generator, so q and NumPy print the same digits =======
.lab.unif:{[s;n] (1_n{(48271*x)mod 2147483647}\s)%2147483647}  / Lehmer's generator; s is the seed
.lab.norm:{[s;n] u:.lab.unif[s;2*h:ceiling n%2]; r:sqrt -2*log u 2*til h; a:2*acos[-1]*u 1+2*til h;
  n#(r*cos a),r*sin a}                                        / Box and Muller
.lab.mat:{[s;n;T] (n;T)#.lab.norm[s;n*T]}                     / n columns of T independent normals
.lab.lauchli:{(1f,x,0f;1f,0f,x)}                              / two columns, x apart
/ daily curve changes in basis points: level, slope and curvature shocks, and noise at every tenor
.lab.ten:1 2 3 5 7 10 15 20 30
.lab.tcol:`y1`y2`y3`y5`y7`y10`y15`y20`y30
.lab.curve:{[s;T] a:.lab.ten%4; e:exp neg a; b:(1-e)%a;
  L:(count[a]#1f;b-avg b;(b-e)-avg b-e);
  flip .lab.tcol!(flip[L]mmu 5 7 7*.lab.mat[s;3;T])+1.4*.lab.mat[s+1;count a;T]}
/ equities, percent a day: market, value, momentum, five sectors, and each stock's own noise
.lab.eq:{[s;n;T] x:.eig.z .lab.mat[s;3;n]; beta:1+.25*x 0; sec:til[n]mod 5;
  B:(beta;x 1;x 2),"f"$sec=/:til 5; sd:1.2+.8*.lab.unif[s+1;n];
  F:1 .3 .4 .6 .6 .6 .6 .6*.lab.mat[s+2;8;T];
  r:(flip[B]mmu F)+sd*.lab.mat[s+3;n;T];
  i:x[1 1 2 2]+.6*.lab.mat[s+4;4;n];                          / what a vendor sees: noisy indicators
  `ret`B`F`sd`ind!(r;B;F;sd;`bp`ey`mom12`mom6!i)}
.lab.truth:{[e] v:1 .09 .16 .36 .36 .36 .36 .36; n:count e`sd; (flip[e`B]mmu v*e`B)+(e[`sd]*e`sd)*.gv.eye n}
/ fundamental factors: standardise the indicators, average them, standardise again; sectors sum to zero
.lab.expo:{[e] i:.eig.z value e`ind; s:3_e`B; enlist[e[`B]0],(.eig.z(avg i 0 1;avg i 2 3)),(4#s)-\:s 4}
/ share of each series in Y that the top k principal components of C explain
.lab.r2:{[C;Y;k] F:.eig.score[.eig.pca C;C;k]; F%:sqrt sum each F*F; y:.eig.center Y;
  (sum each x*x:y mmu flip F)%sum each y*y}
/ share of all variance in the columns Y left standing after projecting each day on loadings B
.lab.fitted:{[B;Y] H:flip[B]mmu .eig.pinv[B;1e-10]; sum[sum each x*x:H mmu Y]%sum sum each Y*Y}
/ 10s against 2s and 30s: wing weights that leave no level or slope in the fly, from the top two loadings
.lab.fly:{[p] v:2#p`vec; .hh.ls[(v[;1];v[;8]);v[;5]]}
/ walk forward: estimate on w days, hold for h. pred is the volatility each method promised itself.
/ V is the true covariance when it is known, and () when it is not
.lab.roll:{[C;w;h;V] T:count C 0; n:count C;
  one:{[C;V;w;h;n;t] X:C[;t+til w]; Y:C[;t+w+til h]; c:.eig.clean X; S:.eig.cov X;
    M:(S;c`cov;S); W:(.eig.gmv S;.eig.gmv c`cov;n#1%n); if[count V;M,:enlist V;W,:enlist .eig.gmv V];
    (W mmu Y;sum each abs W;{x mmu y mmu x}'[W;M];c`kept)};
  r:one[C;V;w;h;n]peach h*til(T-w)div h; m:count r[0;1];
  ([]method:m#`sample`cleaned`equal`truth;pred:sqrt avg r[;2];vol:dev each raze each flip r[;0];gross:avg r[;1];kept:m#avg r[;3])}
.lab.walk:{[e;w;h] delete kept from .lab.roll[e`ret;w;h;.lab.truth e]}

/ ======================= real returns: Ken French's daily files, which you download yourself =======
.lab.raw:{x first where{0<count key hsym`$x}each x}("data/raw/";"../bayes-hmm/data/raw/")
.lab.file:{[z] t:system"unzip -p ",.lab.raw,z,"_CSV.zip"; h:first where t like",*"; l:(h+1)_t; / the first table
  l:(first where not l like"[12][0-9]*")#l; if["\r"=last first l;l:-1_'l]; X:(("J",(sum","=t h)#"F");",")0:l;
  (X 0;`$trim each 1_","vs(t h)except"\r";1_X)}
/ from December 1995, in percent; a portfolio with a missing day is left out, never filled
.lab.french:{[z] f:.lab.file z; k:where 19951201<=f 0; X:f[2][;k]; ok:where not any each X<=-99; `date`name`ret!(f[0]k;f[1]ok;X ok)}
.lab.ff:`ind`size!("49_Industry_Portfolios_daily";"100_Portfolios_10x10_Daily")
/ put each column in its own random order: the tails stay, the correlations go
.lab.shuffle:{[s;C] {x iasc y}'[C;(count C;count C 0)#.lab.unif[s;(count C)*count C 0]]}
