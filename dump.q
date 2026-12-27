/ dump.q — the tests. One line each, PASS or FAIL, then timings; dumpResults.txt keeps them.
/ Run: q dump.q
system"l eig.q";
.t.L:(); .t.F:0;
.t.out:{-1 x; .t.L,:enlist x;}
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;"f"$r 1;0w]; p:e<=tol; .t.F+:not p;
  .t.out(54$name),(-14$string e),(-9$string tol),"  ",$[p;"PASS";"FAIL"],$[r 0;"";"  '",r 1];}
.t.mx:{max abs raze x}
.t.show:{.t.out each -1_"\n"vs .Q.s x;}
system"c 40 200";

.t.out"q ",string[.z.K]," of ",string .z.k;
.t.out"1 - by hand";
.t.run["sym (2 1;1 2): values 3 and 1";{.t.mx 3 1f-.eig.sym[(2 1f;1 2f)]`val};1e-15];
.t.run["svd (3 4;0 5): values 3r5 and r5";{.t.mx sqrt[45 5f]-.eig.svd[(3 0f;4 5f)]`S};1e-14];
.t.run["power iteration finds the first of them";{abs sqrt[45f]-.eig.top[(3 0f;4 5f);1e-13]0};1e-13];

.t.out"2 - the SVD";
A:.lab.mat[3;8;40]; f:.eig.svd A;
.t.run["U S V' = X, 40 x 8";{.t.mx A-flip[f`V]mmu f[`S]*f`U};1e-13];
.t.run["U'U = I";{.t.mx .gv.eye[8]-f[`U]mmu flip f`U};1e-13];
.t.run["V'V = I";{.t.mx .gv.eye[8]-f[`V]mmu flip f`V};1e-13];
.t.run["S squared = eigenvalues of X'X (givens.q)";{.t.mx(f[`S]*f`S)-.eig.sym[A mmu flip A]`val};1e-11];
.t.run["V = eigenvectors of X'X";{.t.mx f[`V]-.eig.sym[A mmu flip A]`vec};1e-11];
.t.run["wide matrix, 8 x 40";{g:.eig.svd B:flip A; .t.mx B-flip[g`V]mmu g[`S]*g`U};1e-13];
.t.run["power iteration, top 3";{.t.mx(3#f`S)-.eig.tops[A;3;1e-10]`S};1e-9];
.t.run["columns 1e-9 apart: svd keeps the small one";{abs -1+1e9*last .eig.svd[.lab.lauchli 1e-9]`S};1e-6];
.t.run["columns 1e-9 apart: X'X loses it entirely";{C:.lab.lauchli 1e-9; abs last .eig.sym[C mmu flip C]`val};0f];

.t.out"3 - the yield curve";
Y:value flip .lab.curve[7;500]; p:.eig.pca Y;
.t.run["shares sum to 1";{abs 1-sum p`share};1e-14];
.t.run["var(e) = eigenvalue, by direct projection";{.t.mx(p`val)-var each .eig.score[p;Y;9]};1e-11];
.t.run["scores uncorrelated";{s:.eig.score[p;Y;3]; .t.mx(cor/)each(s 0 1;s 0 2;s 1 2)};1e-13];
.t.run["three factors, share";{abs .96-sum 3#p`share};.01];
.t.show ([]tenor:.lab.ten;level:p[`vec]0;slope:p[`vec]1;curvature:p[`vec]2);
.t.out"share    "," "sv string 4#p`share;
w:.lab.fly p; .t.out"fly, 2s and 30s per unit of 10s   "," "sv string w;
fl:{[w] Y[5]-(w[0]*Y 1)+w[1]*Y 8}; s3:.eig.score[p;Y;3];
.t.run["fly has no level or slope in it";{v:p`vec; .t.mx v[0 1;5]-(w[0]*v[0 1;1])+w[1]*v[0 1;8]};1e-13];
.t.show ([]fly:`half`pca;vol:dev each(fl .5 .5;fl w);level:(fl[.5 .5]cor s3 0;fl[w]cor s3 0);slope:(fl[.5 .5]cor s3 1;fl[w]cor s3 1));

hx:Y 5; hy:Y 8; b1:(hx cov hy)%var hx; b2:(hx cov hy)%var hy; h1:.eig.tls[hx;hy];
.t.run["hedge: the two orthogonal ratios multiply to 1";{abs 1-h1*.eig.tls[hy;hx]};1e-13];
.t.out"30s on 10s "," "sv(string b1;"  10s on 30s, inverted ";string 1%b2;"  orthogonal ";string h1);

.t.out"4 - factors and noise";
E:.lab.eq[11;100;600]; X:E[`ret][;til 200]; c:.eig.clean X;
.t.run["cleaned variances = sample variances";{.t.mx(c[`cov]@'til 100)-(.eig.cov X)@'til 100};1e-12];
.t.out"band edge ",string[c`edge],"   above it ",string[c`kept],"   above 1 ",string sum 1<c`val;
.t.out"largest  "," "sv string 9#c`val;
G:.lab.mat[21;100;200]; g:.eig.pca .eig.z G;
.t.run["pure noise: largest eigenvalue near the edge";{abs -1+first[g`val]%last .eig.mp[.5;1]};.05];
.t.out"pure noise: largest ",string[first g`val],"  smallest ",string[last g`val],"  above 1 ",string sum 1<g`val;
.t.out"band, q = 1/2   "," "sv string .eig.mp[.5;1];
Bx:.lab.expo E; h:til 300; FR:.eig.pinv[Bx;1e-10]mmu E`ret;
.t.show ([]factor:`market`value`momentum`sec0`sec1`sec2`sec3;r2:.lab.r2[E`ret;FR;7]);
V7:7#.eig.pca[E[`ret][;h]]`vec;
.t.show ([]model:`statistical`fundamental;first300:.lab.fitted[;E[`ret][;h]]each(V7;Bx);last300:.lab.fitted[;E[`ret][;300+h]]each(V7;Bx));
W:.lab.walk[E;200;20];
.t.run["backtest: cleaned beats sample";{(%/)W[`vol]1 0};.9];
.t.run["sample risk = truth / sqrt 1-q, in 5%";{abs -1+(W[`vol]0)*sqrt[.5]%W[`vol]3};.05];
.t.show W;

.t.out"5 - dependent columns";
D:enlist[100#1f],"f"$(til[100]mod 5)=/:til 5; ret:E[`ret][;0]; r:.eig.ls[D;ret;1e-10];
.t.run["market and five sectors: rank 5 of 6";{abs 5-r`rank};0f];
.t.run["free direction is (1 -1 -1 -1 -1 -1)/r6";{.t.mx abs[first r`free]-1%sqrt 6};1e-14];
.t.run["same fit as the five sectors alone";{.t.mx(r[`b]mmu D)-.hh.ls[1_D;ret]mmu 1_D};1e-13];
z0:first r`free; b0:r[`b]-z0*sum[1_r`b]%sum 1_z0;
.t.run["slide along it until sectors sum to 0";{abs sum 1_b0};1e-13];
.t.run["and the fit has not moved";{.t.mx(b0 mmu D)-r[`b]mmu D};1e-13];
.t.run["pinv: X X+ X = X";{.t.mx D-flip flip[D]mmu .eig.pinv[D;1e-10]mmu flip D};1e-13];
.t.show ([]col:`market`s0`s1`s2`s3`s4;shortest:r`b;sumzero:b0;hhls:.hh.ls[D;ret]);

Z:.eig.center value flip .lab.curve[31;1000]; Zx:Z til[9]except 5; Zy:Z 5;
g3:({1%x};.eig.ridge 200f;.eig.drop 3); bs:.eig.fit[Zx[;til 30];Zy til 30]each g3;
.t.run["ridge by SVD = ridge by its own equations";{A:Zx[;til 30]; .t.mx(bs 1)-.hh.ls[(A mmu flip A)+200*.gv.eye 8;A mmu Zy til 30]};1e-10];
.t.show ([]method:`all`ridge`three;size:sqrt sum each bs*bs;fit30:{sqrt avg v*v:Zy[til 30]-x mmu Zx[;til 30]}each bs;next970:{sqrt avg v*v:Zy[30+til 970]-x mmu Zx[;30+til 970]}each bs);

.t.out"6 - streaming";
R:.eig.fold[1f]/[.eig.new 9;{Y[;x]}each 25 cut til 500]; l:.eig.live R;
.t.run["20 batches: eigenvalues of the whole day";{.t.mx p[`val]-l`val};1e-11];
.t.run["20 batches: eigenvectors, top 3";{.t.mx(3#p`vec)-3#l`vec};1e-11];
.t.run["the mean comes free";{.t.mx l[`mean]-avg each Y};1e-13];
.t.run["subscriber, table batches";{.eig.cols:.lab.tcol; .eig.upd each 25 cut .lab.curve[7;500]; .t.mx p[`val]-.eig.now[]`val};1e-11];

V1:7#.eig.pca[E[`ret][;til 300]]`vec; V2:7#.eig.pca[E[`ret][;300+til 300]]`vec; Vt:.eig.turn[V1;V2];
.t.run["turned factors span the same space";{.t.mx(flip[V2]mmu V2)-flip[Vt]mmu Vt};1e-13];
.t.run["and are still perpendicular";{.t.mx .gv.eye[7]-Vt mmu flip Vt};1e-13];
.t.out"cosines between the spaces  "," "sv string .eig.cosines[V1;V2];
.t.show ([]factor:1+til 7;before:abs sum each V1*V2;turned:sum each V1*Vt);

.t.out"7 - timings, ms";
tm:{string system"t:",string[y]," ",x};
.t.out"svd, 200 x 100             ",tm["f:.eig.svd X";1];
.t.out"clean, 200 x 100           ",tm[".eig.clean X";1];
.t.out"top 3 by power, 200 x 100  ",tm[".eig.tops[.eig.center X;3;1e-9]";1];
M:.lab.mat[5;9;1000000];
.t.out"pca, 1m x 9                ",tm[".eig.pca M";1];
.t.out"fold 1 curve, 1000 times   ",tm[".eig.fold[1f;R;Y[;enlist 7]]";1000];
.t.out"live pca from R, 1000 times ",tm[".eig.live R";1000];
.t.out $[.t.F;string[.t.F]," FAILED";"all passed"];
`:dumpResults.txt 0: .t.L;
exit .t.F
