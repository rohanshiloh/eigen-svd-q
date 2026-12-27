/ real.q — the noise band and the backtest on real returns: Kenneth French's daily portfolios.
/ The files are not in this repo, because his site does not allow them to be redistributed. The README has the
/ command that downloads them. Run: q real.q        Faster on several cores: q real.q -s 8
system"l eig.q"; system"c 40 200";
if[0=count .lab.raw; -1"No data: see the README for the download command."; exit 1];
.r.L:(); .r.out:{-1 x; .r.L,:enlist x;}; .r.show:{.r.out each -1_"\n"vs .Q.s x;}
A:.lab.french .lab.ff`ind; B:.lab.french .lab.ff`size;
.r.out"industries ",(" "sv string(count A`ret;count A`date)),"   size and value ",(" "sv string(count B`ret;count B`date)),"   ",string[first A`date]," to ",string last A`date;
.r.out"1 - the band: the last 200 days, as they came and with every column shuffled";
.r.band:{[n;C;T] X:C[;(neg T)#til count C 0]; c:.eig.clean X; s:(.eig.pca .eig.z .lab.shuffle[5;X])`val;
  `portfolios`n`days`top`edge`above`shuffled`edge1!(n;count C;T;first c`val;c`edge;c`kept;first s;last .eig.mp[count[C]%T;1])};
.r.show .r.band .'((`industry;A`ret;200);(`industry;A`ret;1000);(`sizevalue;B`ret;200);(`sizevalue;B`ret;1000));
.r.out"2 - minimum variance, 1996 to 2026: estimate on w days, hold for 20";
.r.walk:{[n;C;w] update portfolios:n,days:w from .lab.roll[C;w;20;()]};
.r.show`portfolios`days xcols raze .r.walk .'((`industry;A`ret;100);(`industry;A`ret;200);(`industry;A`ret;500);(`sizevalue;B`ret;200);(`sizevalue;B`ret;500));
`:realResults.txt 0: .r.L;
exit 0
