$Title MIPs stopped within the gap tolerance, best bound without a solution, MIP trace

option mip = cuopt;

* --- Multidimensional knapsack (CPLEX: optimum 1264, root bound about 1276)
Set i /i1*i40/, k /k1*k5/;
Parameter v(i), w(k,i), cap(k);
option seed = 3;
v(i) = uniformInt(20,100);
w(k,i) = uniformInt(10,100);
cap(k) = floor(0.4*sum(i, w(k,i)));
Binary Variable x(i);
Free Variable z;
Equations obj, con(k);
obj..    z =e= sum(i, v(i)*x(i));
con(k).. sum(i, w(k,i)*x(i)) =l= cap(k);
Model m /all/;
m.reslim = 60;

$onEcho > cuopt.opt
miptrace mip_gap.trc
$offEcho
$onEcho > cuopt.op2
miptrace thisdirdoesnotexist/mip_gap.trc
$offEcho

* a gap is left: normal completion, but model status 8 instead of 1
Scalar gap;
m.optcr = 0.1;
m.optfile = 1;
Solve m maximizing z using mip;
gap = abs(m.objest - m.objval)/abs(m.objval);
abort$(m.solvestat <> %solveStat.normalCompletion%) 'gap 0.1: unexpected solve status', m.solvestat;
abort$(gap > 0.1) 'gap 0.1: gap too large', gap;
abort$(gap > 1e-6 and m.modelstat <> %modelStat.integerSolution%) 'gap 0.1: unexpected model status', gap, m.modelstat;
abort$(gap < 1e-7 and m.modelstat <> %modelStat.optimal%) 'gap 0.1: unexpected model status', gap, m.modelstat;

* unknown bounds must be written as na to the trace
execute.checkErrorLevel 'grep -q "^1, S" mip_gap.trc';
execute 'grep -q "1e+20" mip_gap.trc';
abort$(errorLevel = 0) 'MIP trace contains 1e+20 as bound';

* no trace file: solve anyway
m.optfile = 2;
Solve m maximizing z using mip;
abort$(m.solvestat <> %solveStat.normalCompletion%) 'bad trace file: unexpected solve status', m.solvestat;
m.optfile = 0;

* no gap: proven optimal
m.optcr = 0;
Solve m maximizing z using mip;
abort$(m.modelstat <> %modelStat.optimal%) 'gap 0: unexpected model status', m.modelstat;
abort$(abs(m.objval - 1264) > 1e-6) 'gap 0: wrong objective', m.objval;

* --- Equality knapsacks: no solution within the time limit, but there is a bound
Set j /j1*j60/, r /r1*r12/;
Parameter a(r,j);
option seed = 11;
a(r,j) = uniformInt(1,9999);
Binary Variable y(j);
Equations objy, eq(r);
objy..  z =e= sum(j, ord(j)*y(j));
eq(r).. sum(j, a(r,j)*y(j)) =e= floor(sum(j, a(r,j))/2);
Model mEq /objy, eq/;
mEq.reslim = 3;
Solve mEq minimizing z using mip;
abort$(mEq.solvestat <> %solveStat.resourceInterrupt%) 'no solution: unexpected solve status', mEq.solvestat;
abort$(mEq.modelstat <> %modelStat.noSolutionReturned%) 'no solution: unexpected model status', mEq.modelstat;
abort$(not (mEq.objest > 0 and mEq.objest < 1830)) 'no solution: best bound missing', mEq.objest;
