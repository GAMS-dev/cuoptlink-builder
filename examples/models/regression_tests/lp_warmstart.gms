$Title LP warm starts: PDLP must get usable levels and marginals for min and max problems

* Re-solving from the optimal levels and marginals takes about 6% of the cold start iterations.
* Without the marginals (solver registered with fileType 1001 instead of 1011), or with their
* wrong sign for the max problem, it takes more than 30%.
Set i 'supply' /i1*i60/, j 'demand' /j1*j60/;
Parameter a(i), b(j), c(i,j);
option seed = 7;
b(j)   = uniform(10,50);
a(i)   = sum(j, b(j))/card(i)*uniform(1.05,1.4);
c(i,j) = uniform(1,20);

Positive Variable x(i,j);
Free Variable z;
Equations sup(i), dem(j), objmin, objmax;
sup(i).. sum(j, x(i,j)) =l= a(i);
dem(j).. sum(i, x(i,j)) =g= b(j);
objmin.. z =e=  sum((i,j), c(i,j)*x(i,j));
objmax.. z =e= -sum((i,j), c(i,j)*x(i,j));
Model mMin /sup, dem, objmin/
      mMax /sup, dem, objmax/;
option lp = cuopt, rmip = cuopt;

$onEcho > cuopt.opt
method 1
$offEcho
mMin.optfile = 1;
mMax.optfile = 1;

* bratio=1 suppresses the starting point, bratio=0 always passes it
Scalar cold, obj;
$macro check(m,sense,type) \
   m.bratio = 1; \
   Solve m sense z using type; \
   abort$(m.modelstat <> %modelStat.optimal%) 'cold start not optimal', m.modelstat; \
   cold = m.iterusd; \
   obj = z.l; \
   m.bratio = 0; \
   Solve m sense z using type; \
   abort$(m.modelstat <> %modelStat.optimal%) 'warm start not optimal', m.modelstat; \
   abort$(abs(z.l - obj) > 1e-3*abs(obj)) 'warm start changes the objective', obj, z.l; \
   abort$(m.iterusd > 0.2*cold) 'warm start does not save enough iterations', cold, m.iterusd;

check(mMin,minimizing,lp)
check(mMax,maximizing,lp)
check(mMin,minimizing,rmip)
check(mMax,maximizing,rmip)
