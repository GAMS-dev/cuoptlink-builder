$Title The cuOpt log must reach the GAMS log file, also for failing solves

* num_gpus 2 makes the solve fail on machines with a single GPU (see solve_error.gms),
* where the log used to get lost with LogOption=2. LogOption=4 never wrote it to the file.
$onEcho > logtest.gms
Positive Variable x;
Free Variable z;
Equations obj, c;
obj.. z =e= x;
c..   x =g= 1;
Model m /obj, c/;
option lp = cuopt;
$echo num_gpus %gpus% >  cuopt.opt
$echo presolve 0      >> cuopt.opt
m.optfile = 1;
Solve m minimizing z using lp;
* second solve with another size: its log must not be mixed up with the one of the first solve
Equation c2;
c2..  x =l= 5;
Model m2 /all/;
m2.optfile = 1;
Solve m2 minimizing z using lp;
$offEcho

* each solve must show up exactly once in the log
$onEcho > checklog.sh
for n in 1 2; do
   test "$(grep -c "Solving a problem with $n constraints" $1)" = 1 || exit 1
done
$offEcho

execute.checkErrorLevel '"%gams.sysdir%gams" logtest.gms --gpus=1 lo=2 lf=log12.log > logtest.con';
execute.checkErrorLevel 'sh checklog.sh log12.log';
execute.checkErrorLevel '"%gams.sysdir%gams" logtest.gms --gpus=1 lo=4 lf=log14.log > logtest.con';
execute.checkErrorLevel 'sh checklog.sh log14.log';
execute.checkErrorLevel '"%gams.sysdir%gams" logtest.gms --gpus=2 lo=2 lf=log22.log > logtest.con';
execute.checkErrorLevel 'sh checklog.sh log22.log';
