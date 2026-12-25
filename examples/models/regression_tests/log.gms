$Title The cuOpt log must reach the GAMS log file, also for failing solves

* num_gpus 2 makes the solve fail on machines with a single GPU (see solve_error.gms),
* where the log used to get lost with LogOption=2. LogOption=4 never wrote it to the file.
$onEcho > logtest.gms
Positive Variable x;
Free Variable z;
Equations obj, c;
obj.. z =e= x;
c..   x =g= 1;
Model m /all/;
option lp = cuopt;
$echo num_gpus %gpus% >  cuopt.opt
$echo presolve 0      >> cuopt.opt
m.optfile = 1;
Solve m minimizing z using lp;
$offEcho

execute.checkErrorLevel '"%gams.sysdir%gams" logtest.gms --gpus=1 lo=2 lf=log12.log > logtest.con';
execute.checkErrorLevel 'grep -q "Solving a problem with 1 constraints" log12.log';
execute.checkErrorLevel '"%gams.sysdir%gams" logtest.gms --gpus=1 lo=4 lf=log14.log > logtest.con';
execute.checkErrorLevel 'grep -q "Solving a problem with 1 constraints" log14.log';
execute.checkErrorLevel '"%gams.sysdir%gams" logtest.gms --gpus=2 lo=2 lf=log22.log > logtest.con';
execute.checkErrorLevel 'grep -q "Solving a problem with 1 constraints" log22.log';
