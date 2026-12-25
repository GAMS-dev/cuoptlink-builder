"""Tests of the cuOpt link (gmscuopt.c) that need neither a GPU nor the cuOpt libraries.

The link is compiled together with fake_cuopt.c, which returns the answers given by a test and records
what the link sends. So this tests the link, not cuOpt. Needs gcc, a GAMS system and the cuOpt headers
(from a virtual environment as described in CONTRIBUTING.md). The GAMS system is not changed.

Run with:
    python3 tests/test-link.py -g /path/to/gams [-v]
"""

from __future__ import annotations

import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NOBOUND = "-1e20"  # cuOpt's value for "no bound"
# cuOpt termination statuses
INFEASIBLE, TIME_LIMIT, PRIMAL_FEASIBLE, FEASIBLE_FOUND = "2", "5", "7", "8"

gams_dir = ""  # copy of the GAMS system with the link under test

LP = """
Positive Variables x, y; Free Variable z; Equations obj, c1, c2;
obj.. z =e= 3*x + 2*y + 7;
c1..  x + 4*y =g= 2;
c2..  5*x =l= 6;
x.up = 9;
Model m /all/;
"""
MIP = """
Integer Variables x, y; Free Variable z; Equations obj, c1;
obj.. z =e= 3*x + 2*y;
c1..  x + y =g= 2;
Model m /all/;
"""
SOLVE_LP = "Solve m using lp minimizing z;"
SOLVE_MIP = "Solve m using mip minimizing z;"
REPORT = """
File res /result.txt/; put res; res.nd = 6;
put 'solvestat ' m.solvestat:0:0 / 'modelstat ' m.modelstat:0:0 / 'objest ' m.objest:0 / 'x ' x.l:0 / 'xm ' x.m:0 /;
"""


def build(system_dir: str, target: str) -> None:
    """Create a GAMS system in target that consists of links to system_dir and has the link under test."""
    own = ("gams", "gamsconfig.yaml", "gmscuopt.out", "gmscuopt.run", "optcuopt.def")
    for name in os.listdir(system_dir):
        if name not in own:
            os.symlink(os.path.join(system_dir, name), os.path.join(target, name))
    shutil.copy(os.path.join(system_dir, "gams"), target)  # GAMS looks for its files next to the real file
    shutil.copy(os.path.join(REPO, "assets", "gamsconfig_cuopt.yaml"), os.path.join(target, "gamsconfig.yaml"))
    for name in ("gmscuopt.run", "optcuopt.def"):
        shutil.copy(os.path.join(REPO, "assets", name), target)
    os.chmod(os.path.join(target, "gmscuopt.run"), 0o755)

    api = os.path.join(system_dir, "apifiles", "C", "api")
    includes = []
    for venv in (".venv", "venv", "venvs/*"):
        includes += glob.glob(os.path.join(REPO, venv, "lib/python*/site-packages/libcuopt_*/include"))
    if not includes:
        sys.exit("Could not find the cuOpt headers, see CONTRIBUTING.md for how to install the cuOpt wheels.")
    sources = [os.path.join(REPO, "gmscuopt.c"), os.path.join(REPO, "tests", "fake_cuopt.c")]
    sources += [os.path.join(api, name) for name in ("gmomcc.c", "optcc.c", "gevmcc.c")]
    subprocess.run(
        ["gcc", "-g", "-Wall", *sources, "-o", os.path.join(target, "gmscuopt.out"), "-I", api]
        + [f"-I{path}" for path in includes]
        + ["-Wl,-rpath,$ORIGIN", "-lm", "-lpthread", "-ldl"],
        check=True,
    )


class Result:
    def __init__(self, directory: str) -> None:
        def read(name: str) -> str:
            path = os.path.join(directory, name)
            if not os.path.exists(path):
                return ""
            with open(path, encoding="utf-8") as file:
                return file.read()

        self.log = read("test.log")
        self.listing = read("test.lst")
        self.trace = read("trace.txt")
        self.calls: dict[str, list[str]] = {}  # what the link sent to cuOpt, in order
        for line in read("calls.txt").splitlines():
            name, _, value = line.partition(" ")
            self.calls.setdefault(name, []).append(value)
        self.values = dict(line.split() for line in read("result.txt").splitlines())

    @property
    def status(self) -> tuple[str, str]:
        return self.values["solvestat"], self.values["modelstat"]


class LinkTest(unittest.TestCase):
    def run_gams(self, model: str, options: str = "", lo: int = 2, **answers: str) -> Result:
        """Run a GAMS model with a cuopt.opt file, answers are the FAKE_* variables of fake_cuopt.c."""
        with tempfile.TemporaryDirectory() as directory:
            with open(os.path.join(directory, "test.gms"), "w", encoding="utf-8") as file:
                file.write("option lp=cuopt, rmip=cuopt, mip=cuopt, qcp=cuopt;\n" + model + REPORT)
            with open(os.path.join(directory, "cuopt.opt"), "w", encoding="utf-8") as file:
                file.write(options)
            env = {**os.environ, "FAKE_CALLS": os.path.join(directory, "calls.txt")}
            env.update({f"FAKE_{name}": value for name, value in answers.items()})
            run = subprocess.run(
                [os.path.join(gams_dir, "gams"), "test.gms", f"lo={lo}", "lf=test.log", "optfile=1"],
                cwd=directory,
                env=env,
                capture_output=True,
                text=True,
                timeout=60,
            )
            result = Result(directory)
            self.assertEqual(run.returncode, 0, run.stdout + result.log + result.listing)
            return result


class ModelTest(LinkTest):
    """The model must reach cuOpt unchanged."""

    def test_lp(self):
        calls = self.run_gams(LP + SOLVE_LP).calls
        expected = {
            "sense": "1",
            "offset": "7",
            "objective": "3 2",
            "row_offsets": "0 2 3",
            "col_indices": "0 1 0",
            "values": "1 4 5",
            "row_sense": "GL",
            "rhs": "2 6",
            "lower": "0 0",
            "upper": "9 inf",
            "types": "CC",
        }
        self.assertEqual({name: calls[name] for name in expected}, {k: [v] for k, v in expected.items()})

    def test_mip(self):
        self.assertEqual(self.run_gams(MIP + SOLVE_MIP).calls["types"], ["II"])

    def test_quadratic(self):
        model = """
        Positive Variables x, y; Free Variable z; Equations obj, c1, c2;
        obj.. z =e= 3*sqr(x) + x*y + 2*sqr(y);
        c1..  4*sqr(x) + 5*y =l= 6;
        c2..  x + y =g= 1;
        Model m /all/;
        Solve m using qcp minimizing z;
        """
        calls = self.run_gams(model).calls
        # x*y may be sent as one entry or split into two
        entries = zip(calls["q_rows"][0].split(), calls["q_cols"][0].split(), calls["q_values"][0].split())
        terms: dict[tuple[str, ...], float] = {}
        for row, col, value in entries:
            key = tuple(sorted((row, col)))
            terms[key] = terms.get(key, 0.0) + float(value)
        self.assertEqual(terms, {("0", "0"): 3.0, ("0", "1"): 1.0, ("1", "1"): 2.0})
        self.assertEqual(calls["row_sense"], ["G"])
        self.assertEqual(calls["qcon"], ["L 6"])
        self.assertEqual(calls["qcon_q_values"], ["4"])
        self.assertIn("5", calls["qcon_values"][0].split())


class WarmStartTest(LinkTest):
    def test_duals_are_passed_in_minimization_convention(self):
        for solve, expected in (("lp min", "2 -1"), ("rmip min", "2 -1"), ("lp max", "-2 1"), ("rmip max", "-2 1")):
            with self.subTest(solve=solve):
                statement = f"m.bratio = 0; Solve m using {solve} z;\n"
                result = self.run_gams(LP + statement * 2, X="1 0.5", DUALS="2 -1")
                self.assertEqual(result.calls["initial_dual"][-1], expected)
                self.assertEqual(result.calls["initial_primal"][-1], "1 0.5")

    def test_warning_if_presolve_is_skipped(self):
        for presolve in (1, 2):
            with self.subTest(presolve=presolve):
                result = self.run_gams(LP + "m.bratio = 0;" + SOLVE_LP, f"presolve {presolve}\n")
                self.assertEqual("cuOpt skips Papilo presolve" in result.log, presolve == 1)


class SolveTest(LinkTest):
    def test_lp_with_only_bounds(self):
        model = """
        Positive Variable x; Free Variable z; Equation obj;
        obj.. z =e= 3*x;  x.lo = 1;
        Model m /all/;
        """
        result = self.run_gams(model + SOLVE_LP + SOLVE_LP, X="1", REDUCED_COSTS="3")
        self.assertEqual(result.status, ("1", "1"))
        self.assertEqual(float(result.values["xm"]), 3.0)

    def test_mip_uses_at_least_two_threads(self):
        for threads, expected in ((1, "2"), (2, "2"), (3, "3")):
            with self.subTest(threads=threads):
                result = self.run_gams(f"option threads={threads};" + MIP + SOLVE_MIP)
                self.assertEqual(result.calls["num_cpu_threads"], [expected])
                self.assertEqual(result.status, ("1", "1"))

    def test_marginals_only_for_optimal_points(self):
        result = self.run_gams(LP + SOLVE_LP, X="1 1", REDUCED_COSTS="3 0")
        self.assertEqual(float(result.values["xm"]), 3.0)
        result = self.run_gams(LP + SOLVE_LP, X="1 1", REDUCED_COSTS="3 0", STATUS=PRIMAL_FEASIBLE)
        self.assertEqual(result.status, ("1", "7"))
        self.assertEqual(result.values["xm"], "NA")

    def test_infeasible(self):
        self.assertEqual(self.run_gams(LP + SOLVE_LP, STATUS=INFEASIBLE).status, ("1", "19"))
        self.assertEqual(self.run_gams(MIP + SOLVE_MIP, STATUS=INFEASIBLE, BOUND=NOBOUND).status, ("1", "10"))


class MipStatusTest(LinkTest):
    def solve(self, options: str = "", **answers: str) -> Result:
        return self.run_gams("option optcr=0.1, optca=0;" + MIP + SOLVE_MIP, options, X="100 0", OBJ="300", **answers)

    def test_remaining_gap(self):
        self.assertEqual(self.solve(BOUND="300").status, ("1", "1"))
        self.assertEqual(self.solve(BOUND="299.99999").status, ("1", "1"))
        self.assertEqual(self.solve(BOUND="290").status, ("1", "8"))

    def test_feasible_found(self):
        # cuOpt can report this although the gap tolerance is met
        self.assertEqual(self.solve(STATUS=FEASIBLE_FOUND, BOUND="300").status, ("1", "1"))
        self.assertEqual(self.solve(STATUS=FEASIBLE_FOUND, BOUND="290").status, ("1", "8"))
        result = self.solve("time_limit 5\n", STATUS=FEASIBLE_FOUND, BOUND="200", TIME="5")
        self.assertEqual(result.status, ("3", "8"))

    def test_bound_without_solution(self):
        result = self.solve(STATUS=TIME_LIMIT, BOUND="4.5")
        self.assertEqual(result.status, ("3", "14"))
        self.assertEqual(float(result.values["objest"]), 4.5)
        self.assertEqual(self.solve(STATUS=TIME_LIMIT, BOUND=NOBOUND).values["objest"], "NA")

    def test_trace(self):
        lines = self.solve("miptrace trace.txt\n", BOUND="299.1234567").trace.splitlines()
        fields = [line.split(", ") for line in lines if not line.startswith("*")]
        self.assertEqual([line[1] for line in fields], ["S", "I", "E"])
        self.assertEqual([line[4:] for line in fields], [["na", "na"], ["300", "na"], ["300", "299.1234567"]])

    def test_unusable_trace_file_does_not_stop_the_solve(self):
        result = self.solve("miptrace /nonexistent/trace.txt\n", BOUND="300")
        self.assertEqual(result.status, ("1", "1"))
        self.assertIn("Could not open MIP trace file >/nonexistent/trace.txt<", result.log)


class ErrorTest(LinkTest):
    def test_setup_errors(self):
        for function in ("cuOptCreateSolverSettings", "cuOptCreateProblem", "cuOptSetParameter num_gpus",
                         "cuOptSetFloatParameter time_limit", "cuOptGetIntegerParameter method"):
            with self.subTest(function=function):
                result = self.run_gams("option reslim=5;" + LP + SOLVE_LP, "num_gpus 1\n", FAIL=function)
                self.assertEqual(result.status, ("9", "13"))

    def test_solver_errors(self):
        for function in ("cuOptSolve", "cuOptGetTerminationStatus", "cuOptGetSolveTime", "cuOptGetObjectiveValue",
                         "cuOptGetPrimalSolution", "cuOptGetDualSolution", "cuOptGetReducedCosts"):
            with self.subTest(function=function):
                self.assertEqual(self.run_gams(LP + SOLVE_LP, FAIL=function).status, ("10", "13"))

    def test_long_message(self):
        message = "start " + "x" * 900 + " end"
        self.assertIn(message, self.run_gams(LP + SOLVE_LP, FAIL="cuOptSolve", ERROR=message).log)

    def test_missing_library(self):
        with tempfile.TemporaryDirectory() as directory:
            shutil.copy(os.path.join(gams_dir, "gmscuopt.out"), directory)
            run = subprocess.run([os.path.join(directory, "gmscuopt.out"), "x"], capture_output=True, text=True)
        self.assertEqual(run.returncode, 0)
        self.assertIn("Could not load shared library", run.stderr)


class LogTest(LinkTest):
    LINES = ("first line, 2 rows", "first line, 1 rows")

    def test_log_file_has_the_complete_log_of_each_solve(self):
        # the second model has one row less
        models = LP + SOLVE_LP + "Model m2 /obj, c1/; Solve m2 using lp minimizing z;"
        for lo in (2, 4):
            for fail in ("", "cuOptSolve"):
                with self.subTest(lo=lo, fail=fail):
                    log = self.run_gams(models, lo=lo, FAIL=fail).log
                    found = [line[12:] for line in log.splitlines() if line.startswith("fake cuOpt: ")]
                    expected = []
                    for first in self.LINES:
                        expected += [first, "line from another thread", "last line"]
                    self.assertEqual(found, expected)

    def test_console(self):
        for lo, expected in ((0, ["0"]), (2, ["0"]), (4, ["0"])):
            with self.subTest(lo=lo):
                self.assertEqual(self.run_gams(LP + SOLVE_LP, lo=lo).calls["log_to_console"], expected)
        self.assertNotIn("log_to_console", self.run_gams(LP + SOLVE_LP, lo=3).calls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Test the cuOpt link without a GPU.")
    parser.add_argument("-g", "--gams-dir", default=os.path.dirname(shutil.which("gams") or ""))
    args, remaining = parser.parse_known_args()
    if not args.gams_dir:
        parser.error("no GAMS system found in PATH, please pass --gams-dir")
    with tempfile.TemporaryDirectory() as gams_dir:
        build(os.path.abspath(args.gams_dir), gams_dir)
        unittest.main(argv=sys.argv[:1] + remaining)
