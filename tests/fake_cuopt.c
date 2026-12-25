// Stand-in for the cuOpt library, to test the GAMS link without a GPU (see test-link.py).
// It does not solve anything: the answers come from FAKE_* environment variables, and everything
// the link sends is appended to the file FAKE_CALLS, one call per line.
#include <math.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <cuopt/mathematical_optimization/cuopt_c.h>

#define MAX_PARAMS 200

typedef struct { int rows, cols, is_mip; } problem_t;
typedef struct
{
  int count;
  char name[MAX_PARAMS][64], value[MAX_PARAMS][512];
  cuOptMIPGetSolutionCallback callback;
  void *callback_data;
} settings_t;

// The defaults of cuOpt that the link queries
static const char *DEFAULTS[][2] = {
  {CUOPT_METHOD, "0"}, {CUOPT_NUM_GPUS, "1"}, {CUOPT_PRESOLVE, "-1"}, {CUOPT_DUAL_POSTSOLVE, "1"},
  {CUOPT_TIME_LIMIT, "inf"}, {CUOPT_WORK_LIMIT, "inf"}, {CUOPT_NODE_LIMIT, "2147483647"},
  {CUOPT_MIP_ABSOLUTE_GAP, "1e-10"}, {CUOPT_MIP_RELATIVE_GAP, "1e-4"},
  {CUOPT_ABSOLUTE_PRIMAL_TOLERANCE, "1e-4"}, {CUOPT_RELATIVE_PRIMAL_TOLERANCE, "1e-4"},
  {CUOPT_NUM_CPU_THREADS, "-1"}, {CUOPT_LOG_TO_CONSOLE, "1"}, {CUOPT_LOG_FILE, ""}};

static const char *answer(const char *name, const char *otherwise)
{
  const char *value = getenv(name);
  return value ? value : otherwise;
}

// Copies a space separated list of numbers, missing ones are 0
static void answer_vector(const char *name, int n, cuopt_float_t *x)
{
  char *pos = (char *)answer(name, "");
  for (int i = 0; i < n; i++)
    x[i] = strtod(pos, &pos);
}

static void record(const char *format, ...)
{
  FILE *fp = fopen(answer("FAKE_CALLS", "/dev/null"), "a");
  va_list args;
  va_start(args, format);
  vfprintf(fp, format, args);
  va_end(args);
  fclose(fp);
}

static void record_vector(const char *name, int n, const cuopt_float_t *x)
{
  record("%s", name);
  for (int i = 0; i < n; i++)
    record(" %g", x[i] + 0.0); // + 0.0 turns -0 into 0
  record("\n");
}

static void record_indices(const char *name, int n, const cuopt_int_t *x)
{
  record("%s", name);
  for (int i = 0; i < n; i++)
    record(" %d", x[i]);
  record("\n");
}

// FAKE_FAIL names the function that returns an error, optionally with its first argument
static int fails(const char *function, const char *argument)
{
  char call[256];
  snprintf(call, sizeof(call), "%s %s", function, argument);
  const char *fail = answer("FAKE_FAIL", "");
  return !strcmp(fail, function) || !strcmp(fail, call);
}
#define FAIL_IF_ASKED(argument) if (fails(__func__, argument)) return CUOPT_RUNTIME_ERROR

static const char *get(settings_t *s, const char *name)
{
  for (int i = 0; i < s->count; i++)
    if (!strcmp(s->name[i], name))
      return s->value[i];
  for (size_t i = 0; i < sizeof(DEFAULTS) / sizeof(DEFAULTS[0]); i++)
    if (!strcmp(DEFAULTS[i][0], name))
      return DEFAULTS[i][1];
  return NULL;
}

cuopt_int_t cuOptSetParameter(cuOptSolverSettings settings, const char *name, const char *value)
{
  FAIL_IF_ASKED(name);
  settings_t *s = settings;
  int i = 0;
  while (i < s->count && strcmp(s->name[i], name))
    i++;
  if (i == MAX_PARAMS)
    return CUOPT_INVALID_ARGUMENT;
  if (i == s->count)
    s->count++;
  snprintf(s->name[i], sizeof(s->name[i]), "%s", name);
  snprintf(s->value[i], sizeof(s->value[i]), "%s", value);
  record("%s %s\n", name, value);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptSetIntegerParameter(cuOptSolverSettings settings, const char *name, cuopt_int_t value)
{
  FAIL_IF_ASKED(name);
  char text[64];
  snprintf(text, sizeof(text), "%d", value);
  return cuOptSetParameter(settings, name, text);
}

cuopt_int_t cuOptSetFloatParameter(cuOptSolverSettings settings, const char *name, cuopt_float_t value)
{
  FAIL_IF_ASKED(name);
  char text[64];
  snprintf(text, sizeof(text), "%.15g", value);
  return cuOptSetParameter(settings, name, text);
}

cuopt_int_t cuOptGetIntegerParameter(cuOptSolverSettings settings, const char *name, cuopt_int_t *value)
{
  FAIL_IF_ASKED(name);
  const char *text = get(settings, name);
  if (!text)
    return CUOPT_INVALID_ARGUMENT;
  *value = atoi(text);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetFloatParameter(cuOptSolverSettings settings, const char *name, cuopt_float_t *value)
{
  FAIL_IF_ASKED(name);
  const char *text = get(settings, name);
  if (!text)
    return CUOPT_INVALID_ARGUMENT;
  *value = strtod(text, NULL);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetVersion(cuopt_int_t *major, cuopt_int_t *minor, cuopt_int_t *patch)
{
  *major = *minor = *patch = 0;
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptCreateSolverSettings(cuOptSolverSettings *settings)
{
  FAIL_IF_ASKED("");
  *settings = calloc(1, sizeof(settings_t));
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptReadProblem(const char *filename, cuOptOptimizationProblem *problem)
{
  return CUOPT_MPS_FILE_ERROR; // MPS files are not supported
}

cuopt_int_t cuOptCreateProblem(cuopt_int_t rows, cuopt_int_t cols, cuopt_int_t sense, cuopt_float_t offset,
                               const cuopt_float_t *obj, const cuopt_int_t *row_offsets,
                               const cuopt_int_t *col_indices, const cuopt_float_t *values,
                               const char *row_sense, const cuopt_float_t *rhs, const cuopt_float_t *lower,
                               const cuopt_float_t *upper, const char *types,
                               cuOptOptimizationProblem *problem)
{
  FAIL_IF_ASKED("");
  problem_t *p = calloc(1, sizeof(problem_t));
  p->rows = rows;
  p->cols = cols;
  for (int j = 0; j < cols; j++)
    p->is_mip |= types[j] != CUOPT_CONTINUOUS;
  *problem = p;
  record("sense %d\noffset %g\n", sense, offset);
  record_vector("objective", cols, obj);
  record_indices("row_offsets", rows + 1, row_offsets);
  record_indices("col_indices", row_offsets[rows], col_indices);
  record_vector("values", row_offsets[rows], values);
  record("row_sense %.*s\n", rows, row_sense);
  record_vector("rhs", rows, rhs);
  record_vector("lower", cols, lower);
  record_vector("upper", cols, upper);
  record("types %.*s\n", cols, types);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptSetQuadraticObjective(cuOptOptimizationProblem problem, cuopt_int_t n, const cuopt_int_t *rows,
                                       const cuopt_int_t *cols, const cuopt_float_t *values)
{
  FAIL_IF_ASKED("");
  record_indices("q_rows", n, rows);
  record_indices("q_cols", n, cols);
  record_vector("q_values", n, values);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptAddQuadraticConstraint(cuOptOptimizationProblem problem, cuopt_int_t qn, const cuopt_int_t *qrows,
                                        const cuopt_int_t *qcols, const cuopt_float_t *qvalues, cuopt_int_t n,
                                        const cuopt_int_t *cols, const cuopt_float_t *values, char sense,
                                        cuopt_float_t rhs)
{
  FAIL_IF_ASKED("");
  record("qcon %c %g\n", sense, rhs);
  record_vector("qcon_q_values", qn, qvalues);
  record_vector("qcon_values", n, values);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptSetInitialPrimalSolution(cuOptSolverSettings settings, const cuopt_float_t *x, cuopt_int_t n)
{
  FAIL_IF_ASKED("");
  record_vector("initial_primal", n, x);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptSetInitialDualSolution(cuOptSolverSettings settings, const cuopt_float_t *y, cuopt_int_t n)
{
  FAIL_IF_ASKED("");
  record_vector("initial_dual", n, y);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptAddMIPStart(cuOptSolverSettings settings, const cuopt_float_t *x, cuopt_int_t n)
{
  FAIL_IF_ASKED("");
  record_vector("mip_start", n, x);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptSetMIPGetSolutionCallback(cuOptSolverSettings settings, cuOptMIPGetSolutionCallback callback,
                                           void *data)
{
  FAIL_IF_ASKED("");
  ((settings_t *)settings)->callback = callback;
  ((settings_t *)settings)->callback_data = data;
  return CUOPT_SUCCESS;
}

static void write_log(settings_t *s, const char *mode, const char *line)
{
  FILE *fp = fopen(get(s, CUOPT_LOG_FILE), mode);
  if (fp)
  {
    fprintf(fp, "%s\n", line);
    fclose(fp);
  }
  if (atoi(get(s, CUOPT_LOG_TO_CONSOLE)))
  {
    printf("%s\n", line);
    fflush(stdout);
  }
}

// Like cuOpt's concurrent solvers, this logs and reports solutions from another thread
static void *solve_thread(void *settings)
{
  settings_t *s = settings;
  write_log(s, "a", "fake cuOpt: line from another thread");
  if (s->callback)
  {
    cuopt_float_t obj, bound = -1e20; // cuOpt's value for "no bound yet"
    answer_vector("FAKE_OBJ", 1, &obj);
    s->callback(NULL, &obj, &bound, s->callback_data);
  }
  return NULL;
}

cuopt_int_t cuOptSolve(cuOptOptimizationProblem problem, cuOptSolverSettings settings, cuOptSolution *solution)
{
  problem_t *p = problem;
  char line[64];
  pthread_t thread;
  snprintf(line, sizeof(line), "fake cuOpt: first line, %d rows", p->rows);
  usleep(50000); // cuOpt needs some time as well before it opens the log file
  write_log(settings, "w", line); // cuOpt overwrites the log file as well
  pthread_create(&thread, NULL, solve_thread, settings);
  pthread_join(thread, NULL);
  write_log(settings, "a", "fake cuOpt: last line");

  problem_t *s = malloc(sizeof(problem_t));
  *s = *p;
  *solution = s;
  if (p->is_mip && atoi(get(settings, CUOPT_NUM_CPU_THREADS)) == 1) // as cuOpt
    return CUOPT_VALIDATION_ERROR;
  FAIL_IF_ASKED("");
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetErrorString(cuOptSolution solution, char *text, cuopt_int_t size)
{
  snprintf(text, size, "%s", answer("FAKE_ERROR", ""));
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetTerminationStatus(cuOptSolution solution, cuopt_int_t *status)
{
  FAIL_IF_ASKED("");
  *status = atoi(answer("FAKE_STATUS", "1"));
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetSolveTime(cuOptSolution solution, cuopt_float_t *time)
{
  FAIL_IF_ASKED("");
  *time = atof(answer("FAKE_TIME", "0.1"));
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetSolutionIntAttribute(cuOptSolution solution, cuopt_int_t attribute, cuopt_int_t *value)
{
  int is_lp_attribute = attribute == CUOPT_SOLUTION_ATTR_LP_NUM_ITERATIONS;
  if (is_lp_attribute == ((problem_t *)solution)->is_mip)
    return CUOPT_INVALID_ARGUMENT;
  *value = 0;
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetObjectiveValue(cuOptSolution solution, cuopt_float_t *value)
{
  FAIL_IF_ASKED("");
  answer_vector("FAKE_OBJ", 1, value);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetSolutionBound(cuOptSolution solution, cuopt_float_t *value)
{
  FAIL_IF_ASKED("");
  answer_vector("FAKE_BOUND", 1, value);
  return ((problem_t *)solution)->is_mip ? CUOPT_SUCCESS : CUOPT_INVALID_ARGUMENT;
}

cuopt_int_t cuOptGetMIPGap(cuOptSolution solution, cuopt_float_t *value)
{
  FAIL_IF_ASKED("");
  cuopt_float_t obj, bound;
  answer_vector("FAKE_OBJ", 1, &obj);
  answer_vector("FAKE_BOUND", 1, &bound);
  *value = obj == bound ? 0.0 : fabs(obj - bound) / fmax(fabs(obj), fabs(bound));
  return ((problem_t *)solution)->is_mip ? CUOPT_SUCCESS : CUOPT_INVALID_ARGUMENT;
}

cuopt_int_t cuOptGetPrimalSolution(cuOptSolution solution, cuopt_float_t *x)
{
  FAIL_IF_ASKED("");
  answer_vector("FAKE_X", ((problem_t *)solution)->cols, x);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetDualSolution(cuOptSolution solution, cuopt_float_t *y)
{
  FAIL_IF_ASKED("");
  if (((problem_t *)solution)->rows == 0) // as cuOpt
    return CUOPT_INVALID_ARGUMENT;
  answer_vector("FAKE_DUALS", ((problem_t *)solution)->rows, y);
  return CUOPT_SUCCESS;
}

cuopt_int_t cuOptGetReducedCosts(cuOptSolution solution, cuopt_float_t *d)
{
  FAIL_IF_ASKED("");
  answer_vector("FAKE_REDUCED_COSTS", ((problem_t *)solution)->cols, d);
  return CUOPT_SUCCESS;
}

static void destroy(void **ptr)
{
  free(*ptr);
  *ptr = NULL;
}
void cuOptDestroyProblem(cuOptOptimizationProblem *problem) { destroy(problem); }
void cuOptDestroySolverSettings(cuOptSolverSettings *settings) { destroy(settings); }
void cuOptDestroySolution(cuOptSolution *solution) { destroy(solution); }
