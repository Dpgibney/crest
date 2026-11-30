/*
 * Default for how idle OpenMP threads wait: asleep (OMP_WAIT_POLICY=passive)
 * instead of spinning.
 *
 * The parallel loops of CREST are coarse (whole optimizations and MDs) with
 * serial work in between, so nothing is gained by threads that spin while they
 * have no work. But if the CPUs of a run are shared with anything else - another
 * job on the machine, or more threads than CPUs - spinning threads use up their
 * time slices and the thread that has work waits for a CPU: an 8-thread search
 * pinned to 8 CPUs with one other process busy on one of them took 3 to 5 times
 * as long (alanine dipeptide 4.6 -> 22.1 s, furosemide 14.1 -> 49.1 s; 5.0 and
 * 15.9 s with passive waiting). On a quiet machine passive waiting takes the
 * same wall time and less CPU time, and the results are the same.
 *
 * The OpenMP runtime reads its settings when the program is loaded, before the
 * main program runs, and offers no call to change this one later. In a
 * statically linked executable (the default build) a constructor with a
 * priority runs before the runtime's own, which has none, and sets the variable
 * there, unless the user has set OMP_WAIT_POLICY (or one of its variants) or
 * GOMP_SPINCOUNT. With a shared libgomp the runtime is initialized first and
 * this has no effect; set OMP_WAIT_POLICY=passive in the environment then.
 * "OMP_DISPLAY_ENV=verbose crest --version" shows what is in use: it prints
 * GOMP_SPINCOUNT = '0' for passive waiting (300000 is libgomp's own default).
 *
 * The main program calls crest_wait_policy_restore() first thing: it removes
 * the variable again if it was set here, so that programs started by CREST
 * (xtb, ORCA, ...) get the environment the user gave.
 */
#include <stdlib.h>

static int crest_wait_policy_set = 0;

__attribute__((constructor(101)))
static void crest_wait_policy_default(void)
{
  if (getenv("OMP_WAIT_POLICY") != NULL || getenv("OMP_WAIT_POLICY_ALL") != NULL
      || getenv("OMP_WAIT_POLICY_DEV") != NULL || getenv("OMP_WAIT_POLICY_DEV_0") != NULL
      || getenv("GOMP_SPINCOUNT") != NULL)
    return;
  if (setenv("OMP_WAIT_POLICY", "passive", 1) == 0)
    crest_wait_policy_set = 1;
}

/* returns 1 if the default above was applied (and removes it from the environment) */
int crest_wait_policy_restore(void)
{
  if (crest_wait_policy_set != 1)
    return 0;
  unsetenv("OMP_WAIT_POLICY");
  crest_wait_policy_set = 2;
  return 1;
}
