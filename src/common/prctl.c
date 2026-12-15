/*
 Copyright (c) 2026, The Neko Authors
 All rights reserved.

 Redistribution and use in source and binary forms, with or without
 modification, are permitted provided that the following conditions
 are met:

   * Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.

   * Redistributions in binary form must reproduce the above
     copyright notice, this list of conditions and the following
     disclaimer in the documentation and/or other materials provided
     with the distribution.

   * Neither the name of the authors nor the names of its
     contributors may be used to endorse or promote products derived
     from this software without specific prior written permission.

 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 POSSIBILITY OF SUCH DAMAGE.
*/

/**
 * Process control: operating system settings of the running process,
 * each requested through its own environment variable.
 *
 * To add a setting, write a routine applying it and add a row to the
 * table below. A routine is called once, at start-up, if its variable
 * is set to anything but 0, and is passed the value of the variable.
 */

#include <stdlib.h>
#include <string.h>

#if defined(__linux__)
#include <sys/prctl.h>
#endif

/* Outcome of a setting, keep in sync with procctrl.f90 */
#define PROCCTRL_UNSET       0
#define PROCCTRL_APPLIED     1
#define PROCCTRL_UNSUPPORTED 2
#define PROCCTRL_FAILED      3

/**
 * Disable transparent huge pages for the process
 *
 * Page faults no longer allocate huge pages and khugepaged no longer
 * collapses the memory of the process into huge pages, whatever the
 * system-wide setting is. Huge pages the process already has are kept.
 */
static int procctrl_thp_disable(const char *value) {
  (void) value;
#if defined(__linux__) && defined(PR_SET_THP_DISABLE)
  if (prctl(PR_SET_THP_DISABLE, 1, 0, 0, 0) != 0)
    return PROCCTRL_FAILED;
  if (prctl(PR_GET_THP_DISABLE, 0, 0, 0, 0) != 1)
    return PROCCTRL_FAILED;
  return PROCCTRL_APPLIED;
#else
  return PROCCTRL_UNSUPPORTED;
#endif
}

static struct {
  const char *env;                 /* Variable requesting the setting */
  const char *descr;               /* Description, for the log */
  int (*apply)(const char *value); /* Routine applying the setting */
  int status;                      /* Outcome */
} settings[] = {
  {"NEKO_THP_DISABLE", "Transparent huge pages disabled",
   procctrl_thp_disable, PROCCTRL_UNSET},
};

#define NSETTINGS ((int) (sizeof(settings) / sizeof(settings[0])))

/**
 * Apply the settings requested through the environment
 */
void procctrl_init(void) {
  for (int i = 0; i < NSETTINGS; i++) {
    const char *value = getenv(settings[i].env);

    if (value == NULL || value[0] == '\0' || strcmp(value, "0") == 0) {
      settings[i].status = PROCCTRL_UNSET;
      continue;
    }

    settings[i].status = settings[i].apply(value);
  }
}

/**
 * Return the number of known settings
 */
int procctrl_size(void) {
  return NSETTINGS;
}

/**
 * Return the outcome of setting @a i (zero based), with the name of
 * its environment variable and its description
 */
int procctrl_get(int i, char *env, char *descr, size_t len) {
  if (i < 0 || i >= NSETTINGS)
    return PROCCTRL_UNSET;

  if (len > 0) {
    strncpy(env, settings[i].env, len - 1);
    env[len - 1] = '\0';
    strncpy(descr, settings[i].descr, len - 1);
    descr[len - 1] = '\0';
  }

  return settings[i].status;
}
