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
 * is set to anything but 0. It is passed the value of the variable and
 * a buffer for a detail of the outcome on the calling rank, for the log.
 */

#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__linux__)
#include <sched.h>
#include <unistd.h>
#include <sys/prctl.h>
#include <sys/syscall.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

/* Outcome of a setting, keep in sync with procctrl.f90 */
#define PROCCTRL_UNSET       0
#define PROCCTRL_APPLIED     1
#define PROCCTRL_UNSUPPORTED 2
#define PROCCTRL_FAILED      3

/* Length of the detail of the outcome of a setting */
#define PROCCTRL_DETAIL_LEN 80

#if defined(__linux__) && defined(SYS_set_mempolicy) && \
  defined(SYS_get_mempolicy)

/* Strict memory policy of the Linux kernel ABI, see <linux/mempolicy.h> */
#define PROCCTRL_MPOL_BIND 2

/* Largest number of CPUs and NUMA nodes handled */
#define PROCCTRL_MAX_CPUS  16384
#define PROCCTRL_MAX_NODES 1024

/* Location of the CPU and NUMA node information */
#ifndef PROCCTRL_SYSFS
#define PROCCTRL_SYSFS "/sys/devices/system"
#endif

#define MASK_BITS (8 * sizeof(unsigned long))
#define MASK_WORDS(nbits) (((nbits) + MASK_BITS - 1) / MASK_BITS)

static void mask_set(unsigned long *mask, long i) {
  mask[i / MASK_BITS] |= 1UL << (i % MASK_BITS);
}

static int mask_test(const unsigned long *mask, long i) {
  return (int) ((mask[i / MASK_BITS] >> (i % MASK_BITS)) & 1UL);
}

/**
 * Read a list of the form "0-3,8,10-11" from a file into a bit mask
 */
static int mask_read(const char *path, unsigned long *mask, long nbits) {
  FILE *fp = fopen(path, "r");
  char *line = NULL, *p, *end;
  size_t n = 0;
  long first, last;

  memset(mask, 0, MASK_WORDS(nbits) * sizeof(unsigned long));
  if (fp == NULL)
    return -1;

  if (getline(&line, &n, fp) > 0) {
    p = line;
    while (*p != '\0' && *p != '\n') {
      first = last = strtol(p, &end, 10);
      if (end == p)
        break;
      if (*end == '-') {
        p = end + 1;
        last = strtol(p, &end, 10);
        if (end == p)
          break;
      }
      for (long i = (first < 0) ? 0 : first; i <= last && i < nbits; i++)
        mask_set(mask, i);
      p = (*end == ',') ? end + 1 : end;
    }
  }

  free(line);
  fclose(fp);
  return 0;
}

/**
 * Write a bit mask as a list of the form "0-3,8,10-11"
 */
static void mask_format(const unsigned long *mask, long nbits,
                        char *buf, size_t len) {
  size_t pos = 0;
  long i = 0, j;
  int w;

  if (len == 0)
    return;
  buf[0] = '\0';

  while (i < nbits) {
    if (!mask_test(mask, i)) {
      i++;
      continue;
    }
    j = i;
    while (j + 1 < nbits && mask_test(mask, j + 1))
      j++;
    if (j > i)
      w = snprintf(buf + pos, len - pos, "%s%ld-%ld", pos ? "," : "", i, j);
    else
      w = snprintf(buf + pos, len - pos, "%s%ld", pos ? "," : "", i);
    if (w < 0 || (size_t) w >= len - pos)
      break;
    pos += (size_t) w;
    i = j + 1;
  }
}

#define PROCCTRL_HAVE_MEMBIND
#endif

/**
 * Disable transparent huge pages for the process
 *
 * Page faults no longer allocate huge pages and khugepaged no longer
 * collapses the memory of the process into huge pages, whatever the
 * system-wide setting is. Huge pages the process already has are kept.
 */
static int procctrl_thp_disable(const char *value, char *detail, size_t len) {
  (void) value;
  (void) detail;
  (void) len;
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

/**
 * Bind the memory of the process to the NUMA nodes it runs on
 *
 * Sets a strict memory policy on the calling thread, restricted to the
 * NUMA nodes of the CPUs the process runs on. Threads created later
 * inherit the policy, so this has to run before any other thread
 * exists. Pages are then only allocated from those nodes, and the
 * kernel leaves automatic NUMA balancing off for a task with an
 * explicit policy. Memory allocated before the call is not moved. The
 * detail names the nodes selected.
 */
static int procctrl_membind(const char *value, char *detail, size_t len) {
#ifdef PROCCTRL_HAVE_MEMBIND
  unsigned long cpus[MASK_WORDS(PROCCTRL_MAX_CPUS)];
  unsigned long node_cpus[MASK_WORDS(PROCCTRL_MAX_CPUS)];
  unsigned long online[MASK_WORDS(PROCCTRL_MAX_NODES)];
  unsigned long has_memory[MASK_WORDS(PROCCTRL_MAX_NODES)];
  unsigned long nodes[MASK_WORDS(PROCCTRL_MAX_NODES)];
  char path[128], list[48];
  int mode = -1, nnodes = 0;

  (void) value;

  /* The CPUs the process runs on are those of the affinity mask of the
     calling thread... */
  memset(cpus, 0, sizeof(cpus));
  if (sched_getaffinity(0, sizeof(cpus), (cpu_set_t *) cpus) != 0)
    return PROCCTRL_FAILED;

#if defined(_OPENMP) && _OPENMP >= 201511
  /* ...and those of the OpenMP places, since an OpenMP runtime may
     already have bound the calling thread to the first place */
  for (int p = 0; p < omp_get_num_places(); p++) {
    int nprocs = omp_get_place_num_procs(p);
    int *ids;

    if (nprocs <= 0)
      continue;
    ids = malloc((size_t) nprocs * sizeof(int));
    if (ids == NULL)
      return PROCCTRL_FAILED;
    omp_get_place_proc_ids(p, ids);
    for (int i = 0; i < nprocs; i++) {
      if (ids[i] >= 0 && ids[i] < PROCCTRL_MAX_CPUS)
        mask_set(cpus, ids[i]);
    }
    free(ids);
  }
#endif

  if (mask_read(PROCCTRL_SYSFS "/node/online", online,
                PROCCTRL_MAX_NODES) != 0)
    return PROCCTRL_UNSUPPORTED;

  /* Select the nodes with at least one of these CPUs */
  memset(nodes, 0, sizeof(nodes));
  for (long n = 0; n < PROCCTRL_MAX_NODES; n++) {
    if (!mask_test(online, n))
      continue;
    snprintf(path, sizeof(path), PROCCTRL_SYSFS "/node/node%ld/cpulist", n);
    if (mask_read(path, node_cpus, PROCCTRL_MAX_CPUS) != 0)
      continue;
    for (size_t w = 0; w < MASK_WORDS(PROCCTRL_MAX_CPUS); w++) {
      if (cpus[w] & node_cpus[w]) {
        mask_set(nodes, n);
        break;
      }
    }
  }

  /* A node without memory cannot be bound to */
  if (mask_read(PROCCTRL_SYSFS "/node/has_memory", has_memory,
                PROCCTRL_MAX_NODES) == 0) {
    for (size_t w = 0; w < MASK_WORDS(PROCCTRL_MAX_NODES); w++)
      nodes[w] &= has_memory[w];
  }

  for (long n = 0; n < PROCCTRL_MAX_NODES; n++)
    nnodes += mask_test(nodes, n);
  if (nnodes == 0)
    return PROCCTRL_FAILED;

  /* The kernel takes the number of bits in the node mask plus one */
  if (syscall(SYS_set_mempolicy, PROCCTRL_MPOL_BIND, nodes,
              (unsigned long) PROCCTRL_MAX_NODES + 1) != 0)
    return PROCCTRL_FAILED;
  if (syscall(SYS_get_mempolicy, &mode, NULL, 0UL, NULL, 0UL) != 0 ||
      mode != PROCCTRL_MPOL_BIND)
    return PROCCTRL_FAILED;

  mask_format(nodes, PROCCTRL_MAX_NODES, list, sizeof(list));
  snprintf(detail, len, "node%s %s", (nnodes > 1) ? "s" : "", list);
  return PROCCTRL_APPLIED;
#else
  (void) value;
  (void) detail;
  (void) len;
  return PROCCTRL_UNSUPPORTED;
#endif
}

static struct {
  const char *env;   /* Variable requesting the setting */
  const char *descr; /* Description, for the log */
  int (*apply)(const char *value, char *detail, size_t len); /* Routine */
  int status;        /* Outcome */
  char detail[PROCCTRL_DETAIL_LEN]; /* Detail of the outcome */
} settings[] = {
  {"NEKO_THP_DISABLE", "Transparent huge pages disabled",
   procctrl_thp_disable, PROCCTRL_UNSET, ""},
  {"NEKO_MEMBIND", "Memory bound to local NUMA nodes",
   procctrl_membind, PROCCTRL_UNSET, ""},
};

#define NSETTINGS ((int) (sizeof(settings) / sizeof(settings[0])))

/**
 * Apply the settings requested through the environment
 */
void procctrl_init(void) {
  for (int i = 0; i < NSETTINGS; i++) {
    const char *value = getenv(settings[i].env);

    settings[i].detail[0] = '\0';
    if (value == NULL || value[0] == '\0' || strcmp(value, "0") == 0) {
      settings[i].status = PROCCTRL_UNSET;
      continue;
    }

    settings[i].status = settings[i].apply(value, settings[i].detail,
                                           sizeof(settings[i].detail));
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
 * its environment variable, its description and the detail of the
 * outcome on the calling rank
 */
int procctrl_get(int i, char *env, char *descr, char *detail, size_t len) {
  if (i < 0 || i >= NSETTINGS)
    return PROCCTRL_UNSET;

  if (len > 0) {
    strncpy(env, settings[i].env, len - 1);
    env[len - 1] = '\0';
    strncpy(descr, settings[i].descr, len - 1);
    descr[len - 1] = '\0';
    strncpy(detail, settings[i].detail, len - 1);
    detail[len - 1] = '\0';
  }

  return settings[i].status;
}
