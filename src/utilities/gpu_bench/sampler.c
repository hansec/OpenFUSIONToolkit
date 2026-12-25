/*------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------*/
/* Wall-clock sampling profiler for the main thread of each process, loaded with LD_PRELOAD (Linux, glibc).
   Environment: SAMPLER_OUT (output prefix), SAMPLER_EXE (only sample executables whose path contains this),
   SAMPLER_US (interval, default 5000 us). Read the output with phase_split.py.
   Output: <prefix>.<pid>.smp with records {double time; int32 n; int32 pad; void *addr[n]}, and the
   executable part of /proc/self/maps in <prefix>.<pid>.maps, both completed at a normal exit. */
#define _GNU_SOURCE
#include <execinfo.h>
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>
#ifndef sigev_notify_thread_id
#define sigev_notify_thread_id _sigev_un._tid
#endif
#define MAX_DEPTH 64
#define BUF_SIZE (1 << 20)

static int out_fd = -1;
static char *buf;
static size_t buf_pos;
static timer_t timer_id;
static char prefix[512];

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9*t.tv_nsec;
}

static void flush_buf(void) {
  if (buf_pos) {
    ssize_t rc = write(out_fd, buf, buf_pos);
    (void)rc;
    buf_pos = 0;
  }
}

static void handler(int sig, siginfo_t *info, void *context) {
  void *addr[MAX_DEPTH];
  struct { double t; int n, pad; } head;
  (void)sig; (void)info; (void)context;
  head.t = now();
  head.n = backtrace(addr, MAX_DEPTH);
  head.pad = 0;
  size_t need = sizeof head + head.n*sizeof(void *);
  if (buf_pos + need > BUF_SIZE) flush_buf();
  memcpy(buf + buf_pos, &head, sizeof head);
  memcpy(buf + buf_pos + sizeof head, addr, head.n*sizeof(void *));
  buf_pos += need;
}

static void save_maps(void) {
  char path[600], line[4096];
  snprintf(path, sizeof path, "%s.%d.maps", prefix, getpid());
  FILE *in = fopen("/proc/self/maps", "r"), *out = fopen(path, "w");
  if (in && out)
    while (fgets(line, sizeof line, in))
      if (strstr(line, "r-xp")) fputs(line, out);
  if (in) fclose(in);
  if (out) fclose(out);
}

__attribute__((constructor)) static void sampler_init(void) {
  const char *out = getenv("SAMPLER_OUT"), *match = getenv("SAMPLER_EXE"), *interval = getenv("SAMPLER_US");
  char exe[512], path[600];
  void *addr[4];
  if (!out) return;
  ssize_t len = readlink("/proc/self/exe", exe, sizeof exe - 1);
  if (len < 0) return;
  exe[len] = 0;
  if (match && !strstr(exe, match)) return;
  unsetenv("LD_PRELOAD"); /* Do not sample child processes */
  snprintf(prefix, sizeof prefix, "%s", out);
  snprintf(path, sizeof path, "%s.%d.smp", prefix, getpid());
  out_fd = open(path, O_CREAT|O_TRUNC|O_WRONLY, 0644);
  buf = malloc(BUF_SIZE);
  if (out_fd < 0 || !buf) { out_fd = -1; return; }
  backtrace(addr, 4); /* Loads libgcc now, which is not safe in the handler */
  struct sigaction act;
  memset(&act, 0, sizeof act);
  act.sa_sigaction = handler;
  act.sa_flags = SA_RESTART|SA_SIGINFO;
  sigaction(SIGRTMIN + 7, &act, NULL);
  struct sigevent event;
  memset(&event, 0, sizeof event);
  event.sigev_notify = SIGEV_THREAD_ID;
  event.sigev_signo = SIGRTMIN + 7;
  event.sigev_notify_thread_id = syscall(SYS_gettid);
  timer_create(CLOCK_MONOTONIC, &event, &timer_id);
  long us = interval ? atol(interval) : 5000;
  struct itimerspec spec = {{us/1000000, (us%1000000)*1000}, {us/1000000, (us%1000000)*1000}};
  timer_settime(timer_id, 0, &spec, NULL);
}

__attribute__((destructor)) static void sampler_fini(void) {
  if (out_fd < 0) return;
  timer_delete(timer_id);
  flush_buf();
  close(out_fd);
  save_maps();
}
