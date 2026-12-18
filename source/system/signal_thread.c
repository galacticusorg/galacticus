// Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
//           2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026
//    Andrew Benson <abenson@carnegiescience.edu>
//
// This file is part of Galacticus.
//
//    Galacticus is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    Galacticus is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with Galacticus.  If not, see <http://www.gnu.org/licenses/>.

//% Implements a thread which handles asynchronous terminating signals outside of signal context.

// The handlers for terminating signals (SIGINT, SIGTERM, SIGXCPU) write messages, allocate memory, close HDF5, and call exit(),
// none of which is async-signal-safe. Run inside a signal handler they deadlock if the signal interrupted a thread which holds a
// lock they need (glibc's malloc arena lock, for example), since that thread can not continue until the handler returns. So,
// the handler installed here only writes the signal number to a pipe (write() is async-signal-safe) and returns, letting the
// interrupted thread continue and release its locks. A dedicated thread reads the pipe and calls the Fortran handler, which then
// runs in normal context. (The crash signals, SIGSEGV etc., are synchronous - the faulting thread can not continue - and are
// not handled this way.)

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <signal.h>
#include <string.h>
#include <unistd.h>

static int    signalPipe[2] = {-1, -1};
static void (*signalCallback)(int) = NULL;

static void signalForward(int signalNumber) {
  //% Signal handler: forward the signal number to the signal-handling thread. Only async-signal-safe functions may be used here.
  int           errnoSaved = errno;
  unsigned char byte       = (unsigned char) signalNumber;
  ssize_t       status     = write(signalPipe[1], &byte, 1);
  (void) status; // If the pipe is full, signals are already waiting to be handled, so this one can be dropped.
  errno = errnoSaved;
}

static void *signalThread(void *argument) {
  //% Wait for signal numbers on the pipe, and call the handler for each, in normal (not signal) context.
  unsigned char byte;
  (void) argument;
  for (;;) {
    ssize_t count = read(signalPipe[0], &byte, 1);
    if        (count == 1                     ) {
      signalCallback((int) byte);
    } else if (count <  0 && errno == EINTR   ) {
      continue;
    } else {
      return NULL;
    }
  }
}

int signalThreadStart(void (*callback)(int), const int *signals, int countSignals) {
  //% Start the signal-handling thread, which calls `callback` for each of the `countSignals` signals listed in `signals`, and
  //% install the forwarding handler for those signals. Returns zero on success (or if the thread was already started), and a
  //% non-zero error number otherwise, in which case no handler has been installed.
  pthread_t        thread;
  pthread_attr_t   attributes;
  sigset_t         maskForwarded, maskSaved;
  struct sigaction action;
  int              i, status;
  if (signalCallback != NULL)
    return 0;
  if (pipe(signalPipe) != 0)
    return errno;
  // The write end must never block in the handler; neither end should be inherited by programs which Galacticus runs.
  if (   fcntl(signalPipe[1], F_SETFL, O_NONBLOCK) != 0
      || fcntl(signalPipe[0], F_SETFD, FD_CLOEXEC) != 0
      || fcntl(signalPipe[1], F_SETFD, FD_CLOEXEC) != 0) {
    status = errno;
    close(signalPipe[0]);
    close(signalPipe[1]);
    return status;
  }
  signalCallback = callback;
  // Start the thread with the forwarded signals blocked, so that the kernel delivers them to other threads (whose handlers
  // forward them here). Other signals are left unblocked, so that a crash in the handler is still reported.
  sigemptyset(&maskForwarded);
  for (i = 0; i < countSignals; i++)
    sigaddset(&maskForwarded, signals[i]);
  pthread_sigmask(SIG_BLOCK, &maskForwarded, &maskSaved);
  pthread_attr_init(&attributes);
  pthread_attr_setdetachstate(&attributes, PTHREAD_CREATE_DETACHED);
  status = pthread_create(&thread, &attributes, signalThread, NULL);
  pthread_attr_destroy(&attributes);
  pthread_sigmask(SIG_SETMASK, &maskSaved, NULL);
  if (status != 0) {
    signalCallback = NULL;
    close(signalPipe[0]);
    close(signalPipe[1]);
    return status;
  }
  memset(&action, 0, sizeof(action));
  action.sa_handler = signalForward;
  action.sa_flags   = SA_RESTART;
  sigemptyset(&action.sa_mask);
  for (i = 0; i < countSignals; i++)
    sigaction(signals[i], &action, NULL);
  return 0;
}
