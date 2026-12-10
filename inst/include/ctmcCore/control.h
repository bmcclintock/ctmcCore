#ifndef CTMCCORE_CONTROL_H
#define CTMCCORE_CONTROL_H

// Run control for the (OpenMP-parallel) propagation engines: user interrupts and the cap on
// the uniformization series length.
//
// Interrupts: only the thread that runs R (OpenMP thread 0, or the only thread) asks R whether
// Ctrl-C / Esc was pressed, inside R_ToplevelExec() so R never longjmps out of C++ / OpenMP
// code. It then sets *abort, which every thread polls and stops at. After the parallel region
// the entry point throws (Rcpp::internal::InterruptedException, or the cap error).
//
// Cap: the cost of one time step is linear in alpha * dt (the expected number of uniformized
// jumps), so absurd parameter values (e.g. poor starting values) could otherwise make one
// evaluation run for hours. cap(alpha) returns true (and aborts all threads) when alpha exceeds
// max_at; max_at <= 0 disables the cap.
//
// Typical use:
//   volatile int abort = 0, over = 0; double over_at = 0.0;
//   #pragma omp parallel
//   { ctmc::Ctl ctl{&abort, omp_get_thread_num() == 0, max_unif, &over, &over_at}; ... }
//   if (over) Rcpp::stop("<pkg>_unif_cap: ... %.3g ... %.3g", over_at, max_unif);
//   if (abort) throw Rcpp::internal::InterruptedException();

#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include <Rinternals.h>
#include <R_ext/Utils.h>

namespace ctmc {

inline void chk_int_fn(void*) { R_CheckUserInterrupt(); }

// TRUE if the user requested an interrupt. Safe to call from C++ (never longjmps); call it
// only from the thread that runs R.
inline bool user_interrupt() { return R_ToplevelExec(chk_int_fn, NULL) == FALSE; }

struct Ctl {
  volatile int* abort;           // shared abort flag polled by all threads
  bool main;                     // this thread may call R (check for interrupts)
  double max_at = 0.0;           // cap on alpha * dt per step; <= 0: none
  volatile int* over = nullptr;  // set when a step exceeds max_at (then abort is set too)
  double* over_at = nullptr;     // the offending alpha * dt (for the error message)

  inline bool stop() {
    if (main && !*abort && user_interrupt()) *abort = 1;
    return *abort != 0;
  }
  // Returns true (and aborts all threads) if alpha exceeds the cap.
  inline bool cap(double alpha) {
    if (max_at > 0.0 && over != nullptr && alpha > max_at) {
      if (!*over) *over_at = alpha;
      *over = 1;
      *abort = 1;
      return true;
    }
    return false;
  }
};

}  // namespace ctmc

#endif  // CTMCCORE_CONTROL_H
