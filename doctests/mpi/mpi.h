// This is NOT a real MPI library. It only contains what profiler.hpp needs, to test it without MPI.
// There are 2 processes: this one (rank 0), and an imaginary one, whose values of type double are 3 times bigger
#ifndef FAKE_MPI_H
#define FAKE_MPI_H

typedef int MPI_Comm;
typedef int MPI_Datatype;
typedef int MPI_Op;
const MPI_Comm MPI_COMM_WORLD = 0;
const MPI_Datatype MPI_DOUBLE = 0, MPI_UNSIGNED_LONG = 1;
const MPI_Op MPI_MIN = 0, MPI_MAX = 1, MPI_SUM = 2;

inline bool &fakeSameTimers() {
  static bool same = true;
  return same;
}
inline int &fakeRank() {
  static int rank = 0;
  return rank;
}
inline int MPI_Comm_rank(MPI_Comm, int *rank) {
  *rank = fakeRank();
  return 0;
}
inline int MPI_Comm_size(MPI_Comm, int *size) {
  *size = 2;
  return 0;
}
template <class T> void fakeReduce(T mine, T other, T *res, MPI_Op op) {
  if (op == MPI_SUM) *res = mine + other;
  else *res = ((mine < other) == (op == MPI_MIN)) ? mine : other;
}
inline int MPI_Allreduce(const void *send, void *recv, int, MPI_Datatype type, MPI_Op op, MPI_Comm) {
  if (type == MPI_DOUBLE) {
    const double v = *(const double *)send;
    fakeReduce(v, 3.0 * v, (double *)recv, op);
  } else {
    const unsigned long v = *(const unsigned long *)send;
    fakeReduce(v, fakeSameTimers() ? v : v + 1, (unsigned long *)recv, op);
  }
  return 0;
}

#endif
