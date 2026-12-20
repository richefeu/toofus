// STATUS: [ ] STABLE  [x] EXPERIMENTAL  [ ] DRAFT

#ifndef SPARSE_LINEAR_SOLVER_H
#define SPARSE_LINEAR_SOLVER_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>

class SparseLinearSolver {
private:
  std::vector<double> values;   // Non-zero values of the matrix
  std::vector<int> col_indices; // Corresponding column indices (sorted in each row)
  std::vector<int> row_ptrs;    // Row pointers
  int n;                        // Matrix size (n x n)

  struct Triplet {
    int row, col;
    double value;
  };
  std::vector<Triplet> pending; // Added values that are waiting for finalize

public:
  SparseLinearSolver(int size) : n(size) {
    row_ptrs.resize(n + 1, 0);
  }

  // Method to list all values in the sparse matrix
  void list_values() const {
    for (int row = 0; row < n; row++) {
      for (int j = row_ptrs[row]; j < row_ptrs[row + 1]; j++) {
        std::cout << "(" << row << ", " << col_indices[j] << "): " << values[j] << std::endl;
      }
    }
  }

  // Add a value to the matrix at the specified (row, col).
  // The values can be added in any order; they are cumulated when (row, col) is added several times.
  // finalize must then be called before using the matrix
  void add_value(int row, int col, double value) {
    if (value == 0.0) { return; }
    if (row < 0 || row >= n || col < 0 || col >= n) {
      std::cerr << "@SparseLinearSolver::add_value, (" << row << ", " << col << ") is out of range\n";
      return;
    }

    // If the position already exists in the finalized matrix, the value is directly cumulated
    auto first = col_indices.begin() + row_ptrs[row];
    auto last  = col_indices.begin() + row_ptrs[row + 1];
    auto it    = std::lower_bound(first, last, col);
    if (it != last && *it == col) {
      values[it - col_indices.begin()] += value;
      return;
    }

    pending.push_back({row, col, value});
  }

  // Build the compressed rows with all the added values
  void finalize() {
    if (pending.empty()) { return; }

    std::vector<Triplet> all;
    all.reserve(values.size() + pending.size());
    for (int row = 0; row < n; row++) {
      for (int j = row_ptrs[row]; j < row_ptrs[row + 1]; j++) { all.push_back({row, col_indices[j], values[j]}); }
    }
    all.insert(all.end(), pending.begin(), pending.end());
    pending.clear();

    std::stable_sort(all.begin(), all.end(), [](const Triplet &a, const Triplet &b) {
      return (a.row != b.row) ? a.row < b.row : a.col < b.col;
    });

    values.clear();
    col_indices.clear();
    std::fill(row_ptrs.begin(), row_ptrs.end(), 0);
    for (size_t i = 0; i < all.size(); i++) {
      if (i > 0 && all[i].row == all[i - 1].row && all[i].col == all[i - 1].col) {
        values.back() += all[i].value;
      } else {
        values.push_back(all[i].value);
        col_indices.push_back(all[i].col);
        row_ptrs[all[i].row + 1]++;
      }
    }
    for (int i = 1; i <= n; i++) { row_ptrs[i] += row_ptrs[i - 1]; }
  }

  // Matrix-vector multiplication: result = A * x
  void multiply(const std::vector<double> &x, std::vector<double> &result) const {
    result.assign(n, 0.0);
    for (int row = 0; row < n; row++) {
      for (int j = row_ptrs[row]; j < row_ptrs[row + 1]; j++) { result[row] += values[j] * x[col_indices[j]]; }
    }
  }

  // Conjugate Gradient Solver (CG) for solving Ax = b
  bool solve_CG(const std::vector<double> &b, std::vector<double> &x, double tol = 1e-6, int max_iter = 1000) const {
    std::vector<double> r(n), p(n), Ap(n);
    x.resize(n, 0.0);
    multiply(x, Ap);
    for (int i = 0; i < n; i++) { r[i] = b[i] - Ap[i]; }
    p             = r;
    double rs_old = std::inner_product(r.begin(), r.end(), r.begin(), 0.0);
    if (std::sqrt(rs_old) < tol) { return true; } // x is already the solution

    for (int iter = 0; iter < max_iter; iter++) {
      multiply(p, Ap);
      double pAp = std::inner_product(p.begin(), p.end(), Ap.begin(), 0.0);
      if (pAp == 0.0) { return false; } // the matrix is singular (or not positive-definite)
      double alpha = rs_old / pAp;
      for (int i = 0; i < n; i++) { x[i] += alpha * p[i]; }
      for (int i = 0; i < n; i++) { r[i] -= alpha * Ap[i]; }

      double rs_new = std::inner_product(r.begin(), r.end(), r.begin(), 0.0);
      if (std::sqrt(rs_new) < tol) { return true; }

      double beta = rs_new / rs_old;
      for (int i = 0; i < n; i++) { p[i] = r[i] + beta * p[i]; }

      rs_old = rs_new;
    }
    return false;
  }
};

#endif // SPARSE_LINEAR_SOLVER_H

#if 0

#include <iostream>

int main() {
  int size = 3;
  SparseLinearSolver solver(size);

  solver.add_value(0, 0, 4);
  solver.add_value(0, 1, 1);
  solver.add_value(1, 0, 1);
  solver.add_value(1, 1, 3);
  solver.add_value(1, 2, 1);
  solver.add_value(2, 1, 1);
  solver.add_value(2, 2, 2);

  solver.finalize();
  solver.list_values();

  std::vector<double> b = {1, 2, 3};
  std::vector<double> x(size, 0);

  if (solver.solve_CG(b, x)) {
    std::cout << "Solution trouvée : ";
    for (double xi : x) std::cout << xi << " ";
    std::cout << std::endl;
  } else {
    std::cout << "Échec de convergence.\n";
  }

  return 0;
}

#endif
