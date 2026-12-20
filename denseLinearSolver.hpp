// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

#ifndef DENSE_LINEAR_SOLVER_H
#define DENSE_LINEAR_SOLVER_H

#include <algorithm> // For std::swap
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

class DenseLinearSolver {
private:
  std::vector<double> values; // The matrix values stored in row-major order
  int n;                      // Matrix size (n x n)

public:
  DenseLinearSolver(int size) : n(size) {
    values.resize(n * n, 0.0); // Initialize all values to 0
  }

  // Method to list all values in the dense matrix
  void list_values() const {
    for (int row = 0; row < n; row++) {
      for (int col = 0; col < n; col++) {
        std::cout << "(" << row << ", " << col << "): " << values[row * n + col] << std::endl;
      }
    }
  }

  void pretty_print() const {
    for (int row = 0; row < n; row++) {
      for (int col = 0; col < n; col++) {
        std::cout << values[row * n + col] << " ";
      }
      std::cout << '\n';
    }
  }

  // Add a value to the matrix at the specified (row, col)
  void add_value(int row, int col, double value) {
    if (value == 0.0) {
      return;
    }
    values[row * n + col] += value; // Add value to the position (row, col)
  }

  // Matrix-vector multiplication: result = A * x
  void multiply(const std::vector<double> &x, std::vector<double> &result) const {
    result.assign(n, 0.0);
    for (int row = 0; row < n; row++) {
      for (int col = 0; col < n; col++) {
        result[row] += values[row * n + col] * x[col];
      }
    }
  }

  // Gaussian Elimination with Partial Pivoting (Direct method)
  // It returns false (and x is not modified) if the matrix is singular
  bool solve_Gauss_Pivoting(const std::vector<double> &b, std::vector<double> &x) {
    std::vector<std::vector<double>> augmented(n, std::vector<double>(n + 1));

    // Largest absolute value in each column, used to detect a null pivot
    std::vector<double> col_max(n, 0.0);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        col_max[j] = std::max(col_max[j], std::abs(values[i * n + j]));
      }
    }

    // Form the augmented matrix [A|b]
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        augmented[i][j] = values[i * n + j];
      }
      augmented[i][n] = b[i]; // Add the b vector as the last column
    }

    // Perform Gaussian Elimination with Partial Pivoting
    for (int i = 0; i < n; ++i) {
      // Partial pivoting: find the row with the maximum element in column i
      int max_row = i;
      for (int k = i + 1; k < n; ++k) {
        if (std::abs(augmented[k][i]) > std::abs(augmented[max_row][i])) {
          max_row = k;
        }
      }

      // Swap the current row with the row containing the maximum element
      if (i != max_row) {
        std::swap(augmented[i], augmented[max_row]);
      }

      if (!(std::abs(augmented[i][i]) > n * std::numeric_limits<double>::epsilon() * col_max[i])) {
        return false;
      }

      // Perform the elimination step
      for (int j = i + 1; j < n; ++j) {
        double factor = augmented[j][i] / augmented[i][i];
        for (int k = i; k <= n; ++k) {
          augmented[j][k] -= factor * augmented[i][k];
        }
      }
    }

    // Back substitution
    x.resize(n);
    for (int i = n - 1; i >= 0; --i) {
      x[i] = augmented[i][n] / augmented[i][i];
      for (int j = i - 1; j >= 0; --j) {
        augmented[j][n] -= augmented[j][i] * x[i];
      }
    }

    return true;
  }

  // Conjugate Gradient Solver (CG) for solving Ax = b
  bool solve_CG(const std::vector<double> &b, std::vector<double> &x, double tol = 1e-6, int max_iter = 1000) const {
    std::vector<double> r(n), p(n), Ap(n);
    x.resize(n, 0.0);
    multiply(x, Ap);
    for (int i = 0; i < n; i++) {
      r[i] = b[i] - Ap[i];
    }
    p = r;
    double rs_old = std::inner_product(r.begin(), r.end(), r.begin(), 0.0);
    if (std::sqrt(rs_old) < tol) { return true; } // x is already the solution

    for (int iter = 0; iter < max_iter; iter++) {
      multiply(p, Ap);
      double pAp = std::inner_product(p.begin(), p.end(), Ap.begin(), 0.0);
      if (pAp == 0.0) { return false; } // the matrix is singular (or not positive-definite)
      double alpha = rs_old / pAp;
      for (int i = 0; i < n; i++) {
        x[i] += alpha * p[i];
      }
      for (int i = 0; i < n; i++) {
        r[i] -= alpha * Ap[i];
      }

      double rs_new = std::inner_product(r.begin(), r.end(), r.begin(), 0.0);
      if (std::sqrt(rs_new) < tol) {
        return true;
      }

      double beta = rs_new / rs_old;
      for (int i = 0; i < n; i++) {
        p[i] = r[i] + beta * p[i];
      }

      rs_old = rs_new;
    }
    return false;
  }
};

#endif // DENSE_LINEAR_SOLVER_H

#if 0

#include <iostream>

int main() {
  int size = 3;
  DenseLinearSolver solver(size);

  solver.add_value(0, 1, 1);
  solver.add_value(1, 0, 1);
  solver.add_value(1, 1, 3);
  solver.add_value(1, 2, 1);
  solver.add_value(2, 1, 1);
  solver.add_value(2, 2, 2);

  solver.add_value(0, 0, 4);

  // solver.list_values();
  solver.pretty_print();

  std::vector<double> b = {1, 2, 3};
  std::vector<double> x(size, 0);

  // Use Gaussian Elimination with Partial Pivoting
  if (solver.solve_Gauss_Pivoting(b, x)) {
    std::cout << "Solution found using Gaussian Elimination: ";
    for (double xi : x)
      std::cout << xi << " ";
    std::cout << std::endl;
  } else {
    std::cout << "Convergence failure.\n";
  }

  if (solver.solve_CG(b, x)) {
    std::cout << "Solution trouvée : ";
    for (double xi : x)
      std::cout << xi << " ";
    std::cout << std::endl;
  } else {
    std::cout << "Échec de convergence.\n";
  }

  return 0;
}

#endif
