// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

// Copyright (C) <vincent.richefeu@3sr-grenoble.fr>
//
// This file is part of TOOFUS (TOols OFten USued)
//
// It can not be copied and/or distributed without the express
// permission of the authors.
// It is coded for academic purposes.
//
// Note
// Without a license, the code is copyrighted by default.
// People can read the code, but they have no legal right to use it.
// To use the code, you must contact the author directly and ask permission.

#ifndef POLYREG_HPP
#define POLYREG_HPP

#include <cmath>
#include <iomanip>
#include <iostream>
#include <utility>
#include <vector>

namespace {

/// @fn      polyreg
/// @brief   Polynomial Fit
/// @return  'a' as a vector of n+1 coefficients
///          n is the degree of Polynomial
void polyreg(std::vector<double> &x, std::vector<double> &y, int n, std::vector<double> &a) {
  a.assign(n + 1, 0.0); // values of the final coefficients
  if (x.size() != y.size()) {
    std::cerr << "@polyreg, vectors x and y are not the same size." << std::endl;
    return;
  }
  int N = (int)(x.size());

  // store the values of N,sigma(xi),sigma(xi^2),sigma(xi^3)....sigma(xi^2n)
  std::vector<double> X(2 * n + 1, 0.0);
  // store sigma(yi),sigma(xi*yi),sigma(xi^2*yi)...sigma(xi^n*yi)
  std::vector<double> Y(n + 1, 0.0);
  for (int j = 0; j < N; j++) {
    double xpow = 1.0;
    for (int i = 0; i < 2 * n + 1; i++) {
      X[i] += xpow;
      if (i <= n) Y[i] += xpow * y[j];
      xpow *= x[j];
    }
  }

  std::vector<std::vector<double>> B(n + 1, std::vector<double>(n + 2)); // augmented Normal matrix of the equations
  for (int i = 0; i <= n; i++) {
    for (int j = 0; j <= n; j++) {
      B[i][j] = X[i + j];
      // Build the Normal matrix by storing the corresponding coefficients
      // at the right positions except the last column of the matrix
    }
  }

  // Load the values of Y as the last column of B(Normal Matrix but augmented)
  for (int i = 0; i <= n; i++) B[i][n + 1] = Y[i];

  // n is made n+1 because the Gaussian Elimination part below was for n equations,
  // but here n is the degree of polynomial and for n degree we get n+1 equations
  n = n + 1;

  // Gaussian Elimination with partial pivoting to solve the set of linear equations
  for (int i = 0; i < n - 1; i++) {
    int imax = i;
    for (int k = i + 1; k < n; k++) {
      if (fabs(B[k][i]) > fabs(B[imax][i])) imax = k;
    }
    if (imax != i) std::swap(B[i], B[imax]);

    for (int k = i + 1; k < n; k++) {
      double t = B[k][i] / B[i][i];
      for (int j = i; j <= n; j++) B[k][j] -= t * B[i][j];
    }
  }

  // Back-substitution
  for (int i = n - 1; i >= 0; i--) {
    a[i] = B[i][n];
    for (int j = i + 1; j < n; j++) a[i] -= B[i][j] * a[j];
    a[i] /= B[i][i];
  }
}

} // end of unnamed namespace

#endif /* end of include guard: POLYREG_HPP */
