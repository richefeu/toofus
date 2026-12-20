#include "KStest.hpp"
#include "anova.hpp"
#include "fitCDF.hpp"
#include <iostream>
#include <random>

int main() {
  std::mt19937 gen(1);
  std::normal_distribution<double> N(5.0, 2.0);
  std::uniform_real_distribution<double> U(0.0, 10.0);
  std::vector<double> a(500), b(500);
  for (double &x : a) x = N(gen);
  for (double &x : b) x = U(gen);

  // Are the two samples drawn from the same distribution?
  double D, p;
  KSTWO(a, b, D, p);
  std::cout << "KS test:  D = " << D << ", p < 0.01: " << (p < 0.01 ? "yes" : "no") << '\n';

  // Fit of a cumulative distribution
  std::vector<double> P;
  double r;
  fit_cdf(a, P, "gaussian", D, p, r);
  std::cout << "Gaussian: mean = " << P[0] << ", stddev = " << P[1] << ", r = " << r << '\n';

  // Do the groups have the same mean?
  std::vector<std::vector<double>> groups = {{6, 8, 4, 5, 3, 4}, {8, 12, 9, 11, 6, 8}, {13, 9, 11, 8, 7, 12}};
  anovaResult res;
  anova::test(groups, res);
  std::cout << "ANOVA:    F(" << res.df_treatment << ", " << res.df_residual << ") = " << res.F << ", p = " << res.p
            << '\n';
  return 0;
}
