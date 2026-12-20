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

#ifndef VECTOR_POLAR_PLOT_HPP
#define VECTOR_POLAR_PLOT_HPP

#include "svgPlot.hpp"
#include "vec2.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

class AngularDistributionPlotter {
public:
  AngularDistributionPlotter(const std::vector<vec2r> &normals, int polyDegree = 3)
      : normals(normals), polyDegree(polyDegree) {
    calculateAngularPDF();
  }

  void generatePlot(const std::string &filename) {
    SVGPlot plot;
    plot.width = 400;
    plot.height = 400;
    plot.xlabel = "";
    plot.ylabel = "";
    plot.xRangeMin = -0.1;
    plot.xRangeMax = 0.1;
    plot.yRangeMin = -0.1;
    plot.yRangeMax = 0.1;
    plot.xTickInterval = 0.05;  plot.yTickInterval = 0.05;
    plot.showGrid = true;
    plot.showBox = true;
    plot.hasMarkers = false;

    std::vector<double> x,y;
    for (size_t i = 0 ; i < angles.size();i++) {
      x.push_back(pdf[i]*cos(angles[i]));
      y.push_back(pdf[i]*sin(angles[i]));
    }

    plot.generate(x, y, filename);
  }

private:
  std::vector<vec2r> normals;
  int polyDegree;
  std::vector<double> angles;
  std::vector<double> pdf;

  void calculateAngularPDF() {
    // 1. Calculate angles for all normals
    std::vector<double> allAngles;
    for (const vec2r &normal : normals) {
      double angle = std::acos(normal * vec2r(0, 1)) * (180.0 / M_PI);
      allAngles.push_back(angle);
    }

    // 2. Sort angles in ascending order
    std::sort(allAngles.begin(), allAngles.end());

    // 3. Calculate CDF of angles
    int n = static_cast<int>(allAngles.size());
    std::vector<double> cdf(n);
    std::partial_sum(allAngles.begin(), allAngles.end(), cdf.begin(), [n](double a, double b) { return a + b / n; });

    // 4. Fit a polynomial to the CDF data
    std::vector<double> xValues(n);
    std::iota(xValues.begin(), xValues.end(), 0);
    std::vector<double> coefficients = fitPolynomial(xValues, cdf, polyDegree);

    // 5. Differentiate the fitted curve to obtain the PDF
    std::vector<double> polyDerivativeCoefficients;
    for (size_t i = 1; i < coefficients.size(); ++i) {
      polyDerivativeCoefficients.push_back(coefficients[i] * i);
    }

    // Evaluate the PDF at evenly spaced angles
    double angleStep = 1.0;
    for (double angle = 0.0; angle <= 180.0; angle += angleStep) {
      double pdfValue = evaluatePolynomial(angle, polyDerivativeCoefficients);
      angles.push_back(angle*M_PI/180.0);
      pdf.push_back(pdfValue);
    }
  }

  // Least-squares polynomial fitting (adapted from https://rosettacode.org/wiki/Polynomial_least_squares_fitting#C.2B.2B)
  std::vector<double> fitPolynomial(const std::vector<double> &x, const std::vector<double> &y, int degree) {
    int n = static_cast<int>(x.size());
    std::vector<std::vector<double>> A(degree + 1, std::vector<double>(degree + 1));
    std::vector<double> b(degree + 1);

    for (int i = 0; i <= degree; ++i) {
      for (int j = 0; j <= degree; ++j) {
        for (int k = 0; k < n; ++k) {
          A[i][j] += std::pow(x[k], i + j);
        }
      }
      for (int k = 0; k < n; ++k) {
        b[i] += y[k] * std::pow(x[k], i);
      }
    }

    // Solve linear system using Gaussian elimination
    for (int i = 0; i <= degree; ++i) {
      int maxRow = i;
      for (int j = i + 1; j <= degree; ++j) {
        if (std::fabs(A[j][i]) > std::fabs(A[maxRow][i])) {
          maxRow = j;
        }
      }
      std::swap(A[i], A[maxRow]);
      std::swap(b[i], b[maxRow]);

      for (int j = i + 1; j <= degree; ++j) {
        double factor = A[j][i] / A[i][i];
        for (int k = i; k <= degree; ++k) {
          A[j][k] -= factor * A[i][k];
        }
        b[j] -= factor * b[i];
      }
    }

    std::vector<double> coefficients(degree + 1);
    for (int i = degree; i >= 0; --i) {
      coefficients[i] = b[i];
      for (int j = i + 1; j <= degree; ++j) {
        coefficients[i] -= A[i][j] * coefficients[j];
      }
      coefficients[i] /= A[i][i];
    }

    return coefficients;
  }

  // Evaluate a polynomial at a given x value
  double evaluatePolynomial(double x, const std::vector<double> &coefficients) {
    double result = 0.0;
    for (int i = static_cast<int>(coefficients.size()) - 1; i >= 0; --i) {
      result = result * x + coefficients[i];
    }
    return result;
  }
};

#endif /* end of include guard: VECTOR_POLAR_PLOT_HPP */

#if 0

int main() {
  // Generate a dataset of random normals
  std::vector<vec2r> normals;
  for (int i = 0; i < 1000; ++i) {
    double angle = static_cast<double>(rand()) / RAND_MAX * 2 * M_PI;
    normals.push_back(vec2r(std::cos(angle), std::sin(angle)));
  }

  // Create an instance of AngularDistributionPlotter and generate the plot
  AngularDistributionPlotter plotter(normals, 5);
  plotter.generatePlot("angular_pdf_plot.svg");

  return 0;
}


#endif


