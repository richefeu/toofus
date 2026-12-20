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

#include <cmath>
#include <string>
#include <vector>

/// Polar plot of the distribution of the directions of some vectors.
///
/// The probability density P(theta), with theta in [0, 2 pi] from the x-axis, is a Fourier series whose coefficients are
/// the means of cos(n theta) and sin(n theta) over the vectors: it is periodic, and its integral is 1.
/// The curve is r = P(theta), that is, a circle of radius 1 / (2 pi) when all the directions are equally probable.
class AngularDistributionPlotter {
public:
  /// @param normals    The vectors. Their lengths do not matter, and the null ones are ignored
  /// @param polyDegree Degree of the trigonometric polynomial (the larger, the more details, and the more noise)
  AngularDistributionPlotter(const std::vector<vec2r> &normals, int polyDegree = 3)
      : normals(normals), polyDegree(polyDegree) {
    calculateAngularPDF();
  }

  void generatePlot(const std::string &filename) {
    SVGPlot plot;
    plot.width      = 400;
    plot.height     = 400;
    plot.xlabel     = "";
    plot.ylabel     = "";
    plot.showGrid   = true;
    plot.showBox    = true;
    plot.hasMarkers = false;

    std::vector<double> x, y;
    double rmax = 0.0;
    for (size_t i = 0; i < angles.size(); i++) {
      x.push_back(pdf[i] * cos(angles[i]));
      y.push_back(pdf[i] * sin(angles[i]));
      if (pdf[i] > rmax) rmax = pdf[i];
    }
    if (!(rmax > 0.0)) rmax = 1.0;

    // Same range in both directions, with a round interval (1, 2 or 5 times a power of 10)
    double tick = std::pow(10.0, std::floor(std::log10(rmax)));
    if (rmax / tick < 2.0) tick *= 0.5;
    else if (rmax / tick > 5.0) tick *= 2.0;
    double range       = tick * std::ceil(1.05 * rmax / tick);
    plot.xRangeMin     = -range;
    plot.xRangeMax     = range;
    plot.yRangeMin     = -range;
    plot.yRangeMax     = range;
    plot.xTickInterval = tick;
    plot.yTickInterval = tick;
    int precision      = (int)std::ceil(-std::log10(tick) - 1e-9);
    if (precision < 0) precision = 0;
    plot.xTicksPrecision = precision;
    plot.yTicksPrecision = precision;

    plot.generate(x, y, filename);
  }

  /// The angles (one per degree, in radians, from 0 to 2 pi) and the probability densities
  const std::vector<double> &getAngles() const {
    return angles;
  }
  const std::vector<double> &getPdf() const {
    return pdf;
  }

private:
  std::vector<vec2r> normals;
  int polyDegree;
  std::vector<double> angles;
  std::vector<double> pdf;

  void calculateAngularPDF() {
    // 1. Angles of the vectors, from -pi to pi
    std::vector<double> allAngles;
    for (const vec2r &normal : normals) {
      if (normal.x != 0.0 || normal.y != 0.0) allAngles.push_back(std::atan2(normal.y, normal.x));
    }
    if (allAngles.empty()) return;

    // 2. Coefficients of the Fourier series
    const int degree = (polyDegree > 0) ? polyDegree : 0;
    std::vector<double> a(degree + 1, 0.0), b(degree + 1, 0.0);
    for (double angle : allAngles) {
      for (int n = 1; n <= degree; ++n) {
        a[n] += std::cos(n * angle);
        b[n] += std::sin(n * angle);
      }
    }

    // 3. Density at evenly spaced angles
    const double factor = 2.0 / (double)allAngles.size();
    for (int deg = 0; deg <= 360; ++deg) {
      double angle = deg * M_PI / 180.0;
      double sum   = 1.0;
      for (int n = 1; n <= degree; ++n) {
        sum += factor * (a[n] * std::cos(n * angle) + b[n] * std::sin(n * angle));
      }
      // A truncated series can be slightly negative where there are no vectors
      angles.push_back(angle);
      pdf.push_back(sum > 0.0 ? sum / (2.0 * M_PI) : 0.0);
    }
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


