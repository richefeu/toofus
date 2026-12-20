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

#ifndef HISTO_HPP
#define HISTO_HPP

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <vector>

#include "cubicSpline.hpp"

/**
@file histo.hpp
EXAMPLE:
@code{.cpp}
int main (int argc, char const *argv[])
{
        std::vector<double> v;
        //for (size_t i = 0 ; i < 1000 ; i++) v.push_back(rand()/(double)RAND_MAX);
        for (size_t i = 0 ; i < 1000 ; i++) v.push_back(i/1000.);

        //histo H = histo::histoNumBins(v, 20, false);
        //histo H = histo::pdfNumBins(v, 4);
        histo H = histo::pdfMaxPerBin(v, 200);
        for (size_t i = 0 ; i < H.data.size() ; i++) std::cout << H.data[i].X << " " << H.data[i].ProbDensity << " " <<
H.data[i].Width << std::endl;

        return 0;
}
@endcode
*/

// +-----+  ^
// |     |  |
// |<-W->|  | P
// |     |  |
// +--+--+  v
//    X
struct bar {
  double X;           // mean position of the bar
  double ProbDensity; // height of the bar
  double Width;       // width of the bar
};

class histo {
public:
  double min{0.0};
  double max{0.0};
  std::vector<bar> data;

  // Ctors
  histo(size_t nbins) {
    data.resize(nbins);
  }
  histo() {}
  void clear() {
    data.clear();
  }

  double entropyShannon() {
    double S = 0.0;
    for (size_t i = 0; i < data.size(); i++) {
      if (data[i].ProbDensity > 0.0) S += data[i].ProbDensity * log10(data[i].ProbDensity);
    }
    return -S;
  }

  /// Fisher information: \int (P')^2 / P dx, computed as 4 \int (d sqrt(P) / dx)^2 dx (no division by P).
  /// The larger, the sharper the distribution; it is 1 / sigma^2 for a Gaussian.
  /// @remark It makes sense for probability densities only (pdf...). Because of the derivative, it is sensitive to the
  ///         noise: use smooth data (pdfSpline), or few bins with many values in each of them
  double entropyFisher() {
    double S = 0.0;
    for (size_t i = 1; i < data.size(); i++) {
      double dx = data[i].X - data[i - 1].X;
      if (!(dx > 0.0) || !(data[i].ProbDensity >= 0.0) || !(data[i - 1].ProbDensity >= 0.0)) continue;
      double dq = sqrt(data[i].ProbDensity) - sqrt(data[i - 1].ProbDensity);
      S += dq * dq / dx;
    }
    return 4.0 * S;
  }

  void save(const char *name) {
    std::ofstream out(name);
    for (size_t i = 0; i < data.size(); i++) {
      if (std::isfinite(data[i].ProbDensity)) {
        out << data[i].X << ' ' << data[i].ProbDensity << ' ' << 0.5 * data[i].Width << '\n';
      }
    }
  }

  // histogram where the number of bins have the same width.
  // The histogram can be normalized (number per bin / total number)
  static histo histoNumBins(std::vector<double> &value, size_t nbins, bool normalize = true) {
    histo H(nbins);
    size_t nb = value.size();
    if (value.empty()) return H;
    std::sort(value.begin(), value.end());
    double fact;
    if (normalize == true && nb > 0) {
      fact = 1.0 / (double)nb;
    } else {
      fact = 1.0;
    }
    H.min           = value[0];
    H.max           = value[nb - 1];
    double binWidth = (H.max - H.min) / (double)nbins;
    double binAbscise;
    double threshold;
    size_t count = 0;
    for (size_t b = 0; b < nbins; b++) {
      binAbscise    = H.min + ((double)b + 0.5) * binWidth;
      size_t amount = 0;
      threshold     = (b + 1 < nbins) ? binAbscise + 0.5 * binWidth : H.max; // H.max has to be in the last bin
      while (count < nb && value[count] <= threshold) {
        ++amount;
        ++count;
      }
      H.data[b].Width       = binWidth;
      H.data[b].X           = binAbscise;
      H.data[b].ProbDensity = (double)amount * fact;
    }
    return H;
  }

  // The pdf is normalized (integration from -infty to infty = 1)
  // and the width of all bins is (max - min) / nbins
  static histo pdfNumBins(std::vector<double> &value, size_t nbins) {
    histo H(nbins);
    if (value.empty()) return H;
    std::sort(value.begin(), value.end());
    H.min           = value[0];
    H.max           = value[value.size() - 1];
    double binWidth = (H.max - H.min) / (double)nbins;
    double binAbscise;
    size_t amount;
    double threshold;
    size_t count = 0;
    for (size_t b = 0; b < nbins; b++) {
      binAbscise = H.min + ((double)b + 0.5) * binWidth;
      amount     = 0;
      threshold  = (b + 1 < nbins) ? binAbscise + 0.5 * binWidth : H.max; // H.max has to be in the last bin
      while (count < value.size() && value[count] <= threshold) {
        ++amount;
        ++count;
      }
      H.data[b].Width       = binWidth;
      H.data[b].X           = binAbscise;
      H.data[b].ProbDensity = (double)amount / binWidth; // a density (not yet normalized)
    }

    // normalization: \int P dx = 1
    double sum = 0.0;
    for (size_t b = 0; b < nbins; b++) {
      if (H.data[b].Width > 0.0) sum += H.data[b].ProbDensity * H.data[b].Width;
    }
    double invSum = 1.0;
    if (sum > 0.0) invSum = 1.0 / sum;
    for (size_t b = 0; b < nbins; b++) H.data[b].ProbDensity *= invSum;

    return H;
  }

  // EXPERIMENTAL !!!!
  // remarque : une meilleur solution serait de fixer nbins à une valeur pas trop grande pour limiter les "vagues"
  // et de faire une optimisation des positions des quelques points de la spline,
  // puis on dérive une fois pour obtenir le pdf
  static void pdfNumBinsSpline(std::vector<double> &value, std::vector<double> &xs, std::vector<double> &ys,
                               int nbSlices) {
    if (value.empty()) return;
    std::sort(value.begin(), value.end());
    std::vector<double> x, y;
    // double deltax = (value[value.size() - 1] - value[0]) / (double)nbSlices;
    double deltax = (value.back() - value.front()) / (double)nbSlices;
    double deltap = 1.0 / (double)nbSlices;
    double pval0  = 0.0;
    double xval0  = value[0];
    for (size_t i = 0; i < value.size(); i++) {
      double pval = (double)i / (double)value.size();
      double xval = value[i];
      if ((pval - pval0) >= deltap || (xval - xval0) >= deltax || i == 0 || i == value.size() - 1) {
        x.push_back(xval);
        y.push_back(pval);
        pval0 = pval;
        xval0 = xval;
      }
    }

    std::vector<SplineSet> cs = spline(x, y);
    std::vector<SplineSet> deriv;
    derivSpline(cs, deriv);
    getSlineCurve(deriv, xs, ys, 10);
  }

  /// Smooth probability density: the cumulative distribution is interpolated by a cubic spline, which is derived.
  ///
  /// The spline passes through nbKnots + 1 points with the same number of values between them. Its slopes are limited
  /// (Fritsch and Carlson, 1980) so that it never decreases: contrary to pdfNumBinsSpline, the density can not be
  /// negative and there are no waves.
  ///
  /// @param value    The values (they get sorted)
  /// @param nbPoints Number of bars of the result. Their height is the mean density over their width, and the area is 1
  /// @param nbKnots  Number of intervals of the spline (the fewer, the smoother). 0 means the cubic root of the number
  ///                 of values
  static histo pdfSpline(std::vector<double> &value, size_t nbPoints = 30, size_t nbKnots = 0) {
    histo H;
    if (value.empty() || nbPoints == 0) return H;
    std::sort(value.begin(), value.end());
    H.min = value.front();
    H.max = value.back();
    if (!(H.max > H.min)) return H; // all the values are the same: there is no density

    const size_t last = value.size() - 1;
    if (nbKnots == 0) nbKnots = std::max((size_t)4, (size_t)std::lround(std::cbrt((double)value.size())));
    if (nbKnots > last) nbKnots = last;

    // Knots of the cumulative distribution
    std::vector<double> x, F;
    for (size_t k = 0; k <= nbKnots; k++) {
      size_t i = (size_t)std::lround((double)k * (double)last / (double)nbKnots);
      double p = (double)i / (double)last;
      if (!x.empty() && !(value[i] > x.back())) { // same value repeated many times
        if (x.size() > 1) F.back() = p;
        continue;
      }
      x.push_back(value[i]);
      F.push_back(p);
    }
    F.back() = 1.0;

    // Slopes at the knots
    const size_t n = x.size() - 1; // number of intervals, at least 1
    std::vector<double> secant(n), slope(n + 1);
    for (size_t i = 0; i < n; i++) secant[i] = (F[i + 1] - F[i]) / (x[i + 1] - x[i]);
    if (n == 1) {
      slope[0] = slope[1] = secant[0];
    } else {
      for (size_t i = 1; i < n; i++) {
        double h0 = x[i] - x[i - 1], h1 = x[i + 1] - x[i];
        slope[i] = (h1 * secant[i - 1] + h0 * secant[i]) / (h0 + h1);
        slope[i] = std::min(slope[i], 3.0 * std::min(secant[i - 1], secant[i]));
      }
      slope[0] = std::min(std::max(1.5 * secant[0] - 0.5 * slope[1], 0.0), 3.0 * secant[0]);
      slope[n] = std::min(std::max(1.5 * secant[n - 1] - 0.5 * slope[n - 1], 0.0), 3.0 * secant[n - 1]);
    }

    // Mean density in each bar, from the increments of the spline
    size_t i        = 0;
    double binWidth = (H.max - H.min) / (double)nbPoints;
    double F0       = 0.0;
    for (size_t b = 0; b < nbPoints; b++) {
      double F1 = 1.0;
      if (b + 1 < nbPoints) {
        double xr = H.min + (double)(b + 1) * binWidth;
        while (i + 1 < n && xr > x[i + 1]) ++i;
        double h = x[i + 1] - x[i];
        double s = (xr - x[i]) / h;
        double r = 1.0 - s;
        F1 = F[i] * (1.0 + 2.0 * s) * r * r + h * slope[i] * s * r * r + F[i + 1] * s * s * (3.0 - 2.0 * s) -
             h * slope[i + 1] * s * s * r;
      }
      bar B;
      B.X           = H.min + ((double)b + 0.5) * binWidth;
      B.Width       = binWidth;
      B.ProbDensity = std::max(F1 - F0, 0.0) / binWidth;
      H.data.push_back(B);
      F0 = F1;
    }
    return H;
  }

  /// The values that are not between min and max are ignored.
  static histo pdfNumBinsRange(std::vector<double> &value, size_t nbins, double min, double max) {
    histo H(nbins);
    if (value.empty()) return H;
    std::sort(value.begin(), value.end());
    H.min           = min;
    H.max           = max;
    double binWidth = (H.max - H.min) / (double)nbins;
    double binAbscise;
    size_t amount;
    double threshold;
    size_t count = 0;
#ifndef TOOFUS_LEGACY_NUMERICS // they were counted in the first bin
    while (count < value.size() && value[count] < min) ++count;
#endif
    for (size_t b = 0; b < nbins; b++) {
      binAbscise = H.min + ((double)b + 0.5) * binWidth;
      amount     = 0;
      threshold  = (b + 1 < nbins) ? binAbscise + 0.5 * binWidth : H.max; // H.max has to be in the last bin
      while (count < value.size() && value[count] <= threshold) {
        ++amount;
        ++count;
      }
      H.data[b].Width       = binWidth;
      H.data[b].X           = binAbscise;
      H.data[b].ProbDensity = (double)amount / binWidth; // a density (not yet normalized)
    }

    // normalization: \int P dx = 1
    double sum = 0.0;
    for (size_t b = 0; b < nbins; b++) {
      if (H.data[b].Width > 0.0) sum += H.data[b].ProbDensity * H.data[b].Width;
    }

    double invSum = 1.0;
    if (sum > 0.0) { invSum = 1.0 / sum; }
    for (size_t b = 0; b < nbins; b++) H.data[b].ProbDensity *= invSum;

    return H;
  }

  static histo pdfMaxPerBin(std::vector<double> &value, size_t maxEltPerBin) {
    histo H;
    if (value.empty()) return H;
    std::sort(value.begin(), value.end());
    H.min              = value[0];
    H.max              = value[value.size() - 1];
    double x0          = H.min;
    double x1          = H.min;
    size_t ivalue      = 0;
    size_t prev_ivalue = 0, amount = 0;
    bar B;
    while (ivalue < value.size()) {
      ivalue = prev_ivalue + maxEltPerBin;
      if (ivalue >= value.size()) { ivalue = value.size() - 1; }
      x1     = value[ivalue];
      amount = ivalue - prev_ivalue;
      if (amount == 0) break;
      B.Width = x1 - x0;
      B.X     = 0.5 * (x0 + x1);
      if (B.Width > 0.0) B.ProbDensity = (double)amount / B.Width; // a density (not yet normalized)
      else B.ProbDensity = NAN;
      H.data.push_back(B);
      x0          = x1;
      prev_ivalue = ivalue;
    }

    // normalization: \int P dx = 1
    double sum = 0.0;
    for (size_t b = 0; b < H.data.size(); b++) {
      if (H.data[b].Width > 0.0) sum += H.data[b].ProbDensity * H.data[b].Width;
    }
    double invSum = 1.0;
    if (sum > 0.0) invSum = 1.0 / sum;
    for (size_t b = 0; b < H.data.size(); b++) H.data[b].ProbDensity *= invSum;

    return H;
  }

  static histo pdfMaxPerBin_minWidth(std::vector<double> &value, size_t maxEltPerBin, double minWidth) {
    histo H;
    if (value.empty()) return H;
    std::sort(value.begin(), value.end());
    H.min              = value[0];
    H.max              = value[value.size() - 1];
    double x0          = H.min;
    double x1          = H.min;
    size_t ivalue      = 0;
    size_t prev_ivalue = 0, amount = 0;
    bar B;

    while (ivalue < value.size()) {
      amount           = 0; // it was an infinite loop when minWidth is 0
      double width     = 0.0;
      bool shouldBreak = false;
      while ((amount < maxEltPerBin || width < minWidth)) {
        ++ivalue;
        if (ivalue >= value.size()) {
          ivalue      = value.size() - 1;
          shouldBreak = true;
        }
        x1     = value[ivalue];
        amount = ivalue - prev_ivalue;
        width  = x1 - x0;
        if (shouldBreak == true) break;
      }
      if (amount == 0) break;
      B.Width = x1 - x0;
      B.X     = 0.5 * (x0 + x1);
      if (B.Width > 0.0) B.ProbDensity = (double)amount / B.Width; // a density (not yet normalized)
      else B.ProbDensity = 0.0;
      H.data.push_back(B);
      x0          = x1;
      prev_ivalue = ivalue;
    }

    // normalization: \int P dx = 1
    double sum = 0.0;
    for (size_t b = 0; b < H.data.size(); b++) {
      if (H.data[b].Width > 0.0) sum += H.data[b].ProbDensity * H.data[b].Width;
    }
    double invSum = 1.0;
    if (sum > 0.0) invSum = 1.0 / sum;
    for (size_t b = 0; b < H.data.size(); b++) H.data[b].ProbDensity *= invSum;

    return H;
  }

  static histo pdf(std::vector<double> &value, size_t quality = 100) {
    histo H;
    if (value.empty()) return H;
    std::sort(value.begin(), value.end());
    H.min = value[0];
    H.max = value[value.size() - 1];

    size_t maxEltPerBin = value.size() / quality;
    if (maxEltPerBin < 5) maxEltPerBin = 5;
    double minWidth = (H.max - H.min) / (double)quality;
    if (minWidth <= 0.0) minWidth = 0.1;

    double x0          = H.min;
    double x1          = H.min;
    size_t ivalue      = 0;
    size_t prev_ivalue = 0, amount = 0;
    bar B;

    while (ivalue < value.size()) {
      double width     = 0.0;
      bool shouldBreak = false;
      while (amount < maxEltPerBin || width < minWidth) {
        ++ivalue;
        if (ivalue >= value.size()) {
          ivalue      = value.size() - 1;
          shouldBreak = true;
        }
        x1     = value[ivalue];
        amount = ivalue - prev_ivalue;
        width  = x1 - x0;
        if (shouldBreak == true) break;
      }
      if (amount == 0) break;
      B.Width = x1 - x0;
      B.X     = 0.5 * (x0 + x1);
      if (B.Width > 0.0) B.ProbDensity = (double)amount / B.Width; // a density (not yet normalized)
      else B.ProbDensity = 0.0;
      H.data.push_back(B);
      x0          = x1;
      prev_ivalue = ivalue;
    }

    // normalization: \int P dx = 1
    double sum = 0.0;
    for (size_t b = 0; b < H.data.size(); b++) {
      if (H.data[b].Width > 0.0) sum += H.data[b].ProbDensity * H.data[b].Width;
    }
    double invSum = 1.0;
    if (sum > 0.0) invSum = 1.0 / sum;
    for (size_t b = 0; b < H.data.size(); b++) H.data[b].ProbDensity *= invSum;

    return H;
  }
};

#endif /* end of include guard: HISTO_HPP */
