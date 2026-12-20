#include "histo.hpp"
#include <iostream>
#include <random>

int main() {
  std::mt19937 gen(1);
  std::normal_distribution<double> N(0.0, 1.0);
  std::vector<double> v(10000);
  for (double &x : v) x = N(gen);

  histo H = histo::pdfNumBins(v, 8); // v gets sorted
  for (const bar &b : H.data) std::cout << b.X << '\t' << b.ProbDensity << '\n';

  histo M = histo::pdfMaxPerBin(v, 500); // about 500 values in every bin
  M.save("pdf.txt");
  std::cout << M.data.size() << " bins of variable width\n";

  histo S = histo::pdfSpline(v); // smooth
  S.save("pdf_spline.txt");
  std::cout << "Fisher information: " << S.entropyFisher() << " (theory: 1)\n";
  return 0;
}
