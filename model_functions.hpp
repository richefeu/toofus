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

#ifndef MODEL_FUNCTIONS_HPP
#define MODEL_FUNCTIONS_HPP

#include <cmath>

// Base class for model functions
class ModelFunction {
public:
  virtual ~ModelFunction()                  = default; // Good practice: virtual destructor
  virtual double operator()(double x) const = 0;       // Use operator() for function-like syntax
};

// Affine function: f(x) = A*x + B
class AffineFunction : public ModelFunction {
public:
  AffineFunction(double a = 0.0, double b = 0.0) : A(a), B(b) {}

  double operator()(double x) const override {
    return A * x + B;
  }

  // Getters and setters for parameters
  double getA() const {
    return A;
  }
  double getB() const {
    return B;
  }
  void setA(double a) {
    A = a;
  }
  void setB(double b) {
    B = b;
  }

private:
  double A;
  double B;
};

class GaussFunction : public ModelFunction {
public:
  GaussFunction(double amplitude = 1.0, double mean = 0.0, double sigma = 1.0) : A(amplitude), mu(mean), sigma(sigma) {}

  double operator()(double x) const override {
    double exponent = -0.5 * std::pow((x - mu) / sigma, 2);
    return A * std::exp(exponent);
  }

  // Getters and setters
  double getAmplitude() const {
    return A;
  }
  double getMean() const {
    return mu;
  }
  double getSigma() const {
    return sigma;
  }

  void setAmplitude(double amplitude) {
    A = amplitude;
  }
  void setMean(double mean) {
    mu = mean;
  }
  void setSigma(double sigma) {
    this->sigma = sigma;
  }

private:
  double A;     // Amplitude
  double mu;    // Mean
  double sigma; // Standard deviation
};

class TransitionFunction : public ModelFunction {
public:
  TransitionFunction(double xb, double xe, double yb, double ye, double rate = 0.0)
      : Xb(xb), Xe(xe), Yb(yb), Ye(ye), Rate(rate) {}

  double operator()(double x) const override {
    if (x <= Xb) return Yb;
    if (x >= Xe) return Ye;

    double t = (x - Xb) / (Xe - Xb); // t in (0, 1)

    if (Rate <= 0.0) {
      // Affine
      return Yb + t * (Ye - Yb);
    } else {
      double a        = 1.0 + 1.0 * Rate;
      double t_warped = pow(t, a) / (pow(t, a) + pow(1.0 - t, a));
      // 5th-order polynomial for S-shape
      double t3 = t_warped * t_warped * t_warped;
      double t4 = t3 * t_warped;
      double t5 = t4 * t_warped;
      double p  = 6 * t5 - 15 * t4 + 10 * t3;
      return Yb + p * (Ye - Yb);
    }
  }

private:
  double Xb, Xe;
  double Yb, Ye;
  double Rate;
};

#endif

#if 0
#include <fstream>
#include <iostream>

int main(int argc, char const *argv[]) {

  std::ofstream out("transition_data.txt");

  TransitionFunction tf0(0.0, 1.3, 10.0, 11.0, 0.0);
  TransitionFunction tf1(0.0, 1.3, 10.0, 11.0, 0.25);
  TransitionFunction tf2(0.0, 1.3, 10.0, 11.0, 0.5);
  TransitionFunction tf3(0.0, 1.3, 10.0, 11.0, 1.0);

  out << "x y_rate0 y_rate05 y_rate1\n";
  for (double x = -0.5; x <= 1.5; x += 0.02) {
    out << x << " " << tf0(x) << " " << tf1(x) << " " << tf2(x) << " " << tf3(x) << "\n";
  }

  out.close();
  std::cout << "Data written to transition_data.txt\n";

  return 0;
}

#endif
