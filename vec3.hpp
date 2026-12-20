// STATUS: [x] STABLE  [ ] EXPERIMENTAL  [ ] DRAFT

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

/*
 * vec3 Template Class Documentation
 *
 * Overview:
 * The vec3 class is a template class for vectors with 3 components, typically used for representing 3D vectors.
 * It supports various arithmetic operations, comparisons, and transformations.
 *
 * Key Features:
 * - Template-based: Can be used with different data types (e.g., int, double).
 * - Arithmetic Operations: Supports basic arithmetic operations such as addition, subtraction, multiplication, and
 * division.
 * - Vector Operations: Includes vector-specific operations like dot product, cross product, and normalization.
 * - Transformations: Provides methods for randomizing vector directions and accessing components.
 *
 * Method Descriptions:
 *
 * Constructors:
 * - vec3(): Constructs a vector with all components set to 0.
 * - vec3(T X, T Y, T Z): Constructs a vector with components X, Y, and Z.
 * - vec3(const vec3 &v): Copy constructor.
 *
 * Static Methods:
 * - zero(): Returns a vector with all components set to 0.
 * - unit_x(): Returns a unit vector in the x-direction.
 * - unit_y(): Returns a unit vector in the y-direction.
 * - unit_z(): Returns a unit vector in the z-direction.
 * - one(): Returns a vector with all components set to 1.
 *
 * Basic Operations:
 * - reset(): Resets all components of the vector to 0.
 * - set(T X, T Y, T Z): Sets the components of the vector to X, Y, and Z.
 * - set(T val): Sets all components of the vector to val.
 * - randomize_direction(double val): Randomizes the direction of the vector and scales it by val.
 * - randomize_direction_xz(double val): Randomizes the direction of the vector in the x-z plane and scales it by val.
 * - isnull(const T tol): Checks if the vector is null based on a tolerance value.
 *
 * Accessors:
 * - c_vec(): Provides direct access to the vector data as a C array.
 * - operator[](int i): Provides access to the vector components using an index.
 * - n(): Returns the x-component of the vector.
 * - t(): Returns the y-component of the vector.
 * - s(): Returns the z-component of the vector.
 *
 * Arithmetic Operations:
 * - operator+=, -=, *=, /=: In-place arithmetic operations.
 * - operator+, -, *, /: Arithmetic operations returning a new vector.
 * - operator*: Dot product of two vectors.
 *
 * Vector Operations:
 * - component_product: Multiplies each component of two vectors.
 * - component_min: Returns a vector with the smallest components of two vectors.
 * - component_max: Returns a vector with the largest components of two vectors.
 * - component_abs: Returns a vector with the absolute values of the components.
 * - operator^: Cross product of two vectors.
 * - cross: Computes the cross product of two vectors.
 * - lerp: Performs linear interpolation between two vectors.
 * - norm2: Computes the squared length of the vector.
 * - norm: Computes the length of the vector.
 * - length: Returns the length of the vector.
 * - normSup: Returns the maximum absolute component of the vector.
 * - normalize: Normalizes the vector and returns its original length.
 * - normalizeTested: Normalizes the vector and sets non-dominant components to zero if one component becomes exactly 1.
 * - normalizeQuotientAlgo: Normalizes the vector using the quotient algorithm to avoid floating-point cancellation.
 * - normalized: Returns a normalized copy of the vector.
 * - normalizedTested: Returns a normalized copy of the vector using the tested algorithm.
 *
 * Comparisons:
 * - operator==, !=: Compares two vectors for equality and inequality.
 *
 * Input/Output:
 * - operator<<: Outputs the vector components to an output stream.
 * - operator>>: Reads the vector components from an input stream.
 *
 * Usage Examples:
 *
 * Example 1: Creating and Using a Vector
 *
 * ```cpp
 * #include "vec3.hpp"
 * #include <iostream>
 *
 * int main() {
 *     vec3<double> v(1.0, 2.0, 3.0);
 *     std::cout << "Vector: " << v << std::endl;
 *     return 0;
 * }
 * ```
 *
 * Example 2: Vector Arithmetic
 *
 * ```cpp
 * #include "vec3.hpp"
 * #include <iostream>
 *
 * int main() {
 *     vec3<double> v1(1.0, 2.0, 3.0);
 *     vec3<double> v2(3.0, 4.0, 5.0);
 *     vec3<double> v3 = v1 + v2;
 *     std::cout << "Vector Addition: " << v3 << std::endl;
 *     return 0;
 * }
 * ```
 *
 * Example 3: Vector Normalization
 *
 * ```cpp
 * #include "vec3.hpp"
 * #include <iostream>
 *
 * int main() {
 *     vec3<double> v(3.0, 4.0, 0.0);
 *     v.normalize();
 *     std::cout << "Normalized Vector: " << v << std::endl;
 *     return 0;
 * }
 * ```
 *
 */

#ifndef VEC3_HPP
#define VEC3_HPP

// ============================================
// Template class for vectors with 3 components
// ============================================

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <random>
#include <type_traits>

/// @brief Vector with 3 components
template <typename T> class vec3 {
public:
  T x{0}, y{0}, z{0};

  vec3() : x(0), y(0), z(0) {}
  vec3(T X, T Y, T Z) : x(X), y(Y), z(Z) {}

  // Defaulted so that vec3 is trivially copyable (std::vector<vec3r> can then be copied with memcpy)
  vec3(const vec3 &v)            = default;
  vec3 &operator=(const vec3 &V) = default;

  // Contants
  static vec3 zero() {
    return vec3();
  }
  static vec3 unit_x() {
    return vec3(1, 0, 0);
  }
  static vec3 unit_y() {
    return vec3(0, 1, 0);
  }
  static vec3 unit_z() {
    return vec3(0, 0, 1);
  }
  static vec3 one() {
    return vec3(1, 1, 1);
  }

  void reset() {
    x = y = z = 0;
  }

  /// @brief Set the components of the vector.
  ///
  /// @param X first component
  /// @param Y second component
  /// @param Z third component
  void set(T X, T Y, T Z) {
    x = X;
    y = Y;
    z = Z;
  }

  /// @brief Set all components of the vector to the same value.
  ///
  /// @param val The value to set each component of the vector (x, y, z).
  void set(T val) {
    x = y = z = val;
  }

  /// @brief Randomize the direction of the vector.
  ///
  /// The direction is random but the length is the same as the original
  /// vector. The vector is then multiplied by @a val.
  ///
  /// @param val The value to multiply the vector with.
  void randomize_direction(double val) {
    static std::default_random_engine engine;
    static std::uniform_real_distribution<double> distrib(-1.0, 1.0);
    x = distrib(engine);
    y = distrib(engine);
    z = distrib(engine);
    normalize();
    x *= val;
    y *= val;
    z *= val;
  }

  /// @brief Randomize the direction of the vector.
  ///
  /// The direction is random but the length is the same as the original
  /// vector. The vector is then multiplied by @a val.
  ///
  /// The y component of the vector is set to 0.0.
  ///
  /// @param val The value to multiply the vector with.
  void randomize_direction_xz(double val) {
    static std::default_random_engine engine;
    static std::uniform_real_distribution<double> distrib(-1.0, 1.0);
    x = distrib(engine);
    y = 0.0;
    z = distrib(engine);
    normalize();
    x *= val;
    z *= val;
  }

  /// @brief Test if the vector is null.
  ///
  /// A vector is said to be null if all its components are less than
  /// @a tol in absolute value. The default value of @a tol is 1e-20.
  bool isnull(const T tol = 1e-20) const {
    return (fabs(x) < tol && fabs(y) < tol && fabs(z) < tol);
  }

  /// @brief Get a pointer to the components of the vector as a C array.
  ///
  /// The components of the vector are stored in the order (x, y, z).
  T *c_vec() {
    return &x;
  }

  /// @brief Get a reference to the i-th component of the vector.
  ///
  /// Components are indexed as follows: x = 0, y = 1, z = 2.
  ///
  /// @param i The index of the component to get.
  /// @return A reference to the i-th component of the vector.
  T &operator[](int i) {
    return *(&x + i);
  }
  T &operator[](size_t i) {
    return *(&x + i);
  }

  /// @brief Get a constant reference to the i-th component of the vector.
  ///
  /// Components are indexed as follows: x = 0, y = 1, z = 2.
  ///
  /// @param i The index of the component to get.
  /// @return A constant reference to the i-th component of the vector.
  const T &operator[](int i) const {
    return *(&x + i);
  }
  const T &operator[](size_t i) const {
    return *(&x + i);
  }

  // For local frames, the notation n,t and s is more appropriate than x,y and z
  const T n() const {
    return x;
  }
  const T t() const {
    return y;
  }
  const T s() const {
    return z;
  }

  // Arithmetic operations
  vec3 &operator+=(const vec3 &a) {
    x += a.x;
    y += a.y;
    z += a.z;
    return *this;
  }

  vec3 &operator-=(const vec3 &a) {
    x -= a.x;
    y -= a.y;
    z -= a.z;
    return *this;
  }

  vec3 &operator*=(T k) {
    x *= k;
    y *= k;
    z *= k;
    return *this;
  }

  vec3 &operator/=(T k) {
    if (std::is_integral<T>::value) { // 1/k would be truncated to 0
      x /= k;
      y /= k;
      z /= k;
      return *this;
    }
    T invk = 1.0 / k;
    x *= invk;
    y *= invk;
    z *= invk;
    return *this;
  }

  friend vec3 operator+(const vec3 &a, const vec3 &b) {
    return vec3(a.x + b.x, a.y + b.y, a.z + b.z);
  }

  friend vec3 operator-(const vec3 &a, const vec3 &b) {
    return vec3(a.x - b.x, a.y - b.y, a.z - b.z);
  }

  friend vec3 operator-(const vec3 &a) {
    return vec3(-a.x, -a.y, -a.z);
  }

  friend vec3 operator*(const vec3 &a, T k) {
    return vec3(a.x * k, a.y * k, a.z * k);
  }

  friend vec3 operator*(T k, const vec3 &a) {
    return vec3(a.x * k, a.y * k, a.z * k);
  }

  friend vec3 operator/(const vec3 &a, T k) {
    if (std::is_integral<T>::value) { return vec3(a.x / k, a.y / k, a.z / k); } // 1/k would be truncated to 0
    T invk = 1.0 / k;
    return vec3(a.x * invk, a.y * invk, a.z * invk);
  }

  // --- Specific external operations ---

  /// Dot product
  friend T operator*(const vec3 &a, const vec3 &b) {
    return (a.x * b.x + a.y * b.y + a.z * b.z);
  }

  friend T dot(const vec3 &a, const vec3 &b) {
    return (a.x * b.x + a.y * b.y + a.z * b.z);
  }

  /// Multiply each component one another
  friend vec3<T> component_product(const vec3<T> &a, const vec3<T> &b) {
    return vec3<T>(a.x * b.x, a.y * b.y, a.z * b.z);
  }

  /// Find the smallest components
  friend vec3<T> component_min(const vec3<T> &a, const vec3<T> &b) {
    return vec3<T>((a.x < b.x) ? a.x : b.x, (a.y < b.y) ? a.y : b.y, (a.z < b.z) ? a.z : b.z);
  }

  /// Find the biggest components
  friend vec3<T> component_max(const vec3<T> &a, const vec3<T> &b) {
    return vec3<T>((a.x > b.x) ? a.x : b.x, (a.y > b.y) ? a.y : b.y, (a.z > b.z) ? a.z : b.z);
  }

  /// Absolut value of the components
  friend vec3<T> component_abs(const vec3<T> &a) {
    return vec3<T>(fabs(a.x), fabs(a.y), fabs(a.z));
  }

  /// Cross product
  friend vec3<T> operator^(const vec3<T> &a, const vec3<T> &b) {
    return vec3<T>(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
  }

  friend vec3<T> cross(const vec3<T> &a, const vec3<T> &b) {
    return vec3<T>(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
  }

  /// Linear interpolation
  friend vec3<T> lerp(double t, const vec3<T> &a, const vec3<T> &b) {
    return (1.0f - t) * a + t * b;
  }

  /// Squared length of the vector
  friend T norm2(const vec3 &a) {
    return a * a;
  }

  /// Length of the vector
  friend T norm(const vec3 &a) {
    return sqrt(a * a);
  }
  T length() const {
    return norm(*this);
  }

  T normSup() const {
    return std::max({std::abs(x), std::abs(y), std::abs(z)});
  }

  /// Normalize and return length (before being normalized)
  T normalize() {
    T N = norm2(*this);
    if (N > 0.0) {
      N = sqrt(N);
      *this *= (1.0 / N);
    }
    return N;
  }

  /// @brief Normalize the vector and return its original length.
  ///
  /// This function normalizes the vector and sets the non-dominant components to zero
  /// if one of the components becomes exactly 1 after normalization.
  ///
  /// @return The length of the vector before normalization.
  T normalizeTested() {
    T N = norm2(*this);
    if (N > 0.0) {
      N = sqrt(N);
      *this *= (1.0 / N);
      if (x == 1) {
        y = z = 0;
      } else if (y == 1) {
        x = z = 0;
      } else if (z == 1) {
        x = y = 0;
      }
    }
    return N;
  }

  /// Normalize the vector using the quotient algorithm.
  ///
  /// This function normalizes the vector in a way that is robust against
  /// floating-point cancellation. It works by computing a quotient of the
  /// vector components, which helps to avoid small values of the components
  /// (which can occur due to floating-point cancellation) and thus avoid
  /// NaNs. The algorithm is described in the following paper:
  ///
  ///   @article{Blinn:1997:QNA:265319.265320,
  ///     author = {Blinn, Jim},
  ///     title = {Quaternions, Norman's Quaternions, and the Quotient
  ///         Algorithm},
  ///     journal = {IEEE Comput. Graph. Appl.},
  ///     issue_date = {January 1997},
  ///     volume = {17},
  ///     number = {1},
  ///     month = jan,
  ///     year = {1997},
  ///     issn = {0272-1716},
  ///     pages = {82--85},
  ///     numpages = {4},
  ///     url = {http://doi.acm.org/10.1145/265319.265320},
  ///     doi = {10.1145/265319.265320},
  ///     acmid = {265320},
  ///     publisher = {IEEE Computer Society},
  ///     address = {Washington, DC, USA},
  ///     keywords = {normalization, quaternions},
  ///   }
  T normalizeQuotientAlgo() {
#define NQ(X, Y, Z, N)                                                                                                 \
  T f  = 1.0 / Z;                                                                                                      \
  T q1 = X * f, q2 = Y * f;                                                                                            \
  T h = sqrt(1.0 + q1 * q1 + q2 * q2);                                                                                 \
  T r = N * h;                                                                                                         \
  Z   = copysign(1.0, Z) / h;                                                                                          \
  X   = q1 * Z;                                                                                                        \
  Y   = q2 * Z;                                                                                                        \
  return r;

    if (x == 0 && y == 0 && z == 0) { return 0; } // a null vector cannot be normalized

    T x1 = fabs(x), x2 = fabs(y), x3 = fabs(z);
    if (x1 > x2) {
      if (x3 > x1) {
        NQ(x, y, z, x3);
      } else {
        NQ(z, y, x, x1);
      }
    } else {
      if (x3 > x2) {
        if (z == 0) return 0;
        NQ(x, y, z, x3);
      } else {
        NQ(x, z, y, x2);
      }
    }
#undef NQ
  }

  /// Return a normalized vector (without changing 'this' vector)
  vec3 normalized() const {
    vec3 V = *this;
    V.normalize();
    return V;
  }

  /// @brief Return a normalized copy of the vector using the tested algorithm.
  ///
  /// This function normalizes a copy of the vector using the tested algorithm
  /// and returns it (without changing 'this' vector).
  vec3 normalizedTested() const {
    vec3 V = *this;
    V.normalizeTested();
    return V;
  }

  // Comparisons
  bool operator==(const vec3<T> &other) const {
    return (this->x == other.x && this->y == other.y && this->z == other.z);
  }

  bool operator!=(const vec3<T> &other) const {
    return !(*this == other);
  }

  /// Lexicographic ordering (by x, then y, then z). Same order as the specialization of std::less (see below)
  bool operator<(const vec3<T> &other) const {
    if (this->x != other.x) { return this->x < other.x; }
    if (this->y != other.y) { return this->y < other.y; }
    return this->z < other.z;
  }

  // input/output
  friend std::ostream &operator<<(std::ostream &pStr, const vec3 &pV) {
    return (pStr << pV.x << ' ' << pV.y << ' ' << pV.z);
  }

  friend std::istream &operator>>(std::istream &pStr, vec3 &pV) {
    return (pStr >> pV.x >> pV.y >> pV.z);
  }
};

typedef vec3<double> vec3r;
typedef vec3<int> vec3i;
typedef vec3<unsigned int> vec3ui;
typedef vec3<bool> vec3b;

namespace std {
template <class T> struct less<vec3<T>> {
  bool operator()(const vec3<T> &lhs, const vec3<T> &rhs) const {
    if (lhs.x < rhs.x) return true;
    else if (lhs.x == rhs.x && lhs.y < rhs.y) return true;
    else if (lhs.x == rhs.x && lhs.y == rhs.y && lhs.z < rhs.z) return true;
    return false;
  }
};
} // end namespace std

#endif /* end of include guard: VEC3_HPP */

#if 0
#include <iostream>
int main (int argc, char const *argv[])
{
  vec3r v(1.,2., 3.);
  std::cout << v << '\n';


  return 0;
}

#endif
