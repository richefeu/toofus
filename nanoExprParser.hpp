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

// **** deprecated ****


#ifndef NANO_EXPR_PARSE_HPP
#define NANO_EXPR_PARSE_HPP

#include <cctype>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <vector>

template <typename T> class nanoExprParser {
public:
  /**
   * Constructs a nanoExprParser object and initializes predefined constants.
   *
   * It initializes the parser with some mathematical constants.
   */
  nanoExprParser() {
    addConstant("pi", 3.14159265358979323846);
    addConstant("e", 2.71828182845904523536);
    addConstant("phi", 1.61803398874989484820);
  }

  /**
   * Parses a mathematical expression and stores the result in a variable.
   *
   * The expression is given as a string. The result is stored in the variable
   * passed by reference. The function returns true if the expression has been
   * parsed successfully, and false otherwise.
   */
  bool parse(const std::string &expr, T &result) {
    this->expr = expr;
    pos        = 0;
    has_error  = false;
    result     = parse_expression();
    skip_whitespace();
    return !has_error && pos == this->expr.size();
  }

  /**
   * Adds a variable to the parser.
   *
   * The variable is identified by its name, and its value is passed by pointer.
   * The function stores the address of the variable in the variables map.
   */
  void addVariable(const std::string &name, T *value) {
    variables[name] = value;
  }

  /**
   * Adds a constant to the parser.
   *
   * The constant is identified by its name, and its value is passed by value.
   * The function checks if the constant is already defined in the variables
   * map. If it is, the function does nothing. Otherwise, the constant is added
   * to the constants vector and the address of the last element of the vector
   * is stored in the variables map.
   */
  void addConstant(const std::string &name, T value) {
    if (variables.find(name) != variables.end()) { return; }
    constants.push_back(std::make_shared<T>(value)); // so that its address never changes
    variables[name] = constants.back().get();
  }

private:
  std::string expr;
  size_t pos{0};
  bool has_error{false};
  std::map<std::string, T *> variables;
  std::vector<std::shared_ptr<T>> constants;

  // expression = term { (+|-) term }
  T parse_expression() {
    T result = parse_term();
    while (!has_error) {
      if (match('+')) result += parse_term();
      else if (match('-')) result -= parse_term();
      else break;
    }
    return result;
  }

  // term = power { (*|/) power }
  T parse_term() {
    T result = parse_power();
    while (!has_error) {
      if (match('*')) {
        result *= parse_power();
      } else if (match('/')) {
        T denominator = parse_power();
        if (denominator == 0) return error();
        result /= denominator;
      } else {
        break;
      }
    }
    return result;
  }

  // power = (+|-) power | factor [ ^ power ]
  T parse_power() {
#ifndef TOOFUS_LEGACY_NUMERICS
    // '^' has priority over the sign: -2^2 = -4 (it was 4 before, and still is with TOOFUS_LEGACY_NUMERICS)
    if (match('+')) return parse_power();
    if (match('-')) return -parse_power();
#endif
    T base = parse_factor();
    if (!has_error && match('^')) return std::pow(base, parse_power());
    return base;
  }

  // factor = (+|-) factor | ( expression ) | function | variable | number
  T parse_factor() {
    if (match('+')) return parse_factor();
    if (match('-')) return -parse_factor();
    if (match('(')) {
      T value = parse_expression();
      if (!match(')')) return error();
      return value;
    }

    if (std::isalpha((unsigned char)peek()) || peek() == '_') {
      std::string name;
      while (std::isalnum((unsigned char)peek()) || peek() == '_') { name += expr[pos++]; }
      if (match('(')) return parse_function(name);
      auto it = variables.find(name);
      if (it != variables.end()) return *(it->second);
      return error(); // unknown variable
    }

    return parse_number();
  }

  // The opening parenthesis has already been read
  T parse_function(const std::string &func) {
    T arg = parse_expression();
    if (func == "pow") {
      if (!match(',')) return error();
      T exponent = parse_expression();
      if (!match(')')) return error();
      return std::pow(arg, exponent);
    }
    if (!match(')')) return error();

    if (func == "sqrt") return std::sqrt(arg);
    if (func == "sin") return std::sin(arg);
    if (func == "cos") return std::cos(arg);
    if (func == "tan") return std::tan(arg);
    if (func == "exp") return std::exp(arg);
    if (func == "log") return std::log(arg);
    if (func == "log10") return std::log10(arg);
    return error(); // unknown function
  }

  T parse_number() {
    size_t start = pos;
    while (std::isdigit((unsigned char)peek()) || peek() == '.') { pos++; }
    if (pos > start && (peek() == 'e' || peek() == 'E')) {
      pos++;
      if (peek() == '+' || peek() == '-') pos++;
      while (std::isdigit((unsigned char)peek())) { pos++; }
    }
    try {
      size_t used  = 0;
      double value = std::stod(expr.substr(start, pos - start), &used);
      if (used != pos - start) return error();
      return static_cast<T>(value);
    } catch (...) { return error(); }
  }

  char peek() const {
    return (pos < expr.size()) ? expr[pos] : '\0';
  }

  // Skip the spaces, then read the character c if it is the next one
  bool match(char c) {
    skip_whitespace();
    if (pos < expr.size() && expr[pos] == c) {
      pos++;
      return true;
    }
    return false;
  }

  void skip_whitespace() {
    while (pos < expr.size() && std::isspace((unsigned char)expr[pos])) { pos++; }
  }

  T error() {
    has_error = true;
    return 0;
  }
};

#endif // NANO_EXPR_PARSE_HPP

#if 0

#include <iostream>

int main() {
  nanoExprParser<double> parser;
  double x = 3.0;
  parser.addVariable("x", &x);
  parser.addConstant("kn", 100.0);
  parser.addConstant("TwoPi", 2*M_PI);
  //std::string expr = "2.1 + pow(x,2) + cos(pi)";
  std::string expr = "3 * sqrt(kn)";
  //std::string expr = "TwoPi";
  double result;
  if (parser.parse(expr, result)) {
    std::cout << expr << " = " << result << std::endl;
  } else {
    std::cout << "Error parsing expression: " << expr << std::endl;
    std::cout << expr << " = " << result << std::endl;
  }
  return 0;
}

#endif
