// STATUS: [ ] STABLE  [x] EXPERIMENTAL  [ ] DRAFT

#pragma once

#include <cctype>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

template <typename T> class nanoExprParser {
public:
  nanoExprParser() {
    addConstant("pi", 3.14159265358979323846);
    addConstant("e", 2.71828182845904523536);
    addConstant("phi", 1.61803398874989484820);
  }

  bool parse(const std::string &expr, T &result) {
    this->expr = expr;
    pos        = 0;
    has_error  = false;

    result = parse_expression();

    skip_whitespace();
    return !has_error && pos == this->expr.size();
  }

  void addVariable(const std::string &name, T *value) {
    variables[name] = value;
  }

  void addConstant(const std::string &name, T value) {
    if (variables.find(name) != variables.end()) return;
    constants.push_back(std::make_shared<T>(value)); // so that its address never changes
    variables[name] = constants.back().get();
  }

  void getValue(std::istream &is, T &value) {
    char C;
    is >> C;

    if (C == '$') {
      std::string expr_string;

      // read until closing $
      while (is.get(C) && C != '$') { expr_string += C; }

      // parse expression
      if (!parse(expr_string, value)) { value = std::nan(""); }

      if (std::isnan(value)) { std::cout << "Warning: Expression $" << expr_string << "$ resulted in NaN.\n"; }

    } else {
      is.putback(C);
      is >> value;
    }
  }

  void getValue(std::istream &is, int &value) {
    double dvalue;
    getValue(is, dvalue);
    value = static_cast<int>(std::round(dvalue));
  }

  void getValue(std::istream &is, size_t &value) {
    double dvalue;
    getValue(is, dvalue);
    value = static_cast<size_t>(std::round(fabs(dvalue)));
  }

private:
  std::string expr;
  size_t pos     = 0;
  bool has_error = false;

  std::map<std::string, T *> variables;
  std::vector<std::shared_ptr<T>> constants;

  /* ================= PARSER ================= */

  T parse_expression() {
    T result = parse_term();

    while (!has_error) {
      skip_whitespace();

      if (match('+')) {
        result += parse_term();
      } else if (match('-')) {
        result -= parse_term();
      } else {
        break;
      }
    }

    return result;
  }

  // By default, '^' has priority over '*' and '/', and it is right-associative: 2*3^2 = 18 and 2^3^2 = 512.
  // With TOOFUS_LEGACY_NUMERICS, it has the same priority as '*' and '/' (old behavior): 2*3^2 = 36 and 2^3^2 = 64.
  T parse_term() {
#ifdef TOOFUS_LEGACY_NUMERICS
    T result = parse_factor();
#else
    T result = parse_power();
#endif

    while (!has_error) {
      skip_whitespace();

#ifdef TOOFUS_LEGACY_NUMERICS
      if (match('*')) {
        result *= parse_factor();
      } else if (match('/')) {
        T denom = parse_factor();
        if (denom == 0) return error();
        result /= denom;
      } else if (match('^')) {
        T exponent = parse_factor();
        result     = std::pow(result, exponent);
      } else {
        break;
      }
#else
      if (match('*')) {
        result *= parse_power();
      } else if (match('/')) {
        T denom = parse_power();
        if (denom == 0) return error();
        result /= denom;
      } else {
        break;
      }
#endif
    }

    return result;
  }

#ifndef TOOFUS_LEGACY_NUMERICS
  // '^' also has priority over the sign: -2^2 = -4 (4 with TOOFUS_LEGACY_NUMERICS)
  T parse_power() {
    if (match('+')) return parse_power();
    if (match('-')) return -parse_power();
    T base = parse_factor();
    if (!has_error && match('^')) return std::pow(base, parse_power());
    return base;
  }
#endif

  T parse_factor() {
    skip_whitespace();

    if (match('+')) return parse_factor();
    if (match('-')) return -parse_factor();

    if (match('(')) {
      T value = parse_expression();
      if (!match(')')) return error();
      return value;
    }

    if (std::isalpha((unsigned char)peek())) {
      std::string name = parse_identifier();

      if (match('(')) { return parse_function(name); }

      // variable / constant
      auto it = variables.find(name);
      if (it != variables.end()) { return *(it->second); }

#ifdef TOOFUS_LEGACY_NUMERICS
      return static_cast<T>(0); // an unknown variable was worth 0, without any error
#else
      return error(); // unknown variable
#endif
    }

    return parse_number();
  }

  /* ================= FUNCTIONS ================= */

  T parse_function(const std::string &name) {
    if (name == "sqrt") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::sqrt(v);
    }

    if (name == "sin") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::sin(v);
    }

    if (name == "cos") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::cos(v);
    }

    if (name == "tan") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::tan(v);
    }

    if (name == "exp") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::exp(v);
    }

    if (name == "log") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::log(v);
    }

    if (name == "log10") {
      T v = parse_expression();
      if (!match(')')) return error();
      return std::log10(v);
    }

    if (name == "pow") {
      T base = parse_expression();
      if (!match(',')) return error();
      T exp = parse_expression();
      if (!match(')')) return error();
      return std::pow(base, exp);
    }

    return error(); // unknown function
  }

  /* ================= LEXER ================= */

  char peek() const {
    if (pos >= expr.size()) return '\0';
    return expr[pos];
  }

  bool match(char c) {
    skip_whitespace();
    if (peek() == c) {
      pos++;
      return true;
    }
    return false;
  }

  std::string parse_identifier() {
    std::string name;
    while (std::isalnum((unsigned char)peek())) { name += expr[pos++]; }
    return name;
  }

  T parse_number() {
    skip_whitespace();

    size_t start = pos;
    bool has_dot = false;

    if (peek() == '.') {
      has_dot = true;
      pos++;
    }

    while (std::isdigit((unsigned char)peek()) || (!has_dot && peek() == '.')) {
      if (peek() == '.') has_dot = true;
      pos++;
    }

    if (peek() == 'e' || peek() == 'E') {
      pos++;
      if (peek() == '+' || peek() == '-') pos++;
      while (std::isdigit((unsigned char)peek())) pos++;
    }

    if (start == pos) { return error(); }

    try {
      return static_cast<T>(std::stod(expr.substr(start, pos - start)));
    } catch (...) { // e.g., a single '.'
      return error();
    }
  }

  void skip_whitespace() {
    while (pos < expr.size() && std::isspace((unsigned char)expr[pos])) pos++;
  }

  T error() {
    has_error = true;
    return 0;
  }
};

#if 0

#include <iostream>

int main() {
  nanoExprParser<double> parser;
  double x = 3.0;
  parser.addVariable("x", &x);
  parser.addConstant("kn", 100.0);
  parser.addConstant("TwoPi", 2*M_PI);
  //std::string expr = "2.19785 + pow(x,2) + cos(pi)";
  //std::string expr = " sqrt(kn)  *3.21.  ";
  std::string expr = "TwoPi + x";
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
