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

#ifndef NEXTTOKEN_HPP
#define NEXTTOKEN_HPP

#include <cctype>
#include <iostream>
#include <string>
#include <vector>

// Usage:
// std::string token;
// nextToken tokenizer(stream);
// tokenizer.getNext(token);
class nextToken {
public:
  std::istream &is;
  std::vector<char> ignored;
  char targetCharacter;
  bool reachTarget;

  nextToken(std::istream &IS) : is(IS) {
    // Default tokens that are ignored (excepted space characters)
    ignored.push_back('=');
    ignored.push_back('(');
    ignored.push_back(')');
    ignored.push_back(',');
    ignored.push_back(';');
    ignored.push_back('\"');
    ignored.push_back('{');
    ignored.push_back('}');
    ignored.push_back('[');
    ignored.push_back(']');

    targetCharacter = '}';
    reachTarget     = false;
  }

  ~nextToken() {
    ignored.clear();
  }

  void setTarget(char C) {
    targetCharacter = C;
    reachTarget     = false;
  }

  bool isIgnored(char C) {
    if (isspace((unsigned char)C)) return true;
    if (C == targetCharacter) {
      reachTarget = true;
      return false;
    }
    for (size_t i = 0; i < ignored.size(); i++) {
      if (C == ignored[i]) return true;
    }
    return false;
  }

  void getNext(std::string &token) {
    token.clear();
    char C;

    // Ignored characters
    while (is.good()) {
      C = (char)(is.get());
      if (!is) return; // nothing more to read
      if (C == 34) {
        // Read up to the next quotation mark
        C = (char)(is.get());
        while (is.good() && C != 34) {
          token += C;
          C = (char)(is.get());
        }
        return;
      }
      if (isIgnored(C) == false) {
        token += C;
        break;
      }
    }

    // Now read the token up to the next ignored character
    while (is.good()) {
      C = (char)(is.get());
      if (!is) return; // the token is the last one
      if (isIgnored(C) == true) break;
      else { token += C; }
    }

    // Seek to the next readable token (with >>)
    while (is.good()) {
      if (C == 34 || isIgnored(C) == false) { // an opening quotation mark has to be read by the next call
        is.seekg(-1, std::ios::cur);
        return;
      }
      C = (char)(is.get());
      if (!is) return;
    }
  }
};

#endif /* end of include guard: NEXTTOKEN_HPP */
