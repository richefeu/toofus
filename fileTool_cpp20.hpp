// STATUS: [ ] STABLE  [x] EXPERIMENTAL  [ ] DRAFT
// Alternative C++20: Utilisation de std::filesystem pour une gestion moderne et portable.

// Copyright (C) <vincent.richefeu@3sr-grenoble.fr>
//
// This file is part of TOOFUS (TOols OFten USued)
//
// It can not be copied and/or distributed without the express
// permission of the authors.
// It is coded for academic purposes.

#ifndef FILETOOL_CPP20_HPP
#define FILETOOL_CPP20_HPP

#include <algorithm>
#include <cctype>
#include <cstring>
#include <filesystem> // C++17/20
#include <fstream>
#include <iostream>
#include <string>

namespace fs = std::filesystem;

class fileTool_cpp20 {
public:
  // --- Modern alternative: fs::path::preferred_separator ---
  static char separator() {
    // C++20: Utilise le séparateur préféré du système
    return fs::path::preferred_separator;
  }

  // --- Modern alternative: std::all_of + std::isdigit ---
  static bool containsOnlyDigits(const char *str) {
    // C++20: Utilisation de std::all_of pour une vérification plus claire
    return std::all_of(str, str + std::strlen(str), [](unsigned char c) { return std::isdigit(c) != 0; });
  }
  static bool containsOnlyDigits(const std::string &str) {
    return std::all_of(str.begin(), str.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
  }

  // --- Modern alternative: fs::exists ---
  /// @brief Robust and portable function to test if a file exists.
  /// @param fileName Name of the file to check.
  /// @return true if the file exists, false otherwise.
  static bool fileExists(const char *fileName) {
    // C++20: Utilisation de fs::exists pour une vérification moderne
    return fs::exists(fileName);
  }
  static bool fileExists(const std::string &fileName) {
    return fs::exists(fileName);
  }

  // --- Modern alternative: fs::path::extension ---
  /**
   * @brief Extracts the file extension from a given file name.
   * @param FileName The name of the file from which to extract the extension.
   * @return The file extension as a string, or an empty string if no extension is found.
   */
  static std::string GetFileExt(const std::string &FileName) {
    // C++20: Utilisation de fs::path::extension
    fs::path p(FileName);
    std::string ext = p.extension().string();
    return ext.empty() ? ext : ext.substr(1); // Supprime le point initial
  }

  // --- Modern alternative: fs::path::parent_path ---
  /**
   * @brief Extracts the file path from a given file name.
   * @param FileName The name of the file from which to extract the path.
   * @return The file path as a string, or the current working directory if no path is found.
   */
  static std::string GetFilePath(const std::string &FileName) {
    // C++20: Utilisation de fs::path::parent_path
    fs::path p(FileName);
    return p.parent_path().string().empty() ? "." : p.parent_path().string();
  }

  // --- Modern alternative: fs::path::stem ---
  /**
   * @brief Extracts the file name without extension from a given file name.
   * @param FileName The name of the file from which to extract the file name.
   * @return The file name without extension as a string.
   */
  static std::string GetFileName(const std::string &FileName) {
    // C++20: Utilisation de fs::path::stem
    fs::path p(FileName);
    return p.stem().string();
  }

  // --- Modern alternative: fs::create_directories ---
  /**
   * @brief Creates a directory with the given name.
   * @param folder The name of the directory to be created.
   */
  static void create_folder(const std::string &folder) {
    create_folder(folder.c_str());
  }
  static void create_folder(const char *folder) {
    // C++20: Utilisation de fs::create_directories pour créer récursivement les dossiers
    try {
      if (!fs::exists(folder)) { fs::create_directories(folder); }
    } catch (const fs::filesystem_error &e) {
      std::cerr << "Cannot create the folder " << folder << ": " << e.what() << std::endl;
    }
  }
};

#endif // FILETOOL_CPP20_HPP