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

#ifndef SWEEP_AND_PRUNE_2D
#define SWEEP_AND_PRUNE_2D

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <utility>
#include <vector>

class SweepAndPrune {
public:
  void insertIntervals(int min_x, int max_x, int min_y, int max_y, size_t object_id) {
    intervals.emplace_back(min_x, max_x, min_y, max_y, object_id);
    isDirty = true;
  }

  void updateIntervals(size_t object_id, int new_min_x, int new_max_x, int new_min_y, int new_max_y) {
    auto it = std::find_if(intervals.begin(), intervals.end(),
                           [object_id](const Intervals &interval) { return interval.object_id == object_id; });

    if (it != intervals.end()) {
      it->min_x = new_min_x;
      it->max_x = new_max_x;
      it->min_y = new_min_y;
      it->max_y = new_max_y;
      isDirty = true;
    }
  }

  void forceUpdate() { isDirty = true; }

  // std::vector<std::pair<size_t, size_t>> getIntersections() const { return intersections; }
  const std::vector<std::pair<size_t, size_t>> &getIntersections() const { return intersections; }

  void rebuild() {
    if (!isDirty) {
      return;
    }

    active_list.clear();
    intersections.clear();

    std::sort(intervals.begin(), intervals.end(),
              [](const Intervals &a, const Intervals &b) { return a.min_x < b.min_x; });

    auto compareMax = [](const Intervals &a, const Intervals &b) { return a.max_x < b.max_x; };

    for (const Intervals &interval : intervals) {
      // Remove the intervals that end before this one (active_list is sorted according to max_x)
      auto firstActive = active_list.begin();
      while (firstActive != active_list.end() && firstActive->max_x < interval.min_x) { ++firstActive; }
      active_list.erase(active_list.begin(), firstActive);

      // Check for overlaps with intervals in the active list
      for (const Intervals &active_interval : active_list) {
        if (interval.max_x >= active_interval.min_x && interval.max_y >= active_interval.min_y &&
            active_interval.max_x >= interval.min_x && active_interval.max_y >= interval.min_y) {
          // Store the pair of objects as a potential intersection
          intersections.emplace_back(interval.object_id, active_interval.object_id);
        }
      }

      // Update the active list, which remains sorted
      active_list.insert(std::upper_bound(active_list.begin(), active_list.end(), interval, compareMax), interval);
    }

    isDirty = false;
  }

  void printIntersections() const {
    std::cout << "Intersections:" << std::endl;
    for (const auto &intersection : intersections) {
      std::cout << "Objects " << intersection.first << " and " << intersection.second << std::endl;
    }
  }

  void generateSVG(const std::string &filename) const {
    if (intervals.empty()) { return; }

    int svgWidth = 500;
    int svgHeight = 0;

    // Find the maximum x-coordinate and maximum y-coordinate among all intervals
    int maxX = intervals[0].max_x;
    int maxY = intervals[0].max_y;
    for (const auto &interval : intervals) {
      maxY = std::max(maxY, interval.max_y);
      maxX = std::max(maxX, interval.max_x);
    }

    // Calculate the scaling factors to fit the scene within the SVG width
    double scaleX = static_cast<double>(svgWidth) / maxX;
    svgHeight = scaleX * maxY;

    std::ofstream svgFile(filename);
    if (!svgFile.is_open()) {
      std::cout << "Failed to open the SVG file: " << filename << std::endl;
      return;
    }

    // Write the SVG header
    svgFile << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>" << std::endl;
    svgFile << "<svg xmlns=\"http://www.w3.org/2000/svg\" version=\"1.1\" width=\"" << svgWidth << "\" height=\""
            << svgHeight << "\">" << std::endl;

    // Write the intervals as rectangles
    for (const auto &interval : intervals) {
      int x = static_cast<int>(interval.min_x * scaleX);
      int y = svgHeight - static_cast<int>(interval.max_y * scaleX);
      int width = static_cast<int>((interval.max_x - interval.min_x) * scaleX);
      int height = static_cast<int>((interval.max_y - interval.min_y) * scaleX);

      svgFile << "<rect x=\"" << x << "\" y=\"" << y << "\" width=\"" << width << "\" height=\"" << height
              << "\" fill=\"none\" stroke=\"black\"/>" << std::endl;
    }

    // Write the lines between overlapping intervals
    for (const auto &intersection : intersections) {
      auto interval1 = std::find_if(intervals.begin(), intervals.end(), [intersection](const Intervals &interval) {
        return interval.object_id == intersection.first;
      });
      auto interval2 = std::find_if(intervals.begin(), intervals.end(), [intersection](const Intervals &interval) {
        return interval.object_id == intersection.second;
      });

      if (interval1 == intervals.end() || interval2 == intervals.end()) {
        continue; // Skip if intervals are not found
      }

      const Intervals &intervalObj1 = *interval1;
      const Intervals &intervalObj2 = *interval2;

      int x1 = static_cast<int>(0.5 * (intervalObj1.min_x + intervalObj1.max_x) * scaleX);
      int y1 = svgHeight - static_cast<int>(0.5 * (intervalObj1.min_y + intervalObj1.max_y) * scaleX);
      int x2 = static_cast<int>(0.5 * (intervalObj2.min_x + intervalObj2.max_x) * scaleX);
      int y2 = svgHeight - static_cast<int>(0.5 * (intervalObj2.min_y + intervalObj2.max_y) * scaleX);

      svgFile << "<line x1=\"" << x1 << "\" y1=\"" << y1 << "\" x2=\"" << x2 << "\" y2=\"" << y2
              << "\" stroke=\"red\"/>" << std::endl;
    }

    // Write the SVG footer
    svgFile << "</svg>" << std::endl;

    svgFile.close();
    std::cout << "SVG file generated: " << filename << std::endl;
  }

private:
  struct Intervals {
    int min_x;
    int max_x;
    int min_y;
    int max_y;
    size_t object_id;

    Intervals(int min_x, int max_x, int min_y, int max_y, size_t object_id)
        : min_x(min_x), max_x(max_x), min_y(min_y), max_y(max_y), object_id(object_id) {}
  };

  std::vector<Intervals> intervals;
  std::vector<Intervals> active_list;
  std::vector<std::pair<size_t, size_t>> intersections;
  bool isDirty = false;
};

#endif /* end of include guard: SWEEP_AND_PRUNE_2D */

#if 0

int main() {
  SweepAndPrune sap;

  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_int_distribution<int> dist(-2, 2);

  int gridSize = 32;
  int boxSize = 10;
  int variation = 2;

  for (int i = 0; i < gridSize; i++) {
    for (int j = 0; j < gridSize; j++) {
      int center_x = (i * boxSize) + (boxSize / 2) + dist(gen);
      int center_y = (j * boxSize) + (boxSize / 2) + dist(gen);

      int min_x = center_x - (boxSize / 2);
      int max_x = center_x + (boxSize / 2);
      int min_y = center_y - (boxSize / 2);
      int max_y = center_y + (boxSize / 2);

      sap.insertIntervals(min_x, max_x, min_y, max_y, i * gridSize + j);
    }
  }

  // Measure the time taken to rebuild the structure using set
  auto start = std::chrono::high_resolution_clock::now();
  sap.rebuild();
  auto end = std::chrono::high_resolution_clock::now();

  auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
  std::cout << "Time taken to build structure using vector: " << duration.count() << " microseconds" << std::endl;

  std::cout << "Total intersections: " << sap.getIntersections().size() << std::endl;
  sap.generateSVG("output.svg");

  return 0;
}

#endif
