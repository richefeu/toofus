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

#ifndef SWEEP_AND_PRUNE_3D
#define SWEEP_AND_PRUNE_3D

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
  void insertIntervals(int min_x, int max_x, int min_y, int max_y, int min_z, int max_z, size_t object_id) {
    intervals.emplace_back(min_x, max_x, min_y, max_y, min_z, max_z, object_id);
    isDirty = true;
  }

  void updateIntervals(size_t object_id, int new_min_x, int new_max_x, int new_min_y, int new_max_y, int new_min_z,
                       int new_max_z) {
    auto it = std::find_if(intervals.begin(), intervals.end(),
                           [object_id](const Intervals &interval) { return interval.object_id == object_id; });

    if (it != intervals.end()) {
      it->min_x = new_min_x;
      it->max_x = new_max_x;
      it->min_y = new_min_y;
      it->max_y = new_max_y;
      it->min_z = new_min_z;
      it->max_z = new_max_z;
      isDirty = true;
    }
  }

  void forceUpdate() { isDirty = true; }

  const std::vector<std::pair<size_t, size_t>> &getIntersections() const { return intersections; }

  void rebuild() {
    if (!isDirty) {
      return;
    }

    active_list.clear();
    intersections.clear();

    std::sort(intervals.begin(), intervals.end(),
              [](const Intervals &a, const Intervals &b) { return a.min_x < b.min_x; });

    auto compareMax = [](const Intervals &a, const Intervals &b) {
      if (a.max_x != b.max_x) {
        return a.max_x < b.max_x;
      } else if (a.max_y != b.max_y) {
        return a.max_y < b.max_y;
      } else {
        return a.max_z < b.max_z;
      }
    };

    for (const Intervals &interval : intervals) {
      // Remove the intervals that end before this one (active_list is sorted according to max_x)
      auto firstActive = active_list.begin();
      while (firstActive != active_list.end() && firstActive->max_x < interval.min_x) { ++firstActive; }
      active_list.erase(active_list.begin(), firstActive);

      // Check for overlaps with intervals in the active list
      for (const Intervals &active_interval : active_list) {
        if (interval.max_x >= active_interval.min_x && interval.max_y >= active_interval.min_y &&
            interval.max_z >= active_interval.min_z && active_interval.max_x >= interval.min_x &&
            active_interval.max_y >= interval.min_y && active_interval.max_z >= interval.min_z) {
          // Store the pair of objects as a potential intersection
          intersections.emplace_back(interval.object_id, active_interval.object_id);
        }
      }

      // Update the active list, which remains sorted
      active_list.insert(std::upper_bound(active_list.begin(), active_list.end(), interval, compareMax), interval);
    }

    isDirty = false;
  }

  void buildSlow() {
    intersections.clear();

    size_t numIntervals = intervals.size();
    for (size_t i = 0; i < numIntervals; ++i) {
      for (size_t j = i + 1; j < numIntervals; ++j) {
        if (doIntervalsIntersect(intervals[i], intervals[j])) {
          intersections.emplace_back(intervals[i].object_id, intervals[j].object_id);
        }
      }
    }
  }

  void printIntersections() const {
    std::cout << "Intersections:" << std::endl;
    for (const auto &intersection : intersections) {
      std::cout << "Objects " << intersection.first << " and " << intersection.second << std::endl;
    }
  }

private:
  struct Intervals {
    int min_x;
    int max_x;
    int min_y;
    int max_y;
    int min_z;
    int max_z;
    size_t object_id;

    Intervals(int min_x, int max_x, int min_y, int max_y, int min_z, int max_z, size_t object_id)
        : min_x(min_x), max_x(max_x), min_y(min_y), max_y(max_y), min_z(min_z), max_z(max_z), object_id(object_id) {}
  };

  bool doIntervalsIntersect(const Intervals &a, const Intervals &b) const {
    return (a.min_x <= b.max_x && a.max_x >= b.min_x) && (a.min_y <= b.max_y && a.max_y >= b.min_y) &&
           (a.min_z <= b.max_z && a.max_z >= b.min_z);
  }

  std::vector<Intervals> intervals;
  std::vector<Intervals> active_list;
  std::vector<std::pair<size_t, size_t>> intersections;
  bool isDirty = false;
};

#endif

#if 0

int main() {
  SweepAndPrune sap;

  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_int_distribution<int> dist(-2, 2);

  int gridSize = 30;
  int boxSize = 100;
  int variation = 2;

  for (int i = 0; i < gridSize; i++) {
    for (int j = 0; j < gridSize; j++) {
      for (int k = 0; k < gridSize; k++) {
        int center_x = (i * boxSize) + (boxSize / 2) + (dist(gen) * variation);
        int center_y = (j * boxSize) + (boxSize / 2) + (dist(gen) * variation);
        int center_z = (k * boxSize) + (boxSize / 2) + (dist(gen) * variation);

        int min_x = center_x - (boxSize / 2);
        int max_x = center_x + (boxSize / 2);
        int min_y = center_y - (boxSize / 2);
        int max_y = center_y + (boxSize / 2);
        int min_z = center_z - (boxSize / 2);
        int max_z = center_z + (boxSize / 2);

        sap.insertIntervals(min_x, max_x, min_y, max_y, min_z, max_z, i * gridSize * gridSize + j * gridSize + k);
      }
    }
  }

  // Measure the time taken to rebuild the structure
  auto start = std::chrono::high_resolution_clock::now();
  sap.rebuild();
  auto end = std::chrono::high_resolution_clock::now();

  auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
  std::cout << "Time taken to build structure: " << duration.count() << " microseconds" << std::endl;

  std::cout << "Total intersections: " << sap.getIntersections().size() << std::endl;
  //sap.printIntersections();
	
  // Measure the time taken to build the structure with O(N^2) complexity
  start = std::chrono::high_resolution_clock::now();
  sap.buildSlow();
  end = std::chrono::high_resolution_clock::now();

  duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
  std::cout << "Time taken to build structure: " << duration.count() << " microseconds" << std::endl;

  std::cout << "Total intersections: " << sap.getIntersections().size() << std::endl;
  //sap.printIntersections();

  return 0;
}

#endif
