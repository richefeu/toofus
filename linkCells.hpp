// STATUS: [ ] STABLE  [x] EXPERIMENTAL  [ ] DRAFT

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

#ifndef LINKCELLS_HPP
#define LINKCELLS_HPP

#include <cmath>
#include <cstddef>
#include <vector>

#include "AABB.hpp"
#include "vec3.hpp"

/// Remark: the cells are periodically connected BY DEFAULT (options = 0), and this is the same as PERIODIC_LINKCELLS.
/// Until December 2026, PERIODIC_LINKCELLS was actually removing the periodicity.
///
/// With HALF_CONNECTED_LINKCELLS, two neighboring cells are connected in one direction only: each pair of cells is seen
/// once, and the search is faster (up to 2 times if the test on the bodies is cheap). It changes the way to loop:
///   - the bodies i and j of two different cells are in any order, so a test like 'if (j <= i) continue;' MISSES SOME
///     PAIRS. It must be used only when the cell is compared with itself. forEachCandidatePair does it for you;
///   - in a parallel loop over the cells, a body can be reached from several cells, whatever its number. So, writing
///     in some data of the body i needs a protection (it doesn't with the fully connected cells and i < j).
/// This option can be combined with the other ones.
enum linkCellOptions {
  PERIODIC_LINKCELLS       = 1,      ///< Cells on a side are connected to the cells on the opposite side (default)
  HALF_CONNECTED_LINKCELLS = 1 << 1, ///< Each pair of neighboring cells is connected once (see above)
  NON_PERIODIC_LINKCELLS   = 1 << 2, ///< Cells are only connected to their actual neighbors
};

// An axis aligned box used for neighbor tracking
class AABB_Cell {
public:
  std::vector<size_t> bodies;      ///< Holded bodies identifiers
  std::vector<AABB_Cell *> pcells; ///< Surrounding cells (+ current cell), each one is referenced only once.
                                   ///< Only a half of them with HALF_CONNECTED_LINKCELLS
};

class linkCells {
private:
  vec3r factor;      ///< Used to convert position to index
  int usedOptions{}; ///< The options used for the last init

public:
  AABB box;                                               ///< Overall surrounding box
  vec3r minSizes;                                         ///< Wanted minimum size (along x, y and z) of the cells
  std::vector<std::vector<std::vector<AABB_Cell>>> cells; ///< Cells that hold only free bodies
  AABB_Cell oversized_bodies;                             ///< A particular cell that hold only 'too big' bodies
  vec3ui N;                                               ///< Number of cells in each direction (x, y, and z)

  // Ctor
  linkCells(const AABB &Box, const vec3r &CellMinSizes, int options = 0) : box(Box), minSizes(CellMinSizes) {
    init(options);
  }

  // The cells hold pointers to each others, so they need to be linked again when they are copied
  linkCells(const linkCells &other)
      : factor(other.factor), usedOptions(other.usedOptions), box(other.box), minSizes(other.minSizes),
        cells(other.cells), oversized_bodies(other.oversized_bodies), N(other.N) {
    link();
  }

  linkCells &operator=(const linkCells &other) {
    if (this != &other) {
      factor           = other.factor;
      usedOptions      = other.usedOptions;
      box              = other.box;
      minSizes         = other.minSizes;
      cells            = other.cells;
      oversized_bodies = other.oversized_bodies;
      N                = other.N;
      link();
    }
    return *this;
  }

  // Dtor
  ~linkCells() {}

  void init(int options = 0) {
    usedOptions = options;

    // Partition (we've got at least one element per side)
    N.x = numberOfCells(box.max.x - box.min.x, minSizes.x);
    N.y = numberOfCells(box.max.y - box.min.y, minSizes.y);
    N.z = numberOfCells(box.max.z - box.min.z, minSizes.z);

    // Cell dimensions
    double dx, dy, dz;
    dx = (box.max.x - box.min.x) / (double)N.x;
    dy = (box.max.y - box.min.y) / (double)N.y;
    dz = (box.max.z - box.min.z) / (double)N.z;

    factor.set((dx > 0.0) ? 1.0 / dx : 0.0, (dy > 0.0) ? 1.0 / dy : 0.0, (dz > 0.0) ? 1.0 / dz : 0.0);

    // Reserve memory (the cells are all empty after an init)
    cells.assign(N.x, std::vector<std::vector<AABB_Cell>>(N.y, std::vector<AABB_Cell>(N.z)));

    link();
  }

  void clear() {
    for (size_t ix = 0; ix < cells.size(); ++ix) {
      for (size_t iy = 0; iy < cells[ix].size(); ++iy) {
        for (size_t iz = 0; iz < cells[ix][iy].size(); ++iz) { cells[ix][iy][iz].bodies.clear(); }
      }
    }
    oversized_bodies.bodies.clear();
  }

  void add_body(size_t B, const vec3r &pos, const vec3r &diag) {
    if (diag.x > minSizes.x || diag.y > minSizes.y || diag.z > minSizes.z) oversized_bodies.bodies.push_back(B);
    else add_body(B, pos);
  }

  void add_body(size_t B, const vec3r &pos, const AABB &aabb) {
    add_body(B, pos, aabb.max - aabb.min);
  }

  /// @remark A body that is outside the box is added to oversized_bodies
  void add_body(size_t B, const vec3r &pos) {
    // Not truncated yet, so that a position far outside the box (or NaN) is correctly managed
    const double cx = (pos.x - box.min.x) * factor.x;
    const double cy = (pos.y - box.min.y) * factor.y;
    const double cz = (pos.z - box.min.z) * factor.z;
    const bool inside =
        (cx > -1.0) & (cx < (double)N.x) & (cy > -1.0) & (cy < (double)N.y) & (cz > -1.0) & (cz < (double)N.z);
    if (inside) {
      cells[(size_t)(long)cx][(size_t)(long)cy][(size_t)(long)cz].bodies.push_back(B);
    } else {
      oversized_bodies.bodies.push_back(B);
    }
  }

  /// Call callback(i, j) once for each pair of bodies that may be close to each other, with any options.
  /// The pairs that involve oversized bodies are included. i and j are in any order.
  template <class Callback> void forEachCandidatePair(Callback &&callback) const {
    const bool half = usedOptions & HALF_CONNECTED_LINKCELLS;
    for (const auto &plane : cells) {
      for (const auto &line : plane) {
        for (const AABB_Cell &cell : line) {
          if (cell.bodies.empty()) continue;
          for (const AABB_Cell *other : cell.pcells) {
            if (other == &cell) {
              pairsInside(cell, callback);
            } else if (half || other == &oversized_bodies) {
              for (size_t i : cell.bodies) {
                for (size_t j : other->bodies) { callback(i, j); }
              }
            } else {
              for (size_t i : cell.bodies) {
                for (size_t j : other->bodies) {
                  if (i < j) callback(i, j);
                }
              }
            }
          }
        }
      }
    }
    pairsInside(oversized_bodies, callback);
  }

private:
  template <class Callback> static void pairsInside(const AABB_Cell &cell, Callback &callback) {
    for (size_t a = 0; a < cell.bodies.size(); ++a) {
      for (size_t b = a + 1; b < cell.bodies.size(); ++b) { callback(cell.bodies[a], cell.bodies[b]); }
    }
  }

  static unsigned int numberOfCells(double length, double minSize) {
    if (!(minSize > 0.0)) return 1;
    double n = floor(length / minSize);
    return (n >= 1.0) ? (unsigned int)n : 1;
  }

  // Set the (at most 3) different indices around i. It returns the number of indices
  static int around(size_t i, size_t n, bool periodic, size_t (&ids)[3]) {
    int nb = 0;
    if (i > 0) ids[nb++] = i - 1;
    else if (periodic && n > 1) ids[nb++] = n - 1;
    ids[nb++]   = i;
    size_t next = i;
    if (i + 1 < n) next = i + 1;
    else if (periodic) next = 0;
    if (next != i && next != ids[0]) ids[nb++] = next;
    return nb;
  }

  static bool isBefore(size_t ax, size_t ay, size_t az, size_t bx, size_t by, size_t bz) {
    if (ax != bx) return ax < bx;
    if (ay != by) return ay < by;
    return az < bz;
  }

  // Set the pointers to the surrounding cells
  void link() {
    const bool periodic = !(usedOptions & NON_PERIODIC_LINKCELLS);
    const bool half     = usedOptions & HALF_CONNECTED_LINKCELLS;
    size_t xxx[3], yyy[3], zzz[3];
    for (size_t ix = 0; ix < cells.size(); ++ix) {
      int nx = around(ix, cells.size(), periodic, xxx);
      for (size_t iy = 0; iy < cells[ix].size(); ++iy) {
        int ny = around(iy, cells[ix].size(), periodic, yyy);
        for (size_t iz = 0; iz < cells[ix][iy].size(); ++iz) {
          int nz = around(iz, cells[ix][iy].size(), periodic, zzz);

          std::vector<AABB_Cell *> &pcells = cells[ix][iy][iz].pcells;
          pcells.clear();
          pcells.reserve((size_t)(half ? (nx * ny * nz + 1) / 2 : nx * ny * nz) + 1);
          for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
              for (int k = 0; k < nz; ++k) {
                // The neighborhood is symmetric, so keeping the cells that are after this one connects each pair once
                if (half && isBefore(xxx[i], yyy[j], zzz[k], ix, iy, iz)) continue;
                pcells.push_back(&cells[xxx[i]][yyy[j]][zzz[k]]);
              }
            }
          }
          pcells.push_back(&oversized_bodies); // any cell 'see' the oversized_bodies
        }
      }
    }
  }
};

#endif /* end of include guard: LINKCELLS_HPP */
