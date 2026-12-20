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

#ifndef LINKCELLS_2D_HPP
#define LINKCELLS_2D_HPP

#include <cmath>
#include <cstddef>
#include <vector>

#include "AABB_2D.hpp"
#include "vec2.hpp"

/// An axis aligned box used for neighbor tracking
class AABB_2D_Cell {
public:
  std::vector<size_t> bodies;         ///< Holded bodies identifiers
  std::vector<AABB_2D_Cell *> pcells; ///< Surroundind cells (+ current cell)
};

class linkCells2D {
private:
  vec2r factor; ///< Used to convert position to index

public:
  AABB_2D box;                                  ///< Overall surrounding box
  vec2r minSizes;                               ///< Wanted minimum size (along x, y and z) of the cells
  std::vector<std::vector<AABB_2D_Cell>> cells; ///< Cells that hold only free bodies
  AABB_2D_Cell oversized_bodies;                ///< A particular cell that hold only 'too big' bodies
  vec2ui N;                                     ///< Number of cells in each direction (x, y, and z)

  // Ctor
  linkCells2D(const AABB_2D &Box, const vec2r &CellMinSizes) : box(Box), minSizes(CellMinSizes) {
    init();
  }

  // The cells hold pointers to each others, so they need to be linked again when they are copied
  linkCells2D(const linkCells2D &other)
      : factor(other.factor), box(other.box), minSizes(other.minSizes), cells(other.cells),
        oversized_bodies(other.oversized_bodies), N(other.N) {
    link();
  }

  linkCells2D &operator=(const linkCells2D &other) {
    if (this != &other) {
      factor           = other.factor;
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
  ~linkCells2D() {}

  /**
   * Initializes the linkCells2D object by partitioning the overall bounding box
   * into a grid of smaller cells. The function calculates the number of cells
   * in each direction (x and y) based on the minimum cell sizes and ensures
   * there is at least one cell per direction. It then computes the cell
   * dimensions and sets up a conversion factor for mapping positions to cell
   * indices. Memory is allocated for the cell grid, and each cell is linked to
   * its neighboring cells and the oversized bodies cell.
   */
  void init() {
    // Partition (we've got at least one element per side)
    N.x = numberOfCells(box.max.x - box.min.x, minSizes.x);
    N.y = numberOfCells(box.max.y - box.min.y, minSizes.y);

    // Cell dimensions
    double dx, dy;
    dx = (box.max.x - box.min.x) / (double)N.x;
    dy = (box.max.y - box.min.y) / (double)N.y;

    factor.set((dx > 0.0) ? 1.0 / dx : 0.0, (dy > 0.0) ? 1.0 / dy : 0.0);

    // Reserve memory (the cells are all empty after an init)
    cells.assign(N.x, std::vector<AABB_2D_Cell>(N.y));

    link();
  }

  /**
   * @brief Clear all cells and oversized bodies.
   *
   * This method clears all cells and oversized bodies of any body. It is
   * typically called after all bodies have been updated.
   */
  void clear() {
    for (size_t ix = 0; ix < cells.size(); ++ix) {
      for (size_t iy = 0; iy < cells[ix].size(); ++iy) { cells[ix][iy].bodies.clear(); }
    }
    oversized_bodies.bodies.clear();
  }

  /**
   * @brief Add a body to a cell.
   *
   * This method adds a body to a cell given its position and AABB. If the
   * body is too large for the grid, it is added to the list of oversized
   * bodies.
   *
   * @param B the body ID
   * @param pos the position of the body
   * @param aabb the AABB of the body
   */
  void add_body(size_t B, const vec2r &pos, const AABB_2D &aabb) {
    double surf = fabs((aabb.max.x - aabb.min.x) * (aabb.max.y - aabb.min.y));
    if (surf >= fabs(minSizes.x * minSizes.y)) oversized_bodies.bodies.push_back(B);
    else add_body(B, pos);
  }

  /**
   * @brief Add a body to a cell based on its position.
   *
   * This method calculates the cell indices for the given position and adds
   * the body to the corresponding cell. If the position is outside the overall
   * bounding box, the body is added to the list of oversized bodies.
   *
   * @param B The body ID to add.
   * @param pos The position of the body.
   */
  void add_body(size_t B, const vec2r &pos) {
    // Not truncated yet, so that a position far outside the box (or NaN) is correctly managed
    const double cx   = (pos.x - box.min.x) * factor.x;
    const double cy   = (pos.y - box.min.y) * factor.y;
    const bool inside = (cx > -1.0) & (cx < (double)N.x) & (cy > -1.0) & (cy < (double)N.y);
    if (inside) {
      cells[(size_t)(long)cx][(size_t)(long)cy].bodies.push_back(B);
    } else {
      oversized_bodies.bodies.push_back(B);
    }
  }

private:
  static unsigned int numberOfCells(double length, double minSize) {
    if (!(minSize > 0.0)) return 1;
    double n = floor(length / minSize);
    return (n >= 1.0) ? (unsigned int)n : 1;
  }

  // Set the (at most 3) different indices around i, with periodicity. It returns the number of indices
  static int around(size_t i, size_t n, size_t (&ids)[3]) {
    int nb = 0;
    if (n > 1) ids[nb++] = (i > 0) ? i - 1 : n - 1;
    ids[nb++]   = i;
    size_t next = (i + 1 < n) ? i + 1 : 0;
    if (next != i && next != ids[0]) ids[nb++] = next;
    return nb;
  }

  // Set the pointers to the surrounding cells (each one is referenced only once)
  void link() {
    size_t xxx[3], yyy[3];
    for (size_t ix = 0; ix < cells.size(); ++ix) {
      int nx = around(ix, cells.size(), xxx);
      for (size_t iy = 0; iy < cells[ix].size(); ++iy) {
        int ny = around(iy, cells[ix].size(), yyy);

        std::vector<AABB_2D_Cell *> &pcells = cells[ix][iy].pcells;
        pcells.clear();
        pcells.reserve((size_t)(nx * ny) + 1);
        for (int i = 0; i < nx; ++i) {
          for (int j = 0; j < ny; ++j) { pcells.push_back(&cells[xxx[i]][yyy[j]]); }
        }
        pcells.push_back(&oversized_bodies); // any cell 'see' the oversized_bodies
      }
    }
  }
};

#endif /* end of include guard: LINKCELLS_2D_HPP */

#if 0

int main(int argc, char const *argv[]) { return 0; }

#endif
