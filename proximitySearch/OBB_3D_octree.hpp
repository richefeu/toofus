// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

#ifndef OBB_3D_OCTREE_HPP
#define OBB_3D_OCTREE_HPP

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <vector>

#include "../OBB.hpp"
#include "AABB_3D_octree.hpp"

/// @brief Oriented boxes stored in a tree, to find quickly the ones that overlap a given box.
///
/// The domain is itself an oriented box. In its frame, the aligned boxes that surround the OBBs are stored in an
/// AABB_3D_octree; then, the exact test is only done for the boxes that it finds.
/// Each box gets an identifier, which is its order of insertion (0, 1, 2...).
class OBB_3D_octree {
public:
  OBB_3D_octree(const OBB &bounds, int maxCapacity = 8, int maxDepth = 10)
      : frame(bounds), tree(AABB(-1.0 * bounds.extent, bounds.extent), maxCapacity, maxDepth) {}

  /// @return The identifier of the box
  size_t insert(const OBB &object) {
    objects.push_back(object);
    return tree.insert(localAABB(object));
  }

  /// Replace a box, when the body has moved. If most of the boxes have moved, building a new tree is better
  void update(size_t id, const OBB &object) {
    if (id >= objects.size()) return;
    objects[id] = object;
    tree.update(id, localAABB(object));
  }

  size_t size() const {
    return objects.size();
  }

  const OBB &get(size_t id) const {
    return objects[id];
  }

  /// The boxes that overlap the range
  std::vector<OBB> query(const OBB &range) const {
    std::vector<OBB> result;
    for (size_t id : queryIDs(range)) { result.push_back(objects[id]); }
    return result;
  }

  /// The identifiers (in increasing order) of the boxes that overlap the range
  std::vector<size_t> queryIDs(const OBB &range) const {
    std::vector<size_t> result;
    for (size_t id : tree.queryIDs(localAABB(range))) {
      if (objects[id].intersect(range)) result.push_back(id);
    }
    return result;
  }

  /// The identifiers of the other boxes that overlap the box objectId
  std::vector<size_t> queryIDs(size_t objectId) const {
    return queryOthers(objectId, 0);
  }

  /// Same thing with identifiers larger than objectId only, so that each pair is found once
  std::vector<size_t> queryIDsFrom(size_t objectId) const {
    return queryOthers(objectId, objectId + 1);
  }

private:
  OBB frame;
  AABB_3D_octree tree;
  std::vector<OBB> objects;

  std::vector<size_t> queryOthers(size_t objectId, size_t minId) const {
    std::vector<size_t> result;
    if (objectId >= objects.size()) return result;
    for (size_t id : tree.queryIDs(tree.get(objectId))) {
      if (id >= minId && id != objectId && objects[objectId].intersect(objects[id])) result.push_back(id);
    }
    return result;
  }

  // Box aligned with the domain that surrounds an OBB
  AABB localAABB(const OBB &obb) const {
    const vec3r d = obb.center - frame.center;
    // The small margin is for the tolerance of OBB::intersect
    const double margin = 4.0 * FLT_EPSILON * (obb.extent.x + obb.extent.y + obb.extent.z);
    vec3r c, h;
    for (int i = 0; i < 3; i++) {
      c[i] = d * frame.e[i];
      h[i] = margin;
      for (int k = 0; k < 3; k++) { h[i] += std::fabs(obb.e[k] * frame.e[i]) * obb.extent[k]; }
    }
    return AABB(c - h, c + h);
  }
};

#endif /* end of include guard: OBB_3D_OCTREE_HPP */
