// STATUS: [ ] STABLE  [ ] EXPERIMENTAL  [x] DRAFT

#ifndef AABB_3D_OCTREE_HPP
#define AABB_3D_OCTREE_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include "../AABB.hpp"

/// @brief Axis-aligned boxes stored in a tree, to find quickly the ones that overlap a given zone.
///
/// Each box gets an identifier, which is its order of insertion (0, 1, 2...).
/// The boxes that are not entirely in the domain are also found, but they are compared one by one.
class AABB_3D_octree {
public:
  AABB_3D_octree(const AABB &bounds, int maxCapacity = 8, int maxDepth = 10)
      : MAX_CAPACITY(maxCapacity), MAX_DEPTH(maxDepth), root(std::make_unique<TreeNode>(bounds)) {}

  /// @return The identifier of the box
  size_t insert(const AABB &object) {
    const size_t id = objects.size();
    objects.push_back(object);
    place(id);
    return id;
  }

  /// Replace a box, when the body has moved. If most of the boxes have moved, building a new tree is better
  void update(size_t id, const AABB &object) {
    if (id >= objects.size()) return;
    if (isInDomain(objects[id])) {
      remove(id, *root);
    } else {
      eraseId(outside, id);
    }
    objects[id] = object;
    place(id);
  }

  size_t size() const {
    return objects.size();
  }

  const AABB &get(size_t id) const {
    return objects[id];
  }

  /// The boxes that overlap the range, each of them once
  std::vector<AABB> query(const AABB &range) const {
    std::vector<AABB> result;
    for (size_t id : queryIDs(range)) { result.push_back(objects[id]); }
    return result;
  }

  /// The identifiers (in increasing order) of the boxes that overlap the range
  std::vector<size_t> queryIDs(const AABB &range) const {
    std::vector<size_t> result;
    query(range, *root, result);
    // A box that overlaps several nodes is stored in each of them
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());

    const size_t nbInside = result.size();
    for (size_t id : outside) {
      if (objects[id].intersect(range)) result.push_back(id);
    }
    if (result.size() > nbInside) std::sort(result.begin(), result.end());
    return result;
  }

  /// The identifiers of the other boxes that overlap the box objectId
  std::vector<size_t> queryIDs(size_t objectId) const {
    if (objectId >= objects.size()) return std::vector<size_t>();
    std::vector<size_t> result = queryIDs(objects[objectId]);
    eraseId(result, objectId);
    return result;
  }

  /// Same thing with identifiers larger than objectId only, so that each pair is found once
  std::vector<size_t> queryIDsFrom(size_t objectId) const {
    std::vector<size_t> result = queryIDs(objectId);
    result.erase(result.begin(), std::upper_bound(result.begin(), result.end(), objectId));
    return result;
  }

  // To be called before the insertions
  void setMaxCapacity(int maxCapacity) {
    MAX_CAPACITY = maxCapacity;
  }
  void setMaxDepth(int maxDepth) {
    MAX_DEPTH = maxDepth;
  }

private:
  int MAX_CAPACITY;
  int MAX_DEPTH;

  struct TreeNode {
    AABB bounds;
    std::vector<size_t> ids;
    std::array<std::unique_ptr<TreeNode>, 8> children;

    TreeNode(const AABB &bbox) : bounds(bbox) {}
  };

  std::vector<AABB> objects;
  std::unique_ptr<TreeNode> root;
  std::vector<size_t> outside; // not entirely in the domain

  static void eraseId(std::vector<size_t> &ids, size_t id) {
    ids.erase(std::remove(ids.begin(), ids.end(), id), ids.end());
  }

  bool isInDomain(const AABB &object) const {
    return root->bounds.contains(object.min) && root->bounds.contains(object.max);
  }

  void place(size_t id) {
    if (isInDomain(objects[id])) {
      insert(id, *root, 0);
    } else {
      outside.push_back(id);
    }
  }

  void insert(size_t id, TreeNode &node, int depth) {
    if (!node.bounds.intersect(objects[id])) return;

    if (node.children[0] == nullptr) {
      // At the maximum depth, the nodes are no more divided (they can hold more than MAX_CAPACITY objects)
      if (static_cast<int>(node.ids.size()) < MAX_CAPACITY || depth + 1 >= MAX_DEPTH) {
        node.ids.push_back(id);
        return;
      }
      splitNode(node, depth);
    }

    for (auto &child : node.children) { insert(id, *child, depth + 1); }
  }

  void splitNode(TreeNode &node, int depth) {
    const vec3r mid = node.bounds.getCenter();
    for (int i = 0; i < 8; ++i) {
      const vec3r corner((i & 1) ? node.bounds.max.x : node.bounds.min.x, (i & 2) ? node.bounds.max.y : node.bounds.min.y,
                         (i & 4) ? node.bounds.max.z : node.bounds.min.z);
      node.children[i] = std::make_unique<TreeNode>(AABB(mid, corner));
    }

    std::vector<size_t> ids;
    ids.swap(node.ids);
    for (size_t id : ids) {
      for (auto &child : node.children) { insert(id, *child, depth + 1); }
    }
  }

  void remove(size_t id, TreeNode &node) {
    if (!node.bounds.intersect(objects[id])) return;
    eraseId(node.ids, id);
    if (node.children[0] == nullptr) return;
    for (auto &child : node.children) { remove(id, *child); }
  }

  void query(const AABB &range, const TreeNode &node, std::vector<size_t> &result) const {
    if (!node.bounds.intersect(range)) return;
    for (size_t id : node.ids) {
      if (objects[id].intersect(range)) result.push_back(id);
    }
    if (node.children[0] == nullptr) return;
    for (const auto &child : node.children) { query(range, *child, result); }
  }
};

#endif /* end of include guard: AABB_3D_OCTREE_HPP */
