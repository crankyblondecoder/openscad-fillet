#include "geometry/manifold/TrackedManifoldGeometry.h"

#include <manifold/manifold.h>

#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
#include <set>
#include <utility>
#include <vector>

#include "core/enums.h"
#include "geometry/Geometry.h"
#include "geometry/linalg.h"
#include "geometry/manifold/ManifoldGeometry.h"

TrackedManifoldGeometry::TrackedManifoldGeometry(const ManifoldGeometry& geom) : ManifoldGeometry(geom)
{
  // E.g. hull() results don't have any registered IDs
  if (originalIDs_.empty()) toOriginal();
  for (const auto id : originalIDs_) {
    objectOf_[id] = 0;
    groupOf_[id] = 0;
  }
}

std::unique_ptr<Geometry> TrackedManifoldGeometry::copy() const
{
  return std::make_unique<TrackedManifoldGeometry>(*this);
}

/*!
   Unlike ManifoldGeometry::setColor(), this doesn't merge everything into one new original.
 */
void TrackedManifoldGeometry::setColor(const Color4f& c)
{
  originalIDToColor_.clear();
  for (const auto id : originalIDs_) originalIDToColor_[id] = c;
  subtractedIDs_.clear();
}

int TrackedManifoldGeometry::numObjects() const
{
  int n = 0;
  for (const auto& item : objectOf_) n = std::max(n, item.second + 1);
  return n;
}

/*!
   Copies of the same (cached) geometry share IDs. This gives us our own set.
 */
void TrackedManifoldGeometry::assignFreshIDs()
{
  auto mesh = manifold_.GetMeshGL64();
  uint32_t next_id = manifold::Manifold::ReserveIDs(originalIDs_.size());
  std::map<uint32_t, uint32_t> old2new;
  for (const auto id : originalIDs_) old2new[id] = next_id++;
  for (auto& id : mesh.runOriginalID) {
    const auto it = old2new.find(id);
    if (it != old2new.end()) id = it->second;
  }
  manifold::Manifold mani(mesh);
  // Not expected, but losing track of an object is better than losing its geometry.
  if (mani.Status() != manifold::Manifold::Error::NoError) return;
  manifold_ = std::move(mani);

  const auto remap = [&old2new](auto& table) {
    std::remove_reference_t<decltype(table)> result;
    for (const auto& item : table) {
      const auto it = old2new.find(item.first);
      if (it != old2new.end()) result.insert({it->second, item.second});
    }
    table = std::move(result);
  };
  remap(originalIDToColor_);
  remap(objectOf_);
  remap(groupOf_);

  std::set<uint32_t> ids, subtracted;
  for (const auto& item : old2new) {
    ids.insert(item.second);
    if (subtractedIDs_.count(item.first)) subtracted.insert(item.second);
  }
  originalIDs_ = std::move(ids);
  subtractedIDs_ = std::move(subtracted);
}

std::shared_ptr<TrackedManifoldGeometry> TrackedManifoldGeometry::combine(
  const std::vector<std::shared_ptr<const TrackedManifoldGeometry>>& operands, OpenSCADOperator op)
{
  std::shared_ptr<TrackedManifoldGeometry> result;
  std::map<uint32_t, int> groups;
  int num_groups = 0;

  for (const auto& operand : operands) {
    if (!operand || operand->isEmpty()) {
      // Intersecting something with nothing, or subtracting from nothing, results in nothing
      if (op == OpenSCADOperator::INTERSECTION) return nullptr;
      if (op == OpenSCADOperator::DIFFERENCE && !result) return nullptr;
      continue;
    }
    if (!result) {
      result = std::make_shared<TrackedManifoldGeometry>(*operand);
      for (const auto id : result->originalIDs_) groups[id] = num_groups;
      num_groups++;
      continue;
    }

    TrackedManifoldGeometry rhs(*operand);
    if (std::any_of(rhs.originalIDs_.begin(), rhs.originalIDs_.end(),
                    [&result](uint32_t id) { return result->originalIDs_.count(id) > 0; })) {
      rhs.assignFreshIDs();
    }

    auto objects = result->objectOf_;
    const int offset = result->numObjects();
    for (const auto& item : rhs.objectOf_) objects.insert({item.first, item.second + offset});
    for (const auto id : rhs.originalIDs_) groups.insert({id, num_groups});
    num_groups++;

    manifold::OpType type = manifold::OpType::Add;
    if (op == OpenSCADOperator::INTERSECTION) type = manifold::OpType::Intersect;
    else if (op == OpenSCADOperator::DIFFERENCE) type = manifold::OpType::Subtract;
    static_cast<ManifoldGeometry&>(*result) = result->binOp(*result, rhs, type);
    result->objectOf_ = std::move(objects);
  }
  if (result && num_groups > 1) result->groupOf_ = std::move(groups);
  return result;
}

std::shared_ptr<TrackedManifoldGeometry> TrackedManifoldGeometry::withParts(
  const manifold::Manifold& mani, const std::vector<Part>& parts) const
{
  auto result = std::make_shared<TrackedManifoldGeometry>(*this);
  result->manifold_ = mani;
  int object = numObjects();
  int group = 0;
  for (const auto& item : groupOf_) group = std::max(group, item.second + 1);
  for (const auto& part : parts) {
    for (const auto id : part.originalIDs) {
      result->originalIDs_.insert(id);
      result->objectOf_[id] = object;
      result->groupOf_[id] = group;
      if (part.color) result->originalIDToColor_[id] = *part.color;
    }
    object++;
    group++;
  }
  return result;
}
