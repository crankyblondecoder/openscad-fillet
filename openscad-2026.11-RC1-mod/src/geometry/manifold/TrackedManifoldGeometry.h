#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <vector>

#include "core/enums.h"
#include "geometry/Geometry.h"
#include "geometry/linalg.h"
#include "geometry/manifold/ManifoldGeometry.h"

/*!
   A ManifoldGeometry which also remembers which generating object each triangle came from,
   independently of its color. Only used while evaluating the children of fillet().

   Invariant: Within one geometry, an originalID belongs to exactly one object.
 */
class TrackedManifoldGeometry : public ManifoldGeometry
{
public:
  TrackedManifoldGeometry() = default;
  /*! The given geometry becomes one single object, regardless of how many colors it has. */
  explicit TrackedManifoldGeometry(const ManifoldGeometry& geom);
  TrackedManifoldGeometry(const TrackedManifoldGeometry& other) = default;

  [[nodiscard]] std::unique_ptr<Geometry> copy() const override;
  void setColor(const Color4f& c) override;

  /*!
     Applies a boolean operation, keeping track of objects. Operands may be nullptr.
     Returns nullptr if the result is trivially empty.
   */
  static std::shared_ptr<TrackedManifoldGeometry> combine(
    const std::vector<std::shared_ptr<const TrackedManifoldGeometry>>& operands, OpenSCADOperator op);

  /*! Generating object of each originalID, numbered from 0 in evaluation order. */
  [[nodiscard]] const std::map<uint32_t, int>& objects() const { return objectOf_; }
  /*! Operand index of each originalID, at the nearest level which had more than one operand. */
  [[nodiscard]] const std::map<uint32_t, int>& groups() const { return groupOf_; }
  [[nodiscard]] const std::map<uint32_t, Color4f>& colors() const { return originalIDToColor_; }

  /*! A new object, which can consist of several meshes. */
  struct Part {
    std::vector<uint32_t> originalIDs;
    std::optional<Color4f> color;
  };

  /*!
     Returns the given mesh, assumed to be derived from this geometry plus a set of new parts, using
     this geometry's bookkeeping. Each part is registered as a new object.
   */
  [[nodiscard]] std::shared_ptr<TrackedManifoldGeometry> withParts(const manifold::Manifold& mani,
                                                                   const std::vector<Part>& parts) const;

private:
  void assignFreshIDs();
  [[nodiscard]] int numObjects() const;

  std::map<uint32_t, int> objectOf_;
  std::map<uint32_t, int> groupOf_;
};
