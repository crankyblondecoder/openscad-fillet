#pragma once

#include <string>

#include "core/NodeVisitor.h"
#include "core/enums.h"
#include "core/node.h"
#include "geometry/GeometryEvaluator.h"

class FilletNode;
class Tree;

/*!
   Evaluates the subtree of a fillet() node, keeping track of which object each triangle came from.
   Requires the Manifold backend. All 3D booleans yield TrackedManifoldGeometry.
 */
class TrackedGeometryEvaluator : public GeometryEvaluator
{
public:
  TrackedGeometryEvaluator(const Tree& tree) : GeometryEvaluator(tree) {}

  using GeometryEvaluator::visit;
  Response visit(State& state, const FilletNode& node) override;

protected:
  std::string cacheKey(const AbstractNode& node) const override;
  ResultObject applyToChildren3D(const AbstractNode& node, OpenSCADOperator op) override;
};
