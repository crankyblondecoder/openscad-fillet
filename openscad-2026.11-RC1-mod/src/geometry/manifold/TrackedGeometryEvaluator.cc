#include "geometry/manifold/TrackedGeometryEvaluator.h"

#include <memory>
#include <string>
#include <vector>

#include "core/FilletNode.h"
#include "core/ModuleInstantiation.h"
#include "core/State.h"
#include "core/Tree.h"
#include "core/enums.h"
#include "core/node.h"
#include "core/progress.h"
#include "geometry/Geometry.h"
#include "geometry/manifold/FilletBuilder.h"
#include "geometry/manifold/ManifoldGeometry.h"
#include "geometry/manifold/TrackedManifoldGeometry.h"
#include "geometry/manifold/manifoldutils.h"
#include "utils/printutils.h"

namespace {

std::shared_ptr<const TrackedManifoldGeometry> toTracked(const std::shared_ptr<const Geometry>& geom)
{
  if (!geom) return nullptr;
  if (auto tracked = std::dynamic_pointer_cast<const TrackedManifoldGeometry>(geom)) return tracked;
  const auto mani = ManifoldUtils::createManifoldFromGeometry(geom);
  return mani ? std::make_shared<const TrackedManifoldGeometry>(*mani) : nullptr;
}

}  // namespace

std::string TrackedGeometryEvaluator::cacheKey(const AbstractNode& node) const
{
  return "tracked:" + GeometryEvaluator::cacheKey(node);
}

GeometryEvaluator::ResultObject TrackedGeometryEvaluator::applyToChildren3D(const AbstractNode& node,
                                                                            OpenSCADOperator op)
{
  if (op != OpenSCADOperator::UNION && op != OpenSCADOperator::INTERSECTION &&
      op != OpenSCADOperator::DIFFERENCE) {
    // These generate a new object
    ResultObject result = GeometryEvaluator::applyToChildren3D(node, op);
    const auto mani = std::dynamic_pointer_cast<const ManifoldGeometry>(result.constptr());
    // Note: With only one child, this could be the unmodified child
    if (!mani || std::dynamic_pointer_cast<const TrackedManifoldGeometry>(mani)) return result;
    return ResultObject::mutableResult(std::make_shared<TrackedManifoldGeometry>(*mani));
  }

  const Geometry::Geometries children = collectChildren3D(node);
  if (children.empty()) return {};
  if (children.size() == 1) return ResultObject::constResult(children.front().second);

  std::vector<std::shared_ptr<const TrackedManifoldGeometry>> operands;
  for (const auto& item : children) {
    operands.push_back(toTracked(item.second));
    if (item.first) item.first->progress_report();
  }
  return ResultObject::mutableResult(TrackedManifoldGeometry::combine(operands, op));
}

Response TrackedGeometryEvaluator::visit(State& state, const FilletNode& node)
{
  if (state.isPrefix() && isSmartCached(node)) return Response::PruneTraversal;
  if (state.isPostfix()) {
    std::shared_ptr<const Geometry> geom;
    if (!isSmartCached(node)) {
      geom = applyToChildren(node, OpenSCADOperator::UNION).constptr();
      const auto& loc = node.modinst->location();
      const auto& path = getTree().getDocumentPath();
      if (geom && geom->getDimension() == 2) {
        LOG(message_group::Warning, loc, path, "fillet() is only supported for 3D objects");
      } else if (geom && !geom->isEmpty() && node.r > 0) {
        if (const auto body = toTracked(geom)) {
          const auto result =
            Fillet::build(*body, node, [&node](double fraction) { node.progress_report(fraction); });
          for (const auto& warning : result.warnings) {
            LOG(message_group::Warning, loc, path, "fillet(): %1$s", warning);
          }
          if (result.chains == 0) {
            LOG(message_group::Warning, loc, path, "fillet() found no edges to fillet");
          } else if (result.geometry->isEmpty()) {
            LOG(message_group::Warning, loc, path, "fillet() result is empty");
          }
          result.geometry->setConvexity(node.convexity);
          geom = result.geometry;
        }
      }
    } else {
      geom = smartCacheGet(node, state.preferNef());
    }
    addToParent(state, node, geom);
    node.progress_report();
  }
  return Response::ContinueTraversal;
}
