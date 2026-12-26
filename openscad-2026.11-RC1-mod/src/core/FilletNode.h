#pragma once

#include <string>
#include <utility>

#include "core/BaseVisitable.h"
#include "core/CurveDiscretizer.h"
#include "core/ModuleInstantiation.h"
#include "core/node.h"

/*! Fillets or chamfers the edges where different objects meet. */
class FilletNode : public AbstractNode
{
public:
  // What counts as an object: Every generating object, or the operands of the nearest level having more
  // than one. With the lazy-union feature, for() passes its children up, so there they're separate
  // operands.
  enum class Between { ALL, NEAREST };
  enum class Edges { BOTH, CONVEX, CONCAVE };
  enum class Output { RESULT, ADD, REMOVE, BOTH };

  VISITABLE();
  FilletNode(const ModuleInstantiation *mi, CurveDiscretizer discretizer)
    : AbstractNode(mi), discretizer(std::move(discretizer))
  {
  }
  std::string toString() const override;
  std::string name() const override { return "fillet"; }
  // Usually much slower than everything else
  int progress_weight() const override { return 2000; }

  CurveDiscretizer discretizer;
  double r = 1;
  double angle = 30;
  Between between = Between::ALL;
  Edges edges = Edges::BOTH;
  bool chamfer = false;
  Output output = Output::RESULT;
  // The result is a single, usually concave shape. If this is too low, preview leaves out surfaces.
  int convexity = 10;
};
