#include "core/FilletNode.h"

#include <cstddef>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "core/Builtins.h"
#include "core/Children.h"
#include "core/CurveDiscretizer.h"
#include "core/ModuleInstantiation.h"
#include "core/Parameters.h"
#include "core/Value.h"
#include "core/module.h"
#include "utils/printutils.h"

namespace {

// These are in the same order as the corresponding enums
const std::vector<std::string> between_names = {"all", "nearest"};
const std::vector<std::string> edges_names = {"both", "convex", "concave"};
const std::vector<std::string> output_names = {"result", "add", "remove", "both"};

void warnInvalid(const ModuleInstantiation *inst, const Parameters& parameters, const std::string& name,
                 const std::string& fallback)
{
  LOG(message_group::Warning, inst->location(), parameters.documentRoot(),
      "fillet(%1$s=%2$s) is invalid, using %3$s", name, parameters[name].toEchoStringNoThrow(),
      fallback);
}

template <typename Enum>
void parseEnum(const ModuleInstantiation *inst, const Parameters& parameters, const std::string& name,
               const std::vector<std::string>& names, Enum& result)
{
  const auto& value = parameters[name];
  if (value.isUndefined()) return;
  if (value.type() == Value::Type::STRING) {
    for (size_t i = 0; i < names.size(); i++) {
      if (value.toString() == names[i]) {
        result = static_cast<Enum>(i);
        return;
      }
    }
  }
  warnInvalid(inst, parameters, name, "\"" + names[static_cast<size_t>(result)] + "\"");
}

std::shared_ptr<AbstractNode> builtin_fillet(const ModuleInstantiation *inst, Arguments arguments,
                                             const Children& children)
{
  const Parameters parameters =
    Parameters::parse(std::move(arguments), inst->location(), {"r", "angle"},
                      {"between", "edges", "chamfer", "output", "convexity"});
  auto node = std::make_shared<FilletNode>(inst, CurveDiscretizer(parameters, inst->location()));

  // r <= 0 is handled during evaluation, by leaving the children alone
  if (!parameters["r"].isUndefined() && !parameters["r"].getFiniteDouble(node->r)) {
    node->r = 1;
    warnInvalid(inst, parameters, "r", "1");
  }
  if (!parameters["angle"].isUndefined() &&
      (!parameters["angle"].getFiniteDouble(node->angle) || node->angle < 0 || node->angle > 180)) {
    node->angle = 30;
    warnInvalid(inst, parameters, "angle", "30");
  }
  parseEnum(inst, parameters, "between", between_names, node->between);
  parseEnum(inst, parameters, "edges", edges_names, node->edges);
  parseEnum(inst, parameters, "output", output_names, node->output);
  if (parameters["chamfer"].isDefinedAs(Value::Type::BOOL)) {
    node->chamfer = parameters["chamfer"].toBool();
  } else if (!parameters["chamfer"].isUndefined()) {
    warnInvalid(inst, parameters, "chamfer", "false");
  }
  double convexity = node->convexity;
  if (parameters["convexity"].getFiniteDouble(convexity) && convexity >= 1) {
    node->convexity = static_cast<int>(convexity);
  }

  if (node->r <= 0) {
    LOG(message_group::Warning, inst->location(), parameters.documentRoot(),
        "fillet() radius must be positive, not filleting");
  }
  if ((node->edges == FilletNode::Edges::CONVEX && node->output == FilletNode::Output::ADD) ||
      (node->edges == FilletNode::Edges::CONCAVE && node->output == FilletNode::Output::REMOVE)) {
    LOG(message_group::Warning, inst->location(), parameters.documentRoot(),
        "fillet(edges=\"%1$s\", output=\"%2$s\") is always empty",
        edges_names[static_cast<size_t>(node->edges)], output_names[static_cast<size_t>(node->output)]);
  }

  return children.instantiate(node);
}

}  // namespace

std::string FilletNode::toString() const
{
  std::ostringstream stream;
  stream << "fillet(r = " << this->r << ", angle = " << this->angle << ", between = \""
         << between_names[static_cast<size_t>(this->between)] << "\", edges = \""
         << edges_names[static_cast<size_t>(this->edges)]
         << "\", chamfer = " << (this->chamfer ? "true" : "false") << ", output = \""
         << output_names[static_cast<size_t>(this->output)] << "\", " << this->discretizer
         << ", convexity = " << this->convexity << ")";
  return stream.str();
}

void register_builtin_fillet()
{
  Builtins::init("fillet", new BuiltinModule(builtin_fillet),
                 {
                   "fillet(r = number, angle = number)",
                   "fillet(r = number, between = \"all\" | \"nearest\")",
                   "fillet(r = number, edges = \"both\" | \"convex\" | \"concave\")",
                   "fillet(r = number, chamfer = true)",
                   "fillet(r = number, output = \"result\" | \"add\" | \"remove\" | \"both\")",
                 });
}
