#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

class FilletNode;
class TrackedManifoldGeometry;

namespace Fillet {

struct Result {
  std::shared_ptr<TrackedManifoldGeometry> geometry;
  int chains = 0;                     // Number of parts of chains which should be filleted
  std::vector<std::string> warnings;  // One for each part which couldn't be
};

// Called now and then with the part of the work which is done, from 0 to 1. It can throw to cancel.
using Progress = std::function<void(double)>;

Result build(
  const TrackedManifoldGeometry& body, const FilletNode& node, const Progress& progress = [](double) {});

}  // namespace Fillet
