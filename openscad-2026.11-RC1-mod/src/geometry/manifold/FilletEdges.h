#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "geometry/linalg.h"

class TrackedManifoldGeometry;

namespace Fillet {

/*! Indexed triangle mesh with adjacency, where each triangle is labelled with the object it's part of.
 */
struct Mesh {
  Mesh(const TrackedManifoldGeometry& geom, bool nearest);

  /*!
     Makes faces narrower than the given width a part of the surface next to them, if that continues
     smoothly on the other side. Those are tiny steps, e.g. where objects are slightly offset to avoid
     coincident faces.
     Also does so where such a face is next to a sharp edge of the same object, with another object on its
     opposite side. Those are slivers sticking out where the edge almost coincides with that object.
   */
  void absorbSteps(double width);
  /*!
     Gives objects the same label if they only meet at edges flatter than angle (in degrees), so that a
     fillet can continue from one to the other.
   */
  void mergeSmoothLabels(double angle);
  // Whether side i of a triangle is the end of an absorbed step, so its angle has no meaning
  [[nodiscard]] bool isStepEnd(int triangle, int i) const;

  std::vector<Vector3d> vertices;
  std::vector<std::array<int, 3>> triangles;
  // neighbours[t][i] is the triangle on the other side of the edge from corner i to corner i+1, or -1
  std::vector<std::array<int, 3>> neighbours;
  std::vector<Vector3d> normals;
  std::vector<int> labels;
  std::vector<uint32_t> originalIDs;
  std::vector<bool> absorbed;  // Triangles changed by absorbSteps()
  std::vector<std::array<bool, 3>> step_ends;  // For each side of each triangle, see isStepEnd()
};

/*!
   An edge between two differently labelled triangles.
   Directed so that the left triangle, seen from outside the object, has the lowest label.
 */
struct Edge {
  int from, to;
  int left, right;
  double angle;  // Angle between the face normals, in degrees. Positive if convex, negative if concave
  bool step_end = false;  // See Mesh::isStepEnd(). The angle is that of the edge before or after it
};

/*! Consecutive edges between the same two objects. */
struct Chain {
  std::vector<Edge> edges;
  bool closed = false;
  int leftLabel = 0;
  int rightLabel = 0;

  [[nodiscard]] double maxAngle() const;
};

// Surfaces and chains bending more than this (in degrees) between two facets are considered to have a
// real corner there. Anything less is considered to approximate a curve.
constexpr double SMOOTH_ANGLE = 30.5;

// Edges flatter than this (in degrees) have nothing to fillet
constexpr double FLAT_ANGLE = 0.5;

/*! Finds all chains of edges between differently labelled triangles. */
std::vector<Chain> findChains(const Mesh& mesh);

/*!
   Splits a chain into parts which are entirely convex or entirely concave, leaving out flat parts and
   kinds which aren't asked for.
 */
std::vector<Chain> splitChain(const Chain& chain, bool convex, bool concave);

}  // namespace Fillet
