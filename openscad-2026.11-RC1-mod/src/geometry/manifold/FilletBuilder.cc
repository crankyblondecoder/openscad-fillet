#include "geometry/manifold/FilletBuilder.h"

#include <manifold/manifold.h>
#include <manifold/polygon.h>
#include <manifold/polygon.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <utility>
#include <vector>

#if ENABLE_TBB
#include <tbb/parallel_for.h>
#endif

#include "core/FilletNode.h"
#include "geometry/linalg.h"
#include "geometry/manifold/FilletEdges.h"
#include "geometry/manifold/TrackedManifoldGeometry.h"

/*
   A sphere of the given radius rolls along each chain, touching the surfaces on both sides. For
   convex edges it rolls on the inside of the object, for concave edges on the outside.

   At a number of stations along the chain we find the center of the sphere and its two contact points,
   and from that the profile of the material between the sphere and the edge:

            edge
             /\
            /  \      The sides follow the surfaces, but are pushed away from the sphere by a small
           / __ \     margin, so that boolean operations never have to deal with almost
          /.'  '.\    coincident surfaces. The arc starts and ends exactly on the surfaces.
     contact    contact

   Connecting the profiles gives one tube, which is added to or removed from the object.
 */

namespace Fillet {

namespace {

constexpr double MARGIN = 0.01;          // Relative to the size of the profile
constexpr double OVERLAP = 1e-4;         // Relative to the radius
constexpr double CLEARANCE = 2e-3;       // Relative to the radius. Hides the facets of the sphere
constexpr int MAX_CLEAR_SEGMENTS = 200;  // There can be many spheres. Accurate to well below CLEARANCE
constexpr double STEP_WIDTH = 1e-3;      // Relative to the radius. Must be well below MARGIN
constexpr int CURVED_SIDE_SEGMENTS = 6;  // Used for profile sides following curved surfaces
constexpr int MAX_SUBDIVISION = 4;
// Cosine of half the angle between the normals at an edge. Below KNIFE_EDGE, the surfaces form such a
// narrow wedge that the sphere only fits if they curve away from each other. Below MIN_KNIFE_EDGE, the
// direction of the wedge isn't known well enough.
constexpr double KNIFE_EDGE = 0.08;
constexpr double MIN_KNIFE_EDGE = 1e-3;

double degrees(double radians)
{
  return radians * 180.0 / M_PI;
}

double angleBetween(const Vector3d& a, const Vector3d& b)
{
  return degrees(std::atan2(a.cross(b).norm(), a.dot(b)));
}

Vector3d closestPointOnTriangle(const Vector3d& p, const Vector3d& a, const Vector3d& b,
                                const Vector3d& c)
{
  // See Ericson, Real-Time Collision Detection, 5.1.5
  const Vector3d ab = b - a, ac = c - a, ap = p - a;
  const double d1 = ab.dot(ap), d2 = ac.dot(ap);
  if (d1 <= 0 && d2 <= 0) return a;
  const Vector3d bp = p - b;
  const double d3 = ab.dot(bp), d4 = ac.dot(bp);
  if (d3 >= 0 && d4 <= d3) return b;
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 == d3 ? 0 : d1 / (d1 - d3));
  const Vector3d cp = p - c;
  const double d5 = ab.dot(cp), d6 = ac.dot(cp);
  if (d6 >= 0 && d5 <= d6) return c;
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 == d6 ? 0 : d2 / (d2 - d6));
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) {
    const double sum = (d4 - d3) + (d5 - d6);
    return b + (c - b) * (sum == 0 ? 0 : (d4 - d3) / sum);
  }
  const double sum = va + vb + vc;
  if (sum == 0) return a;
  return a + ab * (vb / sum) + ac * (vc / sum);
}

/*! The part of one object's surface which the sphere can touch. */
struct Patch {
  std::vector<int> triangles;
  Vector3d normal;  // Close to the edge
  double sign = 1;  // 1 if touched from the inside of the object, -1 from the outside
};

struct Contact {
  Vector3d point;
  int triangle = -1;
};

/*! Cross section at one point along the chain */
struct Station {
  Vector3d edge;
  Vector3d tangent;
  Vector3d center;
  std::array<Vector3d, 2> contact;
  std::array<Vector3d, 2> contact_margin;
  std::vector<Vector3d> profile;
};

/*! A place along a chain where we need a station. */
struct Node {
  Vector3d position;
  Vector3d in, out;                    // Direction of the edges before and after
  std::vector<int> left, right;        // Triangles next to the edges before and after
  std::vector<int> in_seed, out_seed;  // {left, right} of the edge before and after
  std::optional<Station> fixed;        // Where a corner decided the station for us
  bool fixed_at_bend = false;          // The corner ends right where the chain bends
};

/*! Part of a chain to be filleted, with everything needed to build it. */
struct Path {
  Chain chain;
  bool convex = false;
  std::vector<Node> nodes;
  std::array<bool, 2> has_corner = {false, false};
  std::vector<manifold::Manifold> pieces;
  std::vector<int> groups;      // For each piece. Those of one segment have the same number
  std::vector<Vector3d> clear;  // Centers of spheres which have to be free of any pieces
  manifold::Manifold merged;    // All pieces together
  std::vector<uint32_t> ids;    // Of all pieces
  bool failed = false;
};

struct Corner {
  // Paths meeting here, and whether it's their start (0) or end (1)
  std::array<std::pair<int, int>, 3> ends;
  std::vector<manifold::Manifold> pieces;
};

class Builder
{
public:
  Builder(const TrackedManifoldGeometry& body, const FilletNode& node, const Progress& progress)
    : body(body),
      node(node),
      progress(progress),
      mesh(body, node.between == FilletNode::Between::NEAREST),
      r(node.r)
  {
    mesh.absorbSteps(STEP_WIDTH * r);
    mesh.mergeSmoothLabels(std::min(node.angle, SMOOTH_ANGLE));
  }
  Result build();

private:
  Patch makePatch(const std::vector<int>& seeds, const Vector3d& around, double reach,
                  double sign) const;
  Contact closest(const Patch& patch, const Vector3d& p) const;
  bool isCovered(int triangle, const Vector3d& p, const Vector3d& center, double sign) const;
  std::optional<Vector3d> solve(const std::vector<const Patch *>& patches, const Vector3d& edge,
                                const Vector3d& tangent, double sign,
                                const std::optional<Vector3d>& start = {}) const;
  std::optional<Station> makeStation(const Vector3d& edge, const Vector3d& tangent,
                                     const std::vector<int>& left, const std::vector<int>& right,
                                     double sign, bool pivot,
                                     const std::optional<std::array<Vector3d, 2>>& move = {}) const;
  bool setProfile(Station& station, const std::array<const Patch *, 2>& patches, double sign,
                  bool pivot) const;
  bool addSubdivided(std::vector<Station>& stations, const Station& next, const std::vector<int>& left,
                     const std::vector<int>& right, double sign, int depth) const;
  bool isNeeded(const Path& path) const;
  template <class Function>
  void forEachPath(double from, double to, const Function& function);
  void makeNodes(Path& path) const;
  bool makeCorner(Corner& corner, int vertex);
  bool buildPath(Path& path) const;
  manifold::Manifold clearSpheres(const manifold::Manifold& pieces, bool convex);
  bool makeTube(Path& path, const std::vector<Station>& stations, bool closed,
                std::array<bool, 2> extend) const;
  bool isInside(const Vector3d& p) const;
  bool continuesAfter(const Station& station, const Vector3d& direction, bool convex) const;
  double distanceToSurface(const Vector3d& p, const Vector3d& direction, bool leaving) const;

  const TrackedManifoldGeometry& body;
  const FilletNode& node;
  const Progress& progress;
  Mesh mesh;
  const double r;
  int arc_segments = 1;
  std::vector<Path> paths;
};

Vector3d slerp(const Vector3d& a, const Vector3d& b, double t)
{
  const double angle = std::atan2(a.cross(b).norm(), a.dot(b));
  if (angle < 1e-9) return a + (b - a) * t;
  return (a * std::sin((1 - t) * angle) + b * std::sin(t * angle)) / std::sin(angle);
}

/*! Triangulates a profile from its first point, which is the edge. The arc is visible from there. */
std::vector<std::array<int, 3>> fan(int size)
{
  std::vector<std::array<int, 3>> result;
  for (int i = 1; i + 1 < size; i++) result.push_back({0, i, i + 1});
  return result;
}

/*!
   Triangulates the end of a tube, with triangles in the same direction as the points. The sides are
   often straight, so a simple fan would have triangles without any area. Manifold can damage the mesh
   while cleaning those up.
 */
std::vector<std::array<int, 3>> triangulateEnd(const Vector3d *points, int size, const Vector3d& normal)
{
  Vector3d area = Vector3d::Zero();
  for (int i = 1; i + 1 < size; i++) {
    area += (points[i] - points[0]).cross(points[i + 1] - points[0]);
  }
  const Vector3d u = normal.unitOrthogonal();
  Vector3d v = normal.cross(u);
  if (area.dot(normal) < 0) v = -v;
  manifold::SimplePolygonIdx polygon;
  for (int i = 0; i < size; i++) {
    const Vector3d p = points[i] - points[0];
    polygon.push_back({{p.dot(u), p.dot(v)}, i});
  }
  std::vector<std::array<int, 3>> result;
  for (const auto& t : manifold::TriangulateIdx({polygon})) result.push_back({t[0], t[1], t[2]});
  return static_cast<int>(result.size()) == size - 2 ? result : fan(size);
}

std::optional<manifold::Manifold> makeManifold(const std::vector<Vector3d>& vertices,
                                               std::vector<std::array<int, 3>> triangles)
{
  manifold::MeshGL64 mesh;
  mesh.numProp = 3;
  for (const auto& v : vertices) {
    if (!v.allFinite()) return {};
    mesh.vertProperties.insert(mesh.vertProperties.end(), {v[0], v[1], v[2]});
  }
  double volume = 0;
  for (const auto& t : triangles) {
    const Vector3d a = vertices[t[0]] - vertices[0];
    const Vector3d b = vertices[t[1]] - vertices[0];
    const Vector3d c = vertices[t[2]] - vertices[0];
    volume += a.dot(b.cross(c));
  }
  for (auto& t : triangles) {
    if (volume < 0) std::swap(t[1], t[2]);
    for (const int i : t) mesh.triVerts.push_back(i);
  }
  manifold::Manifold result(mesh);
  if (result.Status() != manifold::Manifold::Error::NoError) return {};
  return result;
}

/*!
   Collects triangles which are smoothly connected to the given ones, and no further away than reach.
 */
Patch Builder::makePatch(const std::vector<int>& seeds, const Vector3d& around, double reach,
                         double sign) const
{
  Patch patch;
  patch.sign = sign;
  patch.normal = Vector3d::Zero();
  std::unordered_set<int> seen;
  for (const int seed : seeds) {
    if (!seen.insert(seed).second) continue;
    patch.triangles.push_back(seed);
    patch.normal += mesh.normals[seed];
  }
  patch.normal.normalize();
  const double max_cos = std::cos(SMOOTH_ANGLE * M_PI / 180.0);
  for (size_t i = 0; i < patch.triangles.size(); i++) {
    const int t = patch.triangles[i];
    for (const int other : mesh.neighbours[t]) {
      if (other < 0 || mesh.labels[other] != mesh.labels[t] || seen.count(other)) continue;
      if (mesh.normals[t].dot(mesh.normals[other]) < max_cos) continue;
      const auto& v = mesh.triangles[other];
      const Vector3d p =
        closestPointOnTriangle(around, mesh.vertices[v[0]], mesh.vertices[v[1]], mesh.vertices[v[2]]);
      if ((p - around).norm() > reach) continue;
      seen.insert(other);
      patch.triangles.push_back(other);
    }
  }
  return patch;
}

Contact Builder::closest(const Patch& patch, const Vector3d& p) const
{
  Contact result;
  double best = std::numeric_limits<double>::infinity();
  for (const int t : patch.triangles) {
    const auto& v = mesh.triangles[t];
    const Vector3d q =
      closestPointOnTriangle(p, mesh.vertices[v[0]], mesh.vertices[v[1]], mesh.vertices[v[2]]);
    const double distance = (q - p).squaredNorm();
    if (distance < best) {
      best = distance;
      result.point = q;
      result.triangle = t;
    }
  }
  if (isCovered(result.triangle, result.point, p, patch.sign)) {
    const Vector3d& n = mesh.normals[result.triangle];
    result.point = p - n * n.dot(p - mesh.vertices[mesh.triangles[result.triangle][0]]);
  }
  return result;
}

/*!
   Whether p, the point on the given triangle closest to center, is where its surface continues
   underneath another object. There, we act as if the surface just goes on. In contrast, the sphere can
   roll over the edge where a surface really ends.
 */
bool Builder::isCovered(int triangle, const Vector3d& p, const Vector3d& center, double sign) const
{
  const auto& v = mesh.triangles[triangle];
  for (int i = 0; i < 3; i++) {
    const int other = mesh.neighbours[triangle][i];
    if (other < 0 || mesh.labels[other] == mesh.labels[triangle]) continue;
    const Vector3d& a = mesh.vertices[v[i]];
    const Vector3d ab = mesh.vertices[v[(i + 1) % 3]] - a;
    const double length = ab.norm();
    if (length == 0 || (p - a).cross(ab).norm() / length > 1e-7 * r) continue;
    // The other object can touch the edge where the surface ends in a single point. If the center is
    // beyond that edge, the other object is on the opposite side.
    const Vector3d across = ab.cross(mesh.normals[triangle]) / length;
    if ((center - p).dot(across) < -1e-7 * r) continue;
    const double convexity = mesh.normals[triangle].cross(mesh.normals[other]).dot(ab) / length;
    if (convexity * sign > -0.01) return true;
  }
  return false;
}

/*!
   Finds the center of a sphere touching all patches. With two patches, the center is in the plane
   through edge with the given tangent as its normal.
   sign is 1 for a sphere inside the object, -1 for outside.
   If start is given, begin there, and use the plane through that point instead.
 */
std::optional<Vector3d> Builder::solve(const std::vector<const Patch *>& patches, const Vector3d& edge,
                                       const Vector3d& tangent, double sign,
                                       const std::optional<Vector3d>& start) const
{
  Eigen::Matrix3d m;
  Vector3d rhs;
  const auto solveStep = [&](Vector3d& step) {
    if (patches.size() == 2) {
      m.row(2) = tangent.transpose();
      rhs[2] = 0;
    }
    if (std::abs(m.determinant()) < 1e-6) return false;
    step = m.partialPivLu().solve(rhs);
    return step.allFinite();
  };

  for (size_t i = 0; i < patches.size(); i++) {
    m.row(i) = -sign * patches[i]->normal.transpose();
    rhs[i] = r;
  }
  Vector3d step;
  if (!solveStep(step)) return {};
  // In a narrow wedge, the position for planar surfaces is too far away to be a useful first guess
  if (patches.size() == 2 && step.norm() > r / KNIFE_EDGE) step *= 2 * r / step.norm();
  Vector3d center = start ? *start : Vector3d(edge + step);

  // Newton's method, taking shorter steps if we're not getting closer. That happens because the surfaces
  // consist of facets, so the closest point can suddenly be on a completely different one.
  const auto evaluate = [&](const Vector3d& c) {
    double error = 0;
    for (size_t i = 0; i < patches.size(); i++) {
      const Contact contact = closest(*patches[i], c);
      const Vector3d delta = c - contact.point;
      double distance = delta.norm();
      const Vector3d outward = -sign * mesh.normals[contact.triangle];
      Vector3d direction = distance > 1e-9 * r ? Vector3d(delta / distance) : outward;
      // On the wrong side of the surface. Note that when touching the edge of a facet, the direction can
      // legitimately be quite far from the normal.
      if (direction.dot(outward) < -0.7) {
        direction = -direction;
        distance = -distance;
      }
      m.row(i) = direction.transpose();
      rhs[i] = r - distance;
      error = std::max(error, std::abs(rhs[i]));
    }
    return error;
  };

  double error = evaluate(center);
  for (int iteration = 0; iteration < 60 && error > 1e-9 * r; iteration++) {
    if (!solveStep(step)) return {};
    if (step.norm() > 2 * r) step *= 2 * r / step.norm();
    double best_error = std::numeric_limits<double>::infinity();
    Vector3d best = center;
    for (double length = 1; length > 0.01; length /= 2) {
      const Vector3d candidate = center + length * step;
      const double candidate_error = evaluate(candidate);
      if (candidate_error < best_error) {
        best_error = candidate_error;
        best = candidate;
      }
      if (candidate_error < (1 - length / 4) * error) break;
    }
    if (best_error >= error) break;
    center = best;
    error = evaluate(center);
  }
  return error < 1e-4 * r ? std::optional<Vector3d>(center) : std::nullopt;
}

/*!
   Creates the profile polygon from the edge, center and contact points.
   With pivot, the sphere is rolling around a corner of one of the objects, and all stations need to use
   the same margins.
 */
bool Builder::setProfile(Station& station, const std::array<const Patch *, 2>& patches, double sign,
                         bool pivot) const
{
  const double size =
    std::max((station.contact[0] - station.edge).norm(), (station.contact[1] - station.edge).norm());
  if (size < 1e-6 * r) return false;
  const double margin = MARGIN * std::min(size, r);

  const Vector3d& n0 = patches[0]->normal;
  const Vector3d& n1 = patches[1]->normal;
  const double half = std::sqrt(std::max((1 + n0.dot(n1)) / 2, 0.0));
  if (half < MIN_KNIFE_EDGE) return false;

  std::array<std::vector<Vector3d>, 2> sides;
  for (int side = 0; side < 2; side++) {
    const Vector3d away = pivot ? Vector3d(sign * patches[side]->normal)
                                : Vector3d((station.contact[side] - station.center).normalized());
    station.contact_margin[side] = station.contact[side] + margin * away;
    for (int i = 1; i < CURVED_SIDE_SEGMENTS; i++) {
      const Vector3d p =
        station.edge + (station.contact[side] - station.edge) * i / CURVED_SIDE_SEGMENTS;
      const Contact q = closest(*patches[side], p);
      const Vector3d& normal = pivot ? patches[side]->normal : mesh.normals[q.triangle];
      // Stay in the plane of the profile
      Vector3d offset = q.point + sign * margin * normal - p;
      if (!pivot) offset -= station.tangent * station.tangent.dot(offset);
      sides[side].push_back(p + offset);
    }
  }

  station.profile.clear();
  // In a narrow wedge, the point having the full margin on both sides would be too far behind the edge
  station.profile.push_back(station.edge +
                            sign * margin * (n0 + n1) / (2 * half * std::max(half, KNIFE_EDGE)));
  station.profile.insert(station.profile.end(), sides[0].begin(), sides[0].end());
  station.profile.push_back(station.contact_margin[0]);
  // Starting just past the surface avoids creating edges which almost coincide with it
  const Vector3d a = (station.contact[0] - station.center) * (1 + OVERLAP);
  const Vector3d b = (station.contact[1] - station.center) * (1 + OVERLAP);
  station.profile.push_back(station.center + a);
  for (int i = 1; i < arc_segments; i++) {
    station.profile.emplace_back(station.center +
                                 slerp(a, b, static_cast<double>(i) / arc_segments) / (1 + OVERLAP));
  }
  station.profile.push_back(station.center + b);
  station.profile.push_back(station.contact_margin[1]);
  station.profile.insert(station.profile.end(), sides[1].rbegin(), sides[1].rend());
  return true;
}

/*!
   Lets the sphere rest against both sides, with its center in the plane across the chain.
   Alternatively, move is a point close to the center, and the normal of the plane to keep it in.
 */
std::optional<Station> Builder::makeStation(const Vector3d& edge, const Vector3d& tangent,
                                            const std::vector<int>& left, const std::vector<int>& right,
                                            double sign, bool pivot,
                                            const std::optional<std::array<Vector3d, 2>>& move) const
{
  // Distance from the edge to the center for planar surfaces, to know how far we need to look
  const Patch l = makePatch(left, edge, 0, sign), r0 = makePatch(right, edge, 0, sign);
  const double half = std::sqrt(std::max((1 + l.normal.dot(r0.normal)) / 2, 0.0));
  if (half < MIN_KNIFE_EDGE) return {};
  const double reach = 2 * r / std::max(half, KNIFE_EDGE) + 2 * r;
  const Patch left_patch = makePatch(left, edge, reach, sign);
  const Patch right_patch = makePatch(right, edge, reach, sign);

  const auto center = move ? solve({&left_patch, &right_patch}, edge, (*move)[1], sign, (*move)[0])
                           : solve({&left_patch, &right_patch}, edge, tangent, sign);
  if (!center) return {};
  if (half < KNIFE_EDGE && (*center - edge).norm() > r / KNIFE_EDGE) return {};
  Station station;
  station.edge = edge;
  station.tangent = tangent;
  station.center = *center;
  station.contact = {closest(left_patch, *center).point, closest(right_patch, *center).point};
  if (!setProfile(station, {&left_patch, &right_patch}, sign, pivot)) return {};
  return station;
}

/*! Adds stations until the sphere's path is close enough to a straight line between them. */
bool Builder::addSubdivided(std::vector<Station>& stations, const Station& next,
                            const std::vector<int>& left, const std::vector<int>& right, double sign,
                            int depth) const
{
  const Station previous = stations.back();
  if (depth < MAX_SUBDIVISION && (next.edge - previous.edge).norm() > 0.05 * r) {
    const auto middle =
      makeStation((previous.edge + next.edge) / 2, (previous.tangent + next.tangent).normalized(), left,
                  right, sign, false);
    if (!middle) return false;
    double error = 0;
    for (int side = 0; side < 2; side++) {
      const Vector3d expected = (previous.contact[side] + next.contact[side]) / 2;
      error = std::max(error, (middle->contact[side] - expected).norm());
    }
    if (error > 0.01 * r) {
      if (!addSubdivided(stations, *middle, left, right, sign, depth + 1)) return false;
      return addSubdivided(stations, next, left, right, sign, depth + 1);
    }
  }
  stations.push_back(next);
  return true;
}

void Builder::makeNodes(Path& path) const
{
  path.nodes.clear();
  // Edges too short to have a meaningful direction are leftovers from earlier boolean operations
  std::vector<Edge> edges;
  for (const auto& edge : path.chain.edges) {
    if (edge.step_end) continue;
    if ((mesh.vertices[edge.to] - mesh.vertices[edge.from]).norm() > 1e-5 * r) edges.push_back(edge);
  }
  const size_t n = edges.size();
  if (n == 0) return;
  const auto direction = [&](const Edge& e) {
    return Vector3d((mesh.vertices[e.to] - mesh.vertices[e.from]).normalized());
  };
  for (size_t i = 0; i <= n; i++) {
    const bool has_in = i > 0 || path.chain.closed;
    const bool has_out = i < n || path.chain.closed;
    const Edge& in = edges[has_in ? (i + n - 1) % n : 0];
    const Edge& out = edges[has_out ? i % n : n - 1];
    Node item;
    item.position = i < n ? mesh.vertices[edges[i].from] : mesh.vertices[edges[n - 1].to];
    item.in = direction(in);
    item.out = direction(out);
    item.left = {in.left, out.left};
    item.right = {in.right, out.right};
    item.in_seed = {in.left, in.right};
    item.out_seed = {out.left, out.right};
    path.nodes.push_back(std::move(item));
  }
}

/*!
   Where three objects meet, and all three edges between them are filleted, the sphere comes to rest
   touching all three. End the paths there, and fill the corner with a part of the sphere.
 */
bool Builder::makeCorner(Corner& corner, int vertex)
{
  const Vector3d position = mesh.vertices[vertex];
  const double sign = paths[corner.ends[0].first].convex ? 1 : -1;

  std::map<int, std::vector<int>> seeds;  // By label
  for (const auto& end : corner.ends) {
    const Path& path = paths[end.first];
    const Node& item = end.second ? path.nodes.back() : path.nodes.front();
    const auto& seed = end.second ? item.in_seed : item.out_seed;
    seeds[path.chain.leftLabel].push_back(seed[0]);
    seeds[path.chain.rightLabel].push_back(seed[1]);
  }
  if (seeds.size() != 3) return false;

  std::map<int, Patch> patches;
  std::vector<const Patch *> patch_list;
  for (const auto& item : seeds) {
    patches[item.first] = makePatch(item.second, position, 8 * r, sign);
    patch_list.push_back(&patches[item.first]);
  }
  const auto center = solve(patch_list, position, Vector3d::Zero(), sign);
  if (!center) return false;
  std::map<int, Vector3d> contacts;
  for (const auto& item : patches) contacts[item.first] = closest(item.second, *center).point;

  // Find where each path has to end
  struct Cut {
    size_t keep;  // Number of nodes to remove
    Station station;
    bool at_bend;
  };
  std::vector<Cut> cuts;
  for (const auto& end : corner.ends) {
    const Path& path = paths[end.first];
    const int count = static_cast<int>(path.nodes.size());
    const auto at = [&](int i) -> const Node& { return path.nodes[end.second ? count - 1 - i : i]; };
    double best = std::numeric_limits<double>::infinity();
    int best_segment = -1;
    Vector3d best_point;
    double travelled = 0;
    for (int i = 0; i + 1 < count && travelled < 8 * r; i++) {
      const Vector3d a = at(i).position, b = at(i + 1).position;
      const double t = std::clamp((*center - a).dot(b - a) / (b - a).squaredNorm(), 0.0, 1.0);
      const Vector3d p = a + t * (b - a);
      if ((p - *center).norm() < best) {
        best = (p - *center).norm();
        best_segment = i;
        best_point = p;
      }
      travelled += (b - a).norm();
      // Don't look past a real corner in the chain
      const Node& following = at(i + 1);
      if (angleBetween(following.in, following.out) > SMOOTH_ANGLE) break;
    }
    if (best_segment < 0) return false;
    const Node& far = at(best_segment + 1);
    // At an outwards bend, there's a whole range of positions where the closest point is the node itself
    const bool at_far = (far.position - best_point).norm() < 1e-3 * r;
    if (at_far && best_segment + 2 >= count) return false;
    // If the chain follows a curve, the sphere can come to rest past its end. It then has to roll around
    // the corner itself to get there.
    const bool at_vertex = !at_far && (best_point - position).norm() < 1e-3 * r;

    Station station;
    station.edge = at_far ? far.position : at_vertex ? position : best_point;
    station.tangent = end.second ? far.out : far.in;
    station.center = *center;
    station.contact = {contacts[path.chain.leftLabel], contacts[path.chain.rightLabel]};
    if (at_far || at_vertex) {
      // The sphere moves across the plane through its center and contacts
      const Vector3d normal =
        (station.contact[0] - *center).cross(station.contact[1] - *center).normalized();
      const Vector3d along = at_far ? Vector3d(far.in + far.out) : station.tangent;
      station.tangent = normal.dot(along) < 0 ? Vector3d(-normal) : normal;
    }
    if (!setProfile(station, {&patches[path.chain.leftLabel], &patches[path.chain.rightLabel]}, sign,
                    false)) {
      return false;
    }
    // A small turn doesn't need any stations in between, as elsewhere along a curved chain
    const bool at_bend =
      at_far ? angleBetween(far.in, far.out) > SMOOTH_ANGLE
             : at_vertex && angleBetween(station.tangent, end.second ? far.out : far.in) > SMOOTH_ANGLE;
    cuts.push_back({static_cast<size_t>(best_segment + (at_far ? 1 : 0)), station, at_bend});
  }

  // All three profiles must agree on the points they share
  for (const auto& patch : patches) {
    std::optional<Vector3d> shared;
    for (size_t i = 0; i < 3; i++) {
      const Path& path = paths[corner.ends[i].first];
      for (int side = 0; side < 2; side++) {
        const int label = side ? path.chain.rightLabel : path.chain.leftLabel;
        if (label != patch.first) continue;
        if (!shared) shared = cuts[i].station.contact_margin[side];
        cuts[i].station.contact_margin[side] = *shared;
        const size_t index = side ? CURVED_SIDE_SEGMENTS + arc_segments + 2 : CURVED_SIDE_SEGMENTS;
        cuts[i].station.profile[index] = *shared;
      }
    }
  }

  // Build the corner as one closed mesh. Vertices are shared by position.
  std::vector<Vector3d> vertices;
  std::vector<std::array<int, 3>> triangles;
  std::map<std::array<double, 3>, int> index_of;
  const auto addVertex = [&](const Vector3d& v) {
    const auto inserted = index_of.insert({{v[0], v[1], v[2]}, static_cast<int>(vertices.size())});
    if (inserted.second) vertices.push_back(v);
    return inserted.first->second;
  };
  // Triangles are added in any orientation, and made consistent afterwards
  const auto addTriangle = [&](int a, int b, int c) {
    if (a != b && b != c && c != a) triangles.push_back({a, b, c});
  };

  Vector3d apex_offset;
  {
    Eigen::Matrix3d m;
    for (int i = 0; i < 3; i++) m.row(i) = patch_list[i]->normal.transpose();
    if (std::abs(m.determinant()) < 1e-3) return false;
    apex_offset = m.partialPivLu().solve(Vector3d::Ones());
  }
  const int apex = addVertex(position + sign * MARGIN * r * apex_offset);

  std::map<std::pair<int, int>, std::vector<Vector3d>> arcs;
  for (size_t i = 0; i < 3; i++) {
    const Path& path = paths[corner.ends[i].first];
    const auto& profile = cuts[i].station.profile;
    std::vector<int> ring;
    for (const auto& p : profile) ring.push_back(addVertex(p));
    const int size = static_cast<int>(ring.size());
    // The end of the path
    for (const auto& t : triangulateEnd(profile.data(), size, cuts[i].station.tangent)) {
      addTriangle(ring[t[0]], ring[t[1]], ring[t[2]]);
    }
    // The sides, along the surfaces
    for (int k = 0; k < CURVED_SIDE_SEGMENTS; k++) {
      addTriangle(apex, ring[k], ring[k + 1]);
      addTriangle(apex, ring[(size - k) % size], ring[size - k - 1]);
    }
    std::vector<Vector3d> arc(profile.begin() + CURVED_SIDE_SEGMENTS + 1,
                              profile.begin() + CURVED_SIDE_SEGMENTS + 2 + arc_segments);
    arcs[{path.chain.leftLabel, path.chain.rightLabel}] = arc;
    std::reverse(arc.begin(), arc.end());
    arcs[{path.chain.rightLabel, path.chain.leftLabel}] = arc;
  }

  // The part of the sphere
  std::vector<int> labels;
  for (const auto& patch : patches) labels.push_back(patch.first);
  const auto& ab = arcs[{labels[0], labels[1]}];
  const auto& ac = arcs[{labels[0], labels[2]}];
  const auto& bc = arcs[{labels[1], labels[2]}];
  if (ab.empty() || ac.empty() || bc.empty()) return false;
  std::vector<std::vector<int>> rows;
  for (int i = 0; i <= arc_segments; i++) {
    std::vector<int> row;
    for (int j = 0; j <= i; j++) {
      Vector3d p;
      if (i == arc_segments) p = bc[j];
      else if (j == 0) p = ab[i];
      else if (j == i) p = ac[i];
      else p = *center + slerp(ab[i] - *center, ac[i] - *center, static_cast<double>(j) / i);
      row.push_back(addVertex(p));
    }
    rows.push_back(std::move(row));
  }
  for (int i = 0; i < arc_segments; i++) {
    for (int j = 0; j <= i; j++) {
      addTriangle(rows[i][j], rows[i + 1][j], rows[i + 1][j + 1]);
      if (j < i) addTriangle(rows[i][j], rows[i + 1][j + 1], rows[i][j + 1]);
    }
  }

  // Make the orientation consistent
  std::map<std::pair<int, int>, std::vector<int>> by_edge;
  for (size_t t = 0; t < triangles.size(); t++) {
    for (int k = 0; k < 3; k++) {
      by_edge[std::minmax(triangles[t][k], triangles[t][(k + 1) % 3])].push_back(static_cast<int>(t));
    }
  }
  for (const auto& item : by_edge) {
    if (item.second.size() != 2) return false;
  }
  std::vector<bool> done(triangles.size(), false);
  std::queue<int> queue;
  queue.push(0);
  done[0] = true;
  while (!queue.empty()) {
    const int t = queue.front();
    queue.pop();
    for (int k = 0; k < 3; k++) {
      const int from = triangles[t][k], to = triangles[t][(k + 1) % 3];
      for (const int other : by_edge[std::minmax(from, to)]) {
        if (done[other]) continue;
        auto& o = triangles[other];
        for (int m = 0; m < 3; m++) {
          if (o[m] == from && o[(m + 1) % 3] == to) {
            std::swap(o[1], o[2]);
            break;
          }
        }
        done[other] = true;
        queue.push(other);
      }
    }
  }
  const auto piece = makeManifold(vertices, triangles);
  if (!piece) return false;
  corner.pieces.push_back(*piece);

  // Everything worked, so shorten the paths
  for (size_t i = 0; i < 3; i++) {
    Path& path = paths[corner.ends[i].first];
    const bool at_end = corner.ends[i].second;
    auto& nodes = path.nodes;
    if (at_end) std::reverse(nodes.begin(), nodes.end());
    nodes.erase(nodes.begin(), nodes.begin() + static_cast<std::ptrdiff_t>(cuts[i].keep));
    nodes.front().position = cuts[i].station.edge;
    nodes.front().fixed = cuts[i].station;
    nodes.front().fixed_at_bend = cuts[i].at_bend;
    if (at_end) std::reverse(nodes.begin(), nodes.end());
    path.has_corner[at_end] = true;
  }
  return true;
}

bool Builder::isInside(const Vector3d& p) const
{
  // Winding number, which doesn't depend on hitting anything exactly
  double sum = 0;
  for (const auto& t : mesh.triangles) {
    const Vector3d a = mesh.vertices[t[0]] - p, b = mesh.vertices[t[1]] - p, c = mesh.vertices[t[2]] - p;
    const double la = a.norm(), lb = b.norm(), lc = c.norm();
    sum +=
      2 * std::atan2(a.dot(b.cross(c)), la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb);
  }
  return std::abs(sum) > 2 * M_PI;
}

/*!
   Whether the pieces must continue past the end of a path. That's when there's a wall in front of a
   concave edge, or nothing left to remove after a convex edge.
 */
bool Builder::continuesAfter(const Station& station, const Vector3d& direction, bool convex) const
{
  const Vector3d to_center = (station.center - station.edge).normalized();
  const double size = 0.02 * std::min(r, (station.contact[0] - station.edge).norm());
  // Halfway between the edge and the sphere's surface would be too far away for large angles
  const Vector3d p = station.edge + size * to_center + size * direction;
  return isInside(p) != convex;
}

/*!
   Distance to where a ray enters or leaves the object. 0 if p is already inside or outside,
   respectively.
 */
double Builder::distanceToSurface(const Vector3d& p, const Vector3d& direction, bool leaving) const
{
  double best = std::numeric_limits<double>::infinity();
  bool best_leaving = false;
  for (size_t t = 0; t < mesh.triangles.size(); t++) {
    const double cosine = mesh.normals[t].dot(direction);
    if (std::abs(cosine) < 1e-6) continue;
    const Vector3d& a = mesh.vertices[mesh.triangles[t][0]];
    const Vector3d e1 = mesh.vertices[mesh.triangles[t][1]] - a;
    const Vector3d e2 = mesh.vertices[mesh.triangles[t][2]] - a;
    const Vector3d h = direction.cross(e2);
    const double det = e1.dot(h);
    if (std::abs(det) < 1e-15) continue;
    const Vector3d s = p - a;
    const double u = s.dot(h) / det;
    const Vector3d q = s.cross(e1);
    const double v = direction.dot(q) / det;
    if (u < -1e-9 || v < -1e-9 || u + v > 1 + 1e-9) continue;
    const double distance = e2.dot(q) / det;
    if (distance > -1e-9 * r && distance < best) {
      best = distance;
      best_leaving = cosine > 0;
    }
  }
  return std::isfinite(best) && best_leaving == leaving ? std::max(best, 0.0) : 0.0;
}

/*! Whether a closed polygon, seen along the given normal, doesn't cross itself. */
bool isSimplePolygon(const Vector3d *points, int size, const Vector3d& normal)
{
  const auto side = [&](int a, int b, int c) {
    return (points[b] - points[a]).cross(points[c] - points[a]).dot(normal);
  };
  for (int i = 0; i < size; i++) {
    const int i2 = (i + 1) % size;
    for (int j = i + 2; j < size; j++) {
      const int j2 = (j + 1) % size;
      if (j2 == i) continue;
      if (side(i, i2, j) * side(i, i2, j2) < 0 && side(j, j2, i) * side(j, j2, i2) < 0) return false;
    }
  }
  return true;
}

/*!
   Removes disconnected parts of the surface. The function gets the volume of each part, which is
   negative for a void, the largest volume of all parts, and whether any of its surface has one of the
   given IDs.
 */
template <class Function>
manifold::Manifold removeParts(const manifold::Manifold& mani, const std::vector<uint32_t>& ids,
                               const Function& isUnwanted)
{
  const auto mesh = mani.GetMeshGL64();
  std::vector<int> parent(mesh.NumVert());
  for (size_t i = 0; i < parent.size(); i++) parent[i] = static_cast<int>(i);
  const auto find = [&parent](int i) {
    while (parent[i] != i) i = parent[i] = parent[parent[i]];
    return i;
  };
  const size_t num_tri = mesh.NumTri();
  for (size_t t = 0; t < num_tri; t++) {
    const auto v = mesh.GetTriVerts(t);
    parent[find(static_cast<int>(v[0]))] = find(static_cast<int>(v[1]));
    parent[find(static_cast<int>(v[1]))] = find(static_cast<int>(v[2]));
  }
  // Relative to a vertex of each part, for precision
  std::map<int, double> volumes;
  std::set<int> has_id;
  for (size_t t = 0; t < num_tri; t++) {
    const auto v = mesh.GetTriVerts(t);
    const int part = find(static_cast<int>(v[0]));
    const auto origin = mesh.GetVertPos(part);
    volumes[part] +=
      linalg::dot(mesh.GetVertPos(v[0]) - origin,
                  linalg::cross(mesh.GetVertPos(v[1]) - origin, mesh.GetVertPos(v[2]) - origin)) /
      6;
  }
  for (size_t run = 0; run + 1 < mesh.runIndex.size(); run++) {
    if (std::find(ids.begin(), ids.end(), mesh.runOriginalID[run]) == ids.end()) continue;
    for (size_t t = mesh.runIndex[run] / 3; t < mesh.runIndex[run + 1] / 3; t++) {
      has_id.insert(find(static_cast<int>(mesh.triVerts[3 * t])));
    }
  }
  double largest = 0;
  for (const auto& item : volumes) largest = std::max(largest, std::abs(item.second));
  std::set<int> unwanted;
  for (const auto& item : volumes) {
    if (isUnwanted(item.second, largest, has_id.count(item.first) > 0)) unwanted.insert(item.first);
  }
  if (unwanted.empty()) return mani;

  manifold::MeshGL64 result = mesh;
  result.triVerts.clear();
  result.faceID.clear();
  size_t run = 0;
  for (size_t t = 0; t < num_tri; t++) {
    while (run < mesh.runIndex.size() && mesh.runIndex[run] <= 3 * t) {
      result.runIndex[run++] = result.triVerts.size();
    }
    const auto v = mesh.GetTriVerts(t);
    if (unwanted.count(find(static_cast<int>(v[0]))) > 0) continue;
    for (const int i : {0, 1, 2}) result.triVerts.push_back(v[i]);
    if (!mesh.faceID.empty()) result.faceID.push_back(mesh.faceID[t]);
  }
  while (run < mesh.runIndex.size()) result.runIndex[run++] = result.triVerts.size();
  if (result.triVerts.empty()) return {};
  const manifold::Manifold cleaned(result);
  return cleaned.Status() == manifold::Manifold::Error::NoError ? cleaned : mani;
}

/*! Number of edges which are shared by more than two triangles, when only looking at their position. */
int numPinchedEdges(const manifold::Manifold& mani)
{
  const auto mesh = mani.GetMeshGL64();
  using Position = std::array<double, 3>;
  std::map<Position, int> index_of;
  std::vector<int> index(mesh.NumVert());
  for (size_t i = 0; i < index.size(); i++) {
    const auto p = mesh.GetVertPos(i);
    index[i] = index_of.insert({{p.x, p.y, p.z}, static_cast<int>(index_of.size())}).first->second;
  }
  std::vector<std::pair<int, int>> edges;
  for (size_t t = 0; t < mesh.NumTri(); t++) {
    const auto v = mesh.GetTriVerts(t);
    // Each edge is used once in each direction
    for (const int k : {0, 1, 2}) edges.emplace_back(index[v[k]], index[v[(k + 1) % 3]]);
  }
  std::sort(edges.begin(), edges.end());
  int result = 0;
  for (size_t i = 1; i < edges.size(); i++) result += edges[i] == edges[i - 1];
  return result;
}

/*!
   Merges all pieces of a path. When many thin pieces share their faces, this can leave tiny voids and
   flat specks. If these are just below the surface, the result has edges shared by four triangles, which
   isn't watertight after export. The pieces never enclose a real void, so only keep the solid parts.
   Gaps which aren't closed can remain. Where these appear depends on the order of merging, so if there
   are any, also try merging the pieces of each segment first.
 */
manifold::Manifold mergePieces(const std::vector<manifold::Manifold>& pieces,
                               const std::vector<int>& groups)
{
  const auto merge = [](const std::vector<manifold::Manifold>& operands) {
    return removeParts(manifold::Manifold::BatchBoolean(operands, manifold::OpType::Add), {},
                       [](double volume, double largest, bool) { return volume < 1e-9 * largest; });
  };
  const auto result = merge(pieces);
  const int pinched = numPinchedEdges(result);
  if (pinched == 0) return result;

  std::map<int, std::vector<manifold::Manifold>> by_group;
  for (size_t i = 0; i < pieces.size(); i++) by_group[groups[i]].push_back(pieces[i]);
  std::vector<manifold::Manifold> merged;
  for (const auto& item : by_group) merged.push_back(merge(item.second));
  const auto alternative = merge(merged);
  return numPinchedEdges(alternative) < pinched ? alternative : result;
}

/*! Connects the profiles of all stations, giving one or more pieces which are added to the path. */
bool Builder::makeTube(Path& path, const std::vector<Station>& stations, bool closed,
                       std::array<bool, 2> extend) const
{
  if (stations.size() < 2) return false;
  const int size = static_cast<int>(stations[0].profile.size());
  const int count = static_cast<int>(stations.size());
  std::vector<Vector3d> vertices;
  for (int s = 0; s < count; s++) {
    const Station& station = stations[s];
    const int end = s == 0 ? 0 : 1;
    if (closed || (s > 0 && s < count - 1) || !extend[end]) {
      vertices.insert(vertices.end(), station.profile.begin(), station.profile.end());
      continue;
    }
    const Vector3d direction = end ? station.tangent : Vector3d(-station.tangent);
    double limit = 0;
    for (const auto& p : station.profile) limit = std::max(limit, (p - station.edge).norm());
    // The contact points and everything along the sides are just past the surface, so measure close to
    // the contact points, and interpolate from there towards the edge
    std::vector<double> distances(size, 0);
    const int first_arc = CURVED_SIDE_SEGMENTS + 1, last_arc = first_arc + arc_segments;
    for (int i = first_arc; i <= last_arc; i++) {
      Vector3d p = station.profile[i];
      if (i == first_arc || i == last_arc) p += 1e-3 * (station.center - p);
      distances[i] = std::min(distanceToSurface(p, direction, path.convex), limit);
    }
    for (int i = 1; i <= CURVED_SIDE_SEGMENTS; i++) {
      const double t = static_cast<double>(i) / CURVED_SIDE_SEGMENTS;
      distances[i] = t * distances[first_arc];
      distances[size - i] = t * distances[last_arc];
    }
    for (int i = 0; i < size; i++) {
      vertices.push_back(station.profile[i] + direction * (distances[i] + MARGIN * std::min(limit, r)));
    }
  }

  // Close to corners, parts of the profile can move backwards, or the profile can overlap itself. The
  // tube would then be inside out in places. Check that by dividing each segment into tetrahedra.
  const int num_segments = closed ? count : count - 1;
  std::vector<bool> folded(num_segments, false);
  bool any_folded = false;
  for (int s = 0; s < num_segments; s++) {
    const Vector3d *a = &vertices[static_cast<size_t>(s) * size];
    const Vector3d *b = &vertices[static_cast<size_t>((s + 1) % count) * size];
    std::vector<std::array<double, 3>> volumes(size, {0, 0, 0});
    double total = 0;
    double length = 0;
    const auto volume = [](const Vector3d& p, const Vector3d& q, const Vector3d& u, const Vector3d& v) {
      return (q - p).cross(u - p).dot(v - p) / 6;
    };
    for (int i = 1; i + 1 < size; i++) {
      volumes[i] = {volume(a[0], a[i], a[i + 1], b[i + 1]), volume(a[0], a[i], b[i + 1], b[i]),
                    volume(a[0], b[i], b[i + 1], b[0])};
      for (const double v : volumes[i]) total += v;
      length = std::max(length, (b[i] - a[i]).norm());
    }
    bool side_inverted = false;
    for (int i = 1; i + 1 < size; i++) {
      // The slices along the sides are thin, and can be slightly inverted because the margins depend on
      // the normal of the closest facet
      const bool is_side = i <= CURVED_SIDE_SEGMENTS || i >= size - 1 - CURVED_SIDE_SEGMENTS;
      const double tolerance = (is_side ? 0.2 * MARGIN : 1e-6) * r * r * length;
      for (const double v : volumes[i]) {
        if ((total < 0 ? -v : v) >= -tolerance) continue;
        if (is_side) side_inverted = true;
        else folded[s] = true;
      }
    }
    if (side_inverted && !folded[s]) {
      // This is fine if the surface merely curves towards the arc
      const Vector3d along = stations[(s + 1) % count].tangent + stations[s].tangent;
      for (int i = 0; i < size; i++) {
        if ((b[i] - a[i]).dot(along) < -MARGIN * r) folded[s] = true;
      }
      folded[s] = folded[s] || !isSimplePolygon(a, size, stations[s].tangent) ||
                  !isSimplePolygon(b, size, stations[(s + 1) % count].tangent);
    }
    any_folded = any_folded || folded[s];
  }

  const auto addTube = [&](int start, int segments, bool ring) {
    std::vector<Vector3d> points;
    std::vector<std::array<int, 3>> triangles;
    const int rows = ring ? segments : segments + 1;
    for (int k = 0; k < rows; k++) {
      const auto first = vertices.begin() + static_cast<std::ptrdiff_t>((start + k) % count) * size;
      points.insert(points.end(), first, first + size);
    }
    for (int k = 0; k < segments; k++) {
      const int a = k * size, b = ((k + 1) % rows) * size;
      for (int i = 0; i < size; i++) {
        const int j = (i + 1) % size;
        triangles.push_back({a + i, a + j, b + j});
        triangles.push_back({a + i, b + j, b + i});
      }
    }
    if (!ring) {
      const int last = (rows - 1) * size;
      // Next to a segment which is divided into slices, the triangles must match those of the slices
      const auto triangulate = [&](int row, int neighbor) {
        const bool sliced = (closed || (neighbor >= 0 && neighbor < num_segments)) &&
                            folded[(neighbor + num_segments) % num_segments];
        return sliced ? fan(size)
                      : triangulateEnd(points.data() + row * size, size,
                                       stations[(start + row) % count].tangent);
      };
      for (const auto& t : triangulate(0, start - 1)) triangles.push_back({t[0], t[2], t[1]});
      for (const auto& t : triangulate(rows - 1, start + segments)) {
        triangles.push_back({last + t[0], last + t[1], last + t[2]});
      }
    }
    const auto piece = makeManifold(points, triangles);
    if (piece) {
      path.pieces.push_back(*piece);
      path.groups.push_back(path.groups.empty() ? 0 : path.groups.back() + 1);
    }
    return piece.has_value();
  };

  if (!any_folded) return addTube(0, num_segments, closed);

  for (int s = 0; s < num_segments;) {
    int end = s;
    while (end < num_segments && !folded[end]) end++;
    if (end > s) {
      if (!addTube(s, end - s, false)) return false;
      s = end;
      continue;
    }
    // Use the convex hull of each slice instead
    const int group = path.groups.empty() ? 0 : path.groups.back() + 1;
    const int a = s * size, b = ((s + 1) % count) * size;
    for (int i = 1; i + 1 < size; i++) {
      std::vector<manifold::vec3> points;
      for (const int k : {a, a + i, a + i + 1, b, b + i, b + i + 1}) {
        points.emplace_back(vertices[k][0], vertices[k][1], vertices[k][2]);
      }
      auto hull = manifold::Manifold::Hull(points);
      if (hull.IsEmpty()) continue;
      path.pieces.push_back(std::move(hull));
      path.groups.push_back(group);
    }
    s++;
  }
  return true;
}

bool Builder::buildPath(Path& path) const
{
  const double sign = path.convex ? 1 : -1;
  const auto& nodes = path.nodes;
  path.clear.clear();
  if (nodes.size() < 2) return false;
  const int num_edges = static_cast<int>(nodes.size()) - 1;
  const bool closed = path.chain.closed;

  // Stations before and after each node. These are different where the chain has an inwards corner.
  struct NodeStations {
    std::vector<Station> stations;
    bool split = false;
  };
  std::vector<NodeStations> at_node(nodes.size());
  // The sphere rolls around a bend in the chain
  const auto rollAround = [&](const Node& item, const Station& before, const Station& after,
                              std::vector<Station>& stations) {
    const double turn = angleBetween(before.tangent, after.tangent);
    const int steps = std::max(1, node.discretizer.getCircularSegmentCount(r, turn).value_or(1));
    const auto roll = [&](bool between_centers) {
      stations.clear();
      const Vector3d path = after.center - before.center;
      for (int k = 0; k <= steps; k++) {
        const double t = static_cast<double>(k) / steps;
        std::optional<std::array<Vector3d, 2>> move;
        if (between_centers) {
          move = {Vector3d(before.center + path * (1 - std::cos(t * M_PI)) / 2), path.normalized()};
        }
        const Vector3d tangent = slerp(before.tangent, after.tangent, t).normalized();
        const auto station =
          makeStation(item.position, tangent, item.left, item.right, sign, true, move);
        if (!station) return false;
        stations.push_back(*station);
      }
      return true;
    };
    // Turning the plane across the chain gives evenly spaced stations. However, if the contacts are much
    // further away on one side of the corner than on the other, the plane can miss the sphere's path.
    return roll(false) || roll(true);
  };
  for (int i = 0; i <= num_edges; i++) {
    const Node& item = nodes[i];
    auto& result = at_node[i];
    if (item.fixed) {
      result.stations.push_back(*item.fixed);
      if (item.fixed_at_bend) {
        // The sphere still has to roll around the rest of the bend
        const bool at_end = i == num_edges;
        const auto& seed = at_end ? item.in_seed : item.out_seed;
        const auto straight =
          makeStation(item.position, at_end ? item.in : item.out, {seed[0]}, {seed[1]}, sign, false);
        std::vector<Station> rolling;
        if (straight && (at_end ? rollAround(item, *straight, *item.fixed, rolling)
                                : rollAround(item, *item.fixed, *straight, rolling))) {
          // The corner's own profile has to stay as it is
          (at_end ? rolling.back() : rolling.front()) = *item.fixed;
          for (const auto& station : rolling) path.clear.push_back(station.center);
          result.stations = std::move(rolling);
        }
      }
      continue;
    }
    if (closed && i == num_edges) {
      result = at_node[0];
      continue;
    }
    const double turn = angleBetween(item.in, item.out);
    if (turn <= SMOOTH_ANGLE) {
      const auto station = makeStation(item.position, (item.in + item.out).normalized(), item.left,
                                       item.right, sign, false);
      if (!station) return false;
      result.stations.push_back(*station);
      continue;
    }

    if (turn > 175) return false;
    const auto before =
      makeStation(item.position, item.in, {item.in_seed[0]}, {item.in_seed[1]}, sign, false);
    const auto after =
      makeStation(item.position, item.out, {item.out_seed[0]}, {item.out_seed[1]}, sign, false);
    if (!before || !after) return false;
    if ((after->center - before->center).dot(item.in + item.out) <= 0) {
      result.stations = {*before, *after};
      result.split = true;
      continue;
    }
    if (!rollAround(item, *before, *after, result.stations)) return false;
  }

  // Connect them
  int first = 0;
  bool ring = closed;
  if (closed) {
    for (int i = 0; i < num_edges; i++) {
      if (at_node[i].split) {
        first = i;
        ring = false;
        break;
      }
    }
  }
  // Let the tube continue a bit inside of a corner, just below its surface. Two pieces which only touch
  // each other could end up with tiny gaps in between.
  const auto insideCorner = [&](const Station& station, int vertex, double direction) {
    const double available = (mesh.vertices[vertex] - station.edge).norm();
    Station result = station;
    // If the sphere rests past the end of the chain, all of the corner is on the other side of it
    const double distance = available > 0 ? std::min(0.02 * r, available / 4) : 0.02 * r;
    const Vector3d move = direction * distance * station.tangent;
    result.edge += move;
    result.center += move;
    for (auto& p : result.profile) {
      // Next to a curved surface, the contact doesn't move in the same direction as the edge. Nothing
      // may get closer to the center, since it would then stick out of the surface.
      const Vector3d outward = (p - station.center).normalized();
      p += move - std::min(move.dot(outward), 0.0) * outward + MARGIN / 2 * (p - station.center);
    }
    return result;
  };
  // Where a chain just ends at the edge of some other face, let the fillet end flush with that face
  const auto alignEnd = [&](Station& station, int vertex, const Edge& edge) {
    std::optional<Vector3d> normal;
    for (size_t t = 0; t < mesh.triangles.size(); t++) {
      const auto& v = mesh.triangles[t];
      if (std::find(v.begin(), v.end(), vertex) == v.end()) continue;
      const Vector3d& n = mesh.normals[t];
      const double max_cos = std::cos(SMOOTH_ANGLE * M_PI / 180.0);
      if (n.dot(mesh.normals[edge.left]) > max_cos || n.dot(mesh.normals[edge.right]) > max_cos)
        continue;
      if (normal && normal->dot(n) < 1 - 1e-9) return;  // More than one face
      normal = n;
    }
    if (!normal || std::abs(normal->dot(station.tangent)) < 0.5) return;
    for (auto& p : station.profile) {
      p -= station.tangent * ((p - station.edge).dot(*normal) / station.tangent.dot(*normal));
    }
  };
  std::vector<Station> tube;
  if (at_node[first].split) tube.push_back(at_node[first].stations[1]);
  else tube = at_node[first].stations;
  if (path.has_corner[0]) {
    tube.insert(tube.begin(), insideCorner(tube.front(), path.chain.edges.front().from, -1));
  }
  bool extend_start = false;
  if (!closed) {
    extend_start =
      !path.has_corner[0] && continuesAfter(tube.front(), Vector3d(-tube.front().tangent), path.convex);
    if (!extend_start && !path.has_corner[0]) {
      alignEnd(tube.front(), path.chain.edges.front().from, path.chain.edges.front());
    }
  } else {
    extend_start = !ring;
  }

  for (int k = 0; k < num_edges; k++) {
    const int i = first + k;
    const int from = closed ? i % num_edges : i;
    const int to = closed ? (i + 1) % num_edges : i + 1;
    const auto& seed = nodes[from].fixed ? nodes[to].in_seed : nodes[from].out_seed;
    const Vector3d along = nodes[from].fixed ? nodes[to].in : nodes[from].out;
    const auto& next = at_node[to];

    // If the sphere has to go backwards, it doesn't fit
    if ((next.stations.front().center - tube.back().center).dot(along) < -1e-3 * r) return false;
    if (!addSubdivided(tube, next.stations.front(), {seed[0]}, {seed[1]}, sign, 0)) return false;

    const bool last = k == num_edges - 1;
    if (next.split) {
      if (!makeTube(path, tube, false, {extend_start, true})) return false;
      tube = {next.stations[1]};
      extend_start = true;
    } else if (last && ring) {
      tube.pop_back();  // Same as the first
      if (!makeTube(path, tube, true, {false, false})) return false;
    } else {
      tube.insert(tube.end(), next.stations.begin() + 1, next.stations.end());
      if (last) {
        if (path.has_corner[1]) {
          tube.push_back(insideCorner(tube.back(), path.chain.edges.back().to, 1));
        }
        const bool extend_end =
          !path.has_corner[1] && continuesAfter(tube.back(), tube.back().tangent, path.convex);
        if (!extend_end && !path.has_corner[1]) {
          alignEnd(tube.back(), path.chain.edges.back().to, path.chain.edges.back());
        }
        if (!makeTube(path, tube, false, {extend_start, extend_end})) return false;
      }
    }
  }
  return true;
}

/*!
   If the sphere moves sideways while rolling around a bend, its surface can fold over itself, and the
   pieces then get in the way of the sphere. Cut away whatever is inside of it.
 */
manifold::Manifold Builder::clearSpheres(const manifold::Manifold& pieces, bool convex)
{
  if (node.chamfer) return pieces;
  std::vector<manifold::Manifold> operands = {pieces};
  for (auto& path : paths) {
    if (path.convex != convex || path.pieces.empty() || path.clear.empty()) continue;
    // Using one original for each path, so that they all have the same ID
    const auto sphere =
      manifold::Manifold::Sphere((1 - CLEARANCE) * r, std::min(8 * arc_segments, MAX_CLEAR_SEGMENTS));
    path.ids.push_back(sphere.OriginalID());
    for (const auto& c : path.clear) operands.push_back(sphere.Translate({c[0], c[1], c[2]}));
  }
  if (operands.size() == 1) return pieces;
  return manifold::Manifold::BatchBoolean(operands, manifold::OpType::Subtract);
}

/*!
   Removes tiny disconnected parts which were cut loose by a fillet, or are the result of rounding
   errors. Parts without any fillet surface are always kept.
 */
manifold::Manifold removeDust(const manifold::Manifold& mani, const std::vector<uint32_t>& fillet_ids,
                              double min_volume)
{
  return removeParts(mani, fillet_ids, [&](double volume, double largest, bool has_fillet) {
    // With a large radius on a shallow edge, the limit can exceed the volume of the whole object
    return has_fillet && std::abs(volume) < std::min(min_volume, 1e-3 * largest);
  });
}

/*! Whether the pieces of a path are part of the requested output. */
bool Builder::isNeeded(const Path& path) const
{
  switch (node.output) {
  case FilletNode::Output::ADD:    return !path.convex;
  case FilletNode::Output::REMOVE: return path.convex;
  default:                         return true;
  }
}

/*!
   Calls the function for all needed paths, in parallel if possible, while progress goes between the
   given fractions. Progress is only reported from the calling thread, which always does a part of the
   work. It can throw an exception to cancel.
 */
template <class Function>
void Builder::forEachPath(double from, double to, const Function& function)
{
  const auto caller = std::this_thread::get_id();
  std::atomic<size_t> done{0};
  const auto process = [&](size_t i) {
    if (isNeeded(paths[i])) function(paths[i]);
    const size_t count = ++done;
    if (std::this_thread::get_id() == caller) progress(from + (to - from) * count / paths.size());
  };
#if ENABLE_TBB
  if (!getenv("OPENSCAD_NO_PARALLEL")) {
    tbb::parallel_for(static_cast<size_t>(0), paths.size(), process);
    return;
  }
#endif
  for (size_t i = 0; i < paths.size(); i++) process(i);
}

Result Builder::build()
{
  Result result;
  const bool convex = node.edges != FilletNode::Edges::CONCAVE;
  const bool concave = node.edges != FilletNode::Edges::CONVEX;
  double max_angle = 0;
  for (const auto& chain : findChains(mesh)) {
    if (chain.maxAngle() <= node.angle) continue;
    for (auto& part : splitChain(chain, convex, concave)) {
      Path path;
      path.convex = part.edges[0].angle > 0;
      max_angle = std::max(max_angle, part.maxAngle());
      path.chain = std::move(part);
      paths.push_back(std::move(path));
    }
  }
  result.chains = static_cast<int>(paths.size());
  if (!node.chamfer) {
    arc_segments = std::max(2, node.discretizer.getCircularSegmentCount(r, max_angle).value_or(2));
  }

  // Find corners where three objects meet
  std::map<int, std::vector<std::pair<int, int>>> ends;
  for (size_t i = 0; i < paths.size(); i++) {
    makeNodes(paths[i]);
    if (paths[i].chain.closed) continue;
    ends[paths[i].chain.edges.front().from].emplace_back(static_cast<int>(i), 0);
    ends[paths[i].chain.edges.back().to].emplace_back(static_cast<int>(i), 1);
  }
  std::vector<Corner> corners;
  for (const auto& item : ends) {
    if (item.second.size() != 3) continue;
    std::set<std::pair<int, int>> pairs;
    bool same_kind = true;
    bool valid = true;
    for (const auto& end : item.second) {
      const Path& path = paths[end.first];
      pairs.insert({path.chain.leftLabel, path.chain.rightLabel});
      same_kind = same_kind && path.convex == paths[item.second[0].first].convex;
      valid = valid && path.nodes.size() >= 2;
    }
    if (pairs.size() != 3 || !same_kind || !valid) continue;
    Corner corner{{item.second[0], item.second[1], item.second[2]}, {}};
    if (makeCorner(corner, item.first)) corners.push_back(std::move(corner));
  }

  forEachPath(0, 0.4, [&](Path& path) { path.failed = !buildPath(path); });
  for (auto& path : paths) {
    if (path.failed) {
      path.pieces.clear();
      const Vector3d& p = mesh.vertices[path.chain.edges[path.chain.edges.size() / 2].from];
      std::ostringstream stream;
      stream << "A sphere with r=" << r << " doesn't fit along the edge near [" << p[0] << ", " << p[1]
             << ", " << p[2] << "], not filleting it";
      result.warnings.push_back(stream.str());
    }
  }
  for (const auto& corner : corners) {
    // A corner is only useful if all edges leading there worked
    if (std::any_of(corner.ends.begin(), corner.ends.end(), [&](const auto& end) {
          return paths[end.first].failed || !isNeeded(paths[end.first]);
        })) {
      continue;
    }
    auto& path = paths[corner.ends[0].first];
    for (const auto& piece : corner.pieces) {
      path.pieces.push_back(piece);
      path.groups.push_back(path.groups.empty() ? 0 : path.groups.back() + 1);
    }
  }

  // There can be thousands of tiny overlapping pieces. Merge those of each path first, since they're
  // close together. When given all pieces at once, Manifold combines unrelated ones into large meshes
  // spanning the whole object, which makes this many times slower.
  forEachPath(0.4, 0.8, [](Path& path) {
    if (path.pieces.empty()) return;
    for (const auto& piece : path.pieces) {
      const auto piece_ids = piece.GetMeshGL64().runOriginalID;
      path.ids.insert(path.ids.end(), piece_ids.begin(), piece_ids.end());
    }
    path.merged = mergePieces(path.pieces, path.groups);
  });

  std::vector<manifold::Manifold> added, removed;
  for (const auto& path : paths) {
    if (!path.pieces.empty()) (path.convex ? removed : added).push_back(path.merged);
  }
  const auto add = clearSpheres(manifold::Manifold::BatchBoolean(added, manifold::OpType::Add), false);
  const auto remove =
    clearSpheres(manifold::Manifold::BatchBoolean(removed, manifold::OpType::Add), true);

  std::vector<TrackedManifoldGeometry::Part> parts;
  std::vector<uint32_t> ids;
  for (const auto& path : paths) {
    if (path.pieces.empty()) continue;
    // The pieces keep their own IDs. Merging them using AsOriginal() would also simplify the mesh, which
    // leaves folds and gaps where a fillet is almost tangential to a surface.
    TrackedManifoldGeometry::Part part;
    const auto color = body.colors().find(mesh.originalIDs[path.chain.edges[0].left]);
    if (color != body.colors().end()) part.color = color->second;
    part.originalIDs = path.ids;
    ids.insert(ids.end(), part.originalIDs.begin(), part.originalIDs.end());
    parts.push_back(std::move(part));
  }

  const manifold::Manifold& original = body.getManifold();
  add.Status();
  remove.Status();
  progress(0.9);
  manifold::Manifold output;
  switch (node.output) {
  case FilletNode::Output::RESULT:
    output = original;
    if (!removed.empty()) output -= remove;
    if (!added.empty()) output += add;
    break;
  // These are meant to be combined with the object again. Trimming them exactly at its surface would
  // make that a boolean operation on almost coincident surfaces, and the result isn't watertight. So let
  // them keep their margins, which overlap the object, or stick out of it.
  case FilletNode::Output::ADD:    output = add; break;
  case FilletNode::Output::REMOVE: output = remove; break;
  case FilletNode::Output::BOTH:   output = (add - original) + (remove ^ original); break;
  }
  output.Status();
  progress(0.95);
  const double min_volume = (node.output == FilletNode::Output::RESULT ? 1e-2 : 1e-5) * r * r * r;
  result.geometry = body.withParts(removeDust(output, ids, min_volume), parts);
  return result;
}

}  // namespace

Result build(const TrackedManifoldGeometry& body, const FilletNode& node, const Progress& progress)
{
  return Builder(body, node, progress).build();
}

}  // namespace Fillet
