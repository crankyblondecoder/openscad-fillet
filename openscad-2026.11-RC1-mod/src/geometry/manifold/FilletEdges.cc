#include "geometry/manifold/FilletEdges.h"

#include <manifold/manifold.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

#include "geometry/linalg.h"
#include "geometry/manifold/TrackedManifoldGeometry.h"

namespace Fillet {

namespace {

uint64_t edgeKey(int from, int to)
{
  return (static_cast<uint64_t>(static_cast<uint32_t>(from)) << 32) | static_cast<uint32_t>(to);
}

Vector3d edgeDirection(const Mesh& mesh, const Edge& edge)
{
  return (mesh.vertices[edge.to] - mesh.vertices[edge.from]).normalized();
}

// 0: flat, 1: convex, -1: concave
int edgeKind(const Edge& edge)
{
  if (std::abs(edge.angle) < FLAT_ANGLE) return 0;
  return edge.angle > 0 ? 1 : -1;
}

}  // namespace

Mesh::Mesh(const TrackedManifoldGeometry& geom, bool nearest)
{
  const auto mesh = geom.getManifold().GetMeshGL64();
  const size_t num_tri = mesh.NumTri();

  vertices.reserve(mesh.NumVert());
  for (size_t i = 0; i < mesh.NumVert(); i++) {
    const auto v = mesh.GetVertPos(i);
    vertices.emplace_back(v[0], v[1], v[2]);
  }

  triangles.reserve(num_tri);
  std::unordered_map<uint64_t, int> half_edges;
  half_edges.reserve(num_tri * 3);
  for (size_t t = 0; t < num_tri; t++) {
    const auto v = mesh.GetTriVerts(t);
    triangles.push_back({static_cast<int>(v[0]), static_cast<int>(v[1]), static_cast<int>(v[2])});
    for (int i = 0; i < 3; i++) {
      half_edges[edgeKey(triangles[t][i], triangles[t][(i + 1) % 3])] = static_cast<int>(t);
    }
  }
  neighbours.resize(num_tri);
  for (size_t t = 0; t < num_tri; t++) {
    for (int i = 0; i < 3; i++) {
      const auto it = half_edges.find(edgeKey(triangles[t][(i + 1) % 3], triangles[t][i]));
      neighbours[t][i] = it == half_edges.end() ? -1 : it->second;
    }
  }

  const auto& table = nearest ? geom.groups() : geom.objects();
  labels.resize(num_tri, -1);
  originalIDs.resize(num_tri, 0);
  // Booleans can leave slivers whose own normal is meaningless, so use the normal of the largest
  // triangle in the same plane of the same object.
  std::map<std::pair<size_t, uint64_t>, std::pair<double, Vector3d>> planes;
  std::vector<std::pair<size_t, uint64_t>> plane_of(num_tri);
  for (size_t run = 0; run < mesh.runOriginalID.size(); run++) {
    const uint32_t id = mesh.runOriginalID[run];
    const auto it = table.find(id);
    const int label = it == table.end() ? -1 : it->second;
    for (size_t t = mesh.runIndex[run] / 3; t < mesh.runIndex[run + 1] / 3; t++) {
      labels[t] = label;
      originalIDs[t] = id;
      const Vector3d& a = vertices[triangles[t][0]];
      const Vector3d n = (vertices[triangles[t][1]] - a).cross(vertices[triangles[t][2]] - a);
      const double area = n.norm();
      plane_of[t] = {run, mesh.faceID.empty() ? t : static_cast<uint64_t>(mesh.faceID[t])};
      const Vector3d unit = area > 0 ? Vector3d(n / area) : Vector3d(0, 0, 1);
      auto inserted = planes.insert({plane_of[t], {area, unit}});
      if (!inserted.second && area > inserted.first->second.first) inserted.first->second = {area, unit};
    }
  }
  normals.reserve(num_tri);
  for (size_t t = 0; t < num_tri; t++) normals.push_back(planes[plane_of[t]].second);
}

void Mesh::absorbSteps(double width)
{
  const int num_tri = static_cast<int>(triangles.size());
  const double max_cos = std::cos(SMOOTH_ANGLE * M_PI / 180.0);
  absorbed.assign(num_tri, false);
  step_ends.assign(num_tri, {false, false, false});
  struct Border {
    int triangle, side;
    int other;  // Triangle on the other side
    double length;
  };
  struct Change {
    std::vector<int> face;
    std::vector<Vector3d> normals;
    int label;
    std::vector<Border> ends;
  };
  std::vector<Change> changes;
  // Normal on the other side of the closest border with the given label
  const auto closestNormal = [&](const std::vector<Border>& border, int t, int label) {
    const auto& v = triangles[t];
    const Vector3d center = (vertices[v[0]] + vertices[v[1]] + vertices[v[2]]) / 3;
    std::pair<double, double> best = {std::numeric_limits<double>::infinity(), 0};
    Vector3d normal = normals[t];
    for (const auto& item : border) {
      if (labels[item.other] != label) continue;
      const auto& w = triangles[item.triangle];
      const Vector3d& from = vertices[w[item.side]];
      const Vector3d along = vertices[w[(item.side + 1) % 3]] - from;
      const double squared = along.squaredNorm();
      const double position =
        squared > 0 ? std::clamp((center - from).dot(along) / squared, 0.0, 1.0) : 0.0;
      // With equal distances, use the longest edge
      const std::pair<double, double> candidate = {(from + along * position - center).norm(),
                                                   -item.length};
      if (candidate < best) {
        best = candidate;
        normal = normals[item.other];
      }
    }
    return normal;
  };
  std::vector<bool> seen(num_tri, false);
  for (int start = 0; start < num_tri; start++) {
    if (seen[start]) continue;
    seen[start] = true;
    std::vector<int> face = {start};
    std::vector<Border> border;
    double area = 0, perimeter = 0;
    for (size_t i = 0; i < face.size(); i++) {
      const int t = face[i];
      const auto& v = triangles[t];
      area += (vertices[v[1]] - vertices[v[0]]).cross(vertices[v[2]] - vertices[v[0]]).norm() / 2;
      for (int k = 0; k < 3; k++) {
        const int other = neighbours[t][k];
        if (other >= 0 && labels[other] == labels[t] && normals[t].dot(normals[other]) > max_cos) {
          if (!seen[other]) face.push_back(other);
          seen[other] = true;
          continue;
        }
        const double length = (vertices[v[(k + 1) % 3]] - vertices[v[k]]).norm();
        perimeter += length;
        if (other >= 0) border.push_back({t, k, other, length});
      }
    }
    if (border.empty() || 2 * area > width * perimeter) continue;

    // Where the edge of an object almost coincides with another surface, such as the rim of a cylinder
    // touching a sphere made of facets, slivers of the face behind that edge can stick out. These only
    // hide where the two surfaces really meet, so let them continue the other face of the same object.
    const auto continueOwnFace = [&]() {
      double own_length = 0;
      for (const auto& item : border) {
        if (labels[item.other] == labels[start]) own_length += item.length;
      }
      // One side along the same object, and the other along something else
      if (std::min(own_length, perimeter - own_length) < perimeter / 4) return;
      Change change;
      change.label = labels[start];
      for (const int t : face) change.normals.push_back(closestNormal(border, t, change.label));
      change.face = face;
      changes.push_back(std::move(change));
    };

    // A step can go around a curve, where each side consists of many short edges. So compare the total
    // length along each object, and let every triangle continue the surface which is closest to it.
    std::map<int, double> lengths;
    for (const auto& item : border) lengths[labels[item.other]] += item.length;
    const auto longest = std::max_element(
      lengths.begin(), lengths.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    // The ends of a step can touch anything
    if (longest->second <= width) {
      continueOwnFace();
      continue;
    }

    Change change;
    change.label = longest->first;
    std::map<int, Vector3d> normal_of;
    for (const int t : face) {
      const Vector3d normal = closestNormal(border, t, change.label);
      normal_of[t] = normal;
      change.normals.push_back(normal);
    }

    // It has to be smooth everywhere except at the ends
    double sharp_length = 0;
    bool sharp = false;
    for (const auto& item : border) {
      const bool bends = normals[item.other].dot(normal_of[item.triangle]) < max_cos;
      if (bends) {
        sharp_length += item.length;
        sharp = sharp || item.length > 2 * width;
      }
      if (item.length <= 2 * width && (bends || lengths[labels[item.other]] <= 2 * width)) {
        change.ends.push_back(item);
      }
    }
    if (sharp || sharp_length > std::max(4 * width, perimeter / 4)) {
      continueOwnFace();
      continue;
    }
    change.face = std::move(face);
    changes.push_back(std::move(change));
  }
  for (const auto& change : changes) {
    for (size_t i = 0; i < change.face.size(); i++) {
      const int t = change.face[i];
      labels[t] = change.label;
      normals[t] = change.normals[i];
      absorbed[t] = true;
    }
    for (const auto& end : change.ends) {
      step_ends[end.triangle][end.side] = true;
      for (int k = 0; k < 3; k++) {
        if (neighbours[end.other][k] == end.triangle) step_ends[end.other][k] = true;
      }
    }
  }
}

bool Mesh::isStepEnd(int triangle, int i) const
{
  return !step_ends.empty() && step_ends[triangle][i];
}

void Mesh::mergeSmoothLabels(double angle)
{
  struct Border {
    double max_angle = 0;
    double length = 0;
  };
  std::map<std::pair<int, int>, Border> borders;
  for (size_t t = 0; t < triangles.size(); t++) {
    for (int i = 0; i < 3; i++) {
      const int other = neighbours[t][i];
      if (other < 0 || labels[t] >= labels[other] || isStepEnd(static_cast<int>(t), i)) continue;
      Border& border = borders[{labels[t], labels[other]}];
      border.max_angle = std::max(border.max_angle, std::atan2(normals[t].cross(normals[other]).norm(),
                                                               normals[t].dot(normals[other])) *
                                                      180.0 / M_PI);
      border.length += (vertices[triangles[t][(i + 1) % 3]] - vertices[triangles[t][i]]).norm();
    }
  }
  std::map<int, std::set<int>> groups;  // By lowest label
  std::map<int, int> group_of;
  for (const int label : labels) {
    groups[label] = {label};
    group_of[label] = label;
  }
  const auto isSharp = [&](int a, int b) {
    const auto it = borders.find(std::minmax(a, b));
    return it != borders.end() && it->second.max_angle > angle;
  };
  // Merging one pair can prevent another. Those with the longest border belong together most.
  std::vector<std::pair<double, std::pair<int, int>>> pairs;
  for (const auto& item : borders) {
    if (item.second.max_angle <= angle) pairs.emplace_back(-item.second.length, item.first);
  }
  std::sort(pairs.begin(), pairs.end());
  for (const auto& item : pairs) {
    const int a = group_of[item.second.first], b = group_of[item.second.second];
    if (a == b) continue;
    // Edges inside of a group won't be filleted, so there can't be any sharp ones
    const bool sharp = std::any_of(groups[a].begin(), groups[a].end(), [&](int i) {
      return std::any_of(groups[b].begin(), groups[b].end(), [&](int j) { return isSharp(i, j); });
    });
    if (sharp) continue;
    const int low = std::min(a, b), high = std::max(a, b);
    for (const int label : groups[high]) {
      group_of[label] = low;
      groups[low].insert(label);
    }
    groups.erase(high);
  }
  for (int& label : labels) label = group_of[label];
}

double Chain::maxAngle() const
{
  double result = 0;
  for (const auto& edge : edges) result = std::max(result, std::abs(edge.angle));
  return result;
}

std::vector<Chain> findChains(const Mesh& mesh)
{
  std::map<std::pair<int, int>, std::vector<Edge>> edges_by_pair;
  for (size_t t = 0; t < mesh.triangles.size(); t++) {
    for (int i = 0; i < 3; i++) {
      const int other = mesh.neighbours[t][i];
      // Visit each edge once, from the triangle with the lowest label
      if (other < 0 || mesh.labels[t] >= mesh.labels[other]) continue;
      Edge edge{mesh.triangles[t][i], mesh.triangles[t][(i + 1) % 3], static_cast<int>(t), other, 0};
      const Vector3d& n1 = mesh.normals[t];
      const Vector3d& n2 = mesh.normals[other];
      edge.angle = std::atan2(n1.cross(n2).dot(edgeDirection(mesh, edge)), n1.dot(n2)) * 180.0 / M_PI;
      edge.step_end = mesh.isStepEnd(static_cast<int>(t), i);
      edges_by_pair[{mesh.labels[t], mesh.labels[other]}].push_back(edge);
    }
  }

  std::vector<Chain> chains;
  for (const auto& item : edges_by_pair) {
    const auto& edges = item.second;

    // Decide which edge follows which. If there's a choice, prefer the straightest continuation.
    std::map<int, std::pair<std::vector<int>, std::vector<int>>> vertices;  // incoming, outgoing
    for (size_t i = 0; i < edges.size(); i++) {
      vertices[edges[i].to].first.push_back(static_cast<int>(i));
      vertices[edges[i].from].second.push_back(static_cast<int>(i));
    }
    std::vector<int> next(edges.size(), -1), previous(edges.size(), -1);
    for (const auto& vertex : vertices) {
      std::vector<std::pair<double, std::pair<int, int>>> candidates;
      for (const int in : vertex.second.first) {
        for (const int out : vertex.second.second) {
          candidates.push_back(
            {-edgeDirection(mesh, edges[in]).dot(edgeDirection(mesh, edges[out])), {in, out}});
        }
      }
      std::sort(candidates.begin(), candidates.end());
      for (const auto& candidate : candidates) {
        const auto [in, out] = candidate.second;
        if (next[in] >= 0 || previous[out] >= 0) continue;
        next[in] = out;
        previous[out] = in;
      }
    }

    std::vector<bool> used(edges.size(), false);
    const auto follow = [&](int start) {
      Chain chain;
      chain.leftLabel = item.first.first;
      chain.rightLabel = item.first.second;
      int i = start;
      while (i >= 0 && !used[i]) {
        used[i] = true;
        chain.edges.push_back(edges[i]);
        i = next[i];
      }
      chain.closed = i == start;
      auto& list = chain.edges;
      const auto first =
        std::find_if(list.begin(), list.end(), [](const Edge& edge) { return !edge.step_end; });
      // Without any real edges, there's nothing to fillet
      const double angle = first == list.end() ? 0 : first->angle;
      std::for_each(list.begin(), first, [&](Edge& edge) { edge.angle = angle; });
      for (size_t k = 1; k < list.size(); k++) {
        if (list[k].step_end) list[k].angle = list[k - 1].angle;
      }
      chains.push_back(std::move(chain));
    };
    for (size_t i = 0; i < edges.size(); i++) {
      if (previous[i] < 0) follow(static_cast<int>(i));
    }
    for (size_t i = 0; i < edges.size(); i++) {
      if (!used[i]) follow(static_cast<int>(i));
    }
  }
  return chains;
}

std::vector<Chain> splitChain(const Chain& chain, bool convex, bool concave)
{
  const size_t n = chain.edges.size();
  if (n == 0) return {};
  const auto wanted = [&](int kind) { return (kind > 0 && convex) || (kind < 0 && concave); };

  // For closed chains, start at a transition so that no part spans the start
  size_t start = 0;
  if (chain.closed) {
    while (start < n && edgeKind(chain.edges[start]) == edgeKind(chain.edges[(start + n - 1) % n])) {
      start++;
    }
    if (start == n) {
      if (!wanted(edgeKind(chain.edges[0]))) return {};
      return {chain};
    }
  }

  std::vector<Chain> result;
  int current = 0;
  for (size_t i = 0; i < n; i++) {
    const Edge& edge = chain.edges[(start + i) % n];
    const int kind = edgeKind(edge);
    if (wanted(kind)) {
      if (kind != current) {
        result.emplace_back();
        result.back().leftLabel = chain.leftLabel;
        result.back().rightLabel = chain.rightLabel;
      }
      result.back().edges.push_back(edge);
    }
    current = kind;
  }
  return result;
}

}  // namespace Fillet
