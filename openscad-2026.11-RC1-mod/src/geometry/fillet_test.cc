#ifdef ENABLE_MANIFOLD

#include <algorithm>
#include <array>
#include <catch2/catch_all.hpp>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "glview/RenderSettings.h"
#include "core/BuiltinContext.h"
#include "core/Builtins.h"
#include "core/EvaluationSession.h"
#include "core/ScopeContext.h"
#include "core/SourceFile.h"
#include "core/Tree.h"
#include "core/node.h"
#include "geometry/GeometryCache.h"
#include "geometry/GeometryEvaluator.h"
#include "geometry/Geometry.h"
#include "geometry/linalg.h"
#include "geometry/manifold/FilletEdges.h"
#include "geometry/manifold/ManifoldGeometry.h"
#include "geometry/manifold/TrackedGeometryEvaluator.h"
#include "geometry/manifold/TrackedManifoldGeometry.h"
#include "geometry/manifold/manifoldutils.h"
#include "openscad.h"
#include "utils/printutils.h"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

/*! Evaluates scripts using the Manifold backend, starting with an empty cache. */
class Script
{
public:
  Script() : old_backend(RenderSettings::inst()->backend3D)
  {
    static const bool initialized = (Builtins::initialize(), true);
    (void)initialized;
    RenderSettings::inst()->backend3D = RenderBackend3D::ManifoldBackend;
    GeometryCache::instance()->clear();
    set_output_handler([](const Message& message,
                          void *self) { static_cast<Script *>(self)->messages += message.str() + "\n"; },
                       nullptr, this);
  }
  ~Script()
  {
    set_output_handler(nullptr, nullptr, nullptr);
    GeometryCache::instance()->clear();
    RenderSettings::inst()->backend3D = old_backend;
  }
  Script(const Script&) = delete;
  Script& operator=(const Script&) = delete;

  std::shared_ptr<const ManifoldGeometry> eval(const std::string& text)
  {
    return ManifoldUtils::createManifoldFromGeometry(
      evaluate(text, [](const Tree& tree, const AbstractNode& root) {
        return GeometryEvaluator(tree).evaluateGeometry(root, true);
      }));
  }

  double volume(const std::string& text)
  {
    const auto geom = eval(text);
    if (!geom) return 0;
    CHECK(geom->isValid());
    return geom->getManifold().Volume();
  }

  /*!
     The volume which fillet() adds to or removes from a shape. The pieces it returns for output="add"
     and "remove" are larger, since they overlap the shape or stick out of it.
   */
  double added(const std::string& arguments, const std::string& shape)
  {
    return volume("difference(){fillet(" + arguments + ",output=\"add\")" + shape + "union()" + shape +
                  "}");
  }
  double removed(const std::string& arguments, const std::string& shape)
  {
    return volume("intersection(){fillet(" + arguments + ",output=\"remove\")" + shape + "union()" +
                  shape + "}");
  }

  std::shared_ptr<const TrackedManifoldGeometry> track(const std::string& text)
  {
    return std::dynamic_pointer_cast<const TrackedManifoldGeometry>(
      evaluate(text, [](const Tree& tree, const AbstractNode& root) {
        return TrackedGeometryEvaluator(tree).evaluateGeometry(root, true);
      }));
  }

  std::vector<Fillet::Chain> chains(const std::string& text, bool nearest = false)
  {
    const auto geom = track(text);
    REQUIRE(geom);
    return Fillet::findChains(Fillet::Mesh(*geom, nearest));
  }

  std::string messages;

private:
  template <typename Function>
  std::shared_ptr<const Geometry> evaluate(const std::string& text, Function function)
  {
    messages.clear();
    resetSuppressedMessages();
    SourceFile *parsed = nullptr;
    REQUIRE(parse(parsed, text, "", "", false));
    const std::unique_ptr<SourceFile> file(parsed);
    EvaluationSession session{""};
    const ContextHandle<BuiltinContext> context{Context::create<BuiltinContext>(&session)};
    std::shared_ptr<const FileContext> file_context;
    const std::shared_ptr<const AbstractNode> root = file->instantiate(*context, &file_context);
    REQUIRE(root);
    const Tree tree(root, "");
    return function(tree, *root);
  }

  RenderBackend3D old_backend;
};

std::set<Color4f> colorsOf(const TrackedManifoldGeometry& geom)
{
  std::set<Color4f> result;
  for (const auto& item : geom.colors()) result.insert(item.second);
  return result;
}

int numGroups(const TrackedManifoldGeometry& geom)
{
  std::set<int> groups;
  for (const auto& item : geom.groups()) groups.insert(item.second);
  return static_cast<int>(groups.size());
}

int numObjects(const TrackedManifoldGeometry& geom)
{
  std::set<int> objects;
  for (const auto& item : geom.objects()) objects.insert(item.second);
  return static_cast<int>(objects.size());
}

/*! Counts the edges where the surface folds back onto itself, which is a sign of pieces not joining up.
   Triangles without any height are ignored, since the direction they face is only rounding noise. So are
   triangles which aren't higher than min_height.
 */
int numFolds(const manifold::Manifold& mani, double min_height = 0)
{
  const auto mesh = mani.GetMeshGL64();
  const auto position = [&](size_t tri, int corner) {
    const auto p = mesh.GetVertPos(mesh.triVerts[3 * tri + corner % 3]);
    return Vector3d(p.x, p.y, p.z);
  };
  // Vertices are duplicated between objects, so identify them by position
  std::map<std::pair<std::array<double, 3>, std::array<double, 3>>, std::vector<Vector3d>> normals;
  for (size_t t = 0; t < mesh.NumTri(); t++) {
    const Vector3d ab = position(t, 1) - position(t, 0), ac = position(t, 2) - position(t, 0);
    const Vector3d cross = ab.cross(ac);
    const double longest = std::max({ab.norm(), ac.norm(), (ac - ab).norm()});
    if (cross.norm() <= std::max(1e-6, min_height) * longest) continue;
    const Vector3d normal = cross.normalized();
    for (int k = 0; k < 3; k++) {
      const Vector3d a = position(t, k), b = position(t, k + 1);
      const std::array<double, 3> from{a[0], a[1], a[2]}, to{b[0], b[1], b[2]};
      normals[{std::min(from, to), std::max(from, to)}].push_back(normal);
    }
  }
  return static_cast<int>(std::count_if(normals.begin(), normals.end(), [](const auto& item) {
    return item.second.size() == 2 && item.second[0].dot(item.second[1]) < -0.98;
  }));
}

/*!
   Number of edges which aren't shared by exactly two triangles, when only looking at their position.
   That's all there is in an STL file, so with any of these it isn't watertight.
 */
int numBadEdges(const manifold::Manifold& mani)
{
  const auto mesh = mani.GetMeshGL64();
  using Position = std::array<double, 3>;
  std::map<std::pair<Position, Position>, int> count;
  const auto position = [&](size_t tri, int corner) {
    const auto p = mesh.GetVertPos(mesh.triVerts[3 * tri + corner % 3]);
    return Position{p.x, p.y, p.z};
  };
  for (size_t t = 0; t < mesh.NumTri(); t++) {
    for (int k = 0; k < 3; k++) {
      const auto a = position(t, k), b = position(t, k + 1);
      count[{std::min(a, b), std::max(a, b)}]++;
    }
  }
  return static_cast<int>(
    std::count_if(count.begin(), count.end(), [](const auto& item) { return item.second != 2; }));
}

const std::string L_SHAPE = "{cube([20,20,5]);cube([5,20,20]);}";
const std::string TWO_CUBES = "{cube(5);translate([3,1,1])cube(5);}";

}  // namespace

TEST_CASE("fillet identity survives colors", "[geometry][fillet]")
{
  Script script;
  SECTION("A color outside a difference keeps both objects")
  {
    const auto geom =
      script.track("color(\"red\")difference(){cube(10,center=true);cylinder(r=2,h=20,center=true);}");
    REQUIRE(geom);
    CHECK(numObjects(*geom) == 2);
    CHECK(colorsOf(*geom).size() == 1);
  }
  SECTION("Copies of the same object are different objects")
  {
    const auto geom = script.track(
      "module h()hull(){cube(5);translate([0,0,8])cube(5);}"
      "color(\"red\")h();translate([3,1,1])color(\"blue\")h();");
    REQUIRE(geom);
    CHECK(numObjects(*geom) == 2);
    CHECK(colorsOf(*geom).size() == 2);
  }
  SECTION("Hull makes a multicolored shape one object")
  {
    const auto geom = script.track(
      "union(){hull(){color(\"red\")cube(5);color(\"blue\")translate([9,0,0])cube(5);}"
      "translate([2,2,2])cube(5);}");
    REQUIRE(geom);
    CHECK(numObjects(*geom) == 2);
  }
}

TEST_CASE("fillet is isolated from ordinary evaluation", "[geometry][fillet]")
{
  // The same subtree is used both inside and outside fillet()
  const std::string shape = "module s()color(\"red\")union()" + L_SHAPE;
  const std::string plain = "translate([50,0,0])s();";
  const std::string filleted = "fillet(r=2)s();";
  Script script;
  const double expected = script.volume(shape + plain) + script.volume(shape + filleted);
  GeometryCache::instance()->clear();
  CHECK_THAT(script.volume(shape + plain + filleted), WithinRel(expected, 1e-9));
  GeometryCache::instance()->clear();
  CHECK_THAT(script.volume(shape + filleted + plain), WithinRel(expected, 1e-9));
  // Everything cached
  CHECK_THAT(script.volume(shape + filleted + plain), WithinRel(expected, 1e-9));

  const auto geom = script.eval(shape + filleted);
  REQUIRE(geom);
  CHECK_FALSE(std::dynamic_pointer_cast<const TrackedManifoldGeometry>(geom));
}

TEST_CASE("fillet edge chains", "[geometry][fillet]")
{
  Script script;
  SECTION("Through hole")
  {
    const auto chains =
      script.chains("difference(){cube(10,center=true);cylinder(r=2,h=20,center=true,$fn=32);}");
    REQUIRE(chains.size() == 2);
    for (const auto& chain : chains) {
      CHECK(chain.closed);
      CHECK(chain.edges.size() == 32);
      CHECK_THAT(chain.maxAngle(), WithinAbs(90, 1e-6));
    }
  }
  SECTION("Flush cubes only have flat edges")
  {
    for (const auto& chain : script.chains("cube(5);translate([5,0,0])cube(5);")) {
      CHECK(chain.maxAngle() < Fillet::FLAT_ANGLE);
    }
  }
  SECTION("A chain includes its flat part")
  {
    // The top of the cylinder is level with the top of the cube
    const auto chains = script.chains(
      "translate([-10,-10,-5])cube([20,20,5]);translate([0,10,-5])cylinder(r=4,h=5,$fn=32);");
    REQUIRE(chains.size() == 1);
    CHECK(chains[0].closed);
    double smallest = 180;
    for (const auto& edge : chains[0].edges) smallest = std::min(smallest, std::abs(edge.angle));
    CHECK(smallest < Fillet::FLAT_ANGLE);
    CHECK(chains[0].maxAngle() > 30);

    double flattest = 180;
    for (const auto& part : Fillet::splitChain(chains[0], true, true)) {
      for (const auto& edge : part.edges) flattest = std::min(flattest, std::abs(edge.angle));
    }
    CHECK(flattest >= Fillet::FLAT_ANGLE);
  }
}

TEST_CASE("fillet nearest grouping", "[geometry][fillet]")
{
  const std::string inner = "union()" + TWO_CUBES;
  const auto& [name, code, groups] = GENERATE_REF(table<std::string, std::string, int>({
    {"siblings", TWO_CUBES, 2},
    {"one child", inner, 2},
    {"translate", "translate([1,2,3])" + inner, 2},
    {"color", "color(\"red\")" + inner, 2},
    {"module", "module m()" + inner + "m();", 2},
    {"empty sibling", "union(){}" + inner, 2},
    {"for", "for(i=[0:2])translate([3*i,i,i])cube(5);", 3},
    {"nested", inner + "translate([-3,-1,-1])cube(5);", 2},
    {"hull", "hull()" + TWO_CUBES, 1},
  }));
  INFO(name);
  Script script;
  const auto geom = script.track(code);
  REQUIRE(geom);
  CHECK(numGroups(*geom) == groups);
}

TEST_CASE("fillet nearest ignores edges inside a group", "[geometry][fillet]")
{
  const std::string code = "union()" + L_SHAPE + "translate([12,5,2])cube(8);";
  Script script;
  const double all = script.added("r=1,$fn=100", "{" + code + "}");
  const double nearest = script.added("r=1,between=\"nearest\",$fn=100", "{" + code + "}");
  CHECK(nearest > 0);
  // The difference is the inside corner of the L
  CHECK_THAT(all - nearest, WithinRel((1 - M_PI / 4) * 20, 0.02));
}

TEST_CASE("fillet volumes", "[geometry][fillet]")
{
  Script script;
  const double area = 4 * (1 - M_PI / 4);  // r = 2
  SECTION("Concave")
  {
    CHECK_THAT(script.added("r=2,$fn=100", L_SHAPE), WithinRel(area * 20, 5e-3));
    CHECK_THAT(script.added("r=2,chamfer=true", L_SHAPE), WithinRel(2.0 * 20, 1e-3));
  }
  SECTION("Convex")
  {
    // The rim of a square: Four edges with mitred corners, so each cross section stays a square
    const std::string shape = "difference(){cube(20);translate([-1,-1,10])cube(22);}";
    const double square = 20 * 20 * 2;
    CHECK_THAT(script.removed("r=2,chamfer=true", shape),
               WithinRel(square - (std::pow(20, 3) - std::pow(16, 3)) / 6, 1e-3));
    // With w(t) = 2 - sqrt(4 - t^2), this is the integral of 20^2 - (20 - 2w)^2 for t from 0 to 2
    const double w2 = 16 - 4 * M_PI - 8.0 / 3;
    CHECK_THAT(script.removed("r=2,$fn=100", shape), WithinRel(80 * area - 4 * w2, 5e-3));
  }
  SECTION("Around a hole")
  {
    // Pappus: the centroid of a chamfer's triangle is r/3 from the wall
    CHECK_THAT(script.removed("r=1,chamfer=true",
                              "difference(){translate([-10,-10,0])cube([20,20,5]);"
                              "translate([0,0,-1])cylinder(r=5,h=10,$fn=200);}"),
               WithinRel(2 * 0.5 * 2 * M_PI * (5 + 1.0 / 3), 5e-3));
  }
}

TEST_CASE("fillet edges and output", "[geometry][fillet]")
{
  // A post with a hole: concave around the post, convex around the hole
  const std::string shape =
    "difference(){union(){translate([-10,-10,0])cube([20,20,5]);cylinder(r=6,h=12,$fn=48);}"
    "translate([0,0,-1])cylinder(r=3,h=20,$fn=48);}";
  const std::string chamfer = GENERATE("false", "true");
  const auto fillet = [&](const std::string& edges, const std::string& output) {
    return "fillet(r=1,chamfer=" + chamfer + ",edges=\"" + edges + "\",output=\"" + output +
           "\",$fn=32)" + shape;
  };
  Script script;
  const double body = script.volume(shape);
  const std::string arguments = "r=1,chamfer=" + chamfer + ",$fn=32";
  const double added = script.added(arguments, shape);
  const double removed = script.removed(arguments, shape);
  CHECK(added > 1);
  CHECK(removed > 1);
  CHECK_THAT(script.volume(fillet("both", "result")), WithinAbs(body + added - removed, 1e-3));
  CHECK_THAT(script.volume(fillet("both", "both")), WithinAbs(added + removed, 1e-3));
  CHECK_THAT(script.added(arguments + ",edges=\"concave\"", shape), WithinAbs(added, 1e-6));
  CHECK_THAT(script.removed(arguments + ",edges=\"convex\"", shape), WithinAbs(removed, 1e-6));
  CHECK_THAT(script.volume(fillet("concave", "result")), WithinAbs(body + added, 1e-3));
  CHECK_THAT(script.volume(fillet("convex", "result")), WithinAbs(body - removed, 1e-3));

  CHECK(script.volume(fillet("convex", "add")) == 0);
  CHECK_THAT(script.messages, ContainsSubstring("always empty"));
  CHECK(script.volume(fillet("concave", "remove")) == 0);
  CHECK_THAT(script.messages, ContainsSubstring("always empty"));
}

TEST_CASE("fillet pieces can be combined with the shape", "[geometry][fillet]")
{
  // Curved surfaces in many directions, meeting each other at all kinds of angles
  const std::string base =
    "$fn=64;module shape(){difference(){union(){translate([-20,-15,0])cube([40,30,5]);"
    "cylinder(r1=9,r2=7,h=25);translate([0,-3,0])cube([18,6,15]);"
    "translate([0,0,12])rotate([60,0,20])cylinder(r=4,h=18);}"
    "translate([-13,0,-1])cylinder(r=4,h=8);}}";
  const std::string radius = GENERATE("1", "1.5", "2");
  CAPTURE(radius);
  Script script;
  const auto check = [&](const std::string& separate, const std::string& edges) {
    CAPTURE(edges);
    const auto combined = script.eval(base + separate);
    REQUIRE(combined);
    CHECK(script.messages.empty());
    CHECK(numBadEdges(combined->getManifold()) == 0);
    CHECK_THAT(script.volume(base + "fillet(r=" + radius + ",edges=\"" + edges + "\")shape();"),
               WithinRel(combined->getManifold().Volume(), 1e-6));
  };
  check("shape();fillet(r=" + radius + ",edges=\"concave\",output=\"add\")shape();", "concave");
  check("difference(){shape();fillet(r=" + radius + ",edges=\"convex\",output=\"remove\")shape();}",
        "convex");
}

TEST_CASE("fillet corners", "[geometry][fillet]")
{
  Script script;
  SECTION("Convex ball corners")
  {
    // All faces of the cube are made by different objects
    const std::string shape =
      "intersection(){cube([20,40,40],center=true);cube([40,20,40],center=true);"
      "cube([40,40,20],center=true);}";
    // A box rounded using a sphere, inscribed because of the tessellation
    const double core = 16 * 16 * 16 + 6 * 2 * 16 * 16;
    const double rounded = core + 12 * M_PI * 16 + 4.0 / 3 * M_PI * 8;
    CHECK_THAT(script.volume("fillet(r=2,$fn=64)" + shape), WithinRel(rounded, 1e-3));
    // Chamfered edges, with a triangle at each corner
    const double chamfered = core + 12 * 2.0 * 16 + 8 * 8.0 / 6;
    CHECK_THAT(script.volume("fillet(r=2,chamfer=true)" + shape), WithinRel(chamfered, 1e-3));
  }
  SECTION("Concave ball corner")
  {
    const std::string shape = "{cube([5,30,30]);cube([30,5,30]);cube([30,30,5]);}";
    // Three edges up to the resting sphere, and the corner of a cube outside of the sphere
    const double expected = 3 * 4 * (1 - M_PI / 4) * 23 + 8 * (1 - M_PI / 6);
    CHECK_THAT(script.added("r=2,$fn=64", shape), WithinRel(expected, 0.01));
  }
  SECTION("Mixed corner")
  {
    const std::string shape =
      "{cube([20,20,5]);translate([-5,-5,0])cube([15,15,15]);translate([5,5,0])cube([20,10,10]);}";
    const double body = script.volume("union()" + shape);
    const double added = script.added("r=1", shape);
    const double removed = script.removed("r=1", shape);
    CHECK(added > 0);
    CHECK_THAT(script.volume("fillet(r=1)" + shape), WithinAbs(body + added - removed, 0.05));
  }
}

TEST_CASE("fillet rolls around corners with very different angles", "[geometry][fillet]")
{
  // The sides of the bar meet the cylinder at a much flatter angle than its top and bottom
  const std::string width = GENERATE("1", "3", "4", "4.3");
  const std::string shape =
    "{cylinder(r=5,h=20,$fn=32);translate([0,-" + width + ",8])cube([12,2*" + width + ",5]);}";
  INFO(shape);
  Script script;
  const double body = script.volume("union()" + shape);
  const double added = script.added("r=1,$fn=32", shape);
  CHECK(script.messages.empty());
  CHECK(added > 0);
  CHECK_THAT(script.volume("fillet(r=1,$fn=32)" + shape), WithinAbs(body + added, 1e-3));
}

TEST_CASE("fillet pieces join up without gaps", "[geometry][fillet]")
{
  // A boss on a plate, with webs leading to it. There are ball corners beside each web.
  Script script;
  const std::string shape =
    "module web(x,y){hull(){cylinder(h=28,d=8);translate([x,y,0])cylinder(h=28,d=8);}}"
    "module part(){translate([-60,-50,0])cube([120,100,10]);cylinder(h=28,r=7);web(-45,-34);"
    "if(webs>1)web(45,-34);}";
  const std::string settings = GENERATE("$fa=1;$fs=.4;", "$fn=128;", "$fa=3;$fs=.4;", "$fn=48;");
  const std::string webs = GENERATE("webs=1;", "webs=2;");
  const std::string fillet =
    GENERATE("fillet(r=6)part();", "fillet(r=3)part();", "fillet(r=6,chamfer=true)part();");
  CAPTURE(settings, webs, fillet);
  const auto geom = script.eval(settings + webs + shape + fillet);
  REQUIRE(geom);
  CHECK(script.messages.empty());
  const auto& mani = geom->getManifold();
  CHECK(mani.Genus() == 0);
  CHECK(mani.Decompose().size() == 1);
  CHECK(numFolds(mani) == 0);
}

TEST_CASE("fillet mounting plate with bosses and webs", "[geometry][fillet]")
{
  // The plate that bolts an intake manifold to a cylinder head. Webs zigzag between three upper bosses
  // and two tapered lower ones, which start inside the plate and meet the webs at a slight angle.
  const std::string shape = R"(
    upper = [[-9, 45.75], [167.5, 45.75], [344, 45.75]];
    lower = [[76.5, 11.25], [258.5, 11.25]];

    module web(from, to) hull() for (p = [from, to]) translate(p) cylinder(h=28, d=8);

    module plate() {
      hull() {
        for (x = [7.5, 328.5], y = [7.5, 46.5]) translate([x, y]) cylinder(h=10, r=7.5);
        for (p = [upper[0], upper[2]]) translate(p) cylinder(h=10, r=9);
      }
      for (p = upper) translate(p) cylinder(h=28, r=7);
      for (p = lower) translate([p[0], p[1], 9]) cylinder(h=19, r1=7.9, r2=7);
      web(upper[0], lower[0]);
      web(upper[1], lower[0]);
      web(upper[1], lower[1]);
      web(upper[2], lower[1]);
    }

    module holes() {
      for (p = upper) translate([p[0], p[1], -0.1]) cylinder(h=28.2, r=4);
      for (p = lower) translate([p[0], p[1], -0.1]) {
        cylinder(h=9.1, r=4.9);
        translate([0, 0, 8.95]) cylinder(h=19.2, r1=4.9, r2=4);
      }
    }
  )";
  const std::string settings = GENERATE("$fa=1;$fs=.4;", "$fa=1;$fs=.2;");
  const std::string radius = GENERATE("3", "6");
  CAPTURE(settings, radius);
  const std::string fillet = "fillet(r=" + radius;
  Script script;

  const auto solid = script.eval(settings + shape + fillet + ")plate();");
  REQUIRE(solid);
  CHECK(script.messages.empty());
  CHECK(solid->getManifold().Genus() == 0);
  CHECK(solid->getManifold().Decompose().size() == 1);
  CHECK(numFolds(solid->getManifold()) == 0);

  const double body = script.volume(settings + shape + "plate();");
  const double added =
    script.volume(settings + shape + "difference(){" + fillet + ",output=\"add\")plate();plate();}");
  CHECK(added > 0);
  CHECK_THAT(solid->getManifold().Volume(), WithinAbs(body + added, 1e-2));

  // Adding only the fillets to the finished plate gives the same shape, which must be watertight as well
  const auto separate = script.eval(settings + shape + "difference(){plate();holes();}" + fillet +
                                    ",output=\"add\")plate();");
  REQUIRE(separate);
  CHECK(numBadEdges(separate->getManifold()) == 0);
  CHECK(separate->getManifold().Genus() == 5);

  // The holes run through the bosses, close to the fillets
  const auto drilled = script.eval(settings + shape + "difference(){" + fillet + ")plate();holes();}");
  REQUIRE(drilled);
  CHECK(script.messages.empty());
  CHECK(drilled->getManifold().Genus() == 5);
  CHECK(drilled->getManifold().Decompose().size() == 1);
  CHECK(numFolds(drilled->getManifold()) == 0);
}

TEST_CASE("fillet continues between smoothly connected objects", "[geometry][fillet]")
{
  // Posts with rounded corners, made from one or many objects. With a gap, there are tiny steps where
  // the flat sides end just before the round corners start.
  const std::string shape =
    "$fn=32;"
    "module corners()for(x=[2,12],y=[2,8])translate([x,y])children();"
    "module single()linear_extrude(12)hull()corners()circle(2);"
    "module many(gap){difference(){cube([14,10,12]);"
    "for(x=[-1,12+gap],y=[-1,8+gap])translate([x,y,-1])cube([3-gap,3-gap,14]);}"
    "corners()cylinder(r=2,h=12);}"
    "module plate()translate([-10,-10,0])cube([34,30,3]);";
  const std::string gap = GENERATE("0", "0.01");
  const std::string many = "{plate();many(" + gap + ");}";
  CAPTURE(gap);
  Script script;

  const double expected =
    script.volume(shape + "fillet(r=4,edges=\"concave\",output=\"add\"){plate();single();}");
  CHECK(expected > 0);
  CHECK_THAT(script.volume(shape + "fillet(r=4,edges=\"concave\",output=\"add\")" + many),
             WithinRel(expected, 1e-3));
  CHECK(script.messages.empty());

  const auto solid = script.eval(shape + "fillet(r=4,edges=\"concave\")" + many);
  REQUIRE(solid);
  CHECK(solid->getManifold().Genus() == 0);
  CHECK(numFolds(solid->getManifold()) == 0);
}

TEST_CASE("fillet ignores tiny steps around a curve", "[geometry][fillet]")
{
  // Two cones meeting at a shallow angle. The upper one starts slightly inside the lower one, and is a
  // little wider there, which leaves a narrow ledge all the way around.
  const std::string shape =
    "{cylinder(r1=30,r2=20,h=50,$fn=128);translate([0,0,49.99])cylinder(r1=20.01,r2=22,h=50,$fn=128);}";
  Script script;
  const double body = script.volume("union()" + shape);

  // The ledge itself is sharp, but doesn't count
  CHECK_THAT(script.volume("fillet(r=20)" + shape), WithinRel(body, 1e-9));
  CHECK_THAT(script.messages, ContainsSubstring("found no edges to fillet"));

  // Also when the edges of the facets are shorter than the largest step which is ignored
  for (const double r : {20, 200, 600}) {
    CAPTURE(r);
    const std::string args = "(angle=5,$fn=360,r=" + std::to_string(r);
    const auto solid = script.eval("fillet" + args + ")" + shape);
    CHECK(script.messages.empty());
    REQUIRE(solid);
    CHECK(solid->getManifold().Genus() == 0);
    CHECK(numFolds(solid->getManifold(), 1e-3) == 0);
    // The profile's area is r^2 * (tan(a/2) - a/2). It's further out than the edge for large radii.
    const double angle = std::atan(10.0 / 50) + std::atan(1.99 / 50);
    const double expected = r * r * (std::tan(angle / 2) - angle / 2) * 2 * M_PI * 20;
    const double added = script.added(args.substr(1), shape);
    CHECK_THAT(added, WithinRel(expected, 0.2));
    CHECK_THAT(solid->getManifold().Volume(), WithinRel(body + added, 1e-4));
  }
}

TEST_CASE("fillet ignores slivers of a face behind an edge", "[geometry][fillet]")
{
  // The rim of the cone is exactly on the sphere, so it sticks out of the facets in many places. There,
  // tiny parts of the cone's base are visible, which face away from the fillet.
  const std::string shape =
    "{sphere(r=42.6725);rotate([0,-30,0])translate([0,0,sqrt(42.6725^2-35^2)])"
    "cylinder(h=80,d1=70,d2=80);}";
  const std::string settings = "$fa=3;$fs=0.4;";
  Script script;

  const auto solid = script.eval(settings + "fillet(r=20,edges=\"concave\")" + shape);
  REQUIRE(solid);
  CHECK(script.messages.empty());
  CHECK(solid->getManifold().Genus() == 0);
  CHECK(numFolds(solid->getManifold(), 1e-3) == 0);

  // The same as with a cone starting well inside of the sphere
  const std::string deeper =
    "{sphere(r=42.6725);rotate([0,-30,0])translate([0,0,sqrt(42.6725^2-35^2)-8])"
    "cylinder(h=88,d1=69,d2=80);}";
  const double added =
    script.added("r=20,edges=\"concave\",$fa=3,$fs=0.4", "{$fa=3;$fs=0.4;union()" + shape + "}");
  const double expected =
    script.added("r=20,edges=\"concave\",$fa=3,$fs=0.4", "{$fa=3;$fs=0.4;union()" + deeper + "}");
  CHECK_THAT(added, WithinRel(expected, 0.02));
}

TEST_CASE("fillet rolls over an edge right next to a corner", "[geometry][fillet]")
{
  // The sphere touching the plate, wall and rib rests on the front edge of the plate. From there it
  // rolls down, and sideways since the rib has round corners.
  const std::string shape =
    "$fn=64;"
    "module parts(){cube([40,20,10]);translate([0,3.8,0])cube([40,10,30]);"
    "linear_extrude(30)hull(){for(x=[17,23])translate([x,-1])circle(2);translate([15,5])square([10,2]);}"
    "}"
    "module sphere_at(x)translate([x,-0.2,10+sqrt(16-0.04)])sphere(3.98);";
  Script script;

  const auto solid = script.eval(shape + "fillet(r=4,edges=\"concave\")parts();");
  REQUIRE(solid);
  CHECK(script.messages.empty());
  CHECK(solid->getManifold().Genus() == 0);
  // Cutting the pieces along the sphere leaves slivers of about 0.001
  CHECK(numFolds(solid->getManifold(), 0.002) == 0);

  const double x = GENERATE(11, 29);
  CHECK_THAT(script.volume(shape + "intersection(){fillet(r=4,edges=\"concave\")parts();sphere_at(" +
                           std::to_string(x) + ");}"),
             WithinAbs(0, 1e-6));
}

TEST_CASE("fillet vanishes where an object touches the edge of a plate", "[geometry][fillet]")
{
  // The base of the cone touches the front and back edges of the plate in a single point each
  const int segments = GENERATE(32, 48, 360);
  CAPTURE(segments);
  const std::string shape =
    "{translate([-30,-20,0])cube([60,40,5]);translate([0,0,5])cylinder(r1=20,r2=0,h=20);}";
  const std::string args = "r=4,edges=\"concave\",$fn=" + std::to_string(segments);
  Script script;

  const auto solid = script.eval("fillet(" + args + ")" + shape);
  REQUIRE(solid);
  CHECK(script.messages.empty());
  CHECK(solid->getManifold().Genus() == 0);
  // Nothing may stick out past the plate
  const auto box = solid->getManifold().BoundingBox();
  CHECK_THAT(box.min.y, WithinAbs(-20, 1e-6));
  CHECK_THAT(box.max.y, WithinAbs(20, 1e-6));
  // The rest of the edge is still filleted
  CHECK(solid->getManifold().Volume() >
        script.volume("$fn=" + std::to_string(segments) + ";union()" + shape) + 30);
}

TEST_CASE("fillet fits into a narrow wedge between curved surfaces", "[geometry][fillet]")
{
  // Two cylinders which hardly overlap. At the edges their surfaces are 7.3 degrees apart
  const std::string shape = "{cylinder(r=10,h=20);translate([19.98,0,0])cylinder(r=10,h=20);}";
  Script script;
  const auto solid = script.eval("fillet(r=4,$fn=180)" + shape);
  REQUIRE(solid);
  CHECK(script.messages.empty());
  CHECK(solid->getManifold().Genus() == 0);
  // Between the cylinders and a circle touching both, on both sides
  const double side = 9.99, hypotenuse = 14, height = std::sqrt(hypotenuse * hypotenuse - side * side);
  const double at_cylinder = std::atan2(height, side), at_sphere = M_PI / 2 - at_cylinder;
  const double overlap = 100 * std::acos(0.999) - 9.99 * std::sqrt(100 - 9.99 * 9.99);
  const double area = 2 * (side * height - 100 * at_cylinder - 16 * at_sphere) + overlap;
  CHECK_THAT(solid->getManifold().Volume() - script.volume("$fn=180;union()" + shape),
             WithinRel(20 * area, 0.03));
}

TEST_CASE("fillet makes a corner where the sphere rests past the end of an edge", "[geometry][fillet]")
{
  // The rounded corners of a rib, with radius 2, end at the base of a 45 degree cone
  const double radius = GENERATE(35.9, 36.17, 36.3, 36.6);
  const int segments = GENERATE(72, 180);
  CAPTURE(radius, segments);
  const std::string shape =
    "{translate([-50,-50,-5])cube([100,100,5]);cylinder(r1=" + std::to_string(radius) +
    ",r2=" + std::to_string(radius - 20) +
    ",h=20);translate([-3,20,0])linear_extrude(30)translate([2,2])offset(r=2)square([2,12.67]);}";
  Script script;
  const auto solid =
    script.eval("fillet(r=4,edges=\"concave\",$fn=" + std::to_string(segments) + ")" + shape);
  REQUIRE(solid);
  CHECK(script.messages.empty());
  CHECK(solid->getManifold().Genus() == 0);
  CHECK(numBadEdges(solid->getManifold()) == 0);

  // Seen from above, the center of the resting sphere is on a circle around the cone, and on one around
  // the rounded corner of the rib
  const double around_cone = radius - 4 + 4 * std::sqrt(2), around_rib = 6;
  const Vector3d rib(1, 34.67, 0);
  const double distance = rib.norm();
  const double along =
    (around_cone * around_cone - around_rib * around_rib + distance * distance) / (2 * distance);
  const double across = std::sqrt(around_cone * around_cone - along * along);
  const Vector3d center = (rib * along + Vector3d(34.67, -1, 0) * across) / distance + Vector3d(0, 0, 4);
  const Vector3d to_rib = (rib + Vector3d(0, 0, 4) - center) / around_rib;
  const Vector3d to_cone =
    (Vector3d(-center[0], -center[1], 0) / around_cone - Vector3d(0, 0, 1)) / std::sqrt(2);
  const Vector3d into_corner = (to_rib + to_cone - Vector3d(0, 0, 1)).normalized();
  for (const double side : {-1.0, 1.0}) {
    CAPTURE(side);
    const auto overlap = [&](const Vector3d& p, double r) {
      const auto sphere = manifold::Manifold::Sphere(r, 64).Translate({side * p[0], p[1], p[2]});
      return (solid->getManifold() ^ sphere).Volume() / sphere.Volume();
    };
    CHECK_THAT(overlap(center, 3.95), WithinAbs(0, 1e-6));
    CHECK_THAT(overlap(center + 4.15 * into_corner, 0.1), WithinAbs(1, 1e-6));
  }
}

TEST_CASE("fillet leaves children alone if it can't work", "[geometry][fillet]")
{
  Script script;
  SECTION("Too large radius")
  {
    // A pit with radius 6
    const std::string shape =
      "{difference(){cube([20,20,10]);translate([10,10,-1])cylinder(r=6,h=20,$fn=32);}cube([20,20,3]);}";
    const double body = script.volume("union()" + shape);
    CHECK_THAT(script.volume("fillet(r=7,edges=\"concave\")" + shape), WithinRel(body, 1e-9));
    CHECK_THAT(script.messages, ContainsSubstring("doesn't fit"));
  }
  SECTION("Below the threshold")
  {
    CHECK_THAT(script.volume("fillet(r=2,angle=91)" + L_SHAPE), WithinAbs(3500, 1e-6));
    CHECK_THAT(script.messages, ContainsSubstring("no edges"));
    CHECK(script.volume("fillet(r=2,angle=91,output=\"add\")" + L_SHAPE) == 0);
  }
  SECTION("Own edges")
  {
    CHECK_THAT(script.volume("fillet(r=1)cube(10);"), WithinAbs(1000, 1e-6));
    CHECK_THAT(script.messages, ContainsSubstring("no edges"));
  }
  SECTION("Invalid radius")
  {
    CHECK_THAT(script.volume("fillet(r=-1)" + L_SHAPE), WithinAbs(3500, 1e-6));
    CHECK_THAT(script.messages, ContainsSubstring("must be positive"));
  }
  SECTION("Invalid values use the default")
  {
    const double expected = script.volume("fillet()" + L_SHAPE);
    CHECK(script.messages.empty());
    CHECK_THAT(script.volume("fillet(between=\"some\",edges=1,output=\"x\",angle=-1)" + L_SHAPE),
               WithinRel(expected, 1e-9));
    CHECK_THAT(script.messages, ContainsSubstring("between") && ContainsSubstring("edges") &&
                                  ContainsSubstring("output") && ContainsSubstring("angle"));
  }
}

TEST_CASE("fillet can be overridden by a module", "[geometry][fillet]")
{
  Script script;
  CHECK_THAT(script.volume("module fillet(r)cube(r);fillet(r=3);"), WithinAbs(27, 1e-9));
}

#endif  // ENABLE_MANIFOLD
