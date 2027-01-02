# `fillet()`

Rounds or chamfers the edges where different objects meet.

```openscad
fillet(r=2, $fn=48) {
  translate([-10, -10, 0]) cube([20, 20, 5]);
  cylinder(r=5, h=15);
}
```

![A post on a plate, with a fillet around the post](images/basic.png)

`fillet()` is not part of the official OpenSCAD. It is an addition made in [this fork](../README.md).
It needs the **Manifold** backend. With CGAL it gives a warning and returns its children unchanged.

## Parameters

```openscad
fillet(r=1, angle=30, between="all", edges="both", chamfer=false, output="result", convexity=10) { ... }
```

| Parameter | Default | Meaning |
|---|---|---|
| `r` | `1` | Radius of the sphere which is rolled along the edges |
| `angle` | `30` | How sharp an edge must be, in degrees. See [Which edges are filleted](#which-edges-are-filleted) |
| `between` | `"all"` | What counts as an object: `"all"` or `"nearest"`. See [Choosing the objects](#choosing-the-objects) |
| `edges` | `"both"` | `"convex"`: outside edges, where material is removed. `"concave"`: inside corners, where material is added. `"both"`: all of them |
| `chamfer` | `false` | `true` makes a straight cut instead of a round one |
| `output` | `"result"` | What to return: the finished shape, or only the fillets. See [Getting only the fillets](#getting-only-the-fillets) |
| `convexity` | `10` | Only for preview (F5), as for `render()`. If surfaces look missing when the shape is used in a `difference()` or `intersection()`, increase it. It has no effect on the geometry, F6 or exports |
| `$fn`, `$fa`, `$fs` | | Smoothness of the rounding, as for a circle with radius `r`. As usual, these also apply to the children, unless they set their own |

`r` and `angle` can be given by position: `fillet(2, 45)`. Invalid values give a warning, and the default is
used. If `r` is zero or negative, the children are returned unchanged.

## Which edges are filleted

The children are first combined, like in a `union()`. Then:

1. `fillet()` finds the edges having **different objects** on either side. The edges of a single object, such as
   the twelve edges of a cube, are never filleted.
2. Connected edges between the same two objects form a **chain**, which is treated as a whole.
3. A chain is filleted if **at least one** of its edges is sharper than `angle`. This is measured between the
   directions the two faces point in, so 0 is flat, and the edge of a cube is 90.

Objects which only meet at edges flatter than `angle` (30° at most) count as one, so that a fillet can continue
from one to the other. An example is a box with separate cylinders for its round corners. Steps between them
smaller than `r`/1000, such as those from using 0.01 mm offsets, are ignored.
So are parts of a face narrower than that which stick out where the edge of an object almost coincides with
another surface, such as the rim of a cylinder lying exactly on a sphere.

So a chain which is sharp in one place and nearly flat in another gets a fillet all the way along. It becomes
narrower where the edge gets flatter, and vanishes where it is flat.

The edges of a `difference()` or `intersection()` count too, since the surfaces come from different objects:

```openscad
fillet(r=1.5, $fn=48) difference() {
  translate([-10, -10, 0]) cube([20, 20, 6]);
  translate([0, 0, -1]) cylinder(r=5, h=8);
}
```

![A plate with a hole, having rounded edges at the hole](images/hole.png)

`angle` is applied before `edges`. Changing `edges` therefore never changes which chains are sharp enough.

## Chamfers

With `chamfer=true`, there is a straight cut between the two places where the sphere would touch the surfaces.
Where the faces are at right angles, that is a 45° chamfer with a width of `r` along each face. At other angles
the width differs.

```openscad
fillet(r=2, chamfer=true, $fn=48) {
  translate([-10, -10, 0]) cube([20, 20, 5]);
  cylinder(r=5, h=15);
}
```

![The post on a plate, with a chamfer around the post](images/chamfer.png)

## Choosing the objects

- `between="all"`: every generating object counts separately, however deeply it is nested. Generating objects
  are primitives, extrusions, imports, and the results of `hull()` and `minkowski()`.
- `between="nearest"`: starting from `fillet()`, the first level having more than one child decides. Each child
  there is one object, and edges inside it are left alone.

```openscad
module bracket() {
  cube([20, 20, 4]);
  cube([4, 20, 20]);
}

module part() {
  union() bracket();
  translate([12, 10, 0]) cylinder(r=4, h=12);
}

fillet(r=2, between="all", $fn=48) part();
translate([30, 0, 0]) fillet(r=2, between="nearest", $fn=48) part();
```

![Left: all inside corners are rounded. Right: only around the cylinder](images/between.png)

On the right, the bracket is one object, so its own inside corner stays sharp.

Transformations, colors, modules and groups having only one child don't count as a level. Neither do empty
children. A `for()` does count as a level: if it is the only child, each iteration is a separate object, but
next to other children, the whole loop is one object.

Colors never affect which edges are found.

## Getting only the fillets

| `output` | Returns |
|---|---|
| `"result"` | The finished shape |
| `"add"` | The material added in concave edges |
| `"remove"` | The material cut away from convex edges |
| `"both"` | `"add"` and `"remove"` together |

This is useful for giving the fillets another color, or for using them elsewhere:

```openscad
$fn = 48;

module part() {
  translate([-10, -10, 0]) cube([20, 20, 5]);
  cylinder(r=5, h=15);
}

part();
color("red") fillet(r=2, output="add") part();
```

![The post on a plate, with a red fillet](images/output.png)

To let them join up properly, `"add"` overlaps the objects slightly, and `"remove"` sticks out of them slightly.
The overlap is about 1% of `r`. `"both"` is for display: its pieces end exactly at the surface, so don't
combine it with the objects.

`"add"` can fill the edge of a hole which passes this close to a fillet. If so, cut the hole after adding the
fillets.

Here `$fn` is set for the whole file. Setting it only on `fillet()` would make a fillet for a smoother cylinder
than the one which is drawn.

`edges="convex"` with `output="add"`, and `edges="concave"` with `output="remove"`, are always empty and give a
warning.

In the finished shape, each fillet has the color of one of the two objects it connects, usually the first.

## Corners

Where three filleted edges meet, and they are all convex or all concave, the corner is rounded like a ball. With
`chamfer=true` it becomes a flat triangle.

```openscad
module box() intersection() {
  cube([14, 30, 30], center=true);
  cube([30, 14, 30], center=true);
  cube([30, 30, 14], center=true);
}

fillet(r=3, $fn=48) box();
translate([20, 0, 0]) fillet(r=3, chamfer=true) box();
```

![A box with rounded edges and corners, and one with chamfers](images/corners.png)

This works because each pair of opposite faces comes from a different cube. At other corners, the fillets
continue until they meet, like the mitred corner of a picture frame.

## Example: a mounting plate

This plate bolts an intake manifold to a cylinder head. Webs zigzag between five bosses, and everything is
filleted in one go: around the bosses, along the webs, and where they all meet the plate.

```openscad
$fa = 1;
$fs = 0.4;

upper = [[-9, 45.75], [167.5, 45.75], [344, 45.75]];
lower = [[76.5, 11.25], [258.5, 11.25]];

module web(from, to) hull()
  for (p = [from, to]) translate(p) cylinder(h=28, d=8);

module plate() {
  hull() {
    for (x = [7.5, 328.5], y = [7.5, 46.5]) translate([x, y]) cylinder(h=10, r=7.5);
    for (p = [upper[0], upper[2]]) translate(p) cylinder(h=10, r=9);
  }

  // Bosses. The lower ones are tapered, and start inside the plate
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

difference() {
  fillet(r=3) plate();
  holes();
}
```

![The mounting plate, with fillets around the bosses and along the webs](images/mounting-plate.png)

- The holes are cut **after** `fillet()`. Inside it, the edges of the holes would be rounded too.
- The plate's outline and each web come from a `hull()`, so each is a single object, and its own edges stay sharp.
- `$fa` and `$fs` are set for the whole file, so that the objects are as smooth as the fillets.

### Choosing the radius

Below is the centre boss with `r=3` and `r=6`:

![Left: r=3 follows the boss smoothly. Right: r=6 leaves hollows on each side of it](images/mounting-plate-radius.png)

With `r=6` the corner looks lumpy, although the fillet is correct. The boss has a radius of 7 and the webs are 8
thick, so the boss sticks out only 3 beyond the side of a web. A sphere with a radius of 6 touches the web and the
boss at the same time, and leaves a hollow on each side of the boss. It is most visible where the webs meet at a
narrow angle.

The lighting of the render appears to exaggerate this. A 3D print of this object came out with smooth transitions,
so a fillet which looks lumpy on screen may be fine in practice.

If it does matter, either:

- use a smaller `r`, about as large as the bump or less, or
- make the bump smaller. Here, webs which are 12 thick leave only 1 sticking out, and `r=6` is almost smooth.

## Warnings

| Warning | Meaning |
|---|---|
| `found no edges to fillet` | No chain is sharp enough, or there is only one object. Try a smaller `angle`, or `between="all"` |
| `A sphere with r=... doesn't fit along the edge near [x, y, z]` | That whole chain was left out. Try a smaller `r`. This also happens when two surfaces meet at a very sharp angle, unless they curve away from each other so that the sphere fits. With `output="add"` or `"remove"`, only edges which matter for that output are reported |
| `result is empty` | There is nothing to return for this combination of `edges` and `output` |
| `is only supported for 3D objects` | 2D children are returned unchanged. Use `offset()` instead |
| `is only supported by the Manifold backend` | Choose Manifold in the preferences, or use `--backend=manifold` |

## Known limits

- Coarse curved surfaces really are flat facets, and the sphere follows them. Use a higher `$fn` on the objects
  if a fillet looks uneven. A radius which is large compared with the facets can fail to fit.
- A fillet which is large compared with a bump in the surface can look lumpy, more so on screen than
  in a 3D print. See [Choosing the radius](#choosing-the-radius).
- Sometimes a sphere is reported not to fit although there seems to be room for it. A slightly different `r` may
  work.
- Where convex and concave chamfers meet, a small spike can remain.
- Very awkward shapes, such as surfaces which almost touch, can get tiny flaws like a small tunnel.
- Loose slivers cut off by a fillet are removed if their volume is below 1% of `r³`. Objects which aren't
  touched by a fillet are never removed.
- Each `fillet()` evaluates its children separately from the rest of the model, so an object used both inside
  and outside it is calculated twice.
- A module of your own called `fillet` replaces this one.
