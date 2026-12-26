# OpenSCAD with `fillet()`

This is a **friendly fork** of [OpenSCAD](https://github.com/openscad/openscad), the script-driven solid 3D CAD
modeller. It adds `fillet()`, which rounds or chamfers the edges where different objects meet:

```openscad
fillet(r=2, $fn=48) {
  translate([-10, -10, 0]) cube([20, 20, 5]);
  cylinder(r=5, h=15);
}
```

![A post on a plate, with a fillet around the post](doc/images/basic.png)

**[Read the `fillet()` documentation](doc/fillet.md)** for its parameters, more examples and known limits.

## It can handle complex geometry

https://github.com/user-attachments/assets/ccda8eb8-fffd-4832-af32-1c7157931579

## Why this fork exists

OpenSCAD doesn't officially support a fillet feature like this one. This fork is only intended to facilitate
its development until it does (which might never happen).

It is not a replacement for OpenSCAD, doesn't compete with it, and isn't affiliated with or endorsed by the
OpenSCAD project. For anything other than `fillet()`, please use [OpenSCAD itself](https://openscad.org/).

Please report problems with `fillet()` here, not to the OpenSCAD project. If a problem also occurs in an
unmodified OpenSCAD, report it [there](https://github.com/openscad/openscad/issues) instead.

## Versions

Each modified version of OpenSCAD has its own directory in this repository, and is based on one of these:

- a **tagged release** of OpenSCAD, or
- a **timestamped snapshot** of OpenSCAD's `master` branch.

The directory name shows which one, followed by `-mod`. For example, `openscad-2026.11-RC1-mod` is based on the
tag `openscad-2026.11-RC1`.

To build a version, follow the instructions in the `README.md` in its directory, but skip the steps for getting
the source code and the git submodules: everything is already included.

**IMPORTANT** The `fillet()` functionality requires the Manifold backend.

## License

OpenSCAD is free software under the GNU General Public License. See [LICENSE](LICENSE) for this repository, and
the `COPYING` file in each version's directory for OpenSCAD's own terms.
