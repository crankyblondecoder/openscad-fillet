// Colors must neither hide the edges between objects, nor create new ones

module shape() hull() {
  cube(5);
  translate([0, 0, 8]) cube(5);
}

// One color for everything
color("orange") fillet(r=2, $fn=24) {
  cube([12, 12, 3]);
  cube([3, 12, 12]);
}
translate([20, 0, 0]) fillet(r=2, $fn=24) color("orange") {
  cube([12, 12, 3]);
  cube([3, 12, 12]);
}

// Copies of the same object. The fillet has the color of the first object
translate([0, 20, 0]) fillet(r=1, $fn=24) {
  color("red") shape();
  translate([3, 2, -3]) color("blue") shape();
}

// Only one of the objects has a color, and the fillet follows the first object
translate([20, 20, 0]) fillet(r=1, $fn=24) {
  color("green") cube([12, 12, 3]);
  translate([4, 4, 0]) polyhedron(
    [[0, 0, 0], [5, 0, 0], [5, 5, 0], [0, 5, 0], [0, 0, 9], [5, 0, 9], [5, 5, 9], [0, 5, 9]],
    [[0, 1, 2, 3], [4, 5, 1, 0], [7, 6, 5, 4], [5, 6, 2, 1], [6, 7, 3, 2], [7, 4, 0, 3]]);
}
