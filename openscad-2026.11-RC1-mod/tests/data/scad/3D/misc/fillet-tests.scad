// fillet() rounds or chamfers the edges where different objects meet

module post() {
  translate([-8, -8, 0]) cube([16, 16, 4]);
  cylinder(r=4, h=12, $fn=32);
}

module plate() {
  difference() {
    translate([-8, -8, 0]) cube([16, 16, 6]);
    translate([0, 0, -1]) cylinder(r=4, h=8, $fn=32);
  }
}

module box() {
  intersection() {
    cube([14, 30, 30], center=true);
    cube([30, 14, 30], center=true);
    cube([30, 30, 14], center=true);
  }
}

module corner() {
  cube([3, 14, 14]);
  cube([14, 3, 14]);
  cube([14, 14, 3]);
}

module place(x, y) translate([20 * x, 20 * y, 0]) children();

// Concave, convex, and corners where three edges meet
place(0, 0) fillet(r=2, $fn=32) post();
place(1, 0) fillet(r=1.5, $fn=32) plate();
place(2, 0) translate([0, 0, 7]) fillet(r=3, $fn=32) box();
place(3, 0) rotate(-90) translate([-7, -7, 0]) fillet(r=3, $fn=32) corner();

// The same using chamfers
place(0, 1) fillet(r=2, chamfer=true) post();
place(1, 1) fillet(r=1.5, chamfer=true) plate();
place(2, 1) translate([0, 0, 7]) fillet(r=3, chamfer=true) box();
place(3, 1) rotate(-90) translate([-7, -7, 0]) fillet(r=3, chamfer=true) corner();

// Only the fillets
place(0, 2) fillet(r=2, output="add", $fn=32) post();
place(1, 2) fillet(r=1.5, output="remove", $fn=32) plate();
place(2, 2) translate([0, 0, 7]) fillet(r=3, output="remove", $fn=32) box();
place(3, 2) rotate(-90) translate([-7, -7, 0]) fillet(r=3, output="both", $fn=32) corner();

module mixed() {
  union() {
    translate([-8, -8, 0]) cube([16, 16, 4]);
    cylinder(r=5, h=12, $fn=32);
  }
  translate([0, -4, 8]) cube([8, 8, 2]);
}

// Choosing edges, and what counts as an object
place(0, 3) fillet(r=1, edges="concave", $fn=32) difference() {
  post();
  translate([0, 0, -1]) cylinder(r=2, h=20, $fn=32);
}
place(1, 3) fillet(r=1, edges="convex", $fn=32) difference() {
  post();
  translate([0, 0, -1]) cylinder(r=2, h=20, $fn=32);
}
place(2, 3) fillet(r=1, between="nearest", $fn=32) mixed();
place(3, 3) fillet(r=1, between="all", $fn=32) mixed();
