// The filleted shape is concave, so by default its convexity must be high enough for preview

module part() {
  translate([-20, -10, 0]) cube([40, 20, 4]);
  for (x = [-14, 0, 14]) translate([x, 0, 0]) cylinder(r=4, h=16, $fn=32);
  translate([-14, -1.5, 0]) cube([28, 3, 10]);
}

difference() {
  fillet(r=2, $fn=24) part();
  for (x = [-14, 0, 14]) translate([x, 0, -1]) cylinder(r=2, h=20, $fn=32);
}
