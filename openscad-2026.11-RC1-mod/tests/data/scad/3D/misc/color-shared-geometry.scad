// Differently colored copies of the same geometry must keep their own color

module shape() hull() {
  cube(5);
  translate([0, 0, 8]) cube(5);
}

color("red") shape();
translate([10, 0, 0]) color("blue") shape();
translate([20, 0, 0]) color("lime") shape();
translate([30, 0, 0]) shape();
