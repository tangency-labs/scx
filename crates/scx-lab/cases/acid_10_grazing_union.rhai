// Written for solidcorex. Apache-2.0.
// Acid test 10, stages 1 to 6; the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a cube 50 a side, its corner at the origin.
//   a cylinder r 10, 50 long, lies along x on its top, sunk 2e-5 into it;
//   a ball r 15 stands on its side x 50, sunk 2e-5 into it;
//   a cut 10 wide takes 2e-5 off its side y 0;
//   its four upright edges are rounded 5, each alone;
//   the finished body is moved by (1e6, 1e6, 0).
//
// Truth: derived from the dimensions, no kernel in it.
//   cube, cylinder and ball      154845.130
//   the finished body            153772.111   (the cut takes 0.01)
// The move changes no volume: at 1e6 a coordinate is rounded by 1.2e-10, 3e-6 over the whole area.

describe("acid_10_grazing_union", "Acid test 10: a cube, a cylinder and a ball that overlap by 2e-5, a cut 2e-5 deep, four edges rounded, then moved a kilometre");

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let y  = [0.0, 1.0, 0.0];

let out = box(frame([0.0, 0.0, 0.0], up, x), 50.0, 50.0, 50.0);
out = union(out, cylinder(frame([0.0, 25.0, 59.99998], x, y), 10.0, 50.0));
expect(out, #{ check: "clean", solids: 1, volume: [140707.963, 0.01] });
out = union(out, sphere(frame([64.99998, 25.0, 25.0], up, x), 15.0));
expect(out, #{ check: "clean", solids: 1, volume: [154845.130, 0.01] });
out = subtract(out, box(frame([20.0, -1.0, -1.0], up, x), 10.0, 1.00002, 52.0));
expect(out, #{ check: "clean", solids: 1 });
out = round(out, edges_at([[0.0, 0.0, 25.0], [50.0, 0.0, 25.0], [50.0, 50.0, 25.0], [0.0, 50.0, 25.0]]), 5.0);
expect(out, #{ check: "clean", solids: 1, volume: [153772.111, 0.02] });
out = moved(out, [1000000.0, 1000000.0, 0.0]);
expect(out, #{ check: "clean", solids: 1, volume: [153772.111, 0.02] });
show(out);

gate(#{ });
