// Written for solidcorex. Apache-2.0.
// Acid test 6, stages 1 to 6; the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// Two bodies, one at a time or `both` (`body`):
//   ball   a sphere r 500 cut flat at z 499.99975 (a flat r 0.5), a pin r 0.06, 0.12 high, on the flat;
//          below it a needle r 0.5, 1000 long, from z -1600, its side leaned 0.02 degrees in, so
//          its end is r 0.15; a rod r 0.4 joins the two from z -600.
//   ring   the upper half (z over 600) of a torus of radii 500 and 0.5 about z, shelled closed.
//
// Truth: derived from the dimensions, no kernel in it.
//   cut sphere               523598775.598
//   ball                     523599190.550
//   ring                          1233.701
//   ring, wall 0.06                443.683

describe("acid_6_needle_ball", "Acid test 6: a ball r 500 with a pin of 0.06 and a needle a thousand long, and a ring r 500 of half a millimetre, shelled 0.06");

let body = choice("body", "ball", ["ball", "ring", "both"]);
let wall = param("wall", 0.06, #{ min: 0.0, max: 0.2, unit: "mm" });    // the ring's; 0: no shell

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];

let made = [];
if body != "ring" {
    let z0 = 499.99975;
    let out = subtract(sphere(frame([0.0, 0.0, 0.0], up, x), 500.0),
                       box(frame([-2.0, -2.0, z0], up, x), 4.0, 4.0, 2.0));
    expect(out, #{ check: "clean", solids: 1, volume: [523598775.598, 0.1] });
    out = union(out, cylinder(frame([0.0, 0.0, z0], up, x), 0.06, 0.12));
    let foot = frame([0.0, 0.0, -1600.0], up, x);
    let needle = draft(cylinder(foot, 0.5, 1000.0), [[0.5, 0.0, -1100.0]], foot, 0.02);
    expect(needle, #{ check: "clean", solids: 1, volume: [364.685, 0.001] });
    out = union(union(out, needle), cylinder(frame([0.0, 0.0, -600.0], up, x), 0.4, 200.0));
    expect(out, #{ check: "clean", solids: 1, volume: [523599190.550, 0.1] });
    show(out);
    made.push(out);
}
if body != "ball" {
    let at = frame([0.0, 0.0, 600.0], up, x);
    let out = subtract(torus(at, 500.0, 0.5), box(frame([-510.0, -510.0, 590.0], up, x), 1020.0, 1020.0, 10.0));
    expect(out, #{ check: "clean", solids: 1, volume: [1233.701, 0.001] });
    show(out);
    if wall > 0.0 {
        out = shell(out, [], wall);
        if wall == 0.06 {
            expect(out, #{ check: "clean", solids: 1, volume: [443.683, 0.001] });
        } else {
            expect(out, #{ check: "clean", solids: 1 });
        }
        show(out);
    }
    made.push(out);
}
if body == "both" {
    let all = bodies(made);
    expect(all, #{ check: "clean", solids: 2 });
    show(all);
}

gate(#{ });
gate(#{ body: "ring" });
gate(#{ body: "both" });
