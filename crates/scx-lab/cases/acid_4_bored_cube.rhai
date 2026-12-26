// Written for solidcorex. Apache-2.0.
// Acid test 4, stages 1 to 6; the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// Two bodies, one at a time or `both` (`body`):
//   cube     40 a side about the origin, a bore r 9 through its middle along x, y and z, two bores
//            r 4 along x at y +-10, and two along y at x +-10, those `lift` above the middle: at
//            1e-5 the sides of the two pairs nearly meet.
//   rounds   2 on the cube's twelve edges.
//   pair     two cylinders r 5, 60 high, their axes 9.99999 apart, joined where they overlap by 1e-5,
//            and a ball r 5 set 1e-5 deep into the top of the first.
//
// Truth: derived from the dimensions, no kernel in it.
//   cube, lift 0 or 1e-5           39190.472   (a volume does not tell the two apart)
//   the same + rounds              38789.150
//   pair                            9948.377
// The test asks for the pair as one solid. Whether the ball's 1e-5 is an overlap at all under the
// resolution is open in PF7694.

describe("acid_4_bored_cube", "Acid test 4: a cube with seven crossing bores, the last 1e-5 off, its edges rounded; two cylinders and a ball that overlap by 1e-5. Fails today: final and pair, both at the ball (PF7694)");

let body   = choice("body", "cube", ["cube", "pair", "both"]);
let lift   = param("lift", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });    // the test's is 1e-5
let rounds = choice("rounds", "no", ["no", "yes"]);

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let y  = [0.0, 1.0, 0.0];

let made = [];
if body != "pair" {
    let out = box(frame([-20.0, -20.0, -20.0], up, x), 40.0, 40.0, 40.0);
    out = subtract(out, cylinder(frame([-21.0, 0.0, 0.0], x, up), 9.0, 42.0));
    out = subtract(out, cylinder(frame([0.0, -21.0, 0.0], y, up), 9.0, 42.0));
    out = subtract(out, cylinder(frame([0.0, 0.0, -21.0], up, x), 9.0, 42.0));
    expect(out, #{ check: "clean", solids: 1, volume: [41711.413, 0.05] });
    for at in [-10.0, 10.0] {
        out = subtract(out, cylinder(frame([-21.0, at, 0.0], x, up), 4.0, 42.0));
    }
    // PF7691: at lift 1e-5 scx refused the second of these (pcurve_off_surface) on 12-23; it builds since
    for at in [-10.0, 10.0] {
        out = subtract(out, cylinder(frame([at, -21.0, lift], y, up), 4.0, 42.0));
    }
    let known = lift <= 0.00001;
    if known {
        expect(out, #{ check: "clean", solids: 1, volume: [39190.472, 0.05] });
    } else {
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
    if rounds == "yes" {
        let picks = [];
        for a in [-20.0, 20.0] {
            for b in [-20.0, 20.0] {
                picks.push([1.0, a, b]);
                picks.push([a, 1.0, b]);
                picks.push([a, b, 1.0]);
            }
        }
        out = round(out, edges_at(picks), 2.0);
        if known {
            expect(out, #{ check: "clean", solids: 1, volume: [38789.150, 0.05] });
        } else {
            expect(out, #{ check: "clean", solids: 1 });
        }
        show(out);
    }
    made.push(out);
}
if body != "cube" {
    let out = union(cylinder(frame([26.0, 0.0, -30.0], up, x), 5.0, 60.0),
                    cylinder(frame([35.99999, 0.0, -30.0], up, x), 5.0, 60.0));
    expect(out, #{ check: "clean", volume: [9424.778, 0.01] });
    // PF7694: the ball stays a solid of its own
    out = union(out, sphere(frame([26.0, 0.0, 34.99999], up, x), 5.0));
    expect(out, #{ check: "clean", solids: 1, volume: [9948.377, 0.01] });
    show(out);
    made.push(out);
}
if body == "both" {
    let all = bodies(made);
    expect(all, #{ check: "clean", solids: 2 });
    show(all);
}

sweep("lift", #{ lift: [0.0, 0.00001, 0.0001, 0.001] });

gate(#{ });
gate(#{ lift: 0.00001 });
gate(#{ rounds: "yes" });
gate(#{ body: "pair" });
gate(#{ body: "both", lift: 0.00001, rounds: "yes" });
