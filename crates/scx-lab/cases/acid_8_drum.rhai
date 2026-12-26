// Written for solidcorex. Apache-2.0.
// Acid test 8, stages 1 to 7 (PF7690, PF9590); the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a drum r 50, 120 high.
//   holes   blind bores r 3, 20 deep, pointing at the axis, 15 degrees apart round the drum at z 20;
//           `five_rings` has 24 at each of z 20, 40, 60, 80, 100.
//   bosses  seven cylinders r 2, 3 high, on the top, 30 from the axis, 15 degrees apart.
//   shell   closed, a wall of `wall` inside the faces. A bore grown by the wall runs into its
//           neighbour's, so a whole ring makes one void all the way round. A boss's radius is
//           the wall at 2, so the bosses stay solid.
//   half    with a wall, the drum cut at z 61, one side of it or `both`; `mirrored`: both, and the
//           upper side's mirror image in z 140 beside them.
//
// Truth: volumes after the shell, derived from the dimensions, no kernel in it. The void is the
// cylinder r 48, 116 high, less the bores grown to r 5 from 28 outward; two neighbours overlap in
// twice the part of a bore beyond 7.5 degrees from its axis. Allowance 0.01 (five rings: 0.05).
//   1 hole, wall 2                103844.003
//   2 holes                       104795.600
//   3 holes                       105747.196
//   every second (12)             114853.088
//   ring (24)                     125681.495
//   ring, wall 1.9                119488.410
//   ring, wall 1.5                 94492.867
//   bosses only                   103107.071
//   five rings + bosses           217298.662   (the acid test's own stage 5)
//   ring, the part under z 61      74875.659   (the ring less 59 of the drum with 57 of the void)
//   no hole, the part under z 61   52037.341   (61 of the drum less 59 of the void)
//   five rings + bosses, under z 61 110759.901   (the cut is 1 over the middle of the third ring)
//   the same, over z 61           106538.757   (the two add to 217298.658)
//
// PF7690, repaired: where two bores grown by the wall are proved to overlap, scx splits all the bores
// off the void at once. Before, the ring went hole by hole and took about twice the pin's time, and
// the five rings with the bosses were refused as if no wall of 2 fitted.

describe("acid_8_drum", "Acid test 8: a drum with rings of 24 blind bores and seven bosses, shelled closed. Fails today: nurbs on with bosses (PF7742, PF7836)");

let holes  = choice("holes", "one", ["none", "one", "two", "three", "every_second", "ring", "five_rings"]);
let bosses = choice("bosses", "no", ["no", "yes"]);
let wall   = param("wall", 2.0, #{ min: 0.0, max: 2.9, unit: "mm" });   // 0: no shell

let half   = choice("half", "whole", ["whole", "upper", "lower", "both", "mirrored"]);     // with a wall

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];

let out = cylinder(frame([0.0, 0.0, 0.0], up, x), 50.0, 120.0);
let rings = if holes == "five_rings" { 5 } else if holes == "none" { 0 } else { 1 };
let count = switch holes { "one" => 1, "two" => 2, "three" => 3, "every_second" => 12, _ => 24 };
let pitch = if holes == "every_second" { 30.0 } else { 15.0 };
for j in 0..rings {
    for k in 0..count {
        let c = cos_deg(pitch * k);
        let s = sin_deg(pitch * k);
        out = subtract(out, cylinder(frame([50.0 * c, 50.0 * s, 20.0 + 20.0 * j], [-c, -s, 0.0], up), 3.0, 20.0));
    }
}
if bosses == "yes" {
    for k in 0..7 {
        let a = 15.0 * k;
        out = union(out, cylinder(frame([30.0 * cos_deg(a), 30.0 * sin_deg(a), 120.0], up, x), 2.0, 3.0));
    }
}
expect(out, #{ check: "clean" });
show(out);

if wall > 0.0 {
    // With nurbs on, two or more neighbouring bores build since PF7739. PF7742: the bosses alone are refused.
    // PF7836: the five rings with the bosses, nurbs on, refused.
    out = shell(out, [], wall);
    let truth = switch `${holes} ${bosses} ${wall}` {
        "one no 2.0" => 103844.003,
        "two no 2.0" => 104795.600,
        "three no 2.0" => 105747.196,
        "every_second no 2.0" => 114853.088,
        "ring no 2.0" => 125681.495,
        "ring no 1.9" => 119488.410,
        "ring no 1.5" => 94492.867,
        "none yes 2.0" => 103107.071,
        "five_rings yes 2.0" => 217298.662,
        _ => 0.0,    // not derived
    };
    if truth > 0.0 {
        let tol = if holes == "five_rings" { 0.05 } else { 0.01 };
        expect(out, #{ check: "clean", solids: 1, volume: [truth, tol] });
    } else {
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
    if half != "whole" {
        // stage 6: the drum cut through at z 61 opens the void
        let cut = sheet(frame([-60.0, -60.0, 61.0], x, [0.0, 0.0, -1.0]), line(120.0), 120.0);
        let sides = switch half { "upper" => ["upper"], "lower" => ["lower"], _ => ["lower", "upper"] };
        let made = [];
        for side in sides {
            // a point in the drum's wall, between two rings
            let part = split(out, cut, [49.0, 0.0, if side == "upper" { 90.0 } else { 30.0 }]);
            let known = switch `${side} ${holes} ${bosses} ${wall}` {
                "lower none no 2.0" => 52037.341,
                "lower ring no 2.0" => 74875.659,
                "lower five_rings yes 2.0" => 110759.901,
                "upper five_rings yes 2.0" => 106538.757,
                _ => 0.0,    // not derived
            };
            let tol = if holes == "five_rings" { 0.05 } else { 0.01 };
            if known > 0.0 {
                expect(part, #{ check: "clean", solids: 1, volume: [known, tol] });
            } else {
                expect(part, #{ check: "clean", solids: 1 });
            }
            made.push(part);
        }
        if half == "mirrored" {
            let image = mirrored(made[1], [0.0, 0.0, 140.0], up);
            if holes == "five_rings" && bosses == "yes" && wall == 2.0 {
                expect(image, #{ check: "clean", solids: 1, volume: [106538.757, 0.05] });
            } else {
                expect(image, #{ check: "clean", solids: 1 });
            }
            made.push(image);
        }
        if made.len() > 1 {
            let all = bodies(made);
            expect(all, #{ check: "clean", solids: made.len() });
            show(all);
        } else {
            show(made[0]);
        }
    }
}

sweep("holes", #{ holes: ["none", "one", "two", "three", "every_second"] });
sweep("wall", #{ holes: ["three"], wall: [0.5, 1.0, 1.5, 1.9, 2.0, 2.5] });

gate(#{ });
gate(#{ holes: "ring" });
gate(#{ holes: "none", half: "lower" });
gate(#{ holes: "five_rings", bosses: "yes" });
gate(#{ holes: "five_rings", bosses: "yes", half: "mirrored" });
gate(#{ holes: "two" });
gate(#{ holes: "three" });
gate(#{ holes: "every_second" });
gate(#{ holes: "none", bosses: "yes" });
