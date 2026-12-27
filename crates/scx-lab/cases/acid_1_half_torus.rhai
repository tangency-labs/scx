// Written for solidcorex. Apache-2.0.
// Acid test 1, stages 1 to 8 (PF7686, PF9590); the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a half torus, major radius 30, minor 8, about z, the half above z 0 kept.
//   notch  a cylinder r 0.7, z -1..3, about (0, 38), cut out of the outer rim of the flat face.
//   round  0.8 on both rims of the flat face, the notch's own edge at the rim taken with them.
//   boss   a cylinder r 0.95, 1.9 long, under the flat face; its end face is left open. Its axis is
//          30 from z; at `seam` its side clears the plane y 0 by 1e-5, at `45_deg` it is far off.
//   shell  a wall of `wall` inside the faces; with no boss the void is closed.
//   last   how far the test goes on after the shell: `vents`, twelve bores r 0.5 right through
//          along z, 30 from it, every 30 degrees from 15; `split`, the vented body cut at z 4 and
//          both sides kept; `move`, both moved 10000 along x.
//
// Truth: volumes after the shell (0.6), derived from the dimensions, no kernel in it. Revolved
// sections: the void's half disc has r 7.4 above z 0.6; the rounds are the rolling ball in the
// section (0.8 outside, 0.2 in the void); the notch and its copy grown by 0.6 are integrated over
// their circles. How the round runs round the notch is left out (about 0.11 mm3 of round lies
// there), hence the allowance of 0.3 on the last two.
//   half torus                    4407.859
//   + boss                        4412.284
//   + boss + notch                4412.237
//   + rounds                      4350.694
//   + rounds + boss               4355.119
//   + notch + rounds              4350.647 +- 0.3   (the smallest body refused before PF7686)
//   + boss + notch + rounds       4355.072 +- 0.3   (the acid test's own stage 5)
// The boss's place plays no part: at 45 degrees the volume is the same.
//   the acid test's stage 6       4343.759 +- 0.3   (each bore takes 0.6 of floor and, over its
//                                 circle, what lies between the tubes of r 8 and r 7.4)
//   its part over z 4             1778.707   (the two half discs' strips turned about z, less the
//                                 bores' tops; nothing left out)
//   its part under z 4            2565.053 +- 0.3
// The move changes no volume: at 10000 a coordinate is rounded by 2e-12.

describe("acid_1_half_torus", "Acid test 1: a half torus with a notch in its rim, the rims rounded, a boss under it, shelled. Fails today: notch and rounds with nurbs on (PF7835)");

let notch  = choice("notch", "no", ["yes", "no"]);
let rounds = choice("rounds", "yes", ["yes", "no"]);
let boss   = choice("boss", "none", ["none", "seam", "45_deg"]);
let wall   = param("wall", 0.6, #{ min: 0.0, max: 2.0, unit: "mm" });   // 0: no shell
let last   = choice("last", "shell", ["shell", "vents", "split", "move"]);      // with a wall

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];

let ring = torus(frame([0.0, 0.0, 0.0], up, x), 30.0, 8.0);
let below = box(frame([-100.0, -100.0, -100.0], up, x), 200.0, 200.0, 100.0);
let out = subtract(ring, below);

let open = [];
if boss != "none" {
    // the acid test's place, or the same place turned 45 degrees about z
    let bx = 29.984954243751982;
    let by = 0.95001;
    if boss == "45_deg" {
        let h = sqrt(0.5);
        let tx = h * (bx - by);
        by = h * (bx + by);
        bx = tx;
    }
    out = union(out, cylinder(frame([bx, by, -1.9], up, x), 0.95, 1.9));
    open = [[bx, by, -1.9]];
}
if notch == "yes" {
    out = subtract(out, cylinder(frame([0.0, 38.0, -1.0], up, x), 0.7, 4.0));
}
expect(out, #{ check: "clean" });
show(out);

if rounds == "yes" {
    // points round both rims, off the notch and off the seams, so a rim in several edges is taken whole
    let picks = [];
    for k in 0..4 {
        let a = 30.0 + 90.0 * k;
        picks.push([38.0 * cos_deg(a), 38.0 * sin_deg(a), 0.0]);
        picks.push([22.0 * cos_deg(a), 22.0 * sin_deg(a), 0.0]);
    }
    if notch == "yes" { picks.push([0.0, 37.3, 0.0]); }
    out = round(out, edges_at(picks), 0.8);
    expect(out, #{ check: "clean" });
    show(out);
}

if wall > 0.0 {
    // The notch and the rounds together build since PF7686.
    // PF7835: with nurbs on, notch and rounds, it has no answer in 15 minutes, so those twins are not points.
    out = shell(out, open, wall);
    expect(out, #{ check: "clean" });
    show(out);
    // the volumes of the whole test's shape; of any other, none is derived
    let whole = notch == "yes" && rounds == "yes" && boss != "none" && wall == 0.6;
    if last != "shell" {
        for k in 0..12 {
            let a = 15.0 + 30.0 * k;
            out = subtract(out, cylinder(frame([30.0 * cos_deg(a), 30.0 * sin_deg(a), -5.0], up, x), 0.5, 20.0));
        }
        expect(out, if whole { #{ check: "clean", solids: 1, volume: [4343.759, 0.3] } } else { #{ check: "clean", solids: 1 } });
        show(out);
    }
    if last == "split" || last == "move" {
        let cut = sheet(frame([-60.0, -60.0, 4.0], x, [0.0, 0.0, -1.0]), line(120.0), 120.0);
        // each side by a point inside its wall, 7.7 from the tube's middle
        let under = split(out, cut, [-37.435686, 0.0, 2.0]);
        let over = split(out, cut, [-30.0, 0.0, 7.7]);
        if last == "move" {
            under = moved(under, [10000.0, 0.0, 0.0]);
            over = moved(over, [10000.0, 0.0, 0.0]);
        }
        expect(under, if whole { #{ check: "clean", solids: 1, volume: [2565.053, 0.3] } } else { #{ check: "clean", solids: 1 } });
        expect(over, if whole { #{ check: "clean", solids: 1, volume: [1778.707, 0.01] } } else { #{ check: "clean", solids: 1 } });
        out = bodies([under, over]);
        expect(out, #{ check: "clean", solids: 2 });
        show(out);
    }
}

sweep("features", #{ notch: ["yes", "no"], rounds: ["yes", "no"], boss: ["none", "seam", "45_deg"] });
sweep("wall", #{ notch: ["yes"], wall: [0.0, 0.3, 0.6, 0.79, 0.81, 1.0] });

gate(#{ });
gate(#{ notch: "yes" });
gate(#{ notch: "yes", boss: "seam" });
gate(#{ notch: "yes", boss: "seam", last: "move" });
gate(#{ notch: "yes", boss: "45_deg" });
gate(#{ boss: "seam" });
gate(#{ notch: "yes", rounds: "no", boss: "seam" });
gate(#{ rounds: "no" });
gate(#{ rounds: "no", boss: "seam" });
gate(#{ notch: "yes", boss: "seam", wall: 0.0 });
