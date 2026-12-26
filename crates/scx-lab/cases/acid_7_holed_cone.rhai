// Written for solidcorex. Apache-2.0.
// Acid test 7, stages 1 to 6 (PF7688); the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a cone frustum, radius 100 at z 0 to 40 at z 200.
//   holes   six cylinders r 5 cut down from the top to z 150, their axes 32 from z.
//   draft   the side leaned to 18 degrees from z (from atan 0.3, 16.70), about z 0. The top's radius
//           falls to 35.016061, so the holes (out to 37) break through its rim.
//   round   0.5 on the top's whole outline: six arcs of the rim and six of the holes.
//   seams   where the holes' cylinders have their seams: `outside` the drafted rim, each away from
//           the axis, or (`one_inside`) the same but for the hole at 180 degrees, whose seam faces
//           the axis: it parts that hole's arc in its middle, and the round meets a smooth vertex.
//   pocket  a cylinder r 60, z -1..80, cut into the bottom.
//   shell   a wall of `wall` inside the faces, the bottom (z 0) open. With the pocket the result is
//           two solids: the outer wall and the pocket's own lining.
//
// Truth: volumes after the shell (2), derived from the dimensions, no kernel in it: the drafted
// body less the void, whose side is moved in by 2 / cos 18 and whose holes are grown to r 7 from
// z 148; the lining is pi 62^2 82 - pi 60^2 80. The void keeps its sharp edges (the round, 0.5, is
// under the wall). The twelve points where the rounds meet are left out, hence the 0.5.
//   holes + draft                 202872.719 +- 0.05
//   holes + draft + pocket        288349.172 +- 0.1   (the lining 85476.453 of it)
//   holes + draft + rounds        202861.602 +- 0.5   (the smallest body refused before PF7688)
//   the same + pocket             288338.055 +- 0.55  (the acid test's own stage 6)
//   holes, no draft               212722.801 +- 0.01   (the grown holes just break the void's rim)

describe("acid_7_holed_cone", "Acid test 7: a cone with six holes, drafted until the holes break its top rim, the outline rounded, shelled 2 from below.");

let lean   = choice("lean", "18_deg", ["18_deg", "none"]);
let rounds = choice("rounds", "no", ["yes", "no"]);     // on the drafted body only
let pocket = choice("pocket", "no", ["no", "yes"]);
let seams  = choice("seams", "outside", ["outside", "one_inside"]);
let wall   = param("wall", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });   // the test's is 2; 0: no shell

const H = 200.0;
let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let ground = frame([0.0, 0.0, 0.0], up, x);

// atan 0.3: the cone's own slope from z
let own = atan(0.3) * 180.0 / pi();
let out = tapered(ground, disc([0.0, 0.0], 100.0), H, own);
for k in 0..6 {
    let a = 60.0 * k;
    let turned = seams == "one_inside" && k == 3;
    let to = if turned { x } else { [cos_deg(a), sin_deg(a), 0.0] };
    out = subtract(out, cylinder(frame([32.0 * cos_deg(a), 32.0 * sin_deg(a), 150.0], up, to), 5.0, 51.0));
}
expect(out, #{ check: "clean" });
show(out);

if lean != "none" {
    // the draft turns the side by its angle from where it stands; the point is on the cone at z 50
    out = draft(out, [[85.0 * cos_deg(30.0), 85.0 * sin_deg(30.0), 50.0]], ground, 18.0 - own);
    expect(out, #{ check: "clean" });
    show(out);
    if rounds == "yes" {
        let rim = 100.0 - H * tan(18.0 * pi() / 180.0);
        let picks = [];
        for k in 0..6 {
            let a = 60.0 * k;
            picks.push([rim * cos_deg(a + 30.0), rim * sin_deg(a + 30.0), H]);
            // two points on the hole's arc, either side of the one nearest the axis, where a seam
            // may part the arc in two
            for b in [a + 160.0, a + 200.0] {
                picks.push([32.0 * cos_deg(a) + 5.0 * cos_deg(b), 32.0 * sin_deg(a) + 5.0 * sin_deg(b), H]);
            }
        }
        // a seam `one_inside`: 27 faces, which is right (PF9139, PF6007), for the pin's 28; 32 with nurbs on under
        // Prove (PF9138)
        out = round(out, edges_at(picks), 0.5);
        expect(out, #{ check: "clean" });
        show(out);
    }
}
if pocket == "yes" {
    out = subtract(out, cylinder(frame([0.0, 0.0, -1.0], up, x), 60.0, 81.0));
    expect(out, #{ check: "clean" });
    show(out);
}
if wall > 0.0 {
    // The rounds build since PF7688, with nurbs on since PF8819.
    out = shell(out, [[80.0, 0.0, 0.0]], wall);
    let solids = if pocket == "yes" { 2 } else { 1 };
    if wall == 2.0 && lean == "18_deg" {
        let truth = if rounds == "yes" { 202861.602 } else { 202872.719 };
        let tol = if rounds == "yes" { 0.5 } else { 0.05 };
        if pocket == "yes" { truth += 85476.453; tol += 0.05; }
        expect(out, #{ check: "clean", solids: solids, volume: [truth, tol] });
    } else if wall == 2.0 && pocket == "no" {
        expect(out, #{ check: "clean", solids: solids, volume: [212722.801, 0.01] });
    } else {
        expect(out, #{ check: "clean", solids: solids });
    }
    show(out);
}

sweep("features", #{ lean: ["18_deg", "none"], rounds: ["yes", "no"], pocket: ["no", "yes"], wall: [2.0] });
sweep("wall", #{ rounds: ["yes"], wall: [0.4, 0.6, 1.0, 2.0, 3.0] });

gate(#{ });
gate(#{ rounds: "yes", wall: 2.0 });
gate(#{ rounds: "yes", pocket: "yes", wall: 2.0 });
gate(#{ wall: 2.0 });
gate(#{ pocket: "yes", wall: 2.0 });
gate(#{ lean: "none", wall: 2.0 });
gate(#{ rounds: "yes", pocket: "yes" });
gate(#{ rounds: "yes", seams: "one_inside" });
