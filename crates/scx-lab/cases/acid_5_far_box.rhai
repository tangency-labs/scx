// Written for solidcorex. Apache-2.0.
// Acid test 5, stages 1 to 6; the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a box 30 x 20 x 10, its corner at (1000, 1000, 1000), so its zones are 1e-5.
//   rounds   1.3 on its four upright edges, then 1.29 on its top outline.
//   chamfer  on the straight bottom edge y 1000 alone, `chamfer` wide.
//   tiny     a round on the straight bottom edge x 1000 alone, of radius `tiny`.
//   wall     a shell, the bottom open. The test's is 0.4.
//
// Truth: derived from the dimensions, no kernel in it.
//   rounds                          5951.225
//   rounds, wall 0.4                 591.735   (the void's own rounds are 0.9 and 0.89)
// The chamfer takes 5e-9 mm3 and the tiny round 3e-9: far under any volume's allowance, so the
// face count has to show them: one face or more each.

describe("acid_5_far_box", "Acid test 5: a small box far out, rounded 1.3 and 1.29, two bottom edges cut by 2e-5 and 2.5e-5, shelled 0.4. Fails today: final, at the chamfer 2e-5 (PF7695); tiny 2.5e-5 (PF7696)");

let chamfered = param("chamfer", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });   // the test's is 2e-5; 0: none
let tiny      = param("tiny", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });      // the test's is 2.5e-5; 0: none
let wall      = param("wall", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });      // the test's is 0.4; 0: no shell

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
const O = 1000.0;

let out = box(frame([O, O, O], up, x), 30.0, 20.0, 10.0);
out = round(out, edges_at([[O, O, O + 5.0], [O + 30.0, O, O + 5.0], [O + 30.0, O + 20.0, O + 5.0], [O, O + 20.0, O + 5.0]]), 1.3);
expect(out, #{ check: "clean", solids: 1, volume: [5985.493, 0.001] });
out = round(out, in_plane(out, [O, O, O + 10.0], up), 1.29);
expect(out, #{ check: "clean", solids: 1, volume: [5951.225, 0.001] });
show(out);

if chamfered > 0.0 {
    // PF7695: refused at 2e-5, under eight of the body's zones; the pin refuses it too
    out = chamfer(out, edges_at([[O + 15.0, O, O]]), chamfered);
    expect(out, #{ check: "clean", solids: 1 });
    show(out);
}
if tiny > 0.0 {
    // PF7696: refused at 2.5e-5 as too small to change the part
    out = round(out, edges_at([[O, O + 10.0, O]]), tiny);
    expect(out, #{ check: "clean", solids: 1 });
    show(out);
}
if wall > 0.0 {
    out = shell(out, [[O + 15.0, O + 10.0, O]], wall);
    if wall == 0.4 && chamfered <= 0.00002 && tiny <= 0.000025 {
        expect(out, #{ check: "clean", solids: 1, volume: [591.735, 0.001] });
    } else {
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
}

sweep("chamfer", #{ chamfer: [0.00002, 0.0001, 0.001] });
sweep("tiny", #{ tiny: [0.000025, 0.0001, 0.001] });

gate(#{ wall: 0.4 });
gate(#{ chamfer: 0.00002, tiny: 0.000025, wall: 0.4 });
gate(#{ chamfer: 0.00002 });
gate(#{ tiny: 0.000025 });
