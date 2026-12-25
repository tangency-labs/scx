// Written for solidcorex. Apache-2.0.
// Acid test 2, stage 5 (PF7687). The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a smooth closed spline outline (C2, its parameter the chord length) through eight
// points, 120 by about 75, one curve, extruded 25 up: one side wall.
//   round   3 on the whole top outline.
//   bosses  four cylinders r 3, 10 high, on the top at (+-30, +-12).
//   draft   the side wall leaned 3 degrees outward as it rises, about z 0, after the round: the
//           round has to follow the wall.
//   shell   a wall of `wall` inside the faces, the bottom (z 0) open.
//   vented  a bore r 2 through each boss (stage 6), after the shell.
// Not in the lab yet: stages 7 and 8, the body mirrored in x 80 and the two joined by a bar.
//
// Truth: volumes after the shell (1.5), derived from the dimensions, no kernel in it. The section
// at any height is the outline moved out by d, of area A + P d + pi d^2 (A the outline's area, P
// its length), d followed up the wall and then round the ball (3 outside, 1.5 in the void). Each
// boss adds pi 10 (9 - 2.25). Allowance 0.05.
//   extrusion                     22028.963
//   round                         21573.809
//   round + bosses                22422.039
//   draft                         22790.346
//   round + draft                 22263.864   (the smallest body refused before PF7687)
//   round + bosses + draft        23112.094   (the acid test's own stage 5)
//   the same, vented              22816.784   (each bore takes pi (4 - 2.25) 10 + pi 4 1.5)

describe("acid_2_spline_tray", "Acid test 2: a spline outline extruded, its top rounded, its side drafted outward, shelled 1.5 from below. Fails today: rounded with lean and wall, nurbs on (PF7836)");

let rounded = choice("rounded", "no", ["yes", "no"]);
let bosses  = choice("bosses", "no", ["no", "yes"]);
let vented  = choice("vented", "no", ["no", "yes"]);      // with the bosses and a wall
let lean    = param("lean", 0.0, #{ min: 0.0, max: 10.0, unit: "deg" });     // outward, the test's is 3; 0: no draft
let wall    = param("wall", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });       // the test's is 1.5; 0: no shell

const H = 25.0;
let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let ground = frame([0.0, 0.0, 0.0], up, x);

let outline = closed_spline([[60.0, 0.0], [42.0, 30.0], [0.0, 40.0], [-42.0, 30.0],
                             [-60.0, 0.0], [-42.0, -28.0], [0.0, -35.0], [42.0, -28.0]]);
let out = tapered(ground, outline, H, 0.0);
expect(out, #{ check: "clean" });
show(out);

if rounded == "yes" {
    out = round(out, in_plane(out, [0.0, 0.0, H], up), 3.0);
    expect(out, #{ check: "clean" });
    show(out);
}
if bosses == "yes" {
    for at in [[30.0, 12.0], [-30.0, 12.0], [-30.0, -12.0], [30.0, -12.0]] {
        out = union(out, cylinder(frame([at[0], at[1], H], up, x), 3.0, 10.0));
    }
    expect(out, #{ check: "clean" });
    show(out);
}
if lean > 0.0 {
    // the middle of each of the outline's eight spans, 10 up: the whole side, taken whole however it is parted
    let side = [[54.85439875856491, 16.7461244722741, 10.0], [21.947805700526388, 38.1958535179058, 10.0],
                [-21.947805700526388, 38.1958535179058, 10.0], [-54.85439875856491, 16.7461244722741, 10.0],
                [-54.50420210309623, -15.886211715476287, 10.0], [-21.94656392172101, -34.364160238557034, 10.0],
                [21.94656392172101, -34.364160238557034, 10.0], [54.50420210309623, -15.886211715476287, 10.0]];
    out = draft(out, side, ground, -lean);
    expect(out, #{ check: "clean" });
    show(out);
}
if wall > 0.0 {
    // The round and the draft together build since PF7687. PF7836: with nurbs on scx refuses them here
    // (offset_unsupported_join).
    out = shell(out, [[0.0, 0.0, 0.0]], wall);
    let truth = switch `${rounded} ${bosses} ${lean} ${wall}` {
        "no no 0.0 1.5" => 22028.963,
        "yes no 0.0 1.5" => 21573.809,
        "yes yes 0.0 1.5" => 22422.039,
        "no no 3.0 1.5" => 22790.346,
        "yes no 3.0 1.5" => 22263.864,
        "yes yes 3.0 1.5" => 23112.094,
        _ => 0.0,    // not derived
    };
    if truth > 0.0 {
        expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.05] });
    } else {
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
    if vented == "yes" && bosses == "yes" {
        // stage 6: a bore r 2 through each hollow boss (its void r 1.5) and its roof
        for at in [[30.0, 12.0], [-30.0, 12.0], [-30.0, -12.0], [30.0, -12.0]] {
            out = subtract(out, cylinder(frame([at[0], at[1], -5.0], up, x), 2.0, 50.0));
        }
        if truth > 0.0 && wall == 1.5 {
            expect(out, #{ check: "clean", solids: 1, volume: [truth - 295.310, 0.05] });
        } else {
            expect(out, #{ check: "clean", solids: 1 });
        }
        show(out);
    }
}

sweep("features", #{ rounded: ["yes", "no"], bosses: ["no", "yes"], lean: [0.0, 3.0], wall: [1.5] });
sweep("lean", #{ rounded: ["yes"], lean: [0.5, 1.0, 3.0, 5.0], wall: [1.5] });
sweep("wall", #{ rounded: ["yes"], lean: [3.0], wall: [0.5, 1.5, 2.9, 3.1, 4.0] });

gate(#{ });
gate(#{ rounded: "yes", lean: 3.0, wall: 1.5 });
gate(#{ rounded: "yes", bosses: "yes", lean: 3.0, wall: 1.5 });
gate(#{ rounded: "yes", bosses: "yes", vented: "yes", lean: 3.0, wall: 1.5 });
gate(#{ lean: 3.0, wall: 1.5 });
gate(#{ rounded: "yes", wall: 1.5 });
gate(#{ rounded: "yes", bosses: "yes", wall: 1.5 });
gate(#{ wall: 1.5 });
gate(#{ rounded: "yes", bosses: "yes", lean: 3.0 });
