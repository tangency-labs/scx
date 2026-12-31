// Written for solidcorex. Apache-2.0.
// Acid test 3, stages 1 to 7; the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a block 80 x 60 x 30, its corner at the origin.
//   pads     six blocks 3 x 3 x 2 on its top, centred on x 20, 40, 60 and y 20, 40.
//   drilled  a blind bore r 2.4585 down the middle from the top to z 10 (an M6x1 thread's minor
//            radius), and eight bores r 1.25 to z 20, 12 from it. Two of them
//            cut the edges of the middle pads.
//   threaded in the bore's top 15, the basic M6x1 groove: 0.125 wide at r 3, its flanks at 60 degrees,
//            run on to r 2.3 inside the bore, 15 turns up from z 15, the last out through the top.
//   slot     in place of the bores, not of the acid test: one slot 2.5 wide with round ends, down to
//            z 20, its middle line x 40 from y 12 to y 18: its end cuts the edge of a middle pad.
//   notch    half a bore r 1.5, 4 deep, out of the top edge y 0, its side `notch` clear of the side x 0.
//   wall     a closed shell. The test's is 1.2.
//   rounds   0.5 on the block's top outline, after the shell.
//
// Truth: derived from the dimensions, no kernel in it.
//   pads + drilled                143330.577
//   the same + notch              143316.440   (at any clearance)
//   the same + thread             143258.774   (the groove takes 57.666, cut off at the top)
//   the whole, wall 1.2, rounds    22421 +- 1    (the groove grown by the wall is wider than the
//                                 pitch, so the bore's own wall in the void is r 4.2 there; how the
//                                 groove begins is left out)
//   the top outline's rounds take 14.974, with the notch 15.003: every wall is upright, so at each depth
//                                 the outline is drawn in by one distance
//   pads, wall 1.2                 20738.304
//   pads, wall 1.2, rounds         20723.330
//   pads + drilled, wall 1.2      22311.894   (the void is the block's, less the bores grown by the
//                                 wall; two of them take the middle pads' columns whole)
//   pads + drilled, wall 0.5       9438.413   (there each of the two leaves 2.701 mm2 of its pad's 4)
//   pads + drilled + thread, wall 0.1   1922.097   (thinner than the 0.2157 at which the grown turns
//                                 meet: the groove grown by the wall, its blunt start on the bore's
//                                 seam moved past it, its end cut off at the top)
//   pads + drilled + notch, wall 1.2   22309.933   (the notch 1e-5 clear: its half bore, 14.137, goes,
//                                 and the void loses the bore grown by the wall, 4 deep, where it
//                                 reaches past the moved side and front: 3.043972 x 4)
//   pads + slot                   143906.436
//   pads + slot, wall 1.2          21020.034   (the slot grown takes its pad's column whole)
//
// The notch at 1e-5 leaves a wall as thick as the resolution along a line; scx closes it there, with a
// warning (PF8251).

describe("acid_3_padded_block", "Acid test 3: a padded block, drilled, notched 1e-5 from a corner, shelled closed, its outline rounded.");

let drilled = choice("drilled", "yes", ["yes", "no", "slot"]);
let threaded = choice("threaded", "no", ["no", "yes"]);      // with the bores
let notch   = param("notch", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });    // the test's is 1e-5; 0: no notch
let wall    = param("wall", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });     // the test's is 1.2; 0: no shell
let rounds  = choice("rounds", "no", ["no", "yes"]);

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];

let out = box(frame([0.0, 0.0, 0.0], up, x), 80.0, 60.0, 30.0);
for px in [20.0, 40.0, 60.0] {
    for py in [20.0, 40.0] {
        out = union(out, box(frame([px - 1.5, py - 1.5, 30.0], up, x), 3.0, 3.0, 2.0));
    }
}
expect(out, #{ check: "clean", solids: 1, volume: [144108.0, 0.001] });
show(out);

let truth = 144108.0;
if drilled == "yes" {
    out = subtract(out, cylinder(frame([40.0, 30.0, 10.0], up, x), 2.4585, 20.0));
    truth = 143330.577;
    if threaded == "yes" {
        let half = 0.0625 + 0.7 * tan(pi() / 6.0);    // of the groove's width at r 2.3
        let mid = 15.0 + half;
        out = subtract(out, screw(frame([40.0, 30.0, 0.0], up, x),
            polygon([[2.3, mid - half], [3.0, mid - 0.0625], [3.0, mid + 0.0625], [2.3, mid + half]]), 1.0, 15.0));
        truth -= 57.666;
    }
    for k in 0..8 {
        let a = 45.0 * k;
        out = subtract(out, cylinder(frame([40.0 + 12.0 * cos_deg(a), 30.0 + 12.0 * sin_deg(a), 20.0], up, x), 1.25, 12.0));
    }
    expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    show(out);
}
if drilled == "slot" {
    let tool = union(cylinder(frame([40.0, 12.0, 20.0], up, x), 1.25, 12.0), cylinder(frame([40.0, 18.0, 20.0], up, x), 1.25, 12.0));
    tool = union(tool, box(frame([38.75, 12.0, 20.0], up, x), 2.5, 6.0, 12.0));
    out = subtract(out, tool);
    truth = 143906.436;
    expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    show(out);
}
if notch > 0.0 {
    out = subtract(out, cylinder(frame([1.5 + notch, 0.0, 26.0], up, x), 1.5, 6.0));
    truth -= 14.137;
    expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    show(out);
}
if wall > 0.0 {
    // with the bores (PF7693, PF8975) and with the slot (PF9004) solidcore refuses here; with the
    // thread, from the wall 0.2157 on its grown turns meet and its groove is taken off in bands
    // (PF10713, PF10146), where solidcore refuses
    out = shell(out, [], wall);
    if threaded == "yes" && notch == 0.00001 && wall == 1.2 && rounds == "yes" {
        truth = 0.0;    // held after the rounds
        expect(out, #{ check: "clean", solids: 1 });
    } else if threaded == "no" && notch == 0.0 && (wall == 1.2 || (wall == 0.5 && drilled == "yes")) {
        truth = if wall == 0.5 { 9438.413 } else if drilled == "yes" { 22311.894 } else if drilled == "slot" { 21020.034 } else { 20738.304 };
        expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    } else if threaded == "no" && notch == 0.00001 && wall == 1.2 && drilled != "slot" {
        truth = if drilled == "yes" { 22309.933 } else { 20736.343 };
        expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    } else if threaded == "yes" && notch == 0.0 && wall == 0.1 {
        truth = 1922.097;
        expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.001] });
    } else if threaded == "yes" && notch == 0.0 && wall == 1.2 {
        truth = 22438.606;    // drilled_shell's, less the groove's 57.666 of the block, and the grown groove's 184.378 out of the void
        expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    } else {
        truth = 0.0;    // not derived
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
}
if rounds == "yes" {
    // all of the top's outline, as the test says it: with the notch its arc too, and what it
    // leaves of the edge beside it, which no point tells from its neighbours at 1e-5 (PF11176)
    out = round(out, outline_at([[10.0, 10.0, 30.0]]), 0.5);
    if threaded == "yes" && notch == 0.00001 && wall == 1.2 {
        expect(out, #{ check: "clean", solids: 1, volume: [22421.0, 1.0] });
    } else if truth > 0.0 && (notch == 0.0 || notch == 0.00001) {
        let off = if notch == 0.0 { 14.974 } else { 15.003 };
        expect(out, #{ check: "clean", solids: 1, volume: [truth - off, 0.01] });
    } else {
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
}

sweep("notch", #{ notch: [0.0, 0.00001, 0.00002, 0.0001, 0.001] });
sweep("wall", #{ drilled: ["yes", "no"], wall: [0.5, 1.2, 2.0] });

gate(#{ });
gate(#{ notch: 0.00001 });
gate(#{ wall: 1.2 });
gate(#{ threaded: "yes", notch: 0.00001, wall: 1.2, rounds: "yes" });
gate(#{ drilled: "no", wall: 1.2, rounds: "yes" });
