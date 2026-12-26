// Written for solidcorex. Apache-2.0.
// Acid test 3, stages 1 to 7. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a block 80 x 60 x 30, its corner at the origin.
//   pads     six blocks 3 x 3 x 2 on its top, centred on x 20, 40, 60 and y 20, 40.
//   drilled  a blind bore r 2.4585 down the middle from the top to z 10 (the test cuts an M6x1 thread in
//            its top 15: not in the lab yet), and eight bores r 1.25 to z 20, 12 from it. Two of them
//            cut the edges of the middle pads.
//   slot     in place of the bores, not of the acid test: one slot 2.5 wide with round ends, down to
//            z 20, its middle line x 40 from y 12 to y 18: its end cuts the edge of a middle pad.
//   notch    half a bore r 1.5, 4 deep, out of the top edge y 0, its side `notch` clear of the side x 0.
//   wall     a closed shell. The test's is 1.2.
//   rounds   0.5 on the block's top outline, after the shell.
//
// Truth: derived from the dimensions, no kernel in it.
//   pads + drilled                143330.577
//   the same + notch              143316.440   (at any clearance)
//   pads, wall 1.2                 20738.304
//   pads, wall 1.2, rounds         20723.330
//   pads + drilled, wall 1.2      22311.894   (the void is the block's, less the bores grown by the
//                                 wall; two of them take the middle pads' columns whole)
//   pads + drilled, wall 0.5       9438.413   (there each of the two leaves 2.701 mm2 of its pad's 4)
//   pads + slot                   143906.436
//   pads + slot, wall 1.2          21020.034   (the slot grown takes its pad's column whole)
//
// The notch at 1e-5 leaves a sliver of wall 1e-5 thick at its rim, which is thinner than the
// resolution, so scx refuses it. That is the resolution rule at work, no fault with a row.

describe("acid_3_padded_block", "Acid test 3: a padded block, drilled, notched 1e-5 from a corner, shelled closed, its outline rounded. The notch at 1e-5 is under the resolution. Not in the lab yet: the M6x1 thread");

let drilled = choice("drilled", "yes", ["yes", "no", "slot"]);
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
    for k in 0..8 {
        let a = 45.0 * k;
        out = subtract(out, cylinder(frame([40.0 + 12.0 * cos_deg(a), 30.0 + 12.0 * sin_deg(a), 20.0], up, x), 1.25, 12.0));
    }
    truth = 143330.577;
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
    // refused at 1e-5: what is left between the notch and the side x 0 is thinner than the resolution
    out = subtract(out, cylinder(frame([1.5 + notch, 0.0, 26.0], up, x), 1.5, 6.0));
    truth -= 14.137;
    expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    show(out);
}
if wall > 0.0 {
    // with the bores solidcore refuses here (PF7693, PF8975); with the slot scx does too (PF9004)
    out = shell(out, [], wall);
    if notch == 0.0 && (wall == 1.2 || (wall == 0.5 && drilled == "yes")) {
        truth = if wall == 0.5 { 9438.413 } else if drilled == "yes" { 22311.894 } else if drilled == "slot" { 21020.034 } else { 20738.304 };
        expect(out, #{ check: "clean", solids: 1, volume: [truth, 0.01] });
    } else {
        truth = 0.0;    // not derived
        expect(out, #{ check: "clean", solids: 1 });
    }
    show(out);
}
if rounds == "yes" {
    out = round(out, edges_at([[33.0, 0.0, 30.0], [80.0, 33.0, 30.0], [33.0, 60.0, 30.0], [0.0, 33.0, 30.0]]), 0.5);
    if truth > 0.0 && notch == 0.0 {
        expect(out, #{ check: "clean", solids: 1, volume: [truth - 14.974, 0.01] });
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
gate(#{ drilled: "no", wall: 1.2, rounds: "yes" });
