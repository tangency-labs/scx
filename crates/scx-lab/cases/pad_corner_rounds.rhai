// Written for solidcorex. Apache-2.0.
// A user's design (2026-12-26, "no room for corner") from its plain values (PF9559, PF9560,
// PF9589): a plate 60 x 60 x 10 with a pad 30 x 30, `pad` high, on its middle. Two top edges of the pad that
// meet, alone or with the upright edge between them, are rounded `r` in one blend.
//
// What the sliders change: the top rounds reach r down the pad's sides, whose foot is `pad` below. Under
// that a strip of the side stays; past it `overflow` says what the round does: keep the
// pad's foot edge where it is, or roll past it onto the plate. The corner has to follow either way.
//
// Volumes: 36000 + 900 pad less the rounds; under `pad`, k = 1 - pi/4: the mitre of two rounds
// 2 k r^2 30 - (5/3 - pi/2) r^3, or, with the upright, 2 k r^2 (30 - r) + k r^2 (pad - r) + (1 - pi/6) r^3.

describe("pad_corner_rounds", "A flat pad on a plate, two of its top edges and the upright between them rounded by up to more than the pad's height");

let r        = param("r", 3.0, #{ min: 0.5, max: 8.0, unit: "mm" });
let pad      = param("pad", 4.0, #{ min: 1.0, max: 10.0, unit: "mm" });
let edges    = choice("edges", "corner", ["tops", "corner"]);
let overflow = choice("overflow", "keep_edges", ["keep_edges", "roll_past"]);

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let plate = box(frame([-30.0, -30.0, 0.0], up, x), 60.0, 60.0, 10.0);
let top = box(frame([-15.0, -15.0, 10.0], up, x), 30.0, 30.0, pad);
let body = union(plate, top);
let volume = 36000.0 + 900.0 * pad;
expect(body, #{ check: "clean", faces: 11, volume: [volume, 0.000001] });
show(body);
let picks = [between(face(top, "+x"), face(top, "+z")), between(face(top, "+y"), face(top, "+z"))];
if edges == "corner" { picks.push(between(face(top, "+x"), face(top, "+y"))); }
let out = round(body, picks, r, #{ overflow: overflow });
if r < pad {
    let k = 1.0 - pi() / 4.0;
    let gone = if edges == "tops" { 60.0 * k * r * r - (5.0 / 3.0 - pi() / 2.0) * r * r * r }
        else { 2.0 * k * r * r * (30.0 - r) + k * r * r * (pad - r) + (1.0 - pi() / 6.0) * r * r * r };
    expect(out, #{ check: "clean", faces: if edges == "tops" { 13 } else { 15 }, volume: [volume - gone, 0.00001] });
} else {
    expect(out, #{ check: "clean" });
}
show(out);
gate(#{});
