// Written for solidcorex. Apache-2.0.
// A user's design (44, 2026-12-26) from its plain values (PF9589): a cube of 20 about the origin
// with its corner (+x, -y, +z) cut away by a box that is tilted about the notch's inner corner
// (0, 0, -2): `tilt_x`, `tilt_y` and `tilt_z` degrees about x, then y, then z. Four edges of the
// cut are rounded one after the other, each a round of its own; 0 leaves one sharp:
//   back   the notch's -x wall with the cube's top     (the design: 1)
//   side   the notch's +y wall with the cube's top     (2)
//   front  the notch's floor with the cube's front     (1)
//   right  the notch's floor with the cube's right side (2)
//
// What the sliders change: `back` and `side` meet at the notch's upright inner edge, which leans, so
// one of two rounds of unlike radii has to end on the other; and with the tilts at 0 every wall
// stands square and the four rounds are plain cylinders.

describe("tilted_notch", "A cube with a tilted notch out of one corner; the notch's outer edges rounded one after another by unlike radii");

let tilt_x = param("tilt_x", -8.0, #{ min: -20.0, max: 20.0, unit: "deg" });
let tilt_y = param("tilt_y", -5.0, #{ min: -20.0, max: 20.0, unit: "deg" });
let tilt_z = param("tilt_z", 1.0, #{ min: -20.0, max: 20.0, unit: "deg" });
let back   = param("back", 1.0, #{ min: 0.0, max: 4.0, unit: "mm" });
let side   = param("side", 1.0, #{ min: 0.0, max: 4.0, unit: "mm" });
let front  = param("front", 1.0, #{ min: 0.0, max: 4.0, unit: "mm" });
let right  = param("right", 2.0, #{ min: 0.0, max: 4.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let o  = [0.0, 0.0, -2.0];
let cube = box(frame([-10.0, -10.0, -10.0], up, x), 20.0, 20.0, 20.0);
let notch = box(frame([0.0, -60.0, -2.0], up, x), 60.0, 60.0, 60.0);
let tilted = turned(turned(turned(notch, o, x, tilt_x), o, [0.0, 1.0, 0.0], tilt_y), o, up, tilt_z);
let out = subtract(cube, tilted);
expect(out, #{ check: "clean", faces: 9 });
show(out);
// a point of each edge: `n` the notch's own axis turned as the notch is, and the wall through `o`
// square to it, met where two of the coordinates are given
let turn = |v| {
    let y = v[1] * cos_deg(tilt_x) - v[2] * sin_deg(tilt_x);
    let z = v[1] * sin_deg(tilt_x) + v[2] * cos_deg(tilt_x);
    let xx = v[0] * cos_deg(tilt_y) + z * sin_deg(tilt_y);
    let zz = z * cos_deg(tilt_y) - v[0] * sin_deg(tilt_y);
    [xx * cos_deg(tilt_z) - y * sin_deg(tilt_z), xx * sin_deg(tilt_z) + y * cos_deg(tilt_z), zz]
};
let a = turn.call([1.0, 0.0, 0.0]);
let b = turn.call([0.0, 1.0, 0.0]);
let c = turn.call([0.0, 0.0, 1.0]);
let steps = [
    [[-(a[1] * -5.0 + a[2] * 12.0) / a[0], -5.0, 10.0], back],
    [[5.0, -(b[0] * 5.0 + b[2] * 12.0) / b[1], 10.0], side],
    [[5.0, -10.0, -2.0 - (c[0] * 5.0 - c[1] * 10.0) / c[2]], front],
    [[10.0, -5.0, -2.0 - (c[0] * 10.0 - c[1] * 5.0) / c[2]], right],
];
for step in steps {
    if step[1] > 0.0 {
        out = round(out, edges_at([step[0]]), step[1]);
        expect(out, #{ check: "clean" });
        show(out);
    }
}
gate(#{});
