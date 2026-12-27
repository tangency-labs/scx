// Written for solidcorex. Apache-2.0.
// A user's design (52, 2026-12-26) from its plain values (PF9589): a cube of 20 about the origin
// with a bore cutting its side y = -10, radius 7.5 at mid height and widening `taper` degrees to
// both ends, so it has a waist. The four upright edges the bore leaves in the side are rounded
// `edge`, then the waist's edge between those rounds is rounded `waist`.
//
// What the sliders change: at the side the bore's half width is 7.5 at the waist and
// 7.5 + 10 tan(taper) (8.375 at 5 degrees) at the ends, so 1.625 of the side is left there. The round of an
// upright edge touches the side at x = sqrt((7.5 + z tan(taper) + edge / cos(taper))^2 - edge^2): from edge
// 1.7746 on that passes 10 before the end, so the round rides over the cube's upright edge there.

describe("waisted_bore_side", "A bore with a waist cut out of a cube's side, its upright edges rounded until they run over the cube's corners, then the waist rounded across them");

let edge  = param("edge", 0.5, #{ min: 0.0, max: 3.0, unit: "mm" });
let waist = param("waist", 0.5, #{ min: 0.0, max: 3.0, unit: "mm" });
let taper = param("taper", 5.0, #{ min: 1.0, max: 10.0, unit: "deg" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let cube = box(frame([-10.0, -10.0, -10.0], up, x), 20.0, 20.0, 20.0);
let upper = tapered(frame([0.0, -10.0, 0.0], up, x), disc([0.0, 0.0], 7.5), 10.0, -taper);
let lower = tapered(frame([0.0, -10.0, 0.0], [0.0, 0.0, -1.0], x), disc([0.0, 0.0], 7.5), 10.0, -taper);
let body = subtract(cube, union(upper, lower));
let s = sin_deg(taper) / cos_deg(taper);
let wide = 7.5 + 10.0 * s;
let volume = 8000.0 - pi() / 3.0 / s * (wide * wide * wide - 7.5 * 7.5 * 7.5);
expect(body, #{ check: "clean", faces: 9, volume: [volume, 0.00001] });
show(body);
let out = body;
if edge > 0.0 {
    out = round(out, [between(face(cube, "-y"), upper), between(face(cube, "-y"), lower)], edge);
    expect(out, #{ check: "clean" });
    show(out);
}
if waist > 0.0 {
    out = round(out, edges_at([[0.0, -2.5, 0.0]]), waist);
    expect(out, #{ check: "clean" });
    show(out);
}
gate(#{});
