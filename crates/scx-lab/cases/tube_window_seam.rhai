// Written for solidcorex. Apache-2.0.
// A user's design (51, 2026-12-26) from its plain values (PF9589): a cylinder of radius 10, 20 high
// about the origin, a window 5 high cut in from its -y side with its sides through the axis and
// (+-6, -8), and a tapered bore, radius 6 at the top, widening 5 degrees downwards. Every edge of
// the window is rounded `r` in one blend. `seam` turns the cylinder, and with it only its seam.
//
// What the sliders change: nothing may change with the seam. It stands clear of the window
// (90), crosses it (-90) or lies on its corner (-53.130102 = -acos(6/10)), and the solid is the
// same each time. With `r` the window's rounds grow till they meet across its height.
// With NURBS faces and the seam on the window's corner scx's body is invalid, and takes minutes: no
// point here (PF9776).
// The case opens without them, as a default has to build on both kernels and in both modes: Prove takes minutes over the rounds.

describe("tube_window_seam", "A cylinder with a tapered bore and a window, all the window's edges rounded, the cylinder's seam clear of the window, across it or on its corner");

let seam = param("seam", 90.0, #{ min: -180.0, max: 180.0, unit: "deg" });
let r    = param("r", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let rod = cylinder(frame([0.0, 0.0, -10.0], up, [cos_deg(seam), sin_deg(seam), 0.0]), 10.0, 20.0);
let window = extruded(frame([0.0, 0.0, -2.5], up, x), polygon([[0.0, 0.0], [-12.0, -16.0], [12.0, -16.0]]), 5.0);
let bore = tapered(frame([0.0, 0.0, 10.0], [0.0, 0.0, -1.0], x), disc([0.0, 0.0], 6.0), 20.0, -5.0);
let body = subtract(subtract(rod, window), bore);
// the window's section is the sector of angle 2 asin(0.6); its share of the wall goes
let t5 = sin_deg(5.0) / cos_deg(5.0);
let wide = |a, b| pi() / 3.0 / t5 * (b * b * b - a * a * a);
let all = pi() * 2000.0 - wide.call(6.0, 6.0 + 20.0 * t5);
let slot = asin(0.6) / pi() * (pi() * 500.0 - wide.call(6.0 + 7.5 * t5, 6.0 + 12.5 * t5));
expect(body, #{ check: "clean", volume: [all - slot, 0.00001] });
show(body);
if r > 0.0 {
    let out = round(body, [convex(window), concave(window)], r);
    expect(out, #{ check: "clean" });
    show(out);
}
gate(#{});
