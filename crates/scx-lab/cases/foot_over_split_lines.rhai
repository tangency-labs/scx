// Written for solidcorex. Apache-2.0.
// A user's design (47, 2026-12-26) from its plain values (PF9589): a cube of 20 with a round boss
// (d 12, 10 high, its wall leaning in 5 degrees) on its top, the top face split by the lines of
// the boss's sketch: the square of 12 round the boss, which touches its foot in four points, and
// the square of `outer` round that. Then the boss's foot is rounded `r`. (The design has a boss of
// another outline on each of three sides too, none near this round.)
//
// What the sliders change: the round's contact on the top is the circle of radius
// 6 + r tan(42.5 deg). It crosses the inner square's sides near where they touch the foot as soon
// as there is a round; past radius 6 sqrt(2) (r 2.712) it holds the whole inner square; past
// outer / 2 (r 2.183 at 16) it crosses the outer square's sides.
// The lines only part the faces, so the solid is that of the unsplit cube.
// The case opens without that round, as a default has to build on both kernels and in both modes: solidcore refuses the round.

describe("foot_over_split_lines", "A tapered boss on a cube whose top is split by sketch lines round it, the foot rounded over the lines");

let r     = param("r", 0.0, #{ min: 0.0, max: 4.0, unit: "mm" });
let lines = choice("lines", "both", ["none", "inner", "both"]);
let outer = param("outer", 16.0, #{ min: 13.0, max: 19.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let cube = box(frame([-10.0, -10.0, -10.0], up, x), 20.0, 20.0, 20.0);
// the circle in the four arcs the square's sides cut it into where they touch it
let sag = 6.0 * (cos_deg(45.0) - 1.0);
let boss = tapered(frame([0.0, 0.0, 10.0], up, x),
    arcs([[6.0, 0.0], [0.0, 6.0], [-6.0, 0.0], [0.0, -6.0]], [sag, sag, sag, sag]), 10.0, 5.0);
let body = union(cube, boss);
if lines != "none" {
    body = imprint(body, box(frame([-6.0, -6.0, 5.0], up, x), 12.0, 12.0, 20.0));
}
if lines == "both" {
    body = imprint(body, box(frame([-outer / 2.0, -outer / 2.0, 5.0], up, x), outer, outer, 20.0));
}
// the cube, the frustum, and the foot's ring: the kite between corner, contacts and ball centre
// less the ball's sector, turned about the axis
let t5 = sin_deg(5.0) / cos_deg(5.0);
let e = 6.0 - 10.0 * t5;
let volume = 8000.0 + pi() * 10.0 / 3.0 * (36.0 + 6.0 * e + e * e);
expect(body, #{ check: "clean", volume: [volume, 0.00001] });
show(body);
if r > 0.0 {
    let t = r * sin_deg(42.5) / cos_deg(42.5);
    let phi = 42.5 * pi() / 180.0;
    let kite = r * t / 2.0 * ((6.0 + 2.0 * (6.0 + t)) + (12.0 + t + 6.0 - t * sin_deg(5.0))) / 3.0;
    let sector = r * r * phi * (6.0 + t - 2.0 * r * sin(phi) / (3.0 * phi) * sin_deg(42.5));
    let out = round(body, between(face(cube, "+z"), boss), r);
    expect(out, #{ check: "clean", volume: [volume + 2.0 * pi() * (kite - sector), 0.0001] });
    show(out);
}
gate(#{});
