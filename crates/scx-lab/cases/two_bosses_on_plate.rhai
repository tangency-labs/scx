// Written for solidcorex. Apache-2.0.
// A user's design (43, 2026-12-26) from its plain values (PF9589): a plate 63 x 24 x 10 with its
// upright corners rounded 10 and two bosses 20 high on it, boss A (d 20, its wall leaning in by
// `lean` degrees) at x -16.5 and boss B (d 15, straight) at x 13.5, both on the plate's middle
// line. Each boss's foot is rounded, A by `foot_a` and then B by `foot_b`; 0 leaves it sharp.
//
// What the sliders change. The foot of a boss of radius R whose wall leans in by `lean` rounds
// to R + r tan(45 - lean/2) on the plate's top, and the plate ends 12 from its middle line:
//   boss A runs over the plate's long sides past r = 2 / tan(42.5 deg) = 2.182617,
//   boss B past r = 4.5 (each builds some way past it). Up to there the foot is a whole ring, past it the plate's long sides
//   cut it, and past r 5.5 / tan(42.5 deg) it would meet boss B's ring.
//
// Volumes in closed form (tests: none of it from a kernel): the plate (63 24 - (4 - pi) 100) 10,
// the frustum, the cylinder pi 7.5^2 20, and each whole ring by Pappus. Past the sides the ring
// is cut, so no volume is claimed there. The allowance, 0.001 mm^3, is for the NURBS form, whose foot is
// fitted (2.3e-4 off).
// The design asks for 5 and 8. The sliders end past those, where the two feet run into each other: 5 and
// 8 together reach 14.58 + 15.5 of the 30 between the bosses.

describe("two_bosses_on_plate", "Two bosses on a narrow plate, one tapered, their feet rounded until the rounds run over the plate's long sides");

let foot_a = param("foot_a", 2.0, #{ min: 0.0, max: 8.0, unit: "mm" });
let foot_b = param("foot_b", 4.0, #{ min: 0.0, max: 10.0, unit: "mm" });
let lean   = param("lean", 5.0, #{ min: 0.0, max: 15.0, unit: "deg" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let block = box(frame([-31.5, -12.0, 0.0], up, x), 63.0, 24.0, 10.0);
let a = tapered(frame([-16.5, 0.0, 10.0], up, x), disc([0.0, 0.0], 10.0), 20.0, lean);
let b = cylinder(frame([13.5, 0.0, 10.0], up, x), 7.5, 20.0);
let body = union(union(block, a), b);
let corners = [between(face(block, "-x"), face(block, "-y")), between(face(block, "+x"), face(block, "-y")),
               between(face(block, "-x"), face(block, "+y")), between(face(block, "+x"), face(block, "+y"))];
let plate = round(body, corners, 10.0);

let slope = sin_deg(lean) / cos_deg(lean);
let top = 10.0 - 20.0 * slope;
let volume = (63.0 * 24.0 - (4.0 - pi()) * 100.0) * 10.0
    + pi() * 20.0 / 3.0 * (100.0 + 10.0 * top + top * top) + pi() * 7.5 * 7.5 * 20.0;
expect(plate, #{ check: "clean", faces: 14, volume: [volume, 0.00001] });
show(plate);

// The foot's ring about the boss's axis: the kite between the corner, the two contacts and the
// ball's centre, less the ball's sector, each turned about the axis at its centroid.
let ring = |R, r, lean| {
    let half = 45.0 - lean / 2.0;           // half the angle the ball's centre sees
    let t = r * sin_deg(half) / cos_deg(half);
    // both triangles by their corners: (R, 0), (R + t, 0), (R + t, r) and (R, 0), (R + t, r), wall foot
    let wall = [R - t * sin_deg(lean), t * cos_deg(lean)];
    let one = r * t / 2.0;
    let first = one * (R + (R + t) + (R + t)) / 3.0;
    let second = one * (R + (R + t) + wall[0]) / 3.0;
    // the sector of angle 2 half about (R + t, r), its middle towards the corner
    let phi = half * pi() / 180.0;
    let area = r * r * phi;
    let reach = 2.0 * r * sin(phi) / (3.0 * phi);
    let sector = area * (R + t - reach * sin_deg(half));
    2.0 * pi() * (first + second - sector)
};
let out = plate;
let faces = 14;
let whole = true;
if foot_a > 0.0 {
    let inside = foot_a * sin_deg(45.0 - lean / 2.0) / cos_deg(45.0 - lean / 2.0) < 2.0;
    whole = inside;
    out = round(out, between(face(block, "+z"), a), foot_a);
    faces += 1;
    volume += ring.call(10.0, foot_a, lean);
    if whole { expect(out, #{ check: "clean", faces: faces, volume: [volume, 0.001] }); } else { expect(out, #{ check: "clean" }); }
    show(out);
}
if foot_b > 0.0 {
    whole = whole && foot_b < 4.5;
    out = round(out, between(face(block, "+z"), b), foot_b);
    faces += 1;
    volume += ring.call(7.5, foot_b, 0.0);
    if whole { expect(out, #{ check: "clean", faces: faces, volume: [volume, 0.001] }); } else { expect(out, #{ check: "clean" }); }
    show(out);
}
gate(#{});
