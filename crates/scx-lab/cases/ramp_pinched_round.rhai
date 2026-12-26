// Written for solidcorex. Apache-2.0.
// From Brett's design 5 (2026-12-21, user case 05, "a weird fillet at the front"), re-made from its
// plain values. The peer's case folder has both kernels' results on plain-value SolidCraft scripts.
//
// Rows (12-21): PF6356 this case; PF6357 the round's end under the continued ramp plane (the design
// point and every r below the crease width: material left); PF6358 r >= 6 refused by scx
// (blend_end_faces), built by the pin.
//
// The shape (the design's frame moved so the round's edge is x 0, z H, y 0..W):
//   plate  x 0..40, y 0..W, z 0..H (W 40, H 20).
//   block  on the plate's back strip y W-S..W (S 15), z H..H+T (T 20), its x = 0 end cut by a RAMP:
//          the plane through the CREASE line, which starts at (gap, W, H) and runs towards -y at
//          `crease` degrees off the edge (towards +x), rising at `ramp` degrees away from the edge:
//          normal (-sin ramp cos crease, -sin ramp sin crease, cos ramp); the piece below is kept.
//          With gap 0 (the design) the crease starts at the round edge's back end vertex, so the
//          plate's top face beside the edge narrows to a point there: its width (W - y) tan(crease)
//          falls below r for y > W - r / tan(crease) (26.26 at r 5, crease 20).
//   round  r on the plate's side x = 0 / top z = H edge (the whole edge, y 0..W).
//
// The subject: where the top face beside the round narrows below r, the ball must ride over the
// concave crease onto the ramp: side face + top face (the cylinder), then side face + crease line,
// then side face + ramp, its foot line on the side face rising towards the back, ending on the back
// face y = W. Both kernels instead end the round under the ramp plane CONTINUED down through the
// plate's corner: a flat facet from the corner (0, W, H) down to the round's foot (0, 14.68, 15 at
// r 5), the cylinder dying out in an elliptical tip under it. The facet leaves material
// beside the side face and, over the crease, cuts a little past the ball.
//
// Truth (k = 1 - pi/4; volumes removed from the unrounded body, whose volume is exact: the plate,
// 32000, plus the block box cut by one plane, the box-and-half-space formula in
// tests/ramp_pinched_round.rs; 37654.554357 at the design):
//   gap >= r, or no ramp reaching the edge (control): the top face is never narrower than r; the round
//     is the plain cylinder and removes k r^2 W exactly (r 5: 214.601837, r 2: 34.336294). Both
//     kernels to 1e-6.
//   gap < r, intended: the round of the SELECTED edge. The ball stays on the side face and rolls
//     from the top face over the crease onto the ramp; side, top, crease and ramp are carried on
//     past y 0 and y W and the result cut back to the end faces. The material between the ball's
//     two contact lines goes; the ramp past the contact stays; no other edge is rounded. With
//     s = (r - gap) cos crease + (y - W) sin crease the ball centre (r, y, z) has
//       s <= 0: z = H - r;  0 < s < r sin ramp: z = H - sqrt(r^2 - s^2) (on the crease);
//       past that: z = H + (s sin ramp - r) / cos ramp (on the ramp),
//     and z is also the height of the contact line on the side face at that y: at the design 15 up
//     to y 26.262613, on the ramp from y 33.572124, 16.939156 at y 40.
//     Where it holds: gap < r <= gap + S tan crease (5.459553 at the design), so that the ball
//     leaves the top face at or behind the block's front face, y W - S. NO target outside that.
//     Volumes removed (tests/ramp_pinched_round.rs integrates the envelope; numerical, not proved
//     bounds, steady to about 2e-6 in the step):
//       r  1: 8.360798   2: 32.550092   3: 71.228229   4: 123.055557   4.9: 179.835490   5: 186.692426
//     sweeps at r 5 (r 2): ramp 15 195.071332 (33.086342), 45 183.594716 (32.351838),
//     60 182.698850 (32.294503); crease 10 none (30.535089), 45 206.416379 (33.812425),
//     70 213.222433 (34.248012); gap 1 197.002306, 3 211.692319, 4.9 214.601396, 5 = k r^2 W.
//     A body is right only with its contact lines and the kept ramp checked beside its volume
//     (the_ball_rides_onto_the_ramp, PF6357): today's error changes sign on steep ramps.
//     Diagnostic only: tests/data/ramp_pinched_round/open.c, an r-ball opening summed over columns.
//     With the same local supports it converges to these numbers. The full opening of the solid is
//     NOT the target: it also rounds the block's front edge at y W - S, which nobody selected,
//     inside x < r and already below the limit above (r 5, ramp 60: 0.033 more removed).
//   r 6, 8 at gap 0, and r 5 at crease 10: past the limit. Build checks only; no shape or volume
//     is claimed.
//   gap 0 before PF9065 (12-22: scx and the pin, identical to 1e-6), wrong: the cylinder round united with the material
//     under the continued ramp plane: removes r 1: 8.209620, r 2: 31.340669, r 3: 67.146429,
//     r 4: 113.380182, r 5: 167.795209 (PF6357).
//     Since PF9065 scx stops the plane at the block's front face (y W - S): at r 5 it removes 168.666024,
//     the 0.870815 kept in front of the block gone, and is still wrong behind it.
//   r 6, 8 (gap 0): scx refuses (blend_end_faces: "the end faces' shared edge does not cross the
//     round along the edge at one point", PF6358); the pin builds the same continued-ramp kind
//     (r 8 removes 383.79). gap 6 with r 8 (< r again) refuses on scx in the peer's scripts.
//
// Known from the sweeps (12-21, pin 784a872481):
//   gap 1, 3, 4.9 at r 5: scx refuses blend_too_large, the pin builds (removes 182.524988 /
//     205.309796 / 213.022378; intended 197.002306 / 211.692319 / 214.601396).
//   crease 10, r 2: both build, different bodies (pin 11 faces removes 28.350351, scx 10 faces
//     28.336435; intended 30.535089). ramp 15, r 5: both refuse (pin TooLarge, scx
//     blend_end_faces; intended 195.071332).
//   Steep ramps: the continued plane removes MORE than intended (ramp 60, r 5: 188.024561 vs
//     182.698850), the round dug down to the cylinder where the ball rides up.
//   nurbs on: scx refuses blend_end_faces wherever gap < r; the pin builds the analytic body.
//   keep_edges and roll_past give identical results at every r (the app passes one edge, r and the
//     overflow, no end style).

describe("ramp_pinched_round", "A plate's edge rounded where its top face narrows to a point against a ramp rising from a crease at the edge's end");

let r      = param("r", 5.0, #{ min: 0.5, max: 12.0, unit: "mm" });
let ramp   = param("ramp", 30.0, #{ min: 10.0, max: 75.0, unit: "deg" });
let crease = param("crease", 20.0, #{ min: 5.0, max: 80.0, unit: "deg" });
let gap    = param("gap", 0.0, #{ min: 0.0, max: 10.0, unit: "mm" });

let W = 40.0; let H = 20.0; let S = 15.0; let T = 20.0;
let x  = [1.0, 0.0, 0.0];
let up = [0.0, 0.0, 1.0];
let plate = box(frame([0.0, 0.0, 0.0], up, x), 40.0, W, H);
// the block overhangs the side face by 1 so no face of it lies on the plate's x = 0 face
let block = box(frame([-1.0, W - S, H], up, x), 41.0, S, T);

// the crease's direction d (towards -y, leaning +x), the ramp's normal n, and e = n x d (the
// cutter's y): the cutter is the 200 x 200 x 100 box above the ramp, centred on the crease's start
let d  = [sin_deg(crease), -cos_deg(crease), 0.0];
let n  = [-sin_deg(ramp) * cos_deg(crease), -sin_deg(ramp) * sin_deg(crease), cos_deg(ramp)];
let e  = [-n[2] * d[1], n[2] * d[0], n[0] * d[1] - n[1] * d[0]];
let o  = [gap - 100.0 * d[0] - 100.0 * e[0], W - 100.0 * d[1] - 100.0 * e[1], H - 100.0 * d[2] - 100.0 * e[2]];
let cutter = box(frame(o, n, d), 200.0, 200.0, 100.0);
let body = union(plate, subtract(block, cutter));
if gap == 0.0 && ramp == 30.0 && crease == 20.0 {
    // both kernels (the peer's D_base): 9 faces, 20 edges
    expect(body, #{ check: "clean", faces: 9, edges: 20, vertices: 13 });
} else {
    expect(body, #{ check: "clean" });
}
show(body);

let out = round(body, between(face(plate, "-x"), face(plate, "+z")), r);
expect(out, #{ check: "clean" });
show(out);

sweep("radius", #{ r: [1.0, 2.0, 3.0, 4.0, 4.9, 5.0, 6.0, 8.0] });
sweep("ramp",   #{ ramp: [15.0, 30.0, 45.0, 60.0], r: [2.0, 5.0] });
sweep("crease", #{ crease: [10.0, 20.0, 45.0, 70.0], r: [2.0, 5.0] });
sweep("gap",    #{ gap: [0.0, 1.0, 3.0, 4.9, 5.0, 6.0], r: [5.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in the
// viewer (`scx-lab record`). Brett's design is the default point.
gate(#{ });                 // the design: intended 186.692426 removed (PF6357: 167.795209 today)
gate(#{ gap: 6.0 });        // control: k r^2 W = 214.601837, both kernels
gate(#{ r: 2.0 });          // small round: intended 32.550092 (PF6357: 31.340669 today)
gate(#{ r: 6.0 });          // PF6358, a build check only: scx refuses, the pin builds
