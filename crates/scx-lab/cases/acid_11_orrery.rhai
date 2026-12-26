// Written for solidcorex. Apache-2.0.
// Acid test 11, the parts and their placing (PF9590); the point `final` is all the kernel does of the
// test. The shape is from the CAD acid tests of github.com/theironchef/cad-acid-tests (Apache-2.0), made
// here again from its plain dimensions.
//
// Three bodies, none joined:
//   base  a plate 160 x 100 x 10 with two pins r 3, 2 high, on its top at (-40, 0) and (13.5, 0).
//   ring  acid test 1 at its stage 3, a half torus of radii 30 and 8 with a boss under it and a notch
//         in its outer rim, its flat face at z 30, its axis through the first pin.
//   cam   acid test 2 at its stage 3, the spline outline 25 high with its top round and four bosses,
//         scaled by 0.25, bored r 1 on its axis, its foot at z 30, its axis through the second pin.
//   turn    the ring's turn; the cam turns three times as fast the other way.
//   nearer  how far the cam is moved towards the ring.
//   steps   `all`: besides the placing shown, the ring and the cam are asked at all 36 steps of the
//           drive, 0 to 350 degrees by 10.
//
// The kernel's stages here: 1 to 3, the parts and their places, and the question of stage 6, whether any
// two parts meet. The application's, not tested here: the joints of 2 and 3, the gear of 4 and the
// drive of 5. The turns the drive would give are worked out below instead.
//
// Truth: derived from the dimensions, no kernel in it.
//   base   160113.097   (160000 + 36 pi)
//   ring    18953.488   (1920 pi^2, the boss 5.387, less the notch 1.5396)
//   cam      2867.984   ((25 A - the round 602.160 + 360 pi) / 64 - 6.25 pi, A 7371.152744 the outline's
//                       area; the round takes P (9 - 9 pi / 4) - pi (45 - 13.5 pi), P 315.981424 its length)
// Distances: the cam's side stands straight up from z 30 and the ring only draws back above it, so the
// two are nearest in the plane z 30, rim to outline: over the outline, the least of the distance to
// (-40, 0) less 38, or to the notch's ends where the outline looks into it. The outline reaches 15.003217 from the
// cam's axis, so the least over every turn is 53.5 - 38 - 15.003217 = 0.496783, at the turn 359.681326;
// of the 36 steps the nearest are 0.498304 apart. There the way between the two is along x, so moving
// the cam by `nearer` takes just that off the distance. The ring's boss stands 18.1 over the plate
// and the cam 18 over its pin at every turn.
// Allowances: a kernel states a bracket of the distance and the whole of it is judged. The points found
// lie on the two bodies, so its upper end is close (scx's is the derived distance to 1e-8); the lower
// end, a proof about every pair of points, costs more the closer it is asked: 0.01 where shown, a tenth
// of the distance at the 36 steps.

describe("acid_11_orrery", "Acid test 11: a ring and a spline cam on a plate, turned as a gear would, half a millimetre apart; clear or overlapping by the distance itself. Fails today: just_over_shallow (PF9890)");

let turn   = param("turn", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let nearer = param("nearer", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });
let steps  = choice("steps", "shown", ["shown", "all"]);

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let o  = [0.0, 0.0, 0.0];

let base = box(frame([-80.0, -50.0, 0.0], up, x), 160.0, 100.0, 10.0);
base = union(base, cylinder(frame([-40.0, 0.0, 10.0], up, x), 3.0, 2.0));
base = union(base, cylinder(frame([13.5, 0.0, 10.0], up, x), 3.0, 2.0));
expect(base, #{ check: "clean", solids: 1, volume: [160113.097336, 0.001] });
show(base);

let ring = subtract(torus(frame(o, up, x), 30.0, 8.0),
                    box(frame([-100.0, -100.0, -100.0], up, x), 200.0, 200.0, 100.0));
ring = union(ring, cylinder(frame([29.984954243751982, 0.95001, -1.9], up, x), 0.95, 1.9));
ring = subtract(ring, cylinder(frame([0.0, 38.0, -1.0], up, x), 0.7, 4.0));
ring = moved(ring, [-40.0, 0.0, 30.0]);
expect(ring, #{ check: "clean", solids: 1, volume: [18953.487944, 0.001] });
show(ring);

let outline = closed_spline([[60.0, 0.0], [42.0, 30.0], [0.0, 40.0], [-42.0, 30.0],
                             [-60.0, 0.0], [-42.0, -28.0], [0.0, -35.0], [42.0, -28.0]]);
let cam = tapered(frame(o, up, x), outline, 25.0, 0.0);
cam = round(cam, in_plane(cam, [0.0, 0.0, 25.0], up), 3.0);
for at in [[30.0, 12.0], [-30.0, 12.0], [-30.0, -12.0], [30.0, -12.0]] {
    cam = union(cam, cylinder(frame([at[0], at[1], 25.0], up, x), 3.0, 10.0));
}
cam = scaled(cam, o, 0.25);
cam = subtract(cam, cylinder(frame([0.0, 0.0, -10.0], up, x), 1.0, 50.0));
cam = moved(cam, [13.5, 0.0, 30.0]);
expect(cam, #{ check: "clean", solids: 1, volume: [2867.984299, 0.001] });
show(cam);

// how far apart the two are at a step of the drive, by the cam's own turn; every 120 degrees of the
// ring's it is the same again, but at 270, where the notch faces the cam
let gaps = [0.498303896, 1.855303579, 4.453256652, 6.75, 4.453256652, 1.855303579,
            0.498303896, 1.655622719, 3.894623455, 5.5, 3.894623455, 1.655622719];
let gap_at = |k| if k == 27 { 6.755078289 } else { gaps[k % 12] };
let near_turn = 359.681326;
let near_gap = 0.496782700;

if steps == "all" {
    for k in 0..36 {
        let a = 10.0 * k;
        expect(turned(ring, [-40.0, 0.0, 0.0], up, a),
               #{ apart: [turned(cam, [13.5, 0.0, 0.0], up, -3.0 * a), gap_at.call(k), 0.1 * gap_at.call(k)] });
    }
}

if turn != 0.0 {
    ring = turned(ring, [-40.0, 0.0, 0.0], up, turn);
    cam = turned(cam, [13.5, 0.0, 0.0], up, -3.0 * turn);
}
if nearer != 0.0 {
    cam = moved(cam, [-nearer, 0.0, 0.0]);
}
if turn == near_turn {
    // (at the touch itself nothing is said: `near_gap` is rounded, and still leaves 2.6e-10 clear)
    let left = near_gap - nearer;
    if left > 1e-9 {
        expect(ring, #{ apart: [cam, left, if nearer == 0.0 { 0.01 } else { 0.004 }] });
    } else if left < -1e-9 {
        // PF9890: pushed in by 0.0032 scx leaves it undecided whether the two overlap; from 0.0062 it says so
        expect(ring, #{ overlaps: cam });
    }
} else if turn == 0.0 && nearer == 0.0 {
    expect(ring, #{ apart: [cam, gaps[0], 0.01] });
}
expect(base, #{ apart: [ring, 18.1, 0.2] });
expect(base, #{ apart: [cam, 18.0, 0.2] });

let all = bodies([base, ring, cam]);
expect(all, #{ check: "clean", solids: 3 });
show(all);

gate(#{ });
gate(#{ turn: 359.681326 });
gate(#{ turn: 359.681326, nearer: 0.49 });
gate(#{ turn: 359.681326, nearer: 0.51 });
