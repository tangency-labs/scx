// Written for solidcorex. Apache-2.0.
// A user's design (2026-12-26, "early cone extension") from its plain values (PF9565, PF9589): a block
// 30 x 30 x 20 with a cone boss on its middle, radius 10 at the foot, `tip` at the top, 15 high.
// One top edge of the block (y = -15) is rounded `r`.
//
// What the sliders change, the round's far rail lying at y = r - 15 on the top:
//   r <= 5    clear of the boss;
//   r > 5     the rail runs into the boss's foot (y -10): the round reaches under the boss, whose wall is
//             carried on down to it;
//   larger    the wall carried on comes out through the round a second time beside the first, and
//             a loose piece of it must not be kept.
// Volumes past 5: 18000 + pi 15 (100 + 10 tip + tip^2) / 3, less (1 - pi/4) r^2 30, plus what stands
// between the carried cone and the round, integrated outside the kernels (in the points' notes).

describe("cone_foot_round", "A block with a cone boss, one top edge rounded so far that the round runs under the boss: the cone's wall is carried on down to it");

let r   = param("r", 4.0, #{ min: 0.5, max: 18.0, unit: "mm" });
let tip = param("tip", 4.0, #{ min: 1.0, max: 10.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let block = box(frame([-15.0, -15.0, 0.0], up, x), 30.0, 30.0, 20.0);
let cone = tapered(frame([0.0, 0.0, 20.0], up, x), disc([0.0, 0.0], 10.0), 15.0, atan((10.0 - tip) / 15.0) * 180.0 / pi());
let body = union(block, cone);
let volume = 18000.0 + pi() * 5.0 * (100.0 + 10.0 * tip + tip * tip);
expect(body, #{ check: "clean", faces: 8, volume: [volume, 0.00001] });
show(body);
let out = round(body, between(face(block, "-y"), face(block, "+z")), r);
if r < 5.0 {
    expect(out, #{ check: "clean", faces: 9, volume: [volume - (1.0 - pi() / 4.0) * r * r * 30.0, 0.00001] });
} else {
    expect(out, #{ check: "clean" });
}
show(out);
gate(#{});
