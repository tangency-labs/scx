// Written for solidcorex. Apache-2.0.
// A drum r 20, h 20 with its top rim rounded 6, and a hole r 3 through it about (0, y), plain or
// with a 90 degree countersink of 2 (its cone from r 3 at z 17). At y 17 the hole touches the
// drum's wall from inside along a whole ruling. The curvature-continuous round leaves the wall as
// the fourth power of the height, so at the ruling's end, (0, 20, 14), the hole's edge on the round
// splits into two curves tangent to each other. PF8568.
//
// Truth, countersunk: discs of the round's section less circle lenses, summed over the height (no
// kernel in it). scx's sampled round is 0.0017 small in all (PF8822), so the allowance is 0.002.
//   y 16.999999   23642.272305586
//   y 17          23642.272337074
//   y 17.000001   23642.272368611
//   y 17.0001     23642.275536316
// scx builds y 17 under Sample only: the touch is read, not proved.

describe("drum_wall_touch", "A drum with a rounded rim and a hole that touches its wall from inside along a line");

let y    = param("y", 17.0, #{ min: 0.0, max: 17.5, unit: "mm" });
let rnd  = choice("round", "curvature", ["curvature", "circular", "none"]);
let hole = choice("hole", "countersunk", ["countersunk", "plain"]);

const UP = [0.0, 0.0, 1.0];
const X = [1.0, 0.0, 0.0];
let drum = cylinder(frame([0.0, 0.0, 0.0], UP, X), 20.0, 20.0);
let rim = in_plane(drum, [0.0, 0.0, 20.0], UP);
if rnd == "curvature" {
    drum = curvature_round(drum, rim, 6.0);
} else if rnd == "circular" {
    drum = round(drum, rim, 6.0);
}
let tool = if hole == "countersunk" {
    revolved(frame([0.0, y, 0.0], UP, X), polygon([[0.0, -20.0], [3.0, -20.0], [3.0, 17.0], [8.0, 22.0], [0.0, 22.0]]))
} else {
    cylinder(frame([0.0, y, -20.0], UP, X), 3.0, 60.0)
};
let out = subtract(drum, tool);
expect(out, #{ check: "clean" });
show(out);

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ y: 17.000001 });
gate(#{ y: 16.999999 });
