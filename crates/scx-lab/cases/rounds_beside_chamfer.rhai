// Written for solidcorex. Apache-2.0.
// A user's design (45, 2026-12-26) from its plain values (PF9589): a cube of 20 whose upright edge
// at (20, 0) is chamfered `n` at 45 degrees, then the two top edges beside the chamfer, along
// (20, y, 20) and (x, 0, 20), are rounded `r` in one blend. The chamfer's own top edge stays sharp.
//
// What the sliders change: the two rounds meet on the chamfer's top edge, whose length is
// n sqrt(2). While r is small both run out on the chamfer apart, a piece of the sharp edge between them;
// as r grows they meet on it. The section of each round on the chamfer's plane is half an ellipse r sqrt(2) wide,
// so the rounds meet on it at r = n / 2: past that they trim each other.
//
// Volume for r <= n, in closed form. With u and v the depths from the two sides, a round takes
// s(u) = r - sqrt(r^2 - (r - u)^2) off the top at depth u, for v from n - u to 20:
//   k r^2 (20 - n) + m r^3 each, k = 1 - pi/4, m = 5/6 - pi/4,
// and where both reach, u + v > n and both below r, only the deeper is taken: the other,
//   2 times the integral of s(u) (2 u - n) over u from n / 2 to r, was counted twice.

describe("rounds_beside_chamfer", "A cube's upright edge chamfered, then the two top edges beside the chamfer rounded: the rounds end apart on the chamfer or run into each other over it");

let r = param("r", 1.5, #{ min: 0.25, max: 8.0, unit: "mm" });
let n = param("n", 4.0, #{ min: 1.0, max: 8.0, unit: "mm" });

let cube = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 20.0, 20.0, 20.0);
let cut = chamfer(cube, between(face(cube, "+x"), face(cube, "-y")), n);
expect(cut, #{ check: "clean", faces: 7, volume: [8000.0 - 10.0 * n * n, 0.000001] });
show(cut);
let out = round(cut, edges_at([[20.0, 10.0 + n / 2.0, 20.0], [10.0 - n / 2.0, 0.0, 20.0]]), r);
if r <= n {
    let gone = 2.0 * ((1.0 - pi() / 4.0) * r * r * (20.0 - n) + (5.0 / 6.0 - pi() / 4.0) * r * r * r);
    let t = r - n / 2.0;
    if t > 0.0 {
        let q = sqrt(r * r - t * t);
        let g = (t * q + r * r * asin(t / r)) / 2.0;
        gone -= 2.0 * (r * t * t - 2.0 * t * g + 2.0 * (r * r * r - q * q * q) / 3.0);
    }
    expect(out, #{ check: "clean", faces: 9, volume: [8000.0 - 10.0 * n * n - gone, 0.00001] });
} else {
    expect(out, #{ check: "clean", faces: 9 });
}
show(out);
gate(#{});
