// Written for solidcorex. Apache-2.0.
// A block 20 deep and 10 high, `w` wide at its foot, its side at x = w leaning in by `lean` about the
// foot. The upright edge across from that side is rounded by r, and the leaning edge beside it on
// the same wall too: one after the other in either order, or in one blend (issue #1309, PF11635).
//
// What the sliders show: while the wall is wide, a piece of its sharp top edge stays between the
// two rounds; narrower than r + r / cos(lean) at the top, the rounds trim each other over it. At a
// top just 2 r wide (w 20, lean 45, r 5) the leaning round's end on the side lies on the circle of
// the upright round's top arc.
//
// The volume, by integration without a kernel. At a distance s inside its own side a round takes
// g(s) = r - sqrt(r^2 - (r - s)^2) off the wall, s = x for the upright one and
// s = (X - x) cos(lean) for the leaning one, X = w - z tan(lean) the width at height z. Where both
// reach, the wall loses the larger, and they are equal at x = m(z) = X / K, K = 1 + 1 / cos(lean): a
// section loses K times the integral of g from 0 to min(m, r). Over the height, with
// p = r - m(10) (0 where the rounds stay apart) and q = sqrt(r^2 - p^2), this is
//   10 K r^2 (1 - pi/4) - (K^2 / tan(lean)) (r p^2 / 2 - J),
//   J = ((r^3 - q^3) / 3 + r^2 (p asin(p / r) + q - r)) / 2.
// It holds while the wall keeps a foot between the two, w > K r (PF12262); past that no round of r
// has the wall to roll on, and the size is refused.

describe("leaning_side_rounds", "A block with one side leaning in: the upright edge across from it and the leaning edge beside it rounded, in either order or together, until the rounds trim each other");

let w = param("w", 26.0, #{ min: 16.0, max: 40.0, unit: "mm" });
let lean = param("lean", 45.0, #{ min: 5.0, max: 50.0, unit: "deg" });
let r = param("r", 5.0, #{ min: 0.5, max: 12.0, unit: "mm" });
let order = choice("order", "upright_first", ["upright_first", "leaning_first", "together"]);

let t = tan(lean * pi() / 180.0);
let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
let block = draft(box(f, w, 20.0, 10.0), [[w, 10.0, 5.0]], f, lean);
let upright = edges_at([[0.0, 20.0, 1.0]]);
let leaning = edges_at([[w - t, 20.0, 1.0]]);
let out = switch order {
    "upright_first" => round(round(block, upright, r), leaning, r),
    "leaning_first" => round(round(block, leaning, r), upright, r),
    _ => round(block, edges_at([[0.0, 20.0, 1.0], [w - t, 20.0, 1.0]]), r)
};

let k = 1.0 + 1.0 / cos(lean * pi() / 180.0);
let top = w - 10.0 * t;
if w > r * k {
    let p = r - top / k;
    let met = 0.0;
    if p > 0.0 {
        let q = sqrt(r * r - p * p);
        let j = ((r * r * r - q * q * q) / 3.0 + r * r * (p * asin(p / r) + q - r)) / 2.0;
        met = k * k / t * (r * p * p / 2.0 - j);
    }
    let volume = 20.0 * (10.0 * w - 50.0 * t) - 10.0 * k * r * r * (1.0 - pi() / 4.0) + met;
    expect(out, #{ check: "clean", faces: 8, volume: [volume, 0.00001] });
} else {
    expect(out, #{ check: "clean" });
}
show(out);
gate(#{});
