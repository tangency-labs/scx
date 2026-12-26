// Written for solidcorex. Apache-2.0.
// A tray's outside, 100 x 70 at the bottom and 10 high, its four sides leaning out 5 degrees and
// its upright corners rounded 10. The bottom rim is chamfered 3 (`chamfer`), then the chamfer's
// upper edge, where it meets the walls, is rounded with radius r (`round`): PF8642.
//
// That edge turns by a slight kink where a straight side meets a corner. Just before each such
// join the ball of either link has rolled onto the other's chamfer or wall, so two short pieces
// of the round meet there: 18 faces before the round, 42 after it.
//
// Expected, by integration without a kernel, the chamfer's two feet 3 from the edge at every
// section of the rim: 69225.7755 chamfered; rounded, 69225.4134 at r 0.25, 69219.9857 at 1 and
// 69202.6357 at 2.

describe("drafted_tray", "A tray with sides leaning out and rounded corners, its bottom rim chamfered and the chamfer's upper edge rounded: the round runs on over the slight kink at each corner");

let rim = choice("rim", "chamfer", ["none", "chamfer", "round"]);
let r = param("r", 1.0, #{ min: 0.25, max: 2.0, unit: "mm" });

// `p` in the four corners of the plan
let four = |p| [p, [-p[0], p[1], p[2]], [-p[0], -p[1], p[2]], [p[0], -p[1], p[2]]];

let base = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
let plan = polygon([[-50.0, -35.0], [50.0, -35.0], [50.0, 35.0], [-50.0, 35.0]]);
let up = 5.0 * tan(5.0 * pi() / 180.0);
let body = round(tapered(base, plan, 10.0, -5.0), edges_at(four.call([50.0 + up, 35.0 + up, 5.0])), 10.0);
expect(body, #{ check: "clean", faces: 10 });
show(body);

if rim != "none" {
    let straight = |out, z| [[0.0, -35.0 - out, z], [0.0, 35.0 + out, z], [-50.0 - out, 0.0, z], [50.0 + out, 0.0, z]];
    let done = chamfer(body, edges_at(straight.call(0.0, 0.0) + four.call([47.086787703, 32.086787703, 0.0])), 3.0);
    expect(done, #{ check: "clean", faces: 18 });
    show(done);
    if rim == "round" {
        let s = 3.0 * sin(5.0 * pi() / 180.0);
        let c = 3.0 * cos(5.0 * pi() / 180.0);
        let out = round(done, edges_at(straight.call(s, c) + four.call([47.347267485, 32.347267485, 2.977297527])), r);
        expect(out, #{ check: "clean" });
        show(out);
    }
}
gate(#{});
