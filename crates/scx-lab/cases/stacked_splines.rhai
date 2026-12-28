// Written for solidcorex. Apache-2.0.
// A user's design (54, 2026-12-26) from its plain values (PF9589): two closed splines that cross. One
// (through four points) is a column, 20 high a level; the other (through five) stands out of it as a
// shelf from 5 to 15 of each level. `levels` is one, or three of them stacked and joined. The edges
// where a shelf's top and bottom meet the column's wall are rounded `inner` in one blend, and with
// `cut` on, the body is cut along y = 0 and the half behind it kept.
//
// What the sliders change: each round runs along the column to the two uprights where the outlines cross
// and dies out there. With three levels two shelves are 10 apart, so the rounds above and
// below the gap leave a strip of wall between them under 5 and touch along a line at 5.
// How the levels are joined: each level is its column and its shelf in one union, the second level
// is joined to the first and the third to those two, all before the one blend. That blend builds at
// 0.5; the app reported three levels as refused at every size.
// `inner` ends at 5: past it two rounds of neighbouring shelves would overlap.
// Last the design rounds the shelves' rims, here `rims` (0 leaves them sharp), `which` of them: all, the
// two `outer` ones (the lowest and the highest) or those on the `gaps` between shelves (one level has none).
// A rim runs on, smoothly, along the inner round's edge on the shelf's wall up to the upright, and both are
// picked. At `inner` 5 the edges on both sides of a gap end in one point, halfway up the gap, where the
// shelf's wall narrows to nothing. At a smaller `inner` they end apart on the upright. An `inner` of 0.1 or
// less has no pick on its edge (the points below are 0.1 off the column's wall).
// The volumes given below are integrals worked out outside the kernels: of the inner rounds' section over
// the shelf's part off the column, and of the rims' ball rolled along edge and upright, its band cut by the
// column's wall. Their allowance is a numerical test allowance,
// taken from twelve rounds' faces, each within 5e-6 of the ball's over at most 32 x 8. It proves no volume error.
// The case opens without them, as a default has to build on both kernels and in both modes: Prove refuses the inner
// rounds of one level at 0.5 and 1, which Sample builds (PF9775).

describe("stacked_splines", "Spline shelves standing out of a spline column, one level or three stacked, their inner edges rounded until the rounds of two shelves touch, then their rims");

let levels = choice("levels", "one", ["one", "three"]);
let inner  = param("inner", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });
let cut    = choice("cut", "off", ["off", "on"]);
let rims   = param("rims", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });
let which  = choice("which", "all", ["all", "outer", "gaps"]);

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let column = closed_spline([[0.0, 21.0], [-14.0, 9.0], [-5.0, -16.0], [19.0, -4.0]]);
let shelf  = closed_spline([[10.868397, 18.0663245], [1.0, 15.0], [8.0, -2.0], [8.6672986, -7.930995], [32.6098653, 3.1504353]]);
let level = |z| union(extruded(frame([0.0, 0.0, z], up, x), column, 20.0),
                      extruded(frame([0.0, 0.0, z + 5.0], up, x), shelf, 10.0));
let body = level.call(0.0);
let picks = [[18.384961796, 5.449506226, 5.0], [18.384961796, 5.449506226, 15.0]];
if levels == "three" {
    body = union(union(body, level.call(20.0)), level.call(40.0));
    for z in [25.0, 35.0, 45.0, 55.0] { picks.push([18.384961796, 5.449506226, z]); }
}
expect(body, #{ check: "clean" });
show(body);
let out = body;
if inner > 0.0 {
    out = round(out, edges_at(picks), inner);
    expect(out, #{ check: "clean" });
    show(out);
}
if cut == "on" {
    out = intersect(out, box(frame([-50.0, 0.0, -10.0], up, x), 100.0, 60.0, 80.0));
    expect(out, if levels == "three" && inner == 4.9 { #{ check: "clean", volume: [41297.077054, 0.015] } } else { #{ check: "clean" } });
    show(out);
}
if rims > 0.0 {
    // a rim's height and the side its inner round lies on: 1 above the shelf, -1 below it
    let outer = if levels == "three" { [[5.0, -1.0], [55.0, 1.0]] } else { [[5.0, -1.0], [15.0, 1.0]] };
    let gaps  = if levels == "three" { [[15.0, 1.0], [25.0, -1.0], [35.0, 1.0], [45.0, -1.0]] } else { [] };
    let asked = if which == "outer" { outer } else if which == "gaps" { gaps } else { outer + gaps };
    // the shelf's outline 0.1 off the column's wall, at its two ends; the cut takes the second away
    let ends = [[8.9810796, 18.0010723]];
    if cut == "off" { ends.push([16.0968820, -9.5113967]); }
    let off = 0.1;
    let on = [];
    for a in asked {
        on.push([32.6098653, 3.1504353, a[0]]);
        if inner > off {
            let rise = inner - sqrt(2.0 * inner * off - off * off);
            for e in ends { on.push([e[0], e[1], a[0] + a[1] * rise]); }
        }
    }
    if on.len() > 0 {
        out = round(out, edges_at(on), rims);
        let whole = levels == "three" && cut == "on" && which == "all" && rims == 2.0;
        expect(out, if whole && inner == 4.9 { #{ check: "clean", volume: [41144.218547, 0.015] } }
                    else if whole && inner == 5.0 { #{ check: "clean", volume: [41171.458820, 0.015] } }
                    else { #{ check: "clean" } });
        show(out);
    }
}
gate(#{});
