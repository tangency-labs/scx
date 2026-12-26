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
// The design then rounds the shelves' rims 2; the strip narrows to a point there and neither kernel
// takes it, so it is not asked here.
// The case opens without them, as a default has to build on both kernels and in both modes: Prove refuses the inner
// rounds of one level at 0.5 and 1, which Sample builds (PF9775).

describe("stacked_splines", "Spline shelves standing out of a spline column, one level or three stacked, their inner edges rounded until the rounds of two shelves touch");

let levels = choice("levels", "one", ["one", "three"]);
let inner  = param("inner", 0.0, #{ min: 0.0, max: 5.0, unit: "mm" });
let cut    = choice("cut", "off", ["off", "on"]);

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
    expect(out, #{ check: "clean" });
    show(out);
}
gate(#{});
