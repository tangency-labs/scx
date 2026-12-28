// Written for solidcorex. Apache-2.0.
// A user's designs (48 and 49, 2026-12-26) from their plain values (PF9589): an outline that is ONE
// Bezier curve back to its start, pulled up 10. Its ends meet at a corner, so one spline wall lies on
// both sides of the upright edge there, and the edge is sharp. Two outlines:
//   lobe      controls (0, 0), (0, -10), (30, 30), (-10, 0), (0, 0): its ends leave along -y and
//             -x, a notch of 90 degrees: the corner is concave, 270 degrees of it material, and the
//             far end, where the teardrop has none, is a smooth bend (area 400 / 7);
//   teardrop  controls (0, 0), (20, -10 sqrt 3), (20, 10 sqrt 3), (0, 0): 15 long, 10 wide, the
//             corner 81.787 degrees (area 60 sqrt 3).
// `edges` picks what is rounded, in one blend: `tip` that upright edge, `top` or `rims` the edge of
// one cap or of both, `tip_top` or `all` with the tip. `split` cuts the same curve at its middle into two
// halves, two walls: the same solid, and each edge has two faces.
//
// What the sliders change: whether the picked edge has the one wall on both sides (tip), closes on
// itself at a sharp corner (a rim alone: a mitre with itself), or goes round smoothly
// (a rim with the tip). `r` ends at 0.75: the lobe's far end bends with a radius of
// 0.786, and past that no ball can roll along its rim.
//
// Volumes of the teardrop at r 0.5 by integrals outside the kernels: the flat outline with its
// corner rounded, and the outline moved in by r - sqrt(r^2 - (r - z)^2) at each depth z. The lobe's at
// r 0.1, 0.25 and 0.5 likewise: `solid` holds the area and the length of the outline with its notch filled
// by the arc of `r` that touches both sides. With the notch left sharp, the rounds of the two sides meet
// past the ends of the wall, so the volume hangs on how they are run on: straight, as reckoned here, or
// by the wall's own curve, about 0.0085 r^4 less for both rims (the factor varies with r). The tolerance takes in both, so it does not
// tell which was taken.

describe("edge_of_one_face", "A teardrop or a lobe pulled up from one closed spline: the sharp upright edge has the same wall on both sides; that edge and the rims rounded, alone or together");

let outline = choice("outline", "teardrop", ["teardrop", "lobe"]);
let split   = choice("split", "on", ["off", "on"]);
let edges   = choice("edges", "all", ["none", "tip", "top", "rims", "tip_top", "all"]);
let r       = param("r", 0.5, #{ min: 0.05, max: 0.75, unit: "mm" });

let h = 10.0;
let s = 10.0 * sqrt(3.0);
let control = if outline == "lobe" {
    [[0.0, 0.0], [0.0, -10.0], [30.0, 30.0], [-10.0, 0.0], [0.0, 0.0]]
} else {
    [[0.0, 0.0], [20.0, -s], [20.0, s], [0.0, 0.0]]
};
let area = if outline == "lobe" { 400.0 / 7.0 } else { 60.0 * sqrt(3.0) };
let drawn = if split == "on" { bezier_loop(control, [0.5]) } else { bezier_loop(control) };
let body = extruded(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), drawn, h);
expect(body, #{ check: "clean", faces: if split == "on" { 4 } else { 3 }, volume: [area * h, 0.00001] });
show(body);
if edges != "none" {
    let picks = [];
    if edges != "top" && edges != "rims" { picks.push([0.0, 0.0, h / 2.0]); }
    // a point of the rim off the middle, where the halves meet, and one on the other half
    let quarter = if outline == "lobe" { [[5.859375, 2.109375], [2.109375, 5.859375]] } else { [[11.25, -9.0 / 32.0 * s], [11.25, 9.0 / 32.0 * s]] };
    if edges != "tip" {
        for z in if edges == "top" || edges == "tip_top" { [h] } else { [h, 0.0] } {
            picks.push([quarter[0][0], quarter[0][1], z]);
            if split == "on" { picks.push([quarter[1][0], quarter[1][1], z]); }
        }
    }
    let out = round(body, edges_at(picks), r);
    if outline == "teardrop" && r == 0.5 {
        let volumes = #{ tip: 1038.452367659, top: 1037.198013619, rims: 1035.165542697,
                         tip_top: 1036.432797125, all: 1034.413226590 };
        expect(out, #{ check: "clean", volume: [volumes[edges], 0.00001] });
    } else if outline == "lobe" && (edges == "top" || edges == "rims") {
        let rims = if edges == "top" { 1.0 } else { 2.0 };
        let quarter = 1.0 - pi() / 4.0;
        let off = 31.699842826507 * r * r * quarter - (pi() - quarter) * r * r * r * (5.0 / 3.0 - pi() / 2.0);
        expect(out, #{ check: "clean", volume: [area * h - rims * off, 0.00001 + 0.01 * r * r * r * r] });
    } else if outline == "lobe" && (r == 0.1 || r == 0.25 || r == 0.5) {
        let solid = if r == 0.1 { [57.144856706980, 31.659125244805] } else if r == 0.25 { [57.154068452278, 31.605846822303] } else { [57.180112813211, 31.535234480027] };
        let rims = if edges == "tip" { 0.0 } else if edges == "tip_top" { 1.0 } else { 2.0 };
        let off = solid[1] * r * r * (1.0 - pi() / 4.0) - pi() * r * r * r * (5.0 / 3.0 - pi() / 2.0);
        expect(out, #{ check: "clean", volume: [h * solid[0] - rims * off, 0.00001] });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}
gate(#{});
