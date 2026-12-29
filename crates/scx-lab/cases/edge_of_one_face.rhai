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
// (a rim with the tip), and how the lobe's rims go round its three tight bends: on either side of the
// notch, at (0.502, -1.385) and its mirror, the outline bends with a radius of 0.775947, and at the far end,
// (8.75, 8.75), with 0.785674. A round bigger than a bend cannot keep the ball that rolls along its rim
// there: the two rounds beside the bend meet in a crease, and a ball of the bend's own radius rolls on
// down it (PF11513), as at a corner rounded smaller. How far that goes:
//   up to 0.7759    the ball goes round all three bends (from about 0.773 on the check still
//                   finds the edge on the cap creased there, as before PF11513);
//   to 0.7857       it takes those beside the notch by their own ball, the far one still whole;
//   about a bend's own radius (0.7759 to 0.7775 and 0.7825 to 0.7873): refused by name, for the
//                   edge on the cap would turn there in a few microns;
//   to 1.383        a rim alone: from there on the corner beside the notch runs past the notch, which
//                   is refused by name (row PF11558; a sound body exists, 557.047159015 at r 1.5, one rim);
//   to 1.055        a rim with the tip: from there on that corner runs into the notch's own round.
//
// Volumes of the teardrop at r 0.5 by integrals outside the kernels: the flat outline with its
// corner rounded, and the outline moved in by r - sqrt(r^2 - (r - z)^2) at each depth z. The lobe's at
// r 0.1, 0.25 and 0.5 likewise: `solid` holds the area and the length of the outline with its notch filled
// by the arc of `r` that touches both sides. With the notch left sharp, the rounds of the two sides meet
// past the ends of the wall, so the volume hangs on how they are run on: straight, as reckoned here, or
// by the wall's own curve, about 0.0085 r^4 less for both rims (the factor varies with r). The tolerance takes in both, so it does not
// tell which was taken. Past the bends the ball's part is taken off as well, by two separately written integrals that agree
// within 0.000003.

describe("edge_of_one_face", "A teardrop or a lobe pulled up from one closed spline: the sharp upright edge has the same wall on both sides; that edge and the rims rounded, alone or together");

let outline = choice("outline", "teardrop", ["teardrop", "lobe"]);
let split   = choice("split", "on", ["off", "on"]);
let edges   = choice("edges", "all", ["none", "tip", "top", "rims", "tip_top", "all"]);
let r       = param("r", 0.5, #{ min: 0.05, max: 2.0, unit: "mm" });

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
    } else if outline == "lobe" && r == 1.2 && (edges == "top" || edges == "rims") {
        // past all three bends, the notch left sharp
        let off = area * h - 562.110880701;
        let rims = if edges == "top" { 1.0 } else { 2.0 };
        expect(out, #{ check: "clean", volume: [area * h - rims * off, 0.00001 + 0.01 * r * r * r * r] });
    } else if outline == "lobe" && r == 0.9 && (edges == "tip_top" || edges == "all") {
        // the same with the notch rounded, which leaves nothing open
        let volumes = #{ tip_top: 567.075725576, all: 561.826613871 };
        expect(out, #{ check: "clean", volume: [volumes[edges], 0.00003] });
    } else if outline == "lobe" && r <= 0.7759 && (edges == "top" || edges == "rims") {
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
