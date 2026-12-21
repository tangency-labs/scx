// Written for solidcorex. Apache-2.0.
// A sphere (radius 10) with a straight V-groove cut into its top: the groove is the wedge
// between two planes through the apex line (along y, at height zA), each leaning `half`
// degrees from vertical. The apex line leaves the sphere at y = +-sqrt(100 - zA^2): there the
// groove's two rims (where the walls meet the sphere) close in a tip, beside the end of the
// concave apex edge, so near the tips the groove is narrower than any chamfer: the corner a
// rim blend must close. This is PF5768's situation (a coil's groove rims chamfered) with
// planes for the coil's helicoidal walls: coverage, expected to build and to match the pin at
// every shape. Both rims (between the ball and the groove), or one (wall a's), are chamfered
// or rounded.

//
// The host (PF6259, Brett 12-21: the chamfer-wraps-into-itself family round option F, D95;
// rows PF6268, PF6269, PF6270, PF6109):
// - `sphere` (the default): the ball above;
// - `cylinder`: a rod of radius 10 along x (80 long, centred), so the slit is cut partway
//   round it across its axis; its cross-section at x = 0 is the ball's, so the tips are the
//   same, and each rim's plane meets the rod in a whole ellipse: past s* = (10 + zA) tan(half)
//   (the rail's lowest point, where the section is the rod's straight generator) the rim
//   chamfers run on round the rod and close on themselves on the far side;
// - `torus`: a ring of tube radius 10 about the z axis through (0, -35, 0), so its tube runs
//   along x at the origin like the rod; the wrap goes round the minor circle. `tilt` (torus
//   only) turns the slit about z, taking it off the torus's symmetry plane x = 0.
// The truths (option F, zzME: the D59 sections on the whole closed supports, each wall's cut
// kept where its q is the larger) are in the points' notes, from the normal-plane sweep in
// tests/data/chamfer_wrap/wrap_truth.py, which gives zzME's sphere table to the digits shown.
// Tilted, the truth is open: the equal-q trim rests on the untilted groove's mirror symmetry,
// and the two walls' D59 chords meet that plane in different curves (t2 zzQK); the sweep's
// tilted volumes are exploratory.
describe("groove_tip_in_sphere", "A V-groove in a sphere, rod or torus whose rims meet in tips; the rims chamfered or rounded, wrapping round the host past s*");

let zA    = param("zA", 8.0, #{ min: 6.0, max: 9.5, unit: "mm" });
let half  = param("half", 45.0, #{ min: 5.0, max: 45.0, unit: "deg" });
let s     = param("s", 0.3, #{ min: 0.05, max: 1.5, unit: "mm" });
let rims  = choice("rims", "both", ["both", "one"]);
let blend = choice("blend", "chamfer", ["none", "chamfer", "round"]);
let host  = choice("host", "sphere", ["sphere", "cylinder", "torus"]);
let tilt  = param("tilt", 0.0, #{ min: 0.0, max: 20.0, unit: "deg" });

let ball = if host == "cylinder" {
    // seam along the rod's side at +y
    cylinder(frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), 10.0, 80.0)
} else if host == "torus" {
    // seams on the far side of the ring (-y) and round its outer equator
    torus(frame([0.0, -35.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]), 35.0, 10.0)
} else {
    sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 10.0)
};
let c = cos_deg(half);
let sn = sin_deg(half);
// the slit turned about z by `tilt` on the torus only
let tw = if host == "torus" { tilt } else { 0.0 };
let ct = cos_deg(tw);
let st = sin_deg(tw);
let turn = |v| [ct * v[0] - st * v[1], st * v[0] + ct * v[1], v[2]];
// wall a: the half-space left of the plane through the apex leaning towards +x
let wa = box(frame(turn.call([-40.0 * c, -15.0, zA + 40.0 * sn]), turn.call([sn, 0.0, c]), turn.call([c, 0.0, -sn])), 40.0, 30.0, 40.0);
// wall b: its mirror in x = 0
let wb = box(frame(turn.call([0.0, -15.0, zA]), turn.call([-sn, 0.0, c]), turn.call([c, 0.0, sn])), 40.0, 30.0, 40.0);
let groove = intersect(wa, wb);
let body = subtract(ball, groove);
// the rod keeps its two end discs
expect(body, #{ check: "clean", faces: if host == "cylinder" { 5 } else { 3 } });
show(body);

if blend != "none" {
    let j = if rims == "both" { between(ball, groove) } else { between(ball, wa) };
    let out = if blend == "chamfer" { chamfer(body, j, s) } else { round(body, j, s) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ zA: [7.0, 8.0, 9.0], half: [10.0, 20.0, 30.0, 45.0], s: [0.1, 0.3, 1.0], blend: ["chamfer", "round"] });
sweep("one", #{ half: [10.0, 45.0], s: [0.3], rims: ["one"] });
// across the rod's and the torus's wrap threshold s* (1.412942 at 5 degrees, zA 6.15; tilted, the
// rail-to-plane thresholds 1.412959 and 1.412973 are exploratory: t2 zzQK)
sweep("wrap", #{ host: ["cylinder", "torus"], zA: [6.15], half: [5.0], s: [1.2, 1.41, 1.412, 1.413, 1.42, 1.5], tilt: [0.0, 15.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ half: 10.0 });
gate(#{ blend: "round" });
gate(#{ rims: "one" });
gate(#{ host: "cylinder" });
gate(#{ host: "torus", tilt: 15.0 });
