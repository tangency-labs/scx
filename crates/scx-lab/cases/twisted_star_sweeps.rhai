// Written for solidcorex. Apache-2.0.
// twisted_star_sweeps: a star section with a hole swept along a line, an arc, a helix or a bent
// spline with twist and scale, then rounded on its edges (Brett's user case 19, PF6366, 12-21:
// "tests many different sweep cases and how well their results can be blended"). Re-made from
// plain values only.
//
// The section (t 10, w 2, rc 6 is the design): a disc r rc and two crossing lenses, each two arcs
// of radius R = (t^2 + w^2)/(2w) (26) centred c = R - w (24) off the axis, from tip (0, +-t)
// through (+-w, 0); the second lens turned 90 deg. Every region but the middle one (lens ∩ lens)
// is kept, so the middle is a hole: a curved square, its corners on the diagonals at r 2.727153
// (s = (-c + sqrt(2R^2 - c^2))/2 a coordinate). The four spikes (tip wedge 45.2 deg) leave the disc
// at concave roots, (-1.333333, 5.849976) and its turns (xi = (c^2 + rc^2 - R^2)/(2c)).
// The body: 2 caps and 16 walls (12 outer, 4 hole), 48 edges: 16 along the path (4 tips r t
// convex, 8 roots r rc concave, 4 hole corners concave) and 16 on each cap.
//
// Parameters:
//   t, w, rc  tip radius, lens half-width (the tip sharper as w drops), disc radius
//   section   star / lens: the lens along x alone (no roots or hole; R19d, PF6369). On the spline
//             its sections turn back at the bend; the body is what its walls enclose, about 0.2 of
//             538.9 less than all the sections sweep (PF6675)
//             / segment: a block, x from -1.2 t to 0.1 t and y to 1.1 t either side, with a hole: the
//             circle of radius t cut by the chord x = -t/2, one more corner on the arc 10 deg from the
//             chord's lower end. Its long wall is 110 deg of one arc, whose circle reaches past a
//             bend's axis at rp < t (PF7530)
//   hole      on / off: the curved-square hole (a second loop with concave corners)
//   path      line (L along z) / arc (rp, ang: bending toward +x) / helix (rh, pitch, turns:
//             exact, leaving the origin along z) / helix_fit (the same helix as the drawn 3D
//             spline through 96 points a turn, as SolidCraft's helix path is: R19f, PF6372) /
//             spline (the drawn 3D spline through (0,0,0), (bend,0,L/2), (0,0,L), leaving
//             along its first chord; R19d's bow, which the design drew as a sketch spline)
//   twist     degrees over the path (the pin's limit, four turns either way); scale the end scale
//   edges     none / tips / roots / holes / along (all 16 along the path) / caps (the 32 cap
//             edges) / cap1 (the 16 end-cap edges) / root_vertex / hole_vertex (the 3 at one
//             end-cap corner) / all (the design: 48) / chord (the segment's: its flat wall's edge
//             on the end cap); r the round's radius
// It opens untwisted, all 48 edges rounded: both kernels build that, and it checks clean when
// proved. The design is the same at twist = 90 (point `design`), 1196.454102 by level slices.
//
// Truth (re-derived for PF6366, not taken from the drop):
//   A = pi rc^2 + 4 spike - middle = 120.677966735 (t 10 w 2 rc 6): spike = the lens' tip beyond
//   the disc (5.798016865), middle = lens ∩ lens (15.611436256).
//   line: V = A L (1 + s + s^2)/3, any twist (the section turns about its centroid on the axis):
//   1206.779667 at L 10; s 2: 2815.819224.
//   arc:  V = A rp th (1 + s + s^2)/3 while rp >= t (Pappus; rp = t: the tip
//   turns in place on the axis, a pole of its two spindle walls). rp < t, twist 0: the tip past the
//   axis sweeps out on the far side, so V = Pappus + 2 th M, M = integral over x > rp of (x - rp)
//   (the pin gives Pappus: that piece counted negative). rp < t twisted: the body meets itself;
//   scx refuses (correct), the pin builds the Pappus value self-overlapping.
//   helix: V = A x its length 2 pi turns sqrt(rh^2 + (pitch/2pi)^2) while the curvature radius
//   (rh^2 + c^2)/rh exceeds t and the coils do not meet.
//   Rounds on the 16 edges ALONG a straight twisted path: the body is screw-invariant and so is
//   each round's ball, so every z-slice loses the same area: V = L (A - 4 dA_tip + 8 |dA_root| +
//   4 |dA_hole|), each dA the area a disc of r rolling in the corner of the two helicoids' slices
//   takes or adds (tests/swept.rs derives it): r 0.2 at twist 0 / 30 / 90 / 180 / 360 =
//   1205.150093 / 1204.475528 / 1198.804820 / 1180.009461 / 1117.540970 while the rounds run out
//   through the caps and do not meet.

describe("twisted_star_sweeps", "Star section with a hole swept along a line, arc, helix or spline with twist and scale; rounds on tips, roots, hole corners and caps (user case 19)");

let t     = param("t", 10.0, #{ min: 6.5, max: 20.0, unit: "mm" });
let w     = param("w", 2.0, #{ min: 0.5, max: 4.0, unit: "mm" });
let rc    = param("rc", 6.0, #{ min: 3.0, max: 9.5, unit: "mm" });
let shape = choice("section", "star", ["star", "lens", "segment"]);
let hole  = choice("hole", "on", ["on", "off"]);
let path  = choice("path", "line", ["line", "arc", "helix", "helix_fit", "spline"]);
let len   = param("L", 10.0, #{ min: 2.0, max: 100.0, unit: "mm" });
let rp    = param("rp", 30.0, #{ min: 1.5, max: 200.0, unit: "mm" });
let ang   = param("ang", 90.0, #{ min: 10.0, max: 359.0, unit: "deg" });
let rh    = param("rh", 20.0, #{ min: 5.0, max: 100.0, unit: "mm" });
let pitch = param("pitch", 40.0, #{ min: 5.0, max: 200.0, unit: "mm" });
let turns = param("turns", 0.5, #{ min: 0.1, max: 4.0 });
let bend  = param("bend", 1.0, #{ min: 0.0, max: 12.0, unit: "mm" });
let twist = param("twist", 0.0, #{ min: -1440.0, max: 1440.0, unit: "deg" });
let scale = param("scale", 1.0, #{ min: 0.25, max: 4.0 });
let edges = choice("edges", "all", ["none", "tips", "roots", "holes", "along", "caps", "cap1", "root_vertex", "hole_vertex", "all", "chord"]);
let r     = param("r", 0.2, #{ min: 0.01, max: 2.0, unit: "mm" });

// the sag of the minor arc of radius `rad` over the chord a-b, negative: it bulges out
fn bulge(rad, a, b) {
    let d = hypot(b[0] - a[0], b[1] - a[1]);
    -(rad - sqrt(rad * rad - d * d / 4.0))
}
fn turned(p, deg) {
    [p[0] * cos_deg(deg) - p[1] * sin_deg(deg), p[0] * sin_deg(deg) + p[1] * cos_deg(deg)]
}

let R = (t * t + w * w) / (2.0 * w);
let c = R - w;
let xi = (c * c + rc * rc - R * R) / (2.0 * c);
let yi = sqrt(rc * rc - xi * xi);
let sg = (-c + sqrt(2.0 * R * R - c * c)) / 2.0;

// outer loop, counter-clockwise from the +x tip: tip, upper root, (disc arc) the next spike's lower root
let corners = [];
let sags = [];
for k in 0..4 {
    let a = 90.0 * k;
    let tip = turned([t, 0.0], a);
    let up = turned([yi, -xi], a);
    let nx = turned([-xi, yi], a);
    corners += [tip, up, nx];
    sags += [bulge(R, tip, up), bulge(rc, up, nx), bulge(R, nx, turned([0.0, t], a))];
}
let star = arcs(corners, sags);
let h = [[sg, sg], [-sg, sg], [-sg, -sg], [sg, -sg]];
let section = if shape == "lens" {
    let q = [[-t, 0.0], [0.0, -w], [t, 0.0], [0.0, w]];
    let g = bulge(R, q[0], q[1]);
    holed(arcs(q, [g, g, g, g]), [])
} else if shape == "segment" {
    let y = t * sin_deg(60.0);
    let block = arcs([[-1.2 * t, -1.1 * t], [0.1 * t, -1.1 * t], [0.1 * t, 1.1 * t], [-1.2 * t, 1.1 * t]], [0.0, 0.0, 0.0, 0.0]);
    holed(block, [arcs([[-0.5 * t, -y], [-0.5 * t, y], [t * cos_deg(130.0), -t * sin_deg(130.0)]], [0.0, -(t - t * cos_deg(55.0)), 0.0])])
} else if hole == "on" {
    holed(star, [arcs(h, [bulge(R, h[0], h[1]), bulge(R, h[1], h[2]), bulge(R, h[2], h[3]), bulge(R, h[3], h[0])])])
} else {
    holed(star, [])
};

let pth = if path == "line" {
    line(len)
} else if path == "arc" {
    arc_path(rp, ang)
} else if path == "helix" {
    helix_path(rh, pitch, turns)
} else if path == "helix_fit" {
    // the helix's points in the frame (helix_path's placement): 96 spans a turn
    let ch = pitch / (2.0 * pi());
    let sh = hypot(rh, ch);
    let n = 1;
    while n < 96.0 * turns { n += 1; }
    let pts = [];
    for i in 0..=n {
        let th = 2.0 * pi() * turns * i / n;
        pts.push([rh * cos(th) - rh, (ch * rh * sin(th) - rh * ch * th) / sh, (rh * rh * sin(th) + ch * ch * th) / sh]);
    }
    spline_path(pts)
} else {
    spline_path([[0.0, 0.0, 0.0], [bend, 0.0, len / 2.0], [0.0, 0.0, len]])
};
let body = swept(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), section, pth, #{ twist: twist, scale: scale });
// the lens' two arcs are each drawn in two pieces: one wall an arc where a law or a free-form path
// carries the section (PF7381, as the pin), else a wall a piece
let joined = path == "spline" || path == "helix_fit" || twist != 0.0 || scale != 1.0;
let sides = if shape == "lens" { if joined { 2 } else { 4 } } else if shape == "segment" { 7 } else if hole == "on" { 16 } else { 12 };
if path == "arc" && rp <= t {
    // the section reaches the bend's axis: what passes it sweeps out a piece of its own
    expect(body, #{ check: "clean" });
} else if path == "helix_fit" && twist == 0.0 {
    // an edge across the walls where the fit spline's end spans, bending up to twice as hard as
    // the helix, crease them (PF6371): as many as this path and section have
    expect(body, #{ check: "clean" });
} else {
    expect(body, #{ check: "clean", faces: sides + 2, edges: 3 * sides });
}
show(body);

if edges != "none" {
    let along = sweep_edges(body, "along");
    let pick = if edges == "tips" {
        near_path(along, t - 0.01, t + 0.01)
    } else if edges == "roots" {
        near_path(along, rc - 0.01, rc + 0.01)
    } else if edges == "holes" {
        near_path(along, 0.0, rc - 0.5)
    } else if edges == "along" {
        along
    } else if edges == "caps" {
        [sweep_edges(body, "start"), sweep_edges(body, "end")]
    } else if edges == "cap1" {
        sweep_edges(body, "end")
    } else if edges == "root_vertex" || edges == "hole_vertex" {
        // the three edges that end at one corner of the end cap
        let p = if edges == "root_vertex" { [yi, -xi] } else { [sg, sg] };
        [at_corner(along, p), at_corner(sweep_edges(body, "end"), p)]
    } else if edges == "chord" {
        // a quarter bend's end cap stands in the plane x = rp, the section's x at the height rp - x
        let z = rp + 0.5 * t;
        on_side(on_side(sweep_edges(body, "end"), [0.0, 0.0, z + 0.01], [0.0, 0.0, -1.0]), [0.0, 0.0, z - 0.01], [0.0, 0.0, 1.0])
    } else {
        [along, sweep_edges(body, "start"), sweep_edges(body, "end")]
    };
    let out = round(body, pick, r);
    expect(out, #{ check: "clean" });
    show(out);
}

// Parameter sweeps (each a stress axis):
sweep("twist_along", #{ edges: ["along"], twist: [0.0, 30.0, 90.0, 180.0, 360.0, 720.0], r: [0.05, 0.2, 0.5] });
sweep("design_all", #{ edges: ["all", "caps"], twist: [0.0, 30.0, 90.0, 180.0, 360.0], r: [0.05, 0.2, 0.5, 1.0] });
sweep("arc_ratio", #{ path: ["arc"], rp: [30.0, 15.0, 11.0, 10.5, 10.0, 9.0], twist: [0.0, 90.0], edges: ["none", "all"] });
sweep("helix", #{ path: ["helix"], rh: [20.0, 12.0, 8.0], pitch: [40.0, 25.0, 15.0], turns: [0.5, 1.5], twist: [90.0], edges: ["none", "all"] });
sweep("spline_bend", #{ path: ["spline"], bend: [0.0, 1.0, 2.0, 4.0], twist: [0.0, 90.0], edges: ["none", "all"] });
sweep("tip_sharpness", #{ w: [0.5, 1.0, 2.0, 4.0], twist: [0.0, 90.0, 360.0], edges: ["tips"], r: [0.1, 0.5] });
sweep("scale", #{ scale: [0.5, 1.0, 2.0], twist: [0.0, 90.0], edges: ["none", "all"] });

gate(#{ edges: "none", twist: 90.0 });
gate(#{ edges: "along", twist: 90.0, r: 0.2 });
gate(#{ edges: "along", twist: 360.0, r: 0.2 });
gate(#{ edges: "all", twist: 90.0, r: 0.2 });
gate(#{ path: "arc", rp: 30.0, twist: 90.0, edges: "none" });
gate(#{ scale: 2.0, twist: 90.0, edges: "none" });
