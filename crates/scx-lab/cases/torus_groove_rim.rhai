// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick M (12-19, row PF5977; row PF5934). Uses the torus and, for both rims,
// one blend over several joints.
//
// A 20 mm cube intersected with a cylinder of radius rc (the cube's upright edges become curved
// faces), then a ring groove cut round its waist by a torus (major 12, minor 5, on the z axis). Each
// rim of the groove is a chain of arcs on the cube's flat faces and on the cylinder, with a corner
// wherever the cube face meets the cylinder: there the rim chamfer's corner is between a plane, a
// cylinder and the torus. The reference for the chamfer is D59: d along each face from the edge, held
// at every station, the arcs mitred (rc 11, d 1, derived in PF5934: both rims 5566.97985 mm3, the flat
// faces' arcs alone 5589.15429). scx builds them (PF1992). Each kernel took one station per arc before,
// scx 5569.615788 and 5589.190156, the pin 5570.447046 and 5590.353776 (docs/12
// equal-chamfer-distance-held-at-one-station). Rounds build on both and agree to 1e-8 (r 1: 5620.306795).
//
// The sphere (PF6361, Brett's case 13, 12-21): rs > 0 joins a sphere of radius rs on the axis (the
// design: rs 10, its seam on the +x meridian; `seam` turns it). At rs 10 it fills the groove's floor
// and meets the torus in two circles, rho 219/24 = 9.125, z +-4.090767 (concave, a constant wedge:
// a solid of revolution there). Base volume 6545.677824 = 5626.283253 + the lens sphere n tube,
// 919.394571 (closed form: two circular segments, Pappus). Between each circle and its rim is a band
// of torus, narrowest at the four cube-face middles: tube angle 125.0996 to 113.5782 deg, 1.0054365 mm
// of arc, 1.0037434 of chord. The junction blend (jblend, size rj, on the circles `junction`) is made
// alone, after the rim blend (`blend` on `rim_side`; `design` = the saved design's Fillet1, round s on
// the upper rim, then its Chamfer1, chamfer s on the lower) or in one blend with the rims (order with).
// Derived in the (rho, z) half plane (Green's theorem on each arc, 64-point Gauss-Legendre; the round's
// ball lies outside the sphere by r and inside the tube by r):
//   round alone, one circle: +0.505648 (r 0.25), +2.120157 (0.5), +9.465827 (1); its torus contact
//     reaches the rim at the face middles at r = 35/34 = 1.0294118 and its corners at 25/14. Between
//     them scx keeps the rim by default, the ball rolling on it where the wall has run out (+11.730145
//     at 1.1, +22.969413 at 1.5), or rolls past it, the cube cutting the torus (+11.742318, +24.179879);
//     past 25/14 no wall is left (PF7062): kept, the ball rolls on the whole rim and turns about its
//     corners (+35.349703 at 1.85, +40.421649 at 2), to 25/2, where it reaches the wall across the
//     groove; rolled past, the cube and the cylinder cut the torus (+40.039123, +48.412129), to 7/2,
//     the widest ball between sphere and tube. The pin refuses past 35/34 (PF6362, D98);
//   after the upper rim's round 1, whose torus contact at the face middle is at tube angle 120 deg:
//     the junction round's is there at r = 0.5 exactly (0.5 builds pinched, PF6363); past it the ball
//     rolls on over the rim's round, to 29/22 (6548.500836 at r 1; PF6364). The pin refuses;
//   rims and junction in one round: the two contacts meet at r = 0.6687369; past it the
//     junction goes first and the rim's ball rolls on its round, to 35/34 (6549.563931 at r 1; PF6364).
//     The two orders differ because the second round gives way to the first. The pin refuses;
//   chamfer, one circle, d along each face's arc (D59): +30.109640 at d 1, on the wall to d 1.0054365; the
//     pin measures d as a chord: +30.178212, largest 1.0037434 (docs/12 chamfer-section-chord-setback).
//     Past that (PF7062) it keeps d, its foot on the torus carried on, and the cube and the cylinder cut
//     its cone whatever the overflow option, which is a round's: +36.613155 at 1.1, +97.129321 at 1.85,
//     +120.253851 at 2.1 (from 2.0562311 no wall is left), to 4.2144, where its foot on the sphere
//     reaches the cube's faces. The pin refuses.
//
// One rim's chamfer 1 with the sphere (PF6575, a user's lower rim): D59 at every station removes
// 29.65170, half of both rims' (the rims are mirror images; the feet stay on the torus band, 0.0054
// short of the junction circle at the face middles), so 6516.026124. The pin does not hold it.

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point is gated beside it.
describe("torus_groove_rim", "A torus groove round a rounded-corner block, with or without a sphere filling its floor; its rims and the sphere's junctions chamfered or rounded across plane/cylinder corners");

let rc    = param("rc", 11.0, #{ min: 10.2, max: 14.0, unit: "mm" });
let s     = param("s", 1.0, #{ min: 0.25, max: 1.5, unit: "mm" });
let rims  = choice("rims", "both", ["both", "flat_faces", "cylinder"]);
// the rim blend: one blend of both rims or of one (rim_side), or the saved design's two
let blend = choice("blend", "round", ["none", "chamfer", "round", "design"]);
let rim_side = choice("rim_side", "both", ["both", "upper", "lower"]);
// the sphere's radius, 0 for none (the case before PF6361), and its seam meridian from +x
let rs    = param("rs", 0.0, #{ min: 0.0, max: 10.0, unit: "mm" });
let seam  = param("seam", 0.0, #{ min: 0.0, max: 359.0, unit: "deg" });
// the junction blend, where the sphere meets the torus (needs rs > 0), and the circles it takes
let jblend   = choice("jblend", "none", ["none", "round", "chamfer"]);
let junction = choice("junction", "upper", ["upper", "lower", "both"]);
let rj       = param("rj", 1.0, #{ min: 0.05, max: 4.0, unit: "mm" });
// after: the junction blended after the rim blend; with: the rims (rims, rim_side) join the
// junction's one blend at rj, and `blend` makes none of its own
let order    = choice("order", "after", ["after", "with"]);
let overflow = choice("overflow", "default", ["default", "keep_edges", "roll_past"]);

// the selections in `js`, each kept to the side of z = 0 that `dir` points to (on_side reads an edge at
// nine points; every rim and junction edge here lies wholly above or wholly below z = 0)
fn sided(js, dir) {
    let out = [];
    for j in js { out.push(on_side(j, [0.0, 0.0, 0.0], dir)); }
    out
}

let up = [0.0, 0.0, 1.0];
let down = [0.0, 0.0, -1.0];

let cube = box(frame([-10.0, -10.0, -10.0], [0.0, 0.0, 1.0]), 20.0, 20.0, 20.0);
let cyl  = cylinder(frame([0.0, 0.0, -11.0], [0.0, 0.0, 1.0]), rc, 22.0);
let ring = torus(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 12.0, 5.0);
let body = subtract(intersect(cube, cyl), ring);
let ball = ();
if rs > 0.0 {
    ball = sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [cos_deg(seam), sin_deg(seam), 0.0]), rs);
    body = union(body, ball);
} else if jblend != "none" {
    throw "jblend needs the sphere (rs > 0)";
}
expect(body, #{ check: "clean" });
show(body);

// both: every rim edge (on the flats and on the cylinder); flat_faces: the arcs on the cube's faces only;
// cylinder: the arcs on the cylinder only
let rim = if rims == "both" { [between(ring, cube), between(ring, cyl)] } else if rims == "cylinder" { [between(ring, cyl)] } else { [between(ring, cube)] };
let picked = if rim_side == "upper" { sided(rim, up) } else if rim_side == "lower" { sided(rim, down) } else { rim };

let b = body;
if blend != "none" && !(jblend != "none" && order == "with") {
    if blend == "design" {
        b = chamfer(round(b, sided(rim, up), s), sided(rim, down), s);
    } else if blend == "chamfer" {
        b = chamfer(b, picked, s);
    } else {
        b = round(b, picked, s);
    }
    expect(b, #{ check: "clean" });
    show(b);
}

if jblend != "none" {
    let joint = [between(ball, ring)];
    if junction == "upper" { joint = sided(joint, up); } else if junction == "lower" { joint = sided(joint, down); }
    if order == "with" { joint += picked; }
    let opts = if overflow == "default" { #{} } else { #{ overflow: overflow } };
    let out = if jblend == "chamfer" { chamfer(b, joint, rj, opts) } else { round(b, joint, rj, opts) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{ rc: [10.5, 11.0, 11.5, 13.0], s: [0.5, 1.0, 1.5], blend: ["chamfer", "round"] });
// the sphere's junction thresholds, each side of its derived value
sweep("junction_round", #{ rs: [10.0], blend: ["none"], jblend: ["round"], rj: [0.5, 1.0, 1.02, 1.0294, 1.03, 1.1, 1.5] });
sweep("junction_overflow", #{ rs: [10.0], blend: ["none"], jblend: ["round"], rj: [1.1, 1.5, 1.8, 1.85, 2.0], overflow: ["keep_edges", "roll_past"] });
sweep("after_rim_round", #{ rs: [10.0], blend: ["round"], rim_side: ["upper"], jblend: ["round"], rj: [0.25, 0.499, 0.5, 0.501] });
sweep("with_rim_round", #{ rs: [10.0], blend: ["round"], rim_side: ["upper"], jblend: ["round"], order: ["with"], rj: [0.6, 0.6687, 0.669] });
sweep("after_rim_chamfer", #{ rs: [10.0], blend: ["chamfer"], rim_side: ["lower"], jblend: ["round"], junction: ["lower"], rj: [0.05, 0.1, 0.25] });
sweep("after_design", #{ rs: [10.0], blend: ["design"], jblend: ["round"], junction: ["upper", "both"], rj: [0.25, 0.5] });
sweep("junction_chamfer", #{ rs: [10.0], blend: ["none"], jblend: ["chamfer"], rj: [0.5, 1.0, 1.003, 1.005, 1.006, 1.1, 1.5, 1.85, 2.0, 2.1, 3.0, 4.0] });
sweep("seam", #{ rs: [10.0], blend: ["none"], jblend: ["round"], seam: [0.0, 10.0, 45.0], rj: [1.0, 1.0294, 1.03] });
sweep("sphere", #{ rs: [9.0, 9.5, 10.0], blend: ["none"], jblend: ["round"], junction: ["both"], rj: [0.5, 1.0, 1.5] });

gate(#{ blend: "none" });
gate(#{ blend: "chamfer" });
gate(#{ });
gate(#{ rims: "flat_faces", blend: "chamfer" });
gate(#{ rs: 10.0, blend: "none" });
gate(#{ rs: 10.0, blend: "none", jblend: "round" });
gate(#{ rs: 10.0, blend: "round", rim_side: "upper", jblend: "round", rj: 0.5 });
gate(#{ rs: 10.0, blend: "none", jblend: "chamfer", rj: 1.005 });
