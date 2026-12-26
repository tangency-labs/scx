// Written for solidcorex. Apache-2.0.
// From Brett's design "cylinder_out_of_nowhere" (2026-12-20), re-made from its plain values. The
// candidate folder plans/scx-port/case-lab-candidates/cylinder_out_of_nowhere has both kernels'
// results (README.md, results/table.txt) and the plain-value SolidCraft scripts behind each number.
//
// RUNS IN THE LAB AS IT IS (box, subtract, face, between, round, expect, show, sweep, gate). The
// NURBS comparison Brett asked for is the lab's standard `nurbs` parameter (not declared here):
// with nurbs=on every input of the final operation (the shown shape's: Fillet2 when it is asked)
// is turned into its exact NURBS twin first, so Fillet2 runs on a NURBS nose.
//
// Rows (12-20): PF6133 the cylinder cap where the ledge is intended (the default point: intended
// 135360.308292653, t2 zzLT), PF6134 fillet2 >= R refused on the nose, PF6135 the exact NURBS
// twins' refusals, PF6136 the fitted-spline nose's bump and the round's end on a tilted nose's
// tangent plane (`nose` spline / drafted), PF6137 the one-face nose's refusals
// (`nose` arc / union), PF6138 FIT_MARGIN (9.99 named, 10 builds).
//
// ============================ OPTIONAL LAB EXTENSIONS (not used below) ============================
// The case runs without these; they would let the lab assert what the README asserts by hand.
// X1 expect(shape, #{ volume: V, volume_tol: T }): the shown body's volume within T mm3 of V. The
//    closed forms below give V wherever the case has one (the lab today reports the volume only).
// X2 fits(body, edges, size) -> number: the largest size a round of `edges` builds at, as the
//    kernel names it in its too-large refusal (scx_blend InsertError::TooLarge { fits }, what
//    SolidCraft's dialog shows as "largest that fits"), with expect(fits(..), #{ at_least: L })
//    so a gate can say "Fillet1's named fit is the true limit min(t, h/2)" (10 here; scx and the
//    pin both name 9.99 today: FIT_MARGIN, 1000 zones = 0.01 mm under the bound, kept although
//    the bound itself builds).
// ===================================================================================================
//
// The shape: a block 100 (x) by 40 (y) by 40 (z) on the origin, less a notch y 0..t, z h..40 along its
// whole length, leaving a lip y 0..t, z 0..h at the front (t 10, h 20 in the design).
//   fillet1  rounds the lip's two outer edges, (y 0, z 0) and (y 0, z h), both along x:
//            "full" = radius h/2 (the design: 10), "radius" = fillet1_r, "none".
//            With h/2 = t (the design) the full round is a half-round nose: one cylinder r h/2 about
//            the axis (y t, z h/2) in two faces, the lip's front and top faces gone. Its top line
//            (y t, z h) meets the notch wall y = t at a right angle (concave), tangent to where the
//            lip's top face was.
//   nose     how the half-round is made: "fillet" (Fillet1 above, the design: two cylinder faces), or
//            ONE half-cylinder face r h/2 about (y t, z h/2), the block then y t..40 (the notch's
//            wall carried down): "arc", the sketch's lines closed by a three-point arc through
//            (y t - h/2, z h/2) and extruded (SolidCraft's Extrude1 of the arc form), or "union",
//            the block y t..40 joined with a whole cylinder (its seam inside the block, at y t + h/2,
//            as SolidCraft's sketch circle puts it; only for h/2 <= 40 - t, the cylinder then inside
//            the back face y 40, tangent to it at equality). With arc or union fillet1 is not
//            used. Only at t = h/2 (the design) are the three the same solid, 135707.963268.
//            Two more one-face-like noses from (y t, z h) round to (t, 0), tilted at the junction
//            (PF6136): "spline", the peer's fitted spline (scx_planar's natural cubic through the
//            35 points a fit within 1e-4 mm keeps of the half-round; tan 2.5304e-3 there, a
//            position fit fixes no derivative), and "drafted", the arc about (t + s, h/2),
//            s = h/2 tan(nose_tilt) (default 5 deg). Fillet2's intended end on either is the
//            nose's tangent plane along the junction, z = h + u tan: it removes
//            (40 - h) k r^2 - (5/6 - pi/4) r^3 tan (t2 1220zzLY B). At t 10, h 20, r 3/9/12/20:
//            spline (unrounded 135707.917113) 135669.292057 / 135360.350562 / 135090.073421 /
//            133992.072781; drafted 5 deg (134073.965332) 134035.450234 / 133729.367626 /
//            133463.158902 / 132390.700911. Today scx refuses the spline at every r (PF6136),
//            caps the drafted r 3 with the nose continued (PF6133) and refuses r 9 up (PF6137).
//   fillet2  rounds the edge between the end cap x = 100 and the notch's inner wall y = t (z h..40),
//            radius fillet2_r (0 = none).
//
// Truth (k = 1 - pi/4; a convex round of a right-angled edge removes k r^2 per unit length):
//   body:                V0 = 40*40*100 - t (40 - h) 100                       (140000 at t 10, h 20)
//   fillet1 r (r <= t, 2r <= h): V0 - 2 k r^2 100.  The full round at t = h/2 = 10: 100 (200 - 50 pi)
//                        = 4292.036732 removed, V = 135707.963268 (both kernels, to 1e-6).
//   The largest fillet1 that fits is min(t, h/2) exactly (10): the lip's top face is t wide and the two
//                        rounds share its front face of height h. 10 builds on both kernels.
//   fillet2 r with a flat strip of the lip's top surviving (fillet1 none, or r1 < t): the round's end
//                        is cut by the lip-top plane z = h carried in (a flat ledge): it removes
//                        k r^2 (40 - h) = 20 k r^2, for r up to 40 - t = 30 (the end cap's width; at
//                        30 it meets the back face y = 40 tangentially). Both kernels to 1e-6:
//                        r 3/9/12/20/30 alone: 139961.371669 / 139652.345025 / 139381.946711 /
//                        138283.185307 / 136137.166941; with fillet1 r 5: V0 - 1073.009183 - 20 k r^2.
//                        Past w = 40 - t both keep the end cap's far edge (x 100, y 40): the ball stays
//                        tangent to the wall and passes through that edge, and the round takes
//                        (40 - h)(a r - a (r - w)/2 - r^2 asin(a/r)/2), a = sqrt(r^2 - (r - w)^2)
//                        (r 35: 134969.586786).
//   fillet2 r on the full nose (the subject): no wall-end plane survives. Both kernels cap the
//                        round's end with the nose cylinder CONTINUED into the block (y t..t+r): the
//                        cap dips to z = h/2 + sqrt((h/2)^2 - r^2) at y = t + r (14.359 at r 9), the
//                        "cylinder out of nowhere". It removes 20 k r^2 + E(r),
//                        E(r) = int_0^r (r - sqrt(r^2 - (r-u)^2)) (R - sqrt(R^2 - u^2)) du, R = h/2:
//                        E(3) = 0.074386, E(9) = 6.396385, E(9.5) = 8.017674, E(9.99) = 9.911161.
//                        scx's volumes match V1 - 20 k r^2 - E(r) to 1e-6 (r 9: 135353.911907, the
//                        design's value on both kernels). Because the continued cylinder ends at
//                        y = t + R, every r >= R (10) is refused on both kernels (scx blend_unrolled
//                        "a rail does not end on the end face at the vertex", the pin "the round
//                        passes over the face it ends on"), though nothing in the geometry limits it
//                        below 30.
//                        Intended (Brett: "the user never intended it to follow the cylinder"): the
//                        round's end cut by the nose's tangent plane at its top line, z = h, which
//                        is where the lip's top face was and what every r1 < 10 gives: removes
//                        exactly 20 k r^2: r 3 135669.334937, r 9 135360.308293, r 10 135278.759595,
//                        r 12 135089.909979, r 20 133991.148575, r 30 131845.130209. This also makes
//                        the volume continuous in fillet1_r: at r1 9.99 both kernels give the flat ledge
//                        (135368.888074 = closed form); at 10 the cylinder cap takes E(9) more.
//
// Known (12-20, scx g1093 vs pin17; README):
//  (a) full nose + fillet2 9: both build the cylinder cap (135353.911907, 9 faces), not the ledge.
//  (b) full nose + fillet2 >= 10: both refuse (9.5 and 9.99: scx builds the cylinder cap, the pin
//      refuses "Fillet Corner Error: Vertex Computation Failure"). Should build to 30.
//  (c) the same nose made as ONE half-cylinder face (a sketch arc, or a block joined with a whole
//      cylinder): scx refuses fillet2 9 (blend_finish, "loop 0 of face f2 is open in uv after use 2:
//      62.83 apart", the cylinder's period); the pin refuses the arc form and builds the joined one.
//      Here: the option `nose` (below), arc and union; owned by PF6137.
//  (d) NURBS nose (CLI: a fit spline within 1e-4 of the half-round, not an exact rational one):
//      scx refuses fillet2 9 (geom_rib_needs_general, row BL7n's intersector) and at 3 builds a cap
//      that RISES to z 26.84 at y 13 (the spline's polynomial run-on), leaving material; the pin
//      builds 9 with a cap close to the cylinder's (19.555 at y 13).
//  (d') nurbs=on in this lab (main a0965d3f2, the exact twin, 8/8 faces exact): scx refuses fillet2
//      on the NURBS nose, blend_finish (defect) at r 9 and 3, geom_run_out at 12; the ledge point
//      (fillet1 radius 9.99, fillet2 9) builds the same as analytic, 135368.888074 clean.
//  Lab run of the drop's file (12-20, before `nose`): all gates and sweeps run, no expectation unmet;
//      every volume equals the CLI's and the closed forms to 1e-6; the default point is warned (Prove
//      owes NurbsEdgeFoot on the cylinder cap), the ledge points clean.
//  (f) r1 = t = 10 < h/2 (h 30, the lip top consumed, a front strip left): scx caps Fillet2 9 with the
//      upper round's cylinder continued (E(9) under the ledge), the pin refuses: PF6133 too.
//      r1 = h/2 < t (t 15, a top strip left): both the ledge, 125360.308293.
//  (g) `nose` union in the lab: scx refuses Fillet2 9 with geom_crossing (SolidCraft's run of the
//      same form: blend_finish), the pin builds the cylinder cap; arc: both refuse (PF6137).
//  (e) fillet1 > 10: both refuse naming 9.99 as the largest that fits; 10 builds (X2 above).

describe("cylinder_out_of_nowhere", "Block with a notched front lip; the lip's two outer edges fully rounded into a half-round nose, then the end-cap/notch-wall edge rounded where it ends on the nose");

let t         = param("t", 10.0, #{ min: 2.0, max: 30.0, unit: "mm" });
let h         = param("h", 20.0, #{ min: 4.0, max: 36.0, unit: "mm" });
let fillet1   = choice("fillet1", "full", ["none", "full", "radius"]);
let fillet1_r = param("fillet1_r", 5.0, #{ min: 0.5, max: 20.0, unit: "mm" });
let fillet2_r = param("fillet2_r", 9.0, #{ min: 0.0, max: 39.0, unit: "mm" });
let nose      = choice("nose", "fillet", ["fillet", "arc", "union", "spline", "drafted", "log"]);
let nose_tilt = param("nose_tilt", 5.0, #{ min: -30.0, max: 30.0, unit: "deg" });
// what closes Fillet2's end behind the wall (Brett, D120): the nose's tangent plane, or the nose carried on
let surface   = choice("surface", "tangent", ["tangent", "follow"]);
// a round wider than the block it is on: keeps the far edge (the default), or rolls past it
let overflow  = choice("overflow", "keep_edges", ["keep_edges", "roll_past"]);
// how far the union nose's cylinder sticks out past the block's end cap: past 0 the round lands on the
// cylinder that is there, under either surface
let ext       = param("ext", 0.0, #{ min: 0.0, max: 60.0, unit: "mm" });

let x = [1.0, 0.0, 0.0];
let up = [0.0, 0.0, 1.0];
let block = box(frame([0.0, 0.0, 0.0], up, x), 100.0, 40.0, 40.0);
// the notch overhangs the block on x and -y and past the top so no face of it lies on one of the block's
let notch = box(frame([-1.0, -1.0, h], up, x), 102.0, t + 1.0, 41.0 - h);
let body = subtract(block, notch);
if nose == "fillet" {
    expect(body, #{ check: "clean", faces: 8, edges: 18, vertices: 12 });
    show(body);
}

let r1 = if nose != "fillet" { 0.0 } else if fillet1 == "full" { h / 2.0 } else if fillet1 == "radius" { fillet1_r } else { 0.0 };
let solid = body;
if nose == "fillet" && r1 > 0.0 {
    // the lip's front (block -y) with the block's bottom, and with the lip's top (the notch's floor)
    solid = round(body, [between(face(block, "-y"), face(block, "-z")),
                         between(face(block, "-y"), face(notch, "-z"))], r1);
    if r1 == t && 2.0 * r1 == h {
        // the half-round nose: the lip's front and top faces gone, two cylinder faces
        expect(solid, #{ check: "clean", faces: 8, edges: 18, vertices: 12 });
    } else if r1 < t && 2.0 * r1 < h {
        expect(solid, #{ check: "clean", faces: 10, edges: 24, vertices: 16 });
    } else {
        expect(solid, #{ check: "clean" });
    }
    show(solid);
}
let along = [1.0, 0.0, 0.0];
let across = [0.0, 1.0, 0.0];
let corners = [[t, 0.0], [40.0, 0.0], [40.0, 40.0], [t, 40.0], [t, h]];
if nose == "spline" || nose == "drafted" {
    // the profile in the yz plane (frame x = +y, y = +z), extruded 100 along x
    let profile = if nose == "spline" {
        // the fitted spline through the points of the half-round (radius h/2 about (t, h/2))
        // that a fit within 1e-4 mm keeps (degrees from +y; the lower half mirrors them), from
        // the junction (t, h) round to (t, 0): the peer's spline drawing, tan 2.5304e-3 at the
        // junction (a position fit fixes no derivative)
        let kept = [90.5, 91.0, 92.25, 93.5, 95.5, 98.75, 104.0, 106.75, 111.25, 120.5, 127.0,
                    134.75, 138.0, 147.75, 157.75, 169.25, 180.0];
        let angles = kept;
        for i in 0..kept.len() - 1 { angles.push(360.0 - kept[kept.len() - 2 - i]); }
        let pts = [];
        for a in angles {
            pts.push([t + h / 2.0 * cos_deg(a), h / 2.0 + h / 2.0 * sin_deg(a)]);
        }
        spline_polygon(corners, pts)
    } else {
        // the arc from (t, h) to (t, 0) about (t + s, h/2), s = h/2 tan(nose_tilt): tilted
        // nose_tilt at the junction (positive: the round's end rises behind the wall)
        let s = h / 2.0 * tan(nose_tilt * pi() / 180.0);
        let r = sqrt(h * h / 4.0 + s * s);
        arc_polygon(corners, [t + s - r, h / 2.0])
    };
    solid = tapered(frame([0.0, 0.0, 0.0], along, across), profile, 100.0, 0.0);
    expect(solid, #{ check: "clean" });
    show(solid);
} else if nose == "arc" {
    // the profile in the yz plane (frame x = +y, y = +z), extruded 100 along x
    let profile = arc_polygon(corners, [t - h / 2.0, h / 2.0]);
    solid = tapered(frame([0.0, 0.0, 0.0], along, across), profile, 100.0, 0.0);
    // the nose of the fillet form's design (t = h/2): its counts (t2 zzMQ: only there)
    if h == 2.0 * t {
        expect(solid, #{ check: "clean", faces: 7, edges: 15, vertices: 10 });
    } else {
        expect(solid, #{ check: "clean" });
    }
    show(solid);
} else if nose == "union" {
    // the whole cylinder must stay inside the block's back (y 40): h/2 <= 40 - t, touching it
    // at equality (the tangency control); past that it would add material beyond the back
    if h / 2.0 > 40.0 - t {
        throw "nose union: the whole cylinder (radius h/2 about y t) passes the back face y 40; needs h/2 <= 40 - t";
    }
    let back = box(frame([0.0, t, 0.0], up, x), 100.0, 40.0 - t, 40.0);
    let whole = cylinder(frame([0.0, t, h / 2.0], along, across), h / 2.0, 100.0 + ext);
    solid = union(back, whole);
    if h == 2.0 * t && ext == 0.0 {
        expect(solid, #{ check: "clean", faces: 7, edges: 15, vertices: 10 });
    } else {
        expect(solid, #{ check: "clean" });
    }
    show(solid);
}
if nose == "log" {
    // page D120's block on a log (PF7246): 16 mm wide, its top at z 40, on a log of radius 10
    // about (y t + 8, z 0) that ends flush with it. The log's
    // tangent plane rises behind the wall: the round ends on z = 6 + 4 u / 3
    let block_on_log = [[t + 16.0, 6.0], [t + 16.0, 40.0], [t, 40.0], [t, 6.0]];
    let profile = arc_polygon(block_on_log, [t + 8.0, -10.0]);
    solid = tapered(frame([0.0, 0.0, 0.0], along, across), profile, 100.0, 0.0);
    expect(solid, #{ check: "clean" });
    show(solid);
}
if ext > 0.0 && nose != "union" { throw "ext: only the union nose has a cylinder to stick out"; }
if fillet2_r > 0.0 {
    // the end cap x = 100 with the notch's inner wall y = t (z h..40)
    let edge = if nose == "fillet" {
        between(face(block, "+x"), face(notch, "+y"))
    } else {
        meeting(solid, [100.0, 0.0, 0.0], along, [0.0, t, 0.0], [0.0, -1.0, 0.0])
    };
    let out = round(solid, edge, fillet2_r, #{ surface: surface, overflow: overflow });
    // counts where checked on scx (model.faces / model.edges): no fillet1, or one that leaves
    // both the lip's front and top faces, with the round short of the end cap's width (40 - t)
    let plain = nose == "fillet" && (r1 == 0.0 || (r1 < t && 2.0 * r1 < h));
    // the strip of the end cap left beside the round. Within the zone (1e-5; exactly one zone
    // too, PF6447) it has no width: the round's rail is the cap's far edge, one edge and one
    // vertex fewer. Five zones wide it is kept. Between the two its short side closes on the
    // reach the kernel joins new vertices at, and the counts are not asked.
    let strip = 40.0 - t - fillet2_r;
    let closed = strip >= 0.0 && strip <= 0.00001;
    if plain && (closed || strip >= 0.00005) {
        let f = if r1 > 0.0 { 11 } else { 9 };
        let e = if r1 > 0.0 { 27 } else { 21 };
        if closed { e -= 1; }
        expect(out, #{ check: "clean", faces: f, edges: e, vertices: e - f + 2 });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}

// Fillet1 alone: the full round's limit (r 10 builds, 9.99 is what both kernels name as the largest).
sweep("lip", #{ fillet1: ["radius"], fillet1_r: [5.0, 9.0, 9.99, 10.0], fillet2_r: [0.0, 9.0] });
// Fillet2's end, over a wide range of radii: on the nose (the subject), on a lip-top ledge
// (fillet1 radius 5), and alone. The geometry allows up to 30 (40 - t) in all three.
sweep("end", #{ fillet1: ["full", "none"], fillet2_r: [3.0, 9.0, 9.5, 9.99, 10.0, 12.0, 15.0, 20.0, 25.0, 29.99, 30.0, 35.0] });
// The report's lip (PF6378: t 12, Fillet1 radius 12, its two rounds meeting in a crease on the
// lip's front) either side of the end cap's width, 28: one law on the nose and without it.
sweep("end_cap_width", #{ t: [12.0], fillet1: ["radius", "none"], fillet1_r: [12.0], fillet2_r: [27.99, 28.0, 29.0, 30.0, 35.0] });
sweep("end_ledge", #{ fillet1: ["radius"], fillet1_r: [5.0, 9.99], fillet2_r: [3.0, 9.0, 12.0, 20.0, 30.0, 35.0] });
// Other lips whose full round is still a half-round nose (h = 2t), and lips where it is not
// (h < 2t: a flat strip of the lip's top survives; h > 2t: refused, the round is wider than the lip).
// The one-face nose (PF6137): Fillet2 on the arc and union forms.
sweep("one_face", #{ nose: ["arc", "union"], fillet2_r: [3.0, 9.0, 12.0, 20.0] });
// The noses the tangent-plane end (PF6136) is for: the fitted spline and the arc tilted 5 deg.
// Intended: the round's end on the nose's tangent plane along the junction, z = h + u tan:
// removes (40 - h) k r^2 - (5/6 - pi/4) r^3 tan from the unrounded body.
sweep("tilted", #{ nose: ["spline", "drafted"], fillet2_r: [3.0, 9.0, 12.0, 20.0] });
sweep("followed", #{ surface: ["follow"], nose: ["fillet", "arc", "spline", "drafted"], fillet2_r: [3.0, 9.0, 12.0] });
sweep("sticking_out", #{ surface: ["tangent", "follow"], nose: ["union"], ext: [0.01, 25.0], fillet2_r: [3.0, 9.0] });
// Rounds wider than the 16 mm block on the log, either choice at its far edge (Brett, D120).
// Rolled past: int_0^16 (r - sqrt(2ru - u^2)) (34 - 4u/3) du, 1990.419378 at r 18 and 3984.931547
// at r 27; the far edge kept: less (r - sqrt(32 r - 256)) 1120/3, 1948.809070 and 3110.456458.
sweep("wide", #{ nose: ["log"], overflow: ["keep_edges", "roll_past"], fillet2_r: [9.0, 16.0, 18.0, 27.0] });
sweep("lip_shape", #{ t: [5.0, 8.0, 10.0, 15.0], h: [10.0, 16.0, 20.0], fillet1: ["full"], fillet2_r: [3.0, 9.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in the
// viewer (`scx-lab record`). Brett's design is the default point.
gate(#{});                                                   // (a): the cylinder cap today
gate(#{ fillet2_r: 3.0 });
gate(#{ fillet2_r: 0.0 });                                   // the nose alone: 135707.963268
gate(#{ fillet1: "radius", fillet1_r: 9.99, fillet2_r: 9.0 }); // the ledge: 135368.888074
gate(#{ fillet1: "radius", fillet1_r: 10.0, fillet2_r: 0.0 }); // the limit builds (e)
gate(#{ fillet1: "none", fillet2_r: 30.0 });                 // the end cap's whole width: 136137.166941
gate(#{ fillet1: "radius", fillet1_r: 5.0, fillet2_r: 30.0 }); // 135064.157758
// Known failing (b): should build with the ledge cap, 20 k r^2 removed.
gate(#{ fillet2_r: 12.0 });                                  // intended 135089.909979
gate(#{ fillet2_r: 20.0 });                                  // intended 133991.148575
