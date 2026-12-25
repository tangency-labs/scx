// Written for solidcorex. Apache-2.0.
// A spindle: the arc of radius 109/6 about (-91/6, 0) from (0, -10) through (3, 0) to (0, 10)
// in the half plane (distance from the axis, height), turned the whole way round its axis: a
// sharp-ended lemon of one face, 20 mm long and 6 mm across, its middle on the origin. Two
// bodies made of spindles, the second the first turned `turn` degrees about z and combined
// with it:
// - `one`: one spindle on z, so the turn is about its own axis and the two are one body whose
//   seams alone differ;
// - `crossed`: a spindle on z joined with one on x;
// - `three`: three spindles in the plane y = 0, on z and leaning 45 and 90 degrees from it;
// - `star`: four spindles in the plane y = 0, on z and leaning 45, 90 and 135 degrees from it;
// - `stars`: the star joined with three copies of it, turned 1, 2 and 3 times `turn`;
// - `axes`: three longer spindles (40 long, 10 across: the arc of radius 42.5 through
//   (5, 0)), one on each of x, y and z, no second body. `seam_x`, `seam_y` and `seam_z` turn
//   each about its own axis, which moves its seam and nothing else: at 0 the seam of the
//   spindle on z passes through the y = 0 plane at x > 0, that of the one on x through z = 0 at
//   y > 0, that of the one on y through x = 0 at z > 0.
// Every other body holds the spindle on z, so at `tilt` 0 the operands share it exactly. `tilt`
// leans each body's spindles that much further about y before the turn, given as how far the
// tip of the spindle on z stands off the axis: the shared spindles then stand a hair apart.
// `flip` on turns the second body end for end first (about x: at `tilt` 0 the same body, but for
// `three`, whose spindle at 45 degrees then leans 135).
// `copy` says how the second body is made: `moved`, a copy of the finished first body turned,
// as SolidCraft's Move copies one; `made`, each of its spindles revolved where it stands and
// joined there; `none` (the default), no second body: the first alone.
//
// `valleys` rounds the inside edges of `three` (no second body) with a ball of radius `r`, in
// one blend. Each pair of spindles crosses in two valleys, opposite each other, that run
// between the points (0, 3, 0) and (0, -3, 0), where all three spindles touch: there a valley's
// two faces are tangent, so its round has no width and closes on the point. `one` is a valley
// between the spindles on z and at 45 degrees; `half` half
// a valley of the pair on z and at 90 degrees, from its middle to (0, -3, 0) on the side x > 0;
// `opposite` the two valleys of the pair on z and at 45 degrees; `all` the six; `turns` the six in three blends, a
// pair at a time, which must give the body of `all`. On `axes` only `all` is made: the twelve
// valleys, a pair's four, that meet by threes at the eight points where |x| = |y| = |z|. `cut`
// says what fills a valley: `round`, a ball of radius `r`, or `chamfer`, a flat set back `r`.
//
// Expected, from geometry alone: every ray from the origin meets each spindle once, farther
// out the nearer it is to that spindle's axis, so the union reaches along each ray as far as
// the spindle with the nearest axis and the common part as far as the farthest. The volumes
// below integrate r^3 / 3 over the nearest axes' cells (Gauss, 40 points a piece, the pieces
// split where the nearest axis changes); a face is one such cell on one half of a spindle, two
// for a spindle (one a tip) wherever its middle is covered:
// - one spindle 309.235462178 (1 face); joined with itself at any turn, the same;
// - crossed 481.598779192; turned 45 and joined 613.154991056 (6 faces); 90, 640.987070661;
// - the star 681.678882643 (8 faces); two stars at 45, 958.578016785 (14 faces); all four at
//   45, 1420.839188280 (26 faces: 13 different axes).
// - three spindles 581.638830918, 6 faces (two a spindle); each valley's round adds one between them, and
//   the spindles' own seams part it at y = 0. The rounds, by an integral over the ball's
//   positions with no kernel in it: `half` at r 0.2 581.646033669; `opposite` at 0.5
//   582.085285023; `all` 582.703315175 at 0.5 and 585.411067444 at 1.
// - the three on the axes, one 1705.131224 and joined 3764.929775500 at every seam: 6 spindle
//   tips and no middles, so 6 faces, those a seam crosses counted once.
// Tilted, two spindles stand up to 0.77 tilt apart: `one` at turn 45 has 4 faces and volume
// 329.834763001 at tilt 1, 315.492186996 at 0.3, 310.175656540 at 0.045, 309.339934643 at
// 0.005, 309.244864710 at 0.00045 (45 times the zone, 1e-5: two surfaces, never one).
//
// Known: PF7135 (at tilt 0.00045 to 0.045 the join of two spindles runs without an end, so no
// test point stands there until it is bounded: run it by hand); PF7136 (at tilt 0.1 `one`, and
// `crossed` at 0.045 and 1, are refused; so is a star `made` at 45, where the four spindles touch
// at one point off the coordinate axes). With `nurbs` on scx leaves a revolution as it is.

describe("spindles", "Sharp-ended spindles through one point, crossed and in stars, combined with a copy turned about a spindle's own axis, exactly or a hair off it");

let bodies = choice("bodies", "one", ["one", "crossed", "three", "star", "stars", "axes"]);
let turn   = param("turn", 45.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let tilt   = param("tilt", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });
let op     = choice("op", "union", ["union", "subtract", "intersect"]);
let flip   = choice("flip", "off", ["off", "on"]);
let copy   = choice("copy", "none", ["none", "moved", "made"]);
let valleys = choice("valleys", "none", ["none", "half", "one", "opposite", "all", "turns"]);
let r      = param("r", 0.5, #{ min: 0.01, max: 2.0, unit: "mm" });
let cut    = choice("cut", "round", ["round", "chamfer"]);
let seam_x = param("seam_x", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let seam_y = param("seam_y", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let seam_z = param("seam_z", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });

// the half profile: the axis, then the arc back through (3, 0)
let lens = arc_polygon([[0.0, 10.0], [0.0, -10.0]], [3.0, 0.0]);
// the lean a tip `tilt` off z makes, degrees (the tip is 10 from the origin)
let lean = asin(tilt / 10.0) * 180.0 / pi();

// the frame of the spindle leaning `a` degrees from z towards x, turned end for end about x
// first where `up` is -1 (1: as it is), turned `t` about z
fn along(a, t, up) {
    let ca = cos_deg(a);
    let sa = sin_deg(a);
    let ct = cos_deg(t);
    let st = sin_deg(t);
    frame([0.0, 0.0, 0.0], [sa * ct, sa * st, up * ca], [ca * ct, ca * st, -up * sa])
}

fn body(kind, lens, lean, t, up) {
    let b = revolved(along(lean, t, up), lens);
    let more = if kind == "one" { [] } else if kind == "crossed" { [90.0] } else if kind == "three" { [45.0, 90.0] } else { [45.0, 90.0, 135.0] };
    for a in more {
        b = union(b, revolved(along(lean + a, t, up), lens));
    }
    b
}

// the valleys `edges` of `b` filled by a ball of radius `r` or by a flat set back `r`
fn filled(cut, b, edges, r) {
    if cut == "chamfer" { chamfer(b, edges, r) } else { round(b, edges, r) }
}

let o = [0.0, 0.0, 0.0];
let seams = seam_x != 0.0 || seam_y != 0.0 || seam_z != 0.0;
if seams && bodies != "axes" {
    throw "seam_x, seam_y and seam_z turn the spindles of axes alone";
}
if bodies == "axes" && (copy != "none" || tilt != 0.0 || (valleys != "none" && valleys != "all")) {
    throw "axes stands alone: copy none, tilt 0, valleys none or all";
}
// the spindles of `axes`, on z, x and y
let on_axes = if bodies == "axes" {
    let long = arc_polygon([[0.0, 20.0], [0.0, -20.0]], [5.0, 0.0]);
    [
        revolved(frame(o, [0.0, 0.0, 1.0], [cos_deg(seam_z), sin_deg(seam_z), 0.0]), long),
        revolved(frame(o, [1.0, 0.0, 0.0], [0.0, cos_deg(seam_x), sin_deg(seam_x)]), long),
        revolved(frame(o, [0.0, 1.0, 0.0], [sin_deg(seam_y), 0.0, cos_deg(seam_y)]), long),
    ]
} else {
    []
};
let kind = if bodies == "stars" { "star" } else { bodies };
let a = if bodies == "axes" {
    union(union(on_axes[0], on_axes[1]), on_axes[2])
} else {
    body(kind, lens, lean, 0.0, 1.0)
};
let from = if flip == "on" { turned(a, o, [1.0, 0.0, 0.0], 180.0) } else { a };
let copies = if copy == "none" { 0 } else if bodies == "stars" { 3 } else { 1 };
let out = a;
if bodies == "axes" {
    if valleys == "all" {
        let z = on_axes[0];
        let x = on_axes[1];
        let y = on_axes[2];
        out = filled(cut, a, [between(z, x), between(x, y), between(z, y)], r);
    }
} else if valleys != "none" {
    if bodies != "three" || copy != "none" {
        throw "valleys are rounded on the three spindles alone: bodies three, copy none";
    }
    let s0 = revolved(along(lean, 0.0, 1.0), lens);
    let s1 = revolved(along(lean + 45.0, 0.0, 1.0), lens);
    let s2 = revolved(along(lean + 90.0, 0.0, 1.0), lens);
    out = union(union(s0, s1), s2);
    // the planes stand a little off the points every valley shares
    let near = 0.05;
    // the valley of the first pair on the side of z
    let d = [sin_deg(lean + 22.5), 0.0, cos_deg(lean + 22.5)];
    let one = on_side(between(s0, s1), [-near * d[0], 0.0, -near * d[2]], d);
    out = if valleys == "half" {
        let lower = [cos_deg(lean + 45.0), 0.0, -sin_deg(lean + 45.0)];
        let wide = on_side(between(s0, s2), [-near * lower[0], 0.0, -near * lower[2]], lower);
        filled(cut, out, on_side(wide, [0.0, near, 0.0], [0.0, -1.0, 0.0]), r)
    } else if valleys == "one" {
        filled(cut, out, one, r)
    } else if valleys == "opposite" {
        filled(cut, out, between(s0, s1), r)
    } else if valleys == "all" {
        filled(cut, out, [between(s0, s1), between(s1, s2), between(s0, s2)], r)
    } else {
        let first = filled(cut, out, between(s0, s1), r);
        let second = filled(cut, first, between(s1, s2), r);
        filled(cut, second, between(s0, s2), r)
    };
}
for k in 1..(copies + 1) {
    let b = if copy == "made" {
        body(kind, lens, lean, turn * k, if flip == "on" { -1.0 } else { 1.0 })
    } else {
        turned(from, o, [0.0, 0.0, 1.0], turn * k)
    };
    out = if op == "union" {
        union(out, b)
    } else if op == "subtract" {
        subtract(out, b)
    } else {
        intersect(out, b)
    };
}
if bodies == "axes" && valleys == "none" {
    expect(out, #{ check: "clean", faces: 6 });
} else if tilt == 0.0 && bodies == "one" && op != "subtract" {
    expect(out, #{ check: "clean", faces: 1 });
} else if bodies == "three" && tilt == 0.0 && valleys != "none" {
    // one face a valley's piece between seams that part it for both its faces
    let faces = if valleys == "half" { 8 } else if valleys == "opposite" { 10 } else if valleys == "one" { 8 } else { 17 };
    expect(out, #{ check: "clean", faces: faces });
} else if tilt == 0.0 && turn == 45.0 && op == "union" && copies > 0 {
    let faces = if bodies == "crossed" { 6 } else if bodies == "star" { 14 } else if bodies == "three" { 10 } else { 26 };
    expect(out, #{ check: "clean", faces: faces });
} else {
    expect(out, #{ check: "clean" });
}
show(out);

sweep("turn", #{ turn: [0.0, 15.0, 45.0, 90.0, 180.0, 300.0], bodies: ["one", "crossed"], copy: ["moved"] });
sweep("valleys", #{ bodies: ["three"], copy: ["none"], valleys: ["half", "one", "opposite", "all", "turns"], r: [0.2, 0.5, 1.0] });
sweep("seams", #{ bodies: ["axes"], copy: ["none"], seam_x: [0.0, 30.0], seam_y: [0.0, 60.0], seam_z: [0.0, 45.0, 90.0] });
sweep("cuts", #{ bodies: ["axes"], copy: ["none"], valleys: ["all"], cut: ["round", "chamfer"], r: [0.2, 0.5, 1.0] });
sweep("op", #{ op: ["union", "subtract", "intersect"], bodies: ["one", "crossed"], copy: ["moved"], flip: ["off", "on"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ copy: "moved" });
gate(#{ copy: "moved", turn: 90.0 });
gate(#{ bodies: "crossed", copy: "moved" });
gate(#{ bodies: "star", copy: "moved" });
gate(#{ bodies: "stars", copy: "moved" });
gate(#{ bodies: "three", copy: "none", valleys: "all", r: 0.5 });
gate(#{ bodies: "three", copy: "none", valleys: "all", r: 1.0 });
gate(#{ bodies: "three", copy: "none", valleys: "opposite", r: 0.5 });
gate(#{ bodies: "three", copy: "none", valleys: "half", r: 0.2 });
