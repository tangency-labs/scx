// Written for solidcorex. Apache-2.0.
// A user's design (55, 2026-12-28) from its plain values: a square of 8 swept 10 straight up while it
// turns a whole turn, the four edges its corners sweep rounded 1, then the whole outline of the end
// face rounded 1 in a second blend. That last round is the point `design`, refused today (PF11065), so
// the sliders open with the end left sharp; `end` at round is the design.
//
// The section is `w` by `d` about the path, `h` high, turned `twist` degrees on the way. `along`
// blends the four swept edges by `along_size`; `end` then blends the end face's outline, the arcs the
// first blend left in it too, by `end_size`.
//
// What the sliders change:
//   the walls lean more the further out they are, by atan(k rho) at rho from the path, k the twist
//   per mm: at a whole turn in 10 a corner of the design leans 74 degrees, and the end's outline has a
//   sharp and a blunt side at each corner;
//   the rounds of two swept edges meet on a wall as along_size grows, on the narrower wall first;
//   past end_size = along_size the end's round is wider than the corners it runs round.
//
// Volumes, none of them from a kernel. Unblended w d h at any twist: the section turns about its
// centre. Rounds along the edges: every level slice is the same one turned, so h times its area (the
// ball's centre stands r from both walls, on a helix; `corner` below takes what lies outside
// the balls). Untwisted, the end's blend too: its slice is the outline moved in by s, and s and s^2
// are integrated over the depth. A twisted chamfer or a twisted end is held to a clean check alone.

describe("twisted_bar", "A rectangular bar twisted up to a whole turn: the four edges its corners sweep rounded or chamfered, then the end face's outline");

let w          = param("w", 8.0, #{ min: 1.0, max: 40.0, unit: "mm" });
let d          = param("d", 8.0, #{ min: 1.0, max: 40.0, unit: "mm" });
let h          = param("h", 10.0, #{ min: 1.0, max: 100.0, unit: "mm" });
let twist      = param("twist", 360.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let along      = choice("along", "round", ["none", "round", "chamfer"]);   // the edges the corners sweep
let along_size = param("along_size", 1.0, #{ min: 0.05, max: 10.0, unit: "mm" });
let end        = choice("end", "none", ["none", "round", "chamfer"]);      // the end face's outline, after them
let end_size   = param("end_size", 1.0, #{ min: 0.05, max: 10.0, unit: "mm" });

fn turn(p, a) { [p[0] * cos(a) - p[1] * sin(a), p[0] * sin(a) + p[1] * cos(a)] }

// Where the centre of a ball of radius r touching the wall x = a at (a, t) crosses the slice, the
// wall turning k a mm: the wall's normal there is (1, 0, k t) / q.
fn centre(a, t, k, r) {
    let q = sqrt(1.0 + k * k * t * t);
    turn([a - r / q, t], r * k * k * t / q)
}

// Whether the ball of radius r about c, its centre in the slice at its own height, touches the wall at
// `half` along the normal at `turned` where it is to, `foot` from the wall's middle, and passes neither
// that wall nor the one opposite. In the slice z off the centre the bar has turned k z against c, so the
// ball's disc reaches out |cos(angle - k z)| + sqrt(r^2 - z^2) along the normal. From z = 0 to the
// nearest z where c lies along the normal that is concave: one peak. Any other z has its reach
// matched at one no further from 0, with a disc no smaller, so that peak is the furthest of all.
fn touches(c, half, turned, k, r, foot) {
    let out = hypot(c[0], c[1]);
    let angle = atan2(c[1], c[0]) - turned;
    let turn_to = angle;                             // by what c is turned from the nearest normal
    while turn_to > pi() / 2.0 { turn_to -= pi(); }
    while turn_to < -pi() / 2.0 { turn_to += pi(); }
    let end = max(-r, min(r, turn_to / k));
    let past = |z| out * abs(cos(angle - k * z)) + sqrt(max(0.0, r * r - z * z)) - half;
    let lo = 0.0;
    let hi = 1.0;
    for i in 0..100 {
        let p = lo + (hi - lo) / 3.0;
        let q = hi - (hi - lo) / 3.0;
        if past.call(end * p) < past.call(end * q) { lo = p; } else { hi = q; }
    }
    let most = max(max(past.call(0.0), past.call(end)), past.call(end * (lo + hi) / 2.0));
    let z = r * k * foot / sqrt(1.0 + k * k * foot * foot);      // where the ball meets the wall at `foot`
    let there = z * end >= -1e-9 * r && abs(z) <= abs(end) * (1.0 + 1e-9) + 1e-9 * r;
    most < 1e-8 && there && cos(angle - k * z) > 0.0 && abs(past.call(z)) < 1e-8
}

// The slice's corner (a, b) between the walls x = a and y = b, rounded r: the area taken, and where the
// round's feet stand on the two walls, `t` along x = a and `u` along y = b, each counter-clockwise from
// the wall's middle. `fits`: the solve met, and its ball touches the two walls there and stays inside
// the bar, whose other turns cut it off where the twist is steep for its size.
fn corner(a, b, k, r) {
    if k == 0.0 { return #{ area: (1.0 - pi() / 4.0) * r * r, t: b - r, u: r - a, fits: true }; }
    let miss = |t, u| {
        let p = centre(a, t, k, r);
        let q = turn(centre(b, u, k, r), pi() / 2.0);
        [p[0] - q[0], p[1] - q[1]]
    };
    let t = b - r;
    let u = r - a;
    let fits = false;
    for i in 0..40 {
        let f = miss.call(t, u);
        if hypot(f[0], f[1]) < 1e-11 { fits = true; break; }
        let e = 1e-6;
        let t1 = miss.call(t + e, u);
        let t0 = miss.call(t - e, u);
        let u1 = miss.call(t, u + e);
        let u0 = miss.call(t, u - e);
        let m = [(t1[0] - t0[0]) / (2.0 * e), (u1[0] - u0[0]) / (2.0 * e), (t1[1] - t0[1]) / (2.0 * e), (u1[1] - u0[1]) / (2.0 * e)];
        let det = m[0] * m[3] - m[1] * m[2];
        if det == 0.0 { break; }
        t -= (m[3] * f[0] - m[1] * f[1]) / det;
        u -= (m[0] * f[1] - m[2] * f[0]) / det;
    }
    let c = centre(a, t, k, r);
    if !fits || !touches(c, a, 0.0, k, r, t) || !touches(c, b, pi() / 2.0, k, r, u) {
        return #{ area: 0.0, t: t, u: u, fits: false };
    }
    // the ball cuts the slice in discs, and the round's outline there is what they sweep: the ball at height most sin(s), s from foot to
    // foot. Even steps of s and not of the height, which crowds at a foot where the wall leans much.
    let out = hypot(c[0], c[1]);
    let most = r * k * out / sqrt(1.0 + k * k * out * out);
    let angle = |foot| asin(max(-1.0, min(1.0, -r * k * foot / sqrt(1.0 + k * k * foot * foot) / most)));
    let from = angle.call(u);
    let to = angle.call(t);
    let at = |s| {
        let z = most * sin(s);
        let m = turn(c, k * z);
        let side = z / (k * out);
        let up = r * cos(s);
        [m[0] + (up * m[0] - side * m[1]) / out, m[1] + (up * m[1] + side * m[0]) / out]
    };
    let taken = |n| {
        let q = [-u, b];
        let twice = a * b - t * a + a * b + u * b;   // along the walls, foot to corner to foot
        for i in 1..=n {
            let p = at.call(from + (to - from) * i / n);
            twice += q[0] * p[1] - p[0] * q[1];
            q = p;
        }
        twice / 2.0
    };
    #{ area: (4.0 * taken.call(256) - taken.call(128)) / 3.0, t: t, u: u, fits: true }
}

let blend = |how, body, edges, size| if how == "round" { round(body, edges, size) } else { chamfer(body, edges, size) };

let up = [0.0, 0.0, 1.0];
let section = polygon([[-w / 2.0, -d / 2.0], [w / 2.0, -d / 2.0], [w / 2.0, d / 2.0], [-w / 2.0, d / 2.0]]);
let bar = swept(frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]), section, line(h), #{ twist: twist });
let volume = w * d * h;
expect(bar, #{ check: "clean", faces: 6, edges: 12, volume: [volume, 0.00001] });
show(bar);

let body = bar;
let known = true;
let faces = 6;
if along != "none" {
    let r = along_size;
    body = blend.call(along, body, sweep_edges(bar, "along"), r);
    faces += 4;
    if along == "round" {
        let k = twist * pi() / 180.0 / h;
        let one = corner(w / 2.0, d / 2.0, k, r);
        let two = corner(d / 2.0, w / 2.0, k, r);
        // each ball fits, some of every wall is left between its rounds, and they take some of the slice
        known = one.fits && two.fits && one.t > two.u && two.t > one.u
            && one.area > 0.0 && two.area > 0.0 && 2.0 * (one.area + two.area) < w * d;
        volume -= 2.0 * h * (one.area + two.area);
    } else {
        known = twist == 0.0 && 2.0 * r < min(w, d);
        volume -= 2.0 * h * r * r;
    }
    if known {
        expect(body, #{ check: "clean", faces: faces, volume: [volume, 0.0001] });
    } else {
        expect(body, #{ check: "clean" });
    }
    show(body);
}

if end != "none" {
    let r = end_size;
    body = blend.call(end, body, in_plane(bar, [0.0, 0.0, h], up), r);
    // s, how far in the slice stands, and s^2, over the depth
    let s1 = if end == "round" { (1.0 - pi() / 4.0) * r * r } else { r * r / 2.0 };
    let s2 = if end == "round" { (5.0 / 3.0 - pi() / 2.0) * r * r * r } else { r * r * r / 3.0 };
    volume -= 2.0 * (w + d) * s1 - 4.0 * s2;
    let left = min(w, d) - 2.0 * r;                  // of the narrower side
    if along == "round" {
        volume += (4.0 - pi()) * (2.0 * along_size * s1 - s2);
        known = known && r <= along_size;
    } else if along == "chamfer" {
        let g = 2.0 - sqrt(2.0);
        volume += 2.0 * (2.0 * along_size * g * s1 - g * g * s2);
        left = min(w, d) - 2.0 * along_size - 2.0 * (sqrt(2.0) - 1.0) * r;
        known = known && g * r < along_size;
    }
    faces += if along == "none" { 4 } else { 8 };
    if known && twist == 0.0 && left > 0.0 && r < h {
        expect(body, #{ check: "clean", faces: faces, volume: [volume, 0.0001] });
    } else {
        expect(body, #{ check: "clean" });
    }
    show(body);
}

sweep("twist", #{ twist: [0.0, 45.0, 90.0, 180.0, 270.0, 360.0], along: ["none", "round", "chamfer"], end: ["none", "round", "chamfer"] });
sweep("size", #{ along_size: [0.25, 0.5, 1.0, 1.5, 2.0], end_size: [0.25, 0.5, 1.0, 1.5, 2.0], twist: [90.0, 360.0] });
sweep("section", #{ w: [4.0, 8.0, 16.0], h: [5.0, 10.0, 40.0], end: ["none", "round"] });
gate(#{});
