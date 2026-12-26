// Written for solidcorex. Apache-2.0.
//! Brett's picked cases (PF5977) and the lab extensions they need, on scx: each case loads and
//! builds, checked against values derived apart from the build (closed forms, or the pin's
//! answer where no closed form is derived).

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use scx_num::fmath;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The volume and face count of the shown body under Sample, which must be built and clean
/// (rank 4, or 3 owing only sampled bounds).
fn built(source: &str, point: &[(&str, Value)]) -> (f64, usize) {
    built_saying(source, point, &[])
}

/// [`built`], where the body carries exactly the warnings `said`.
fn built_saying(source: &str, point: &[(&str, Value)], said: &[&str]) -> (f64, usize) {
    let case = load(source, &at(point)).unwrap_or_else(|e| unreachable!("{e}"));
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
    assert!(
        m.warnings == said && (m.outcome.rank == 4 || m.outcome.rank == 3),
        "{m:?}"
    );
    let v = m.volume.unwrap_or_else(|| unreachable!("{m:?}")).0;
    let faces = m
        .counts
        .and_then(|c| c.first().copied())
        .unwrap_or_else(|| unreachable!("{m:?}"));
    (v, faces)
}

/// Composite Simpson over `[a, b]` with `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

const BOX_SPHERE_CAP: &str = include_str!("../cases/box_sphere_cap.rhai");

/// G, `box_sphere_cap`: the cube of side 2a and the sphere of radius R (a sqrt 2 < R < a sqrt 3)
/// in common is the ball less six caps of height R - a, with the twelve lens-shaped
/// regions two caps share added back (no point lies beyond three faces):
/// V = 4/3 pi R^3 - 6 pi h^2 (3R - h) / 3 + 12 D, D = the ball's part with x > a, y > a,
/// integrated in y in closed form and in x by Simpson. 14 faces: 6 planes and 8 sphere
/// triangles.
#[test]
fn box_sphere_cap_unblended_is_the_ball_less_six_caps() {
    let (a, r) = (10.0_f64, 15.0_f64);
    let pi = core::f64::consts::PI;
    let h = r - a;
    // the ball's part over y in [a, c], c = sqrt(R^2 - x^2): the integral of 2 sqrt(c^2 - y^2)
    let column = |x: f64| {
        let c2 = r * r - x * x;
        let c = c2.sqrt();
        c2 * pi / 2.0 - (a * (c2 - a * a).max(0.0).sqrt() + c2 * fmath::asin((a / c).min(1.0)))
    };
    let d = simpson(column, a, (r * r - a * a).sqrt(), 200_000);
    let v = 4.0 / 3.0 * pi * r * r * r - 6.0 * pi * h * h * (3.0 * r - h) / 3.0 + 12.0 * d;
    let (got, faces) = built(BOX_SPHERE_CAP, &[("blend", text("none"))]);
    assert!((got - v).abs() <= 1e-7 * v, "{got} {v}");
    assert_eq!(faces, 14);
}

/// G at its default (round 1 of the 24 arcs): the pin's answer, 7895.887372 mm^3 and 38 faces
/// (the case's header; scx and the pin agree to 1e-9).
#[test]
fn box_sphere_cap_rounded_arcs_match_the_pin() {
    let (got, faces) = built(BOX_SPHERE_CAP, &[]);
    assert!((got - 7895.887372).abs() <= 1e-5, "{got}");
    assert_eq!(faces, 38);
}

/// G at its default, in closed form (row PF6100): the rolling ball of radius 1 has its centre
/// on `x = 9`, 14 from the origin, so each round is the torus of major radius `q = sqrt 115`
/// about a cube axis, from its tangent line on the plane (tube angle 0) to the one on the
/// sphere (`alpha = acos(9/14)`); the plane keeps the square within `q` of its centre, the
/// sphere its points with every coordinate within `X = 15 * 9/14`, and two rounds meeting at
/// a sharp cube edge meet on the symmetry plane between them. With `W(b, r) = pi/2 - 2
/// acos(b/r)`, the azimuth a quadrant keeps where both other coordinates are within `b`:
/// a plane `pi q^2 - 4 (q^2 acos(10/q) - 10 sqrt 15)`, a sphere triangle
/// `15 * integral of W(X, sqrt(225 - x^2))` over `[sqrt(225 - 2 X^2), X]`, a round the integral
/// of `(q + sin t) W(9 + cos t, q + sin t)` over `[0, alpha]` (the same values within 1e-12 by
/// inclusion-exclusion of the six caps on the sphere and by each round's limit solved from its
/// distance to the neighbour's ball centres). Area 2290.511207580, volume (each piece's
/// integrand times `p . n`: 10, 15, `1 + 9 cos t + q sin t`, over 3) 7895.887371890.
///
/// The area holds the ribs where two rounds meet as built: each is marched at 5e-6 (Owed
/// `RibTangentEnd`) into a cubic whose spans keep within 5e-8 of the cut, and its pcurves
/// enclose about 1.8e-8 more of each round than the symmetry plane does (scx 2290.5112080;
/// the 706-span polylines before them enclosed 2.2e-8 more, 2290.5112081, read from the stored
/// pcurves apart from `scx_mass`), so the area is held to 1e-6. The pin's 2290.5115543 is 3.5e-4 high
/// (docs/12 `pin-round-area-high-on-box-sphere-cap`).
#[test]
fn box_sphere_cap_rounded_arcs_have_the_closed_form_area_and_volume() {
    let pi = core::f64::consts::PI;
    let q = 115.0_f64.sqrt();
    let big_x = 15.0_f64 * 9.0 / 14.0;
    let alpha = fmath::acos(9.0 / 14.0);
    let w = |b: f64, r: f64| pi / 2.0 - 2.0 * fmath::acos((b / r).min(1.0));
    let plane = pi * q * q - 4.0 * (q * q * fmath::acos(10.0 / q) - 10.0 * 15.0_f64.sqrt());
    let sphere = 15.0
        * simpson(
            |x| w(big_x, (225.0 - x * x).sqrt()),
            (225.0 - 2.0 * big_x * big_x).sqrt(),
            big_x,
            20_000,
        );
    let ring = |t: f64| (q + fmath::sin(t)) * w(9.0 + fmath::cos(t), q + fmath::sin(t));
    let round = simpson(ring, 0.0, alpha, 20_000);
    let round_moment = simpson(
        |t| ring(t) * (1.0 + 9.0 * fmath::cos(t) + q * fmath::sin(t)),
        0.0,
        alpha,
        20_000,
    );
    let area = 6.0 * plane + 8.0 * sphere + 24.0 * round;
    let volume = (60.0 * plane + 120.0 * sphere + 24.0 * round_moment) / 3.0;
    let case = load(BOX_SPHERE_CAP, &at(&[])).unwrap_or_else(|e| unreachable!("{e}"));
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
    let (v, _) = m.volume.unwrap_or_else(|| unreachable!("{m:?}"));
    let (a, _) = m.area.unwrap_or_else(|| unreachable!("{m:?}"));
    assert!((v - volume).abs() <= 1e-10 * volume, "{v} {volume}");
    assert!((a - area).abs() <= 1e-6, "{a} {area}");
}

/// Adaptive Simpson over `[a, b]` to `tol`, on 64 panels: the integrands below have kinks where one bound
/// takes over from another, which a fixed rule converges on only as `h^2`.
fn adaptive(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    fn step(
        f: &dyn Fn(f64) -> f64,
        ab: (f64, f64),
        fs: (f64, f64, f64),
        tol: f64,
        depth: u32,
    ) -> f64 {
        let ((a, b), (fa, fm, fb)) = (ab, fs);
        let m = (a + b) / 2.0;
        let (l, r) = (f((a + m) / 2.0), f((m + b) / 2.0));
        let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
        let halves = (b - a) / 12.0 * (fa + 4.0 * l + 2.0 * fm + 4.0 * r + fb);
        if depth == 0 || (halves - whole).abs() <= 15.0 * tol {
            return halves + (halves - whole) / 15.0;
        }
        step(f, (a, m), (fa, l, fm), tol / 2.0, depth - 1)
            + step(f, (m, b), (fm, r, fb), tol / 2.0, depth - 1)
    }
    // 64 panels first, so a part of the range the integrand is nonzero on is not missed by
    // the first five samples
    let n = 64;
    (0..n)
        .map(|i| {
            let (p, q) = (
                a + (b - a) * f64::from(i) / f64::from(n),
                a + (b - a) * f64::from(i + 1) / f64::from(n),
            );
            step(
                f,
                (p, q),
                (f(p), f((p + q) / 2.0), f(q)),
                tol / f64::from(n),
                40,
            )
        })
        .sum()
}

/// `box_sphere_cap`'s 24 arcs chamfered `d` with each foot at `turn(d)` radians round the
/// sphere's great circle from the edge (the plane's foot `d` from it): what the body keeps.
///
/// The arc on `z = a` is a circle of radius `rho = sqrt(R^2 - a^2)` about the z axis, so the
/// plane square to it is a meridian plane, where the sphere is a great circle: every station
/// has the same section, and the chamfer is the cone about the axis through the plane's foot
/// `(rho - d, a)` and the sphere's `(R sin t1, R cos t1)`, `t1 = acos(a/R) + turn(d)`. The
/// face's wedge `W_z` (between the plane, the sphere and the cone) is cut by the body: over
/// the square `|x|, |y| <= a` it spans `z` from the cone to the plane or the sphere, so
/// `V = integral of r l(r) Phi(r) dr`, `Phi(r) = 2 pi - 8 acos(a/r)` the circle's angle in the
/// square. Two arcs meeting at a sharp cube edge, e.g. at `(a, rho', a)`, take the same
/// material near it: the two wedges' common part `O` is the integral over `(x, y)` of the `z`
/// in `W_z` with `x` above the other cone (`sqrt(y^2 + z^2)` past the radius where that cone is
/// at height `x`). No point lies in three wedges: each keeps within `a - z2` (0.77) of its face, and a point with
/// all three coordinates past `z2` is outside the ball.
/// The body keeps the cube and ball in common less `6 V - 24 O`.
fn box_sphere_cap_chamfered(d: f64, turn: impl Fn(f64) -> f64) -> f64 {
    let (a, big_r) = (10.0_f64, 15.0_f64);
    let pi = core::f64::consts::PI;
    let rho = (big_r * big_r - a * a).sqrt();
    let t1 = fmath::acos(a / big_r) + turn(d);
    let (r1, r2, z2) = (rho - d, big_r * fmath::sin(t1), big_r * fmath::cos(t1));
    let slope = (a - z2) / (r2 - r1);
    let cone = move |r: f64| a - (r - r1) * slope;
    let top = move |rr: f64| a.min((big_r * big_r - rr).max(0.0).sqrt());
    let ring = |r: f64| r * (top(r * r) - cone(r)).max(0.0) * (2.0 * pi - 8.0 * fmath::acos(a / r));
    let wedge = simpson(ring, r1, rho, 20_000) + simpson(ring, rho, r2, 20_000);
    let column = |x: f64, y: f64| {
        let rz2 = x * x + y * y;
        let mut low = cone(rz2.sqrt());
        let past = r1 + (a - x) / slope;
        if past > y {
            low = low.max((past * past - y * y).sqrt());
        }
        (top(rz2) - low).max(0.0)
    };
    let common = adaptive(
        &|y| adaptive(&|x| column(x, y), z2, a, 1e-13),
        0.0,
        a,
        1e-11,
    );
    // the cube and the ball in common (box_sphere_cap_unblended_is_the_ball_less_six_caps)
    let h = big_r - a;
    let lens = |x: f64| {
        let c2 = big_r * big_r - x * x;
        let c = c2.sqrt();
        c2 * pi / 2.0 - (a * (c2 - a * a).max(0.0).sqrt() + c2 * fmath::asin((a / c).min(1.0)))
    };
    let body = 4.0 / 3.0 * pi * big_r * big_r * big_r - 6.0 * pi * h * h * (3.0 * big_r - h) / 3.0
        + 12.0 * simpson(lens, a, rho, 200_000);
    body - (6.0 * wedge - 24.0 * common)
}

/// G, the 24 arcs chamfered 1 (row PF5987): each foot 1 along its face's section square to the
/// arc (Brett's ruling D59), so 1/15 rad round the sphere: 7838.941131178 by adaptive
/// Gauss-Kronrod to 1e-10 (`bsc2.py`, PF5987; these Simpson figures within 3e-8 of it). scx
/// builds it to 1e-9. The pin's 7838.932004104 is the chord law, each sphere foot the straight
/// 1 from the edge (`2 asin(1/30)` round), to 1e-9 by the same integrals: docs/12
/// `chamfer-section-chord-setback`, which differs on purpose.
#[test]
fn box_sphere_cap_chamfered_arcs_have_the_d59_volume() {
    let along = box_sphere_cap_chamfered(1.0, |d| d / 15.0);
    let chord = box_sphere_cap_chamfered(1.0, |d| 2.0 * fmath::asin(d / 30.0));
    assert!((along - 7_838.941_131_178).abs() <= 1e-7, "{along}");
    assert!(
        (chord - 7_838.932_004_104).abs() <= 1e-7,
        "the pin's chord law: {chord}"
    );
    let (v, faces) = built(BOX_SPHERE_CAP, &[("blend", text("chamfer"))]);
    assert!((v - along).abs() <= 1e-6, "{v} {along}");
    assert_eq!(faces, 38);
}

/// The cube `|x|, |y|, |z| <= 10` and the ball of radius `r` centred at `c` in common: the
/// integral over x of the area the ball's disc there shares with the square, which is the sum
/// of its four quadrants about the centre, each a `p x q` rectangle's part inside the circle.
/// (Apart from the kernels, and checked against the ball less six caps where they are apart.)
fn cube_and_ball(r: f64, c: [f64; 3]) -> f64 {
    let a = 10.0_f64;
    let quadrant = |rho: f64, p: f64, q: f64| {
        let (p, q) = (p.min(rho), q.min(rho));
        if p * p + q * q <= rho * rho {
            return p * q;
        }
        // under the circle from 0 to u, and the flat part up to where it falls below q
        let under = |u: f64| {
            (u * (rho * rho - u * u).max(0.0).sqrt() + rho * rho * fmath::asin((u / rho).min(1.0)))
                / 2.0
        };
        let flat = (rho * rho - q * q).max(0.0).sqrt();
        q * flat + under(p) - under(flat)
    };
    let [cx, cy, cz] = c;
    let section = |x: f64| {
        let rr = r * r - (x - cx) * (x - cx);
        if rr <= 0.0 {
            return 0.0;
        }
        let rho = rr.sqrt();
        [a - cy, a + cy]
            .iter()
            .flat_map(|&p| [a - cz, a + cz].map(|q| quadrant(rho, p, q)))
            .sum()
    };
    adaptive(&section, (cx - r).max(-a), (cx + r).min(a), 1e-8)
}

/// `box_sphere_cap` unblended (row PF6403), centred with R below a sqrt 2 and the ball moved
/// along one, two and three axes: the volume by [`cube_and_ball`], and the face count, each
/// counted here by hand from the distances (a face, edge or corner of the cube is inside the
/// ball's reach when nearer its centre than R; the case derives the same counts by a formula):
/// - centred, R 11, 12, 14: 6 planes and the one sphere face left between 6 circles: 7;
/// - R 15, x 2: the 4 edges of -x are gone (15.6), its circle whole; +x keeps its 4 edges and
///   loses its 4 corners (16.2): the sphere keeps 4 triangles and one band round -x: 6 + 5;
/// - R 15, x 6: -x is out of reach (16) and the corners of +x are inside (14.7): 5 planes and
///   one sphere face over the whole of the -x side: 6;
/// - R 15, (2, 3, 0): -y's edges are all gone (15.3 or more), its circle whole, and -x keeps
///   only its edge with +y; the two corners on +x +y are inside (14.6), the other six are cut in
///   one piece: 6 + 1;
/// - R 15, (2, 3, 4): the corner +++ is inside (12.2) and 6 edges are left: its three, and
///   -x +y, -x +z, -y +z (13.9, 13.4, 14.3). All three edges of the corner -++ (15.1) are left,
///   so it has a triangle of its own; the rest of the sphere is one piece round -z's whole
///   circle: 6 + 2.
#[test]
fn box_sphere_cap_unblended_off_centre_and_small() {
    let caps = |r: f64| {
        let (pi, h) = (core::f64::consts::PI, r - 10.0);
        4.0 / 3.0 * pi * r * r * r - 6.0 * pi * h * h * (3.0 * r - h) / 3.0
    };
    for r in [11.0, 12.0, 14.0] {
        let v = cube_and_ball(r, [0.0; 3]);
        assert!((v - caps(r)).abs() <= 1e-6, "{v} {}", caps(r));
    }
    for (r, c, faces) in [
        (11.0, [0.0; 3], 7),
        (12.0, [0.0; 3], 7),
        (14.0, [0.0; 3], 7),
        (15.0, [2.0, 0.0, 0.0], 11),
        (15.0, [6.0, 0.0, 0.0], 6),
        (15.0, [2.0, 3.0, 0.0], 7),
        (15.0, [2.0, 3.0, 4.0], 8),
    ] {
        let want = cube_and_ball(r, c);
        let [x, y, z] = c.map(Value::Num);
        let at = [
            ("blend", text("none")),
            ("R", Value::Num(r)),
            ("x", x),
            ("y", y),
            ("z", z),
        ];
        let (v, n) = built(BOX_SPHERE_CAP, &at);
        assert!((v - want).abs() <= 1e-6, "R {r} {c:?}: {v} {want}");
        assert_eq!(n, faces, "R {r} {c:?}");
    }
}

/// `box_sphere_cap` centred with R < a sqrt 2 (row PF6403): the six circles stand apart, so each
/// blend is a whole ring of revolution and the body is the six-cap body less six rings, each
/// `pi (R^2 - h^2 - f(h)^2)` over the heights from the ring's edge on the ball to the face. A
/// round of `s`: the ball's centre at height `a - s`, `q = sqrt((R - s)^2 - (a - s)^2)` out,
/// `f = q + sqrt(s^2 - (h - a + s)^2)`, from `h = R (a - s) / (R - s)`. A chamfer (D59, each
/// foot `s` along its face): the cone from `sqrt(R^2 - a^2) - s` at the face to the sphere's
/// point `s / R` further round.
#[test]
fn box_sphere_cap_small_ball_blends_have_their_closed_form() {
    let (a, s, pi) = (10.0_f64, 1.0_f64, core::f64::consts::PI);
    for r in [11.0_f64, 12.0] {
        let base = cube_and_ball(r, [0.0; 3]);
        let q = ((r - s) * (r - s) - (a - s) * (a - s)).sqrt();
        let turn = fmath::acos(a / r) + s / r;
        let (foot, far, low) = (
            (r * r - a * a).sqrt() - s,
            r * fmath::sin(turn),
            r * fmath::cos(turn),
        );
        let round = |h: f64| q + (s * s - (h - a + s) * (h - a + s)).max(0.0).sqrt();
        let cone = |h: f64| foot + (a - h) * (far - foot) / (a - low);
        for (blend, from, f) in [
            (
                "round",
                r * (a - s) / (r - s),
                &round as &dyn Fn(f64) -> f64,
            ),
            ("chamfer", low, &cone),
        ] {
            let ring = adaptive(&|h| pi * (r * r - h * h - f(h) * f(h)), from, a, 1e-9);
            let want = base - 6.0 * ring;
            let (v, _) = built(
                BOX_SPHERE_CAP,
                &[("R", Value::Num(r)), ("blend", text(blend))],
            );
            assert!((v - want).abs() <= 1e-6, "R {r} {blend}: {v} {want}");
        }
    }
}

/// `box_sphere_cap` unblended at R = a sqrt 2 (row PF6403), where the faces' circles touch at
/// the middles of the cube's edges: the common body's volume and its 14 faces.
#[test]
fn box_sphere_cap_unblended_at_the_touch_has_its_closed_form() {
    let touch = 200.0_f64.sqrt();
    let (v, faces) = built(
        BOX_SPHERE_CAP,
        &[("R", Value::Num(touch)), ("blend", text("none"))],
    );
    let want = cube_and_ball(touch, [0.0; 3]);
    assert!((v - want).abs() <= 1e-6, "{v} {want}");
    assert_eq!(faces, 14);
}

/// The body a ball of radius `s` sweeps inside `box_sphere_cap` centred, R at or above a sqrt 2:
/// its centre anywhere in the cube of half side `b = a - s` and the ball of radius `p = R - s`.
/// Those are two convex solids in common, `K`, so the volume is Steiner's
/// `V + S s + M s^2 + 4/3 pi s^3`: `S` its area (the six planes and the sphere's part, `3 / p` of
/// the sphere's cones' volume), `M` the sphere's part over `p` and half of each edge's length
/// times its turn (12 cube edges, a quarter turn; the six circles' arcs, `acos(b / p)`).
/// It is the round of every edge where the cube's edges are there to pick (R above a sqrt 2).
/// Rounds with no picked edge between them do not make it ([`sharp_blend`]).
fn rolling_ball_body(r: f64, s: f64) -> f64 {
    let pi = core::f64::consts::PI;
    let (b, p) = (10.0 - s, r - s);
    // K is the case's own shape at another scale
    let k = cube_and_ball(p * 10.0 / b, [0.0; 3]) * (b / 10.0) * (b / 10.0) * (b / 10.0);
    let q = (p * p - b * b).sqrt();
    let arcs = 2.0 * pi - 8.0 * fmath::acos(b / q);
    let half = (q * q - b * b).sqrt();
    // each face: the square's part inside its circle, a sector and two triangles a side
    let plane = arcs * q * q / 2.0 + 4.0 * b * half;
    let ball = (3.0 * k - 6.0 * b * plane) / p;
    let bent =
        ball / p + (12.0 * 2.0 * half * pi / 2.0 + 6.0 * q * arcs * fmath::acos(b / p)) / 2.0;
    k + (6.0 * plane + ball) * s + bent * s * s + 4.0 / 3.0 * pi * s * s * s
}

/// `box_sphere_cap` with all 36 edges rounded 1 is the rolling ball's body, 74 faces: the 14,
/// 24 tori, 12 cylinders and 24 ball corners. At the default R 15, and 5e-7 above the touch at
/// a sqrt 2, where the 12 cube edges are 0.0075 long and picked all the same (the pin refuses
/// there, docs/12 `pin-round-at-the-arcs-touch-refused`).
#[test]
fn box_sphere_cap_with_every_edge_rounded_is_the_rolling_balls_body() {
    for (r, known) in [
        (15.0, 7_867.611_780_766),
        (200.0_f64.sqrt() + 5e-7, 7_700.942_621_552),
    ] {
        let want = rolling_ball_body(r, 1.0);
        assert!((want - known).abs() <= 1e-6, "R {r}: {want}");
        let (v, faces) = built(
            BOX_SPHERE_CAP,
            &[("R", Value::Num(r)), ("edges", text("all"))],
        );
        assert!((v - want).abs() <= 1e-6, "R {r}: {v} {want}");
        assert_eq!(faces, 74, "R {r}");
    }
}

/// `box_sphere_cap` centred, its arcs blended by `s` and each blend cut where it meets the
/// next: the body less all six rings, whether the rings stand apart, touch or cross.
///
/// The ring on `z = a` keeps `x^2 + y^2 <= f(z)^2`, `f` the blend's profile (as in
/// [`box_sphere_cap_small_ball_blends_have_their_closed_form`]) from the height where it leaves
/// the ball, and the ball's own `sqrt(R^2 - z^2)` below that. `f(h)^2 + h^2` never grows with
/// `h`, so where `z >= |x|, |y|` the ring on `z` asks the most of the three, and two rings meet
/// in the plane midway between their faces, a sharp line. The body is six alike wedges, each
/// the integral over `z` of the square of half side `z` inside the circle of radius `f(z)`.
fn sharp_blend(r: f64, s: f64, blend: &str) -> f64 {
    let (a, pi) = (10.0_f64, core::f64::consts::PI);
    let q = ((r - s) * (r - s) - (a - s) * (a - s)).sqrt();
    let turn = fmath::acos(a / r) + s / r;
    let (foot, far, low) = (
        (r * r - a * a).sqrt() - s,
        r * fmath::sin(turn),
        r * fmath::cos(turn),
    );
    let from = if blend == "round" {
        r * (a - s) / (r - s)
    } else {
        low
    };
    let f = |h: f64| {
        if h <= from {
            (r * r - h * h).sqrt()
        } else if blend == "round" {
            q + (s * s - (h - a + s) * (h - a + s)).max(0.0).sqrt()
        } else {
            foot + (a - h) * (far - foot) / (a - low)
        }
    };
    let slice = |z: f64| {
        let c = f(z);
        if c * c >= 2.0 * z * z {
            4.0 * z * z
        } else if c <= z {
            pi * c * c
        } else {
            pi * c * c - 4.0 * (c * c * fmath::acos(z / c) - z * (c * c - z * z).sqrt())
        }
    };
    6.0 * (adaptive(&slice, 0.0, from, 1e-10) + adaptive(&slice, from, a, 1e-10))
}

/// Rounds that run into each other meet in a sharp line, each cut where it meets the next,
/// continuous from the smaller sizes, and so at the exact touch R = a sqrt 2 too (Brett's
/// decision D97, 12-22; row PF6404). [`sharp_blend`] is the volume check for that row: it gives the separated rings' body and the arcs' round and chamfer at R 15, which scx
/// builds, and runs through the touch without a jump.
///
/// At the touch and at R 14.1422 just above it scx builds that body:
/// 20 faces, the 14 and a round for each circle (scx-blend's `arcs_used_up` holds the 12 sharp lines themselves). The rolling
/// ball's body is no answer there. Round 0.25 at R 14.1422 and scattered sizes within a few
/// nanometres above the touch (`arcs_used_up`, ignored test) are owed still (row PF6453).
#[test]
fn box_sphere_cap_rounds_that_run_into_each_other_meet_in_a_sharp_line() {
    let touch = 200.0_f64.sqrt();
    for (r, s, blend, known) in [
        // apart, or some of each cube edge left
        (12.0, 1.0, "round", 6_381.343_797_796),
        (14.0, 0.25, "round", 7_673.377_659_908),
        (15.0, 1.0, "round", 7_895.887_371_890),
        (15.0, 1.0, "chamfer", 7_838.941_131_178),
        // run into each other (points ball_14_round, ball_14_chamfer and caps_cross_*; corners_collide,
        // chamfer_too_big)
        (14.0, 1.0, "round", 7_665.846_737_604),
        (14.0, 1.0, "chamfer", 7_559.811_157_221),
        (13.4, 1.0, "chamfer", 7_289.082_299_209),
        (13.4, 2.0, "round", 7_378.600_553_305),
        (14.2, 1.5, "round", 7_720.732_413_355),
        (15.0, 2.0, "chamfer", 7_652.154_258_649),
        // the touch
        (touch, 1.0, "round", 7_712.815_612_454),
        (touch, 0.25, "round", 7_720.063_541_951),
    ] {
        let want = sharp_blend(r, s, blend);
        assert!((want - known).abs() <= 1e-6, "R {r} {blend} {s}: {want}");
    }
    for s in [1.0, 0.25] {
        let want = sharp_blend(touch, s, "round");
        for d in [-5e-7, 5e-7] {
            let beside = sharp_blend(touch + d, s, "round");
            assert!((beside - want).abs() <= 1e-3, "s {s}: {beside} {want}");
        }
        // for comparison only: what a ball rolled over each touch would leave
        let rolled = rolling_ball_body(touch, s);
        assert!(want - rolled > 0.3, "s {s}: {want} {rolled}");
        for r in [touch, 14.1422] {
            // the Boolean refuses the smaller round's crossing there (row PF6453)
            if s < 1.0 && r > touch {
                continue;
            }
            let want = sharp_blend(r, s, "round");
            let (v, faces) = built(
                BOX_SPHERE_CAP,
                &[("R", Value::Num(r)), ("s", Value::Num(s))],
            );
            assert!((v - want).abs() <= 1e-6, "R {r} s {s}: {v} {want}");
            assert_eq!(faces, 20, "R {r} s {s}");
        }
    }
}

const HOLE_RIM_OVER_ROUND: &str = include_str!("../cases/hole_rim_over_round.rhai");

/// H, `hole_rim_over_round` with no second blend: the block 50 x 50 x 10 less the round of its
/// top-left edge (radius 10, (1 - pi/4) 10^2 50) less the hole of radius 5 at x = 10: full
/// height 10 over its half x > 10, the round's height sqrt(10^2 - u^2) over the other (u =
/// 10 - x), which with u = 5 sin t is the integral of 50 cos^2 t sqrt(100 - 25 sin^2 t).
#[test]
fn hole_rim_over_round_unblended_has_its_closed_form() {
    let (v, faces) = built(HOLE_RIM_OVER_ROUND, &[("second", text("none"))]);
    let pi = core::f64::consts::PI;
    let wall = simpson(
        |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            50.0 * c * c * (100.0 - 25.0 * s * s).sqrt()
        },
        0.0,
        pi / 2.0,
        2000,
    );
    let want = 25000.0 - (1.0 - pi / 4.0) * 5000.0 - (10.0 * pi * 25.0 / 2.0 + wall);
    assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
    assert_eq!(faces, 7);
}

/// A round's face carries the origins of the faces it joins (PF5977): the hole's rim on the
/// round lies between the hole and the box `l` that gave the rounded edge's left face (which
/// the round took whole), so `between(hole, l)` picks it; and the default chamfer of 8 over
/// `between(hole, t)`, the whole rim, builds the held distances' truth 21698.958082 mm^3 (a
/// chamfer of the top arcs alone would stop at the round's tangent line). The truth is the
/// section integral of PF5366 in the limit of its chords (400 a face section: 21698.95898,
/// falling as their square). The chamfer's 250 mm^2 of net at the accuracy asked, 1e-5, could
/// miss it by 2.5e-3; held tighter here, so that a rail off between its knots (row PF6732,
/// 3.1e-4 high) is seen.
#[test]
fn a_rounds_face_keeps_the_origins_of_the_faces_it_joins() {
    let on_round = HOLE_RIM_OVER_ROUND.replace("between(hole, t), d)", "between(hole, l), d)");
    let (_, faces) = built(&on_round, &[("d", Value::Num(0.5))]);
    assert_eq!(faces, 10);
    let (v, _) = built(HOLE_RIM_OVER_ROUND, &[]);
    assert!((v - 21_698.958_082).abs() <= 1e-4, "{v}");
}

/// H, the whole rim chamfered 0.5 (row PF5986): each foot 0.5 along its face's section in the
/// plane square to the rim (Brett's ruling D59). The section integrator of PF5366 (`hrim3.py`:
/// the wedge's section in each normal plane of the rim, swept, 10-point Gauss on 8 and 16
/// panels per quarter, 50 to 400 chords per face section) gives 23150.293600 at every
/// resolution from 100 chords on (23150.293602 at 50), the base 23154.281738 less 3.988138.
/// scx builds 9 faces at it, the two arcs on the top, of one circle, one exact cone (row PF1992;
/// one net before). The pin's 23150.323154 (10 faces) holds
/// the setback at every station, short on the round: docs/12
/// `chamfer-held-at-feet-short-on-a-round`.
#[test]
fn hole_rim_over_round_small_chamfer_has_the_d59_volume() {
    let (v, faces) = built(HOLE_RIM_OVER_ROUND, &[("d", Value::Num(0.5))]);
    assert!((v - 23_150.293_600).abs() <= 2e-5, "{v}");
    assert_eq!(faces, 9);
}

/// E4, `torus(frame, R, r)`: a ring torus, volume 2 pi^2 R r^2 and one face.
#[test]
fn a_torus_has_its_closed_form_volume() {
    let src = r#"
        describe("t", "a torus");
        let t = torus(frame([1.0, 2.0, 3.0], [0.0, 1.0, 1.0]), 20.0, 5.0);
        show(t);
    "#;
    let (v, faces) = built(src, &[]);
    let pi = core::f64::consts::PI;
    let want = 2.0 * pi * pi * 20.0 * 25.0;
    assert!((v - want).abs() <= 1e-8 * want, "{v} {want}");
    assert_eq!(faces, 1);
}

/// A block a x b x c with `n` of its edges along y (length b) rounded r: each round takes
/// (1 - pi/4) r^2 b away.
fn rounded_block(edges: &str, n: f64) -> (f64, f64) {
    let src = format!(
        r#"
        describe("b", "a block's edges by face name");
        let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 10.0, 6.0, 4.0);
        show(round(b, {edges}, 1.5));
    "#
    );
    let (v, _) = built(&src, &[]);
    let pi = core::f64::consts::PI;
    (v, 10.0 * 6.0 * 4.0 - n * (1.0 - pi / 4.0) * 1.5 * 1.5 * 6.0)
}

/// E1, `face(box, name)`: the edge between a block's +x and +z faces alone, rounded.
#[test]
fn one_edge_picked_by_its_two_faces_names() {
    let (v, want) = rounded_block(r#"between(face(b, "+x"), face(b, "+z"))"#, 1.0);
    assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
}

/// E2, an array of selections: two opposite edges along y in one round.
#[test]
fn two_edges_in_one_blend() {
    let (v, want) = rounded_block(
        r#"[between(face(b, "+x"), face(b, "+z")), between(face(b, "-x"), face(b, "-z"))]"#,
        2.0,
    );
    assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
}

/// A face name the primitive does not have, a sphere's face by name, an empty array and an
/// unknown options key are the script's mistakes.
#[test]
fn bad_picks_and_options_are_refused() {
    let base = r#"
        describe("x", "refusals");
        let b = box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0);
        let s = sphere(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 0.5);
    "#;
    for (tail, says) in [
        (r#"face(b, "side");"#, "no face"),
        (r#"face(s, "+x");"#, "not a box or a cylinder"),
        ("round(b, [], 0.1);", "empty array"),
        (
            r#"round(b, between(b, s), 0.1, #{ over: "x" });"#,
            "no key over",
        ),
        (
            r#"round(b, between(b, s), 0.1, #{ overflow: "x" });"#,
            "is not",
        ),
        (
            r#"round(b, between(b, s), 0.1, #{ wall_foot: "x" });"#,
            "is not",
        ),
        (
            "round(b, between(b, s), 0.1, #{ setback: 0.0 });",
            "not above 0",
        ),
        (
            "round(b, between(b, s), 0.1, #{ setback: 1.0, law: [[1.0, 0.2]], start: [0.0, 0.0, 0.0] });",
            "does not go with a radius law",
        ),
    ] {
        let e = load(&format!("{base}{tail}"), &Point::new()).err();
        assert!(
            e.as_ref().is_some_and(|e| e.message.contains(says)),
            "{tail}: {e:?}"
        );
    }
}

/// The volume of a disc of radius `big_r` and thickness `h` whose top rim is rounded `r`
/// past its thickness: the round's section is the arc of radius `r` centred at
/// `(big_r - c, h - r)`, `c = r` rolling past (cut off by the bottom), `c = sqrt(r^2 - (r -
/// h)^2)` keeping the bottom rim (the arc through `(big_r, 0)`). Integrated in closed form:
/// with `k = big_r - c`, `u = z - (h - r)` and `s = sqrt(r^2 - u^2)`, `pi (k + s)^2`
/// integrates to `pi (k^2 u + k (u s + r^2 asin(u / r)) + r^2 u - u^3 / 3)`.
fn overflowed_disc(big_r: f64, h: f64, r: f64, keep: bool) -> f64 {
    let pi = core::f64::consts::PI;
    let c = if keep {
        (r * r - (r - h) * (r - h)).sqrt()
    } else {
        r
    };
    let k = big_r - c;
    let prim = |u: f64| {
        let s = (r * r - u * u).max(0.0).sqrt();
        pi * (k * k * u + k * (u * s + r * r * fmath::asin((u / r).clamp(-1.0, 1.0))) + r * r * u
            - u * u * u / 3.0)
    };
    // u runs from the bottom (z = 0) to the top (z = h, u = r)
    prim(r) - prim(r - h)
}

/// E3, `#{ overflow: .. }`: A, `disc_rim_overflow` with no bite (b 0): the top rim of the disc
/// (radius 50, wall 20) rounded 22 under each law, against its closed form.
#[test]
fn the_overflow_laws_have_their_closed_forms() {
    const DISC: &str = include_str!("../cases/disc_rim_overflow.rhai");
    for (law, keep) in [("roll_past", false), ("keep_edges", true)] {
        let at = [
            ("b", Value::Num(0.0)),
            ("r", Value::Num(22.0)),
            ("overflow", text(law)),
        ];
        let (v, _) = built(DISC, &at);
        let want = overflowed_disc(50.0, 20.0, 22.0, keep);
        assert!((v - want).abs() <= 1e-9 * want, "{law}: {v} {want}");
    }
}

const SIX_EDGE_VERTEX: &str = include_str!("../cases/six_edge_vertex.rhai");

/// C, `six_edge_vertex` unblended with its pieces tapered: 100 h plus each piece, a rectangle
/// a x b shrinking k = tan(taper) on every side over length L, a b L - k (a + b) L^2 +
/// 4 k^2 L^3 / 3 (tower 10 x 10 over H - h = 10, wings 10 x h over 10).
#[test]
fn six_edge_vertex_tapered_pieces_have_their_closed_form() {
    let piece = |a: f64, b: f64, l: f64, deg: f64| {
        let k = fmath::tan(deg.to_radians());
        a * b * l - k * (a + b) * l * l + 4.0 * k * k * l * l * l / 3.0
    };
    for (t, wx, wy) in [(0.0, 0.0, 0.0), (5.0, 5.0, 5.0), (5.0, -5.0, 5.0)] {
        let (v, _) = built(
            SIX_EDGE_VERTEX,
            &[
                ("edges", text("none")),
                ("taper_tower", Value::Num(t)),
                ("taper_wing_x", Value::Num(wx)),
                ("taper_wing_y", Value::Num(wy)),
            ],
        );
        let want = 1000.0
            + piece(10.0, 10.0, 10.0, t)
            + piece(10.0, 10.0, 10.0, wx)
            + piece(10.0, 10.0, 10.0, wy);
        assert!((v - want).abs() <= 1e-9 * want, "{t} {wx} {wy}: {v} {want}");
    }
}

/// C untapered, H = 2h: the solid near the vertex is the point reflection of its complement,
/// so the concave edges' rounds add what the convex edges' remove: their volumes sum to 8000.
#[test]
fn six_edge_vertex_concave_and_convex_rounds_balance() {
    let (concave, _) = built(SIX_EDGE_VERTEX, &[("edges", text("concave"))]);
    let (convex, _) = built(SIX_EDGE_VERTEX, &[("edges", text("convex"))]);
    assert!(
        (concave + convex - 8000.0).abs() <= 1e-8,
        "{concave} {convex}"
    );
    assert!(concave > 4000.0, "{concave}");
}

/// The volume of [`overflowed_disc`] less a through bite of radius `b` centred on the rim
/// (`big_r` from the axis): the bite is vertical, so at each height it takes the lens where the
/// disc's section circle (radius `rho(z)`) and the bite's circle meet. With `z = h - r + r sin t`
/// the section's radius is `k + r cos t` and `dz = r cos t dt`, smooth up to the top, so
/// composite Simpson in `t` converges fast; the lens is the two circular segments'
/// closed form, zero above where the section circle stops reaching the bite.
fn bitten_disc(big_r: f64, h: f64, r: f64, b: f64, keep: bool) -> f64 {
    let pi = core::f64::consts::PI;
    let c = if keep {
        (r * r - (r - h) * (r - h)).sqrt()
    } else {
        r
    };
    let k = big_r - c;
    let lens = |a: f64| {
        let d = big_r;
        let x = (d * d + a * a - b * b) / (2.0 * d);
        let y = (d * d + b * b - a * a) / (2.0 * d);
        let q = (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b);
        a * a * fmath::acos((x / a).clamp(-1.0, 1.0))
            + b * b * fmath::acos((y / b).clamp(-1.0, 1.0))
            - 0.5 * q.max(0.0).sqrt()
    };
    // the arc covers the whole wall here (`r > h`): from the bottom to the top
    let t0 = fmath::asin((r - h) / r);
    let slice = |t: f64| {
        let rho = k + r * fmath::cos(t);
        (pi * rho * rho - lens(rho)) * r * fmath::cos(t)
    };
    // the bite's lens starts where the section circle reaches it (`rho = R - b`): split there,
    // so each piece is smooth
    let tk = fmath::acos(((c - b) / r).clamp(-1.0, 1.0)).clamp(t0, pi / 2.0);
    simpson(slice, t0, tk, 4000) + simpson(slice, tk, pi / 2.0, 4000)
}

/// Row PF6105, `disc_rim_overflow` kept (`keep_edges`) where the ball's centre circle (radius
/// `R - c`, `c = sqrt(r^2 - (r - h)^2)`) is nearer the axis than the ball's radius: a spindle
/// torus, whose round is a band of its apple (the region taken, from `rho = R - c` out to the
/// rim, never reaches the axis). At r 22 over the 20 wall the spindle ends at `R = r + c =
/// 43.909`: R 42 (spindle, Brett's report 1777b642), 43.909 (at the boundary, a horn torus
/// within the resolution), 44 (ring), and the existing point r 30 at R 50 (spindle), each with
/// and without the bite, against the closed form and its lens integral.
#[test]
fn spindle_kept_rounds_have_their_closed_forms() {
    const DISC: &str = include_str!("../cases/disc_rim_overflow.rhai");
    let edge = 22.0 + 480f64.sqrt();
    for (big_r, r) in [(42.0, 22.0), (edge, 22.0), (44.0, 22.0), (50.0, 30.0)] {
        let at = |b: f64| {
            [
                ("R", Value::Num(big_r)),
                ("r", Value::Num(r)),
                ("b", Value::Num(b)),
                ("overflow", text("keep_edges")),
            ]
        };
        let (v, _) = built(DISC, &at(0.0));
        let want = overflowed_disc(big_r, 20.0, r, true);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "R {big_r} r {r}: {v} {want}"
        );
        let (v, _) = built(DISC, &at(10.0));
        let want = bitten_disc(big_r, 20.0, r, 10.0, true);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "R {big_r} r {r} bite: {v} {want}"
        );
    }
}

const TAPERED_STADIUM: &str = include_str!("../cases/tapered_stadium.rhai");

/// T, the stadium top's outline rounded 1 at rise 10 (row PF5989): the body is its own mirror
/// image in `y = 0` and in `x = 15`, so the round's four ends, where the side walls' rounds
/// (convex) run into the bosses' fillets (concave) at the walls' tangent points, are the same.
/// scx builds the four alike to 1e-9 (each end in the box 9 x 7 x 5 at its corner,
/// 167.837980972). The pin's are not alike: 167.837948 at two ends point-symmetric about the
/// middle and 167.837965 at the other two, and those 9.7e-5 are the whole of its gap to scx
/// (the middle of each fillet and of each wall's round agree to 1e-13): docs/12
/// `round-into-boss-ends-not-mirror-alike`.
#[test]
fn tapered_stadium_round_ends_are_mirror_alike() {
    let end = |x0: f64, y0: f64| stadium_round(Some((x0, y0)), Mode::Sample).0;
    let ends = [
        end(-3.0, -12.0),
        end(-3.0, 5.0),
        end(24.0, -12.0),
        end(24.0, 5.0),
    ];
    for e in ends {
        // each end is part of the clipping box (9 x 7 x 5 = 315), not the whole stadium
        assert!(e > 0.0 && e < 315.0, "{ends:?}");
        assert!((e - ends[0]).abs() <= 1e-9, "{ends:?}");
    }
}

/// `tapered_stadium` at rise 10 with its top's outline rounded 1 under `mode`: the volume and
/// its estimated integration error of the body, or of its part in the box 9 x 7 x 5 with its
/// lowest corner at (x0, y0, 8) where `clip` is given (one round end).
fn stadium_round(clip: Option<(f64, f64)>, mode: Mode) -> (f64, f64) {
    stadium_round_split("none", clip, mode)
}

/// [`stadium_round`] with each boss's cone cut as `split` says before the round.
fn stadium_round_split(split: &str, clip: Option<(f64, f64)>, mode: Mode) -> (f64, f64) {
    let src = match clip {
        None => TAPERED_STADIUM.to_string(),
        Some((x0, y0)) => {
            let shown = "    show(out);\n}\n\nsweep(\"grid\"";
            // the script's blend `show` once, so the clip replaces exactly it
            assert_eq!(TAPERED_STADIUM.matches(shown).count(), 1);
            TAPERED_STADIUM.replace(
                shown,
                &format!(
                    "    show(intersect(out, box(frame([{x0:?}, {y0:?}, 8.0], up, [1.0, 0.0, 0.0]), 9.0, 7.0, 5.0)));\n}}\n\nsweep(\"grid\""
                ),
            )
        }
    };
    let point = at(&[
        ("blend", text("round")),
        ("size", Value::Num(1.0)),
        ("rise", Value::Num(10.0)),
        ("split", text(split)),
    ]);
    let case = load(&src, &point).unwrap_or_else(|e| unreachable!("{e}"));
    let r = run(&case, &[mode]);
    let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
    assert!(
        m.outcome.rank == 4 || (m.outcome.rank == 3 && m.warnings.is_empty()),
        "{m:?}"
    );
    m.volume.unwrap_or_else(|| unreachable!("{m:?}"))
}

/// Gauss-Legendre nodes and weights on [-1, 1] (Newton on the Legendre polynomial).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(core::f64::consts::PI * (i as f64 - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The ideal rolling-ball solid of `tapered_stadium` with its top's outline rounded 1 at rise
/// 10 (draft 5 deg; t2 review zzQM, rows PF5989/PF6284), by the divergence theorem with the
/// field (x, 0, 0): the volume is the flux of `x n_x` over the boundary, and only faces with
/// `n_x != 0` count (the walls, their rounds, the top and the bottom have none).
///
/// The quarter x <= 15, y >= 0 about the left boss (axis the z axis): with t = tan(draft),
/// b = sec(draft) and R(z) = 10 - t z the cone, the side wall y = R(z) is tangent to it along
/// phi = 90 deg (phi from +x), its round's axis is the line (x, w, 9), w = R(9) - b, and the
/// fillet's ball (centre circle radius r0 = R(11) + b at z = 11) runs round the boss until its
/// centre reaches y = w, at `phi_f = asin(w / r0)`. Past it, at the end, the ball rolls on the
/// wall's round and the cone: its centre C(v) = (X, w + 2 cos v, 9 + 2 sin v), v from the
/// draft to 90 deg, at 2 from the round's axis and b + R(Z) from the boss's (X^2 = rho^2 - Y^2,
/// factored so nothing cancels at the start, X = 0), and the face is the arc of contact
/// normals from the round's A = (0, cos v, sin v) to the cone's B, P = C - n.
struct RollingStadium {
    draft: f64,
    t: f64,
    b: f64,
    w: f64,
    r0: f64,
    rule: Vec<(f64, f64)>,
}

impl RollingStadium {
    fn new() -> Self {
        let draft = 5f64.to_radians();
        let t = fmath::tan(draft);
        let b = 1.0 / fmath::cos(draft);
        let w = 10.0 - 9.0 * t - b;
        let r0 = 10.0 - 11.0 * t + b;
        Self {
            draft,
            t,
            b,
            w,
            r0,
            rule: gauss_legendre(48),
        }
    }

    fn r(&self, z: f64) -> f64 {
        10.0 - self.t * z
    }

    /// The integral of `f` over [a, b] on `panels` panels of the 48-point rule.
    fn quad(&self, f: &dyn Fn(f64) -> f64, a: f64, b: f64, panels: u32) -> f64 {
        let h = (b - a) / f64::from(panels);
        (0..panels)
            .map(|i| {
                let m = a + h * (f64::from(i) + 0.5);
                self.rule
                    .iter()
                    .map(|&(x, w)| h / 2.0 * w * f(m + h / 2.0 * x))
                    .sum::<f64>()
            })
            .sum()
    }

    /// The rolling ball's centre at `v` and its distance from the boss's axis.
    fn centre(&self, v: f64) -> ([f64; 3], f64) {
        let z = 9.0 + 2.0 * fmath::sin(v);
        let y = self.w + 2.0 * fmath::cos(v);
        let rho = self.r(z) + self.b;
        let x = 2.0 * fmath::sin((v - self.draft) / 2.0) * (self.b * (rho + y)).sqrt();
        ([x, y, z], rho)
    }

    /// The rolling face's point at `v` and `s` in [0, 1] of its contact arc, and the normal
    /// towards the ball's centre there.
    fn rolling(&self, s: f64, v: f64) -> ([f64; 3], [f64; 3]) {
        let (c, rho) = self.centre(v);
        let a = [0.0, fmath::cos(v), fmath::sin(v)];
        let k = fmath::cos(self.draft) / rho;
        let bn = [k * c[0], k * c[1], fmath::sin(self.draft)];
        let beta = fmath::acos((a[1] * bn[1] + a[2] * bn[2]).clamp(-1.0, 1.0));
        let (sb, cb) = (fmath::sin(beta), fmath::cos(beta));
        let (su, cu) = (fmath::sin(s * beta), fmath::cos(s * beta));
        let n: [f64; 3] = std::array::from_fn(|i| a[i] * cu + (bn[i] - a[i] * cb) / sb * su);
        (std::array::from_fn(|i| c[i] - n[i]), n)
    }

    /// The flux of `x n_x` over one rolling face.
    fn rolling_flux(&self) -> f64 {
        self.rolling_integral(&|p, n| p[0] * n[0])
    }

    /// The integral of `f(point, normal)` over one rolling face (its derivatives by central
    /// differences, step 1e-5: error under 1e-10 here).
    fn rolling_integral(&self, f: &dyn Fn([f64; 3], [f64; 3]) -> f64) -> f64 {
        let h = 1e-5;
        let d = |p: [f64; 3], q: [f64; 3]| -> [f64; 3] {
            std::array::from_fn(|i| (p[i] - q[i]) / (2.0 * h))
        };
        self.quad(
            &|v| {
                self.quad(
                    &|s| {
                        let (p, n) = self.rolling(s, v);
                        let pv = d(self.rolling(s, v + h).0, self.rolling(s, v - h).0);
                        let ps = d(self.rolling(s + h, v).0, self.rolling(s - h, v).0);
                        let c = [
                            pv[1] * ps[2] - pv[2] * ps[1],
                            pv[2] * ps[0] - pv[0] * ps[2],
                            pv[0] * ps[1] - pv[1] * ps[0],
                        ];
                        f(p, n) * (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt()
                    },
                    0.0,
                    1.0,
                    1,
                )
            },
            self.draft,
            core::f64::consts::FRAC_PI_2,
            4,
        )
    }

    /// The area of one rolling face.
    fn rolling_area(&self) -> f64 {
        self.rolling_integral(&|_, _| 1.0)
    }

    /// The integral of cos^2 phi.
    fn q(phi: f64) -> f64 {
        phi / 2.0 + fmath::sin(2.0 * phi) / 4.0
    }

    /// The flux over the inner cone where the rolling face meets it: phi from the contact's
    /// azimuth to 90 deg at the contact's height Z - sin(draft).
    fn inner_cone_by_roll(&self) -> f64 {
        let half = core::f64::consts::FRAC_PI_2;
        self.quad(
            &|v| {
                let (c, _) = self.centre(v);
                let r = self.r(c[2] - fmath::sin(self.draft));
                r * r * (Self::q(half) - Self::q(fmath::atan2(c[1], c[0]))) * 2.0 * fmath::cos(v)
            },
            self.draft,
            half,
            4,
        )
    }

    /// The whole body's volume: four quarters.
    fn whole(&self) -> f64 {
        let (half, quarter) = (core::f64::consts::FRAC_PI_2, core::f64::consts::FRAC_PI_4);
        let top = 11.0 - fmath::sin(self.draft);
        // x = 15: the half waist, a drafted trapezoid with its top corner (90 deg + draft)
        // rounded 1
        let waist = (100.0 - 50.0 * self.t)
            - (1.0 / fmath::tan(quarter + self.draft / 2.0) - (half - self.draft) / 2.0);
        let cone2 = |z: f64| self.r(z) * self.r(z);
        let outer = self.quad(&cone2, 0.0, 20.0, 1) * quarter;
        let inner = self.inner_cone_by_roll() + self.quad(&cone2, top, 20.0, 1) * quarter;
        let phi_f = fmath::asin(self.w / self.r0);
        let fillet = self.quad(
            &|u| fmath::powi(self.r0 - fmath::sin(u), 2) * fmath::sin(u),
            0.0,
            half - self.draft,
            1,
        ) * (Self::q(phi_f) - Self::q(0.0));
        4.0 * (15.0 * waist + outer + inner + fillet + self.rolling_flux())
    }

    /// The part of the body in the box x in [-3, 6], y in [5, 12], z in [8, 13] about the left
    /// boss's +y end, which holds that end's rolling face whole: the box's x faces' sections
    /// and the cone and fillet clipped to the box.
    fn end(&self) -> f64 {
        let half = core::f64::consts::FRAC_PI_2;
        let (sd, top) = (fmath::sin(self.draft), 11.0 - fmath::sin(self.draft));
        let cone2 = |z: f64| self.r(z) * self.r(z);
        // x = 6 (outward): the wall, its round (z = 9 + sin th), the fillet (z = 11 - cos u)
        // and the cone above, each from y = 5
        let near = self.quad(&|z| self.r(z) - 5.0, 8.0, 9.0 + sd, 1)
            + self.quad(
                &|th| (self.w + fmath::cos(th) - 5.0) * fmath::cos(th),
                self.draft,
                half,
                1,
            )
            + self.quad(
                &|u| {
                    ((fmath::powi(self.r0 - fmath::sin(u), 2) - 36.0).sqrt() - 5.0) * fmath::sin(u)
                },
                0.0,
                half - self.draft,
                1,
            )
            + self.quad(&|z| (cone2(z) - 36.0).sqrt() - 5.0, top, 13.0, 1);
        // x = -3 (outward -x): the boss alone
        let far = self.quad(&|z| (cone2(z) - 9.0).sqrt() - 5.0, 8.0, 13.0, 1);
        // the outer cone from 90 deg to x = -3; the inner from x = 6 (which passes the
        // contact's azimuth nowhere) to 90 deg; the fillet from x = 6 to phi_f
        let outer = self.quad(
            &|z| cone2(z) * (Self::q(fmath::acos(-3.0 / self.r(z))) - Self::q(half)),
            8.0,
            13.0,
            1,
        );
        let inner = self.inner_cone_by_roll()
            + self.quad(
                &|z| cone2(z) * (Self::q(half) - Self::q(fmath::acos(6.0 / self.r(z)))),
                top,
                13.0,
                1,
            );
        let phi_f = fmath::asin(self.w / self.r0);
        let fillet = self.quad(
            &|u| {
                let r = self.r0 - fmath::sin(u);
                r * r * fmath::sin(u) * (Self::q(phi_f) - Self::q(fmath::acos(6.0 / r)))
            },
            0.0,
            half - self.draft,
            1,
        );
        6.0 * near + 3.0 * far + outer + inner + fillet + self.rolling_flux()
    }
}

/// T at rise 10, its top's outline rounded 1 (rows PF5989, PF6284): the body and one round
/// end against the ideal rolling-ball solid ([`RollingStadium`], t2 review zzQM:
/// 13356.633343494 whole, 167.837983060 an end), in both modes.
///
/// - Prove builds the ideal solid: whole and end within the build's own integration error and
///   the reference's (its 24- and 48-point rules agree to 1e-9 mm³). Read 12-21: 3.8e-10 and
///   9.2e-11 off.
/// - Sample samples the four rolling faces' sections (`BandSectionSolve`, `SampledTrace`), each
///   within the resolution (the zone) of the ideal face, so each end may be off by the zone
///   times the face's area (4.2 mm²: 4.2e-5 mm³). Read 12-21: 2.09e-6 low at each end, and the
///   whole body 8.35e-6 low, four ends' worth: the middle of every fillet and round is the
///   ideal one, as Prove's.
/// - The pin is 1.056e-4 low (docs/12 `round-into-boss-ends-not-mirror-alike`).
#[test]
fn tapered_stadium_round_has_the_rolling_ball_volume() {
    const REFERENCE: f64 = 1e-9;
    let ideal = RollingStadium::new();
    let (whole, end) = (ideal.whole(), ideal.end());
    let zone = scx_num::Resolution::DEFAULT.zone().mm();
    let sampled = zone * ideal.rolling_area();
    let (v, err) = stadium_round(None, Mode::Prove);
    assert!((v - whole).abs() <= err + REFERENCE, "Prove {v} {whole}");
    let (e, eerr) = stadium_round(Some((-3.0, 5.0)), Mode::Prove);
    assert!((e - end).abs() <= eerr + REFERENCE, "Prove end {e} {end}");
    let (v, err) = stadium_round(None, Mode::Sample);
    assert!(
        (v - whole).abs() <= err + REFERENCE + 4.0 * sampled,
        "Sample {v} {whole}"
    );
    let (e, eerr) = stadium_round(Some((-3.0, 5.0)), Mode::Sample);
    assert!(
        (e - end).abs() <= eerr + REFERENCE + sampled,
        "Sample end {e} {end}"
    );
    // the whole body's gap is its four ends' (mirror-alike, `tapered_stadium_round_ends_are_mirror_alike`)
    assert!(
        ((v - whole) - 4.0 * (e - end)).abs() <= err + 4.0 * eerr + 5.0 * REFERENCE,
        "Sample {v} end {e}"
    );
}

/// The same round where each boss's cone is cut at its seam and along its generators at +-90
/// deg first (row PF6373, `split = cones`): the solid is one, so both modes hold the same ideal
/// volume. The cuts are taken out at the cusps, which left one cone cut open at a cusp a quarter
/// turn from its surface's `u = 0`, and both modes refused `blend_rails_cross`.
#[test]
fn tapered_stadium_round_on_split_cones_has_the_rolling_ball_volume() {
    const REFERENCE: f64 = 1e-9;
    let ideal = RollingStadium::new();
    let whole = ideal.whole();
    let (v, err) = stadium_round_split("cones", None, Mode::Prove);
    assert!((v - whole).abs() <= err + REFERENCE, "Prove {v} {whole}");
    let sampled = 4.0 * scx_num::Resolution::DEFAULT.zone().mm() * ideal.rolling_area();
    let (v, err) = stadium_round_split("cones", None, Mode::Sample);
    assert!(
        (v - whole).abs() <= err + REFERENCE + sampled,
        "Sample {v} {whole}"
    );
}

/// The same round with one boss's break off its tangent point by up to 1e-3 (row PF6455): a cusp
/// at one end only of an arc its cone's seam parts, whose Roll-over ran without end and
/// overflowed the stack. It builds at 1e-5, as the pin does; past that the round is refused by
/// name, as the pin refuses it (`CornerUnsupported`), and its input is made.
///
/// The volume at 1e-5 is held to the rolling-ball integral of the stadium at offset 0, to which
/// the break adds a wall under 1e-11 further in at one end. The windows are regression
/// thresholds, not bounds: 2e-5 under Prove, which reads 1e-9 off, and as much again for the
/// sampled sections, which read 8.4e-6 off. The pin's volume, 1.06e-4 short, is in neither.
///
/// Under Prove the Full check of the body at 1e-5 leaves one touch undecided, and only that one
/// ([`one_touch_at_most`]).
#[test]
fn tapered_stadium_round_off_its_tangent_point_ends() {
    const OFF: f64 = 2e-5;
    const SECTIONS: f64 = 2e-5;
    let whole = RollingStadium::new().whole();
    let case = |offset| {
        let point = at(&[
            ("blend", text("round")),
            ("size", Value::Num(1.0)),
            ("rise", Value::Num(10.0)),
            ("offset", Value::Num(offset)),
        ]);
        load(TAPERED_STADIUM, &point).unwrap_or_else(|e| unreachable!("{e}"))
    };
    let near = case(0.000_01);
    for (mode, window) in [(Mode::Prove, OFF), (Mode::Sample, OFF + SECTIONS)] {
        let r = run(&near, &[mode]);
        let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
        assert!(m.not_made.is_none() && m.findings.is_empty(), "{m:?}");
        let (v, _) = m.volume.unwrap_or_else(|| unreachable!("{m:?}"));
        assert!((v - whole).abs() <= window, "{mode:?}: {v} {whole}");
        if mode == Mode::Prove && m.undecided > 0 {
            one_touch_at_most(&near);
            // the case asks that the round is clean, which the touch leaves open; it misses no
            // other expectation
            let open = matches!(&*m.unmet, [u] if u.ends_with(" and left 1 undecided"));
            assert!(open, "{m:?}");
        } else {
            assert!(m.outcome.rank >= 3 && m.unmet.is_empty(), "{m:?}");
        }
    }
    for offset in [0.000_074_6, 0.001] {
        let far = case(offset);
        for mode in [Mode::Prove, Mode::Sample] {
            let r = run(&far, &[mode]);
            let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
            // the round is the case's only blend
            let why = m.not_made.as_ref().map(|n| &*n.name);
            assert_eq!(why, Some("blend_rails_cross"), "{offset} {m:?}");
        }
    }
}

/// The Full check of `case`'s body under Prove finds nothing and leaves at most one pair
/// undecided, the parted boss's cone against the round of the wall's top edge: both touch the
/// wall's plane at the vertex they share, the cone within the 1e-6 rad its break turns the plane
/// from it, so near the vertex the two part by less than the intersector tells apart. What it
/// could not resolve lies within the zone of that vertex, as the two blends' touch of row
/// PF6379 does.
fn one_touch_at_most(case: &scx_lab::Case) {
    use scx_check::{Class, Scope, Undecided};
    use scx_lab::run::{shown_body, surface_kind};
    let body = shown_body(case, Mode::Prove).unwrap_or_else(|e| unreachable!("{e:?}"));
    let doc = scx_brep::Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let found = scx_check::check(&body, &mut plain.cx(&doc), Scope::Full)
        .unwrap_or_else(|e| unreachable!("{e:?}"));
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    let [
        Undecided::SsiRefused {
            a,
            b,
            cause: scx_ssi::SsiError::Unresolved { at, size },
        },
    ] = found.undecided.as_slice()
    else {
        unreachable!("{:?}", found.undecided)
    };
    let zone = scx_num::Resolution::DEFAULT.zone();
    let kind = |f| body.face(f).map(|f| surface_kind(f.surface()));
    assert_eq!(
        [kind(*a), kind(*b)],
        [Some("cone"), Some("cylinder")],
        "{:?}",
        found.undecided
    );
    let corners = |f| {
        body.face(f)
            .into_iter()
            .flat_map(|f| f.record().loops.iter().flat_map(|l| &l.uses))
            .filter_map(|u| body.edge(u.edge))
            .flat_map(|e| [e.start(), e.end()])
            .collect::<Vec<_>>()
    };
    let mut shared = corners(*a)
        .into_iter()
        .filter(|v| corners(*b).iter().any(|w| w.id() == v.id()));
    assert!(size.mm() <= zone.mm(), "{size:?}");
    assert!(
        shared.any(|v| at.distance(v.point()) <= zone.mm()),
        "{at:?}"
    );
}

/// Row PF6565, `flat_disc_corner`: the disc with a flat, its rim, the flat's top edge and both
/// uprights rounded, both corners set back beside the cylinder (`#{ setback: .. }`). The solid
/// is the same however far below its bottom the cylinder starts, so the rounded body is one:
/// before the row the corners followed the cylinder's origin, 0.1 mm^3 each from 1 to 10. The
/// pin's own volume is 2334.004770101 (54472e42f5) where its cylinder's origin is put at the
/// middle of the heights of the corners' edges on it (z 8), its patches of the least degree it
/// certifies; scx's are of degree 9 (row PF8801). And the option reaches the kernel: a setback of 4 gives another body.
#[test]
fn flat_disc_corner_is_one_body_however_it_is_drawn() {
    const FLAT: &str = include_str!("../cases/flat_disc_corner.rhai");
    let (want, faces) = built(FLAT, &[]);
    assert!((want - 2_333.873_605).abs() <= 1e-6, "{want}");
    for drawn in [10.0, 100.0, 1000.0] {
        let (v, n) = built(FLAT, &[("drawn", Value::Num(drawn))]);
        assert!((v - want).abs() <= 1e-6, "drawn {drawn}: {v} is not {want}");
        assert_eq!(n, faces, "drawn {drawn}");
    }
    let (further, _) = built(FLAT, &[("s", Value::Num(4.0))]);
    assert!(
        (further - want).abs() > 1e-3,
        "the setback changes nothing: {further}, {want}"
    );
}

/// Row PF6819, `low_step_edges`: a slab's front edge and the top edge of a step 0.5 behind it,
/// chamfered 1 in one blend. The riser's foot kept (row PF7858), the front one takes `g / 2` by the
/// length and the top one 1/2, or on a riser `h` lower than 1 `h / 2`; cut under it each
/// takes 1/2, less the triangle `(1 - h)^2 / 2` both take there. The front edge alone tells
/// the two choices apart as well.
#[test]
fn the_wall_foot_choice_stops_at_a_low_step_or_cuts_under_it() {
    const STEP: &str = include_str!("../cases/low_step_edges.rhai");
    for (h, edges, foot, takes) in [
        (1.2, "both", "stop", 0.75),
        (1.2, "both", "cut_under", 1.0),
        (0.8, "both", "stop", 0.25 + 0.4),
        (0.8, "both", "cut_under", 0.98),
        (1.2, "front", "stop", 0.25),
        (1.2, "front", "cut_under", 0.5),
    ] {
        let at = [
            ("h", Value::Num(h)),
            ("edges", text(edges)),
            ("wall_foot", text(foot)),
        ];
        // the kept foot shortens the distance asked on that side, which is said
        let said: &[&str] = if foot == "stop" {
            &["PickNotHonoured"]
        } else {
            &[]
        };
        let (v, _) = built_saying(STEP, &at, said);
        let want = 60.0 * (300.0 + 29.5 * h - takes);
        assert!(
            (v - want).abs() < 1e-6,
            "h {h}, {edges}, {foot}: {v}, not {want}"
        );
    }
}
