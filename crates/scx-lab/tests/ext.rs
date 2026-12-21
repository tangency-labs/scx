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
    let case = load(source, &at(point)).unwrap_or_else(|e| unreachable!("{e}"));
    let r = run(&case, &[Mode::Sample]);
    let m = r.modes.first().unwrap_or_else(|| unreachable!("one mode"));
    assert!(
        m.outcome.rank == 4 || (m.outcome.rank == 3 && m.warnings.is_empty()),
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
/// `between(hole, t)`, the whole rim, builds PF5366's truth 21698.958397 mm^3 (a chamfer of
/// the top arcs alone would stop at the round's tangent line).
#[test]
fn a_rounds_face_keeps_the_origins_of_the_faces_it_joins() {
    let on_round = HOLE_RIM_OVER_ROUND.replace("between(hole, t), d)", "between(hole, l), d)");
    let (_, faces) = built(&on_round, &[("d", Value::Num(0.5))]);
    assert_eq!(faces, 10);
    let (v, _) = built(HOLE_RIM_OVER_ROUND, &[]);
    assert!((v - 21698.958397).abs() <= 1e-6, "{v}");
}

/// H, the whole rim chamfered 0.5 (row PF5986): each foot 0.5 along its face's section in the
/// plane square to the rim (Brett's ruling D59). The section integrator of PF5366 (`hrim3.py`:
/// the wedge's section in each normal plane of the rim, swept, 10-point Gauss on 8 and 16
/// panels per quarter, 50 to 400 chords per face section) gives 23150.293600 at every
/// resolution from 100 chords on (23150.293602 at 50), the base 23154.281738 less 3.988138.
/// scx builds 9 faces at it (6e-6 high under Sample). The pin's 23150.323154 (10 faces) holds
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
        let (v, _) = built(DISC, &[("b", Value::Num(0.0)), ("overflow", text(law))]);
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
    let end = |x0: f64, y0: f64| {
        let src = TAPERED_STADIUM.replace(
            "    show(out);\n}\n\nsweep(\"grid\"",
            &format!(
                "    show(intersect(out, box(frame([{x0:?}, {y0:?}, 8.0], up, [1.0, 0.0, 0.0]), 9.0, 7.0, 5.0)));\n}}\n\nsweep(\"grid\""
            ),
        );
        built(
            &src,
            &[
                ("blend", text("round")),
                ("size", Value::Num(1.0)),
                ("rise", Value::Num(10.0)),
            ],
        )
        .0
    };
    let ends = [
        end(-3.0, -12.0),
        end(-3.0, 5.0),
        end(24.0, -12.0),
        end(24.0, 5.0),
    ];
    for e in ends {
        assert!((e - ends[0]).abs() <= 1e-9, "{ends:?}");
    }
}
