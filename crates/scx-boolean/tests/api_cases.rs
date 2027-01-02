// Written for solidcorex. Apache-2.0.
//! Boolean cases sorted from the pin's public Boolean API tests (81 §34, TP-boolean-b): a body
//! less its rebuilt copy, box edges and faces cutting a sphere near its seam, its poles and a
//! shallow cap, bosses and faces a hair past a rim or inside a wall, a nearly axial bore, a
//! pocket and a slot tangent to a bore, a cone lying on a face along a generator, and arcs
//! grazing, touching or bowing past a coplanar face. Each answer is judged by the contract
//! (`scx_check::contract`) and its volume against a closed form or an independent quadrature;
//! nothing is read from the pin's output. Only the placements (the inputs of a report) are the
//! pin's.
//!
//! A case the Boolean refuses by name (`Unsupported`) is listed in its test, so a case that
//! gains support, or starts failing another way, fails the list. A case it answers wrongly is
//! `#[ignore]`d with its cause and listed in 81 §34.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::too_many_lines
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cone, cylinder, extrude, sphere};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(o), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn cyl_on(f: &Frame, r: f64, h: f64) -> Brep {
    cylinder(f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    cyl_on(&at(base), r, h)
}

/// The ball of radius `r` about `c`, its seam meridian turned `turn` radians about +z from +x.
fn ball(c: [f64; 3], r: f64, turn: f64) -> Brep {
    let (s, k) = turn.sin_cos();
    sphere(
        &frame(c, [0.0, 0.0, 1.0], [k, s, 0.0]),
        mm(r),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    run_done(a, b, op).map(|d| d.body)
}

fn run_done(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
}

/// `body`'s full check ([`scx_check::Scope::Full`]).
fn full_findings(body: &Brep) -> scx_check::Findings {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap()
}

/// The cases a test saw the Boolean refuse by name, as `label op: name`, and its other errors
/// as `label op: DEFECT ...`.
#[derive(Default)]
struct Log(Vec<String>);

impl Log {
    fn ans(&mut self, label: &str, a: &Brep, b: &Brep, op: BooleanOp) -> Option<Brep> {
        self.done(label, a, b, op).map(|d| d.body)
    }

    /// [`Log::ans`] with the operation's report.
    fn done(&mut self, label: &str, a: &Brep, b: &Brep, op: BooleanOp) -> Option<Done<NoItems>> {
        match run_done(a, b, op) {
            Ok(r) => Some(r),
            Err(e @ BooleanError::Unsupported(_)) => {
                self.0.push(format!("{label} {op:?}: {}", e.name()));
                None
            }
            Err(e) => {
                self.0.push(format!("{label} {op:?}: DEFECT {e:?}"));
                None
            }
        }
    }

    /// The refusals seen are exactly `want`; a `DEFECT` fails only when `strict` (the strict
    /// twins are `#[ignore]`d with their cause).
    fn expect(self, want: &[&str], strict: bool) {
        let (defects, refused): (Vec<_>, Vec<_>) =
            self.0.into_iter().partition(|r| r.contains(": DEFECT"));
        assert!(!strict || defects.is_empty(), "defects: {defects:#?}");
        let mut got = refused;
        got.sort();
        got.dedup();
        let mut want: Vec<String> = want.iter().map(|s| (*s).to_string()).collect();
        want.sort();
        assert_eq!(got, want, "refusals seen, against refusals expected");
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn is_empty(body: &Brep) -> bool {
    body.faces().len() == 0 && body.regions().all(|r| !r.is_solid())
}

/// `body` keeps the contract: closed, manifold up to radial contacts, outward. A sign the
/// certified volume cannot settle beside a traced edge is not a failure of the body.
fn proved(body: &Brep, what: &str) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::contract(body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// `body` is valid and its volume is `want` within `rel` of `want` plus `abs`.
fn holds(body: &Brep, want: f64, rel: f64, abs: f64, what: &str) {
    proved(body, what);
    let v = volume(body);
    assert!(
        (v - want).abs() <= rel * want.abs() + abs,
        "{what}: volume {v}, truth {want}"
    );
}

// ---------------------------------------------------------------------------------------
// Quadrature: the reference for a ball cut by two planes.

/// `f` over `[a, b]` by tanh-sinh quadrature at step `h` (endpoint singularities included).
pub(crate) fn tanh_sinh(f: &impl Fn(f64) -> f64, a: f64, b: f64, h: f64) -> f64 {
    let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
    let mut sum = 0.0;
    for k in 0..10_000 {
        let t = f64::from(k) * h;
        let u = PI / 2.0 * t.sinh();
        let (x, w) = (u.tanh(), PI / 2.0 * t.cosh() / u.cosh().powi(2));
        if w < 1e-300 || 1.0 - x < 1e-17 {
            break;
        }
        sum += w * f(mid + half * x);
        if k > 0 {
            sum += w * f(mid - half * x);
        }
    }
    sum * h * half
}

/// The area of the disc of radius `rho` about the origin on the side `y <= b`.
fn disc_below(rho: f64, b: f64) -> f64 {
    if b >= rho {
        PI * rho * rho
    } else if b <= -rho {
        0.0
    } else {
        // the segment above y = b, taken from the disc
        let above = rho * rho * (b / rho).acos() - b * (rho * rho - b * b).sqrt();
        PI * rho * rho - above
    }
}

/// `|ball(0, r) ∩ {z >= a} ∩ {y <= b}|`: the slices `disc_below` integrated over z, split where
/// a slice's disc meets the plane `y = b` (the integrand's one kink). Steps 1/32 and 1/64
/// agree to 1e-12 relative.
fn ball_cut(r: f64, a: f64, b: f64) -> f64 {
    let f = |z: f64| disc_below((r * r - z * z).max(0.0).sqrt(), b);
    let lo = a.max(-r);
    let mut cuts = vec![lo];
    if b.abs() < r {
        let k = (r * r - b * b).sqrt();
        for z in [-k, k] {
            if z > lo && z < r {
                cuts.push(z);
            }
        }
    }
    cuts.push(r);
    let sum = |h: f64| {
        cuts.windows(2)
            .map(|w| tanh_sinh(&f, w[0], w[1], h))
            .sum::<f64>()
    };
    let (coarse, fine) = (sum(1.0 / 32.0), sum(1.0 / 64.0));
    assert!(
        (coarse - fine).abs() <= 1e-12 * fine.abs().max(1e-300),
        "quadrature {coarse} {fine}"
    );
    fine
}

/// The quadrature against the closed forms it must meet: a cap and a half ball.
#[test]
fn the_ball_cut_quadrature_meets_its_closed_forms() {
    for (r, d) in [(1.0, 0.3), (3e-4, 6e-5), (2.0, 0.0)] {
        let h = r - d;
        let cap = PI * h * h * (3.0 * r - h) / 3.0;
        let got = ball_cut(r, -r, -d);
        assert!((got - cap).abs() <= 1e-12 * cap, "{r} {d}: {got} {cap}");
        let got = ball_cut(r, d, r);
        assert!((got - cap).abs() <= 1e-12 * cap, "{r} {d}: {got} {cap}");
    }
}

// ---------------------------------------------------------------------------------------
// A body less its rebuilt copy.

/// A block with a boss of radius `3 r` and height `h` and a blind bore of radius `r` from
/// `z = 0.5` up through the boss, built by two Booleans.
fn bossed_bore(r: f64, h: f64) -> Brep {
    let b = run(
        &blk([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
        &cyl([0.0, 0.0, 1.0], 3.0 * r, h),
        BooleanOp::Union,
    )
    .unwrap();
    run(&b, &cyl([0.0, 0.0, 0.5], r, 2.0), BooleanOp::Subtract).unwrap()
}

/// A bossed, bored block less the same part built again (a distinct body, nothing shared) is
/// nothing, and the part is the block and boss less the bore: the bore's wall and its copy are
/// one surface, on the same side, at every size down to a bore 0.05 across.
#[test]
fn a_bored_part_less_its_rebuilt_copy_is_nothing() {
    for (r, h) in [(0.3, 0.2), (0.1, 0.05), (0.05, 0.02)] {
        let part = bossed_bore(r, h);
        let want = 16.0 + PI * 9.0 * r * r * h - PI * r * r * (0.5 + h);
        holds(&part, want, 1e-8, 0.0, &format!("r {r}: part"));
        let copy = bossed_bore(r, h);
        let left = run(&part, &copy, BooleanOp::Subtract).unwrap();
        assert!(is_empty(&left), "r {r}: {} faces left", left.faces().len());
    }
}

// ---------------------------------------------------------------------------------------
// A box against a sphere: an edge across a shallow cap, a face beside the seam or the poles.

/// The three Booleans of `ball` and `bx`, with `common` their true common volume, judged to
/// `rel` of each answer.
fn three(log: &mut Log, label: &str, ball: &Brep, bx: &Brep, vb: [f64; 2], common: f64, rel: f64) {
    let [vs, vx] = vb;
    for (op, want) in [
        (BooleanOp::Union, vs + vx - common),
        (BooleanOp::Intersect, common),
        (BooleanOp::Subtract, vs - common),
    ] {
        if let Some(out) = log.ans(label, ball, bx, op) {
            holds(&out, want, rel, 0.0, &format!("{label} {op:?}"));
        }
    }
}

/// A ball of radius 3e-4 and a box whose edge (`y = -delta`, `z = zmin`) cuts a cap
/// 1.2e-5 to 1.5e-5 deep: the edge runs inside the ball a little more than the resolution.
/// Then the box's edge `y = r - cap`, `z = -delta` crossing the ball twice, the crossings
/// 1.6e-5 to 2.2e-5 deep. Each Boolean's volume is the quadrature's.
fn sphere_box_edges_cases(strict: bool) {
    let r = 3e-4;
    let vs = 4.0 / 3.0 * PI * r * r * r;
    let s = ball([0.0; 3], r, 0.0);
    let mut log = Log::default();
    for (delta, cap) in [(5e-5, 1.5e-5), (6e-5, 1.2e-5)] {
        let zmin = -r + cap;
        let size = [8e-4, 4e-4 - delta, 4e-4 - zmin];
        let bx = blk([-4e-4, -4e-4, zmin], size);
        let common = ball_cut(r, zmin, -delta);
        let label = format!("cap delta {delta:e} cap {cap:e}");
        three(
            &mut log,
            &label,
            &s,
            &bx,
            [vs, size.iter().product()],
            common,
            1e-6,
        );
    }
    for (delta, cap) in [
        (6e-5, 1.6e-5),
        (6e-5, 1.8e-5),
        (7e-5, 1.8e-5),
        (7e-5, 2e-5),
        (8e-5, 2e-5),
        (8e-5, 2.2e-5),
    ] {
        let size = [8e-4, r - cap + 4e-4, 4e-4 - delta];
        let bx = blk([-4e-4, -4e-4, -4e-4], size);
        // {z <= -delta} mirrored to {z >= delta}
        let common = ball_cut(r, delta, r - cap);
        let label = format!("twice delta {delta:e} cap {cap:e}");
        three(
            &mut log,
            &label,
            &s,
            &bx,
            [vs, size.iter().product()],
            common,
            1e-6,
        );
    }
    log.expect(&SPHERE_EDGE_REFUSED, strict);
}

/// None refused: the four placements whose edge dips less than the coincidence (1e-5) into
/// the ball (5.8e-6 for the cap at delta 6e-5; 9.7e-6, 9.4e-6 and 8.8e-6 for the twice rows
/// at (6e-5, 1.6e-5), (7e-5, 1.8e-5) and (8e-5, 2e-5)), refused `touch_spread` before PF2234,
/// are built as the pin builds them: the edge's closed-form crossings with the sphere are
/// proved farther apart than the coincidence, so the edge is inside the ball between them,
/// and the dip is no touch.
const SPHERE_EDGE_REFUSED: [&str; 0] = [];

/// The shallower cap (6e-5 from the centre, 1.2e-5 deep, its edge 5.8e-6 inside the ball)
/// is built with the deeper one's (5e-5, 1.5e-5) faces, edges and vertices, as the pin builds
/// both alike (`sphere_box_edge_cutting_a_shallow_cap`: "the same for both cases; a lost
/// crossing or an unintended split changes them"): the box edge between its two crossings
/// bounds the box faces' pieces in both (PF2234; before it the shallower was refused
/// `touch_spread`).
#[test]
fn a_shallow_cap_is_built_as_the_deeper_one() {
    let r = 3e-4;
    let s = ball([0.0; 3], r, 0.0);
    let counts = |delta: f64, cap: f64, op| {
        let zmin = -r + cap;
        let bx = blk([-4e-4, -4e-4, zmin], [8e-4, 4e-4 - delta, 4e-4 - zmin]);
        let b = run(&s, &bx, op).unwrap_or_else(|e| panic!("delta {delta:e} {op:?}: {e:?}"));
        [b.faces().count(), b.edges().count(), b.vertices().count()]
    };
    for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
        assert_eq!(
            counts(6e-5, 1.2e-5, op),
            counts(5e-5, 1.5e-5, op),
            "{op:?}: faces/edges/vertices"
        );
    }
}

/// Strict only: no defect is left, so the strict run asserts all a lenient twin did (the
/// lenient twin was dropped, XT12).
#[test]
fn a_box_edge_cutting_a_small_spheres_shallow_cap_or_crossing_it_twice_whole() {
    sphere_box_edges_cases(true);
}

/// The unit ball, its seam meridian at +x or at -y, and a box whose face `y = -delta` runs
/// beside the poles (`delta` from 0.5 to 3 times twice the resolution): the common part is the
/// cap of height `1 - delta`, and the two placements of the seam give it alike. At or inside
/// the resolution the face may be read as passing through the poles; the answer may then miss
/// by the slab between, at most `2 delta` times the section's area, `pi`. Beyond it, within
/// the pole zone (to `2e-5`), the section is cut at a vertex beside each pole (`BO33b`).
fn poles_cases(strict: bool) {
    let res = 1e-5;
    let vs = 4.0 / 3.0 * PI;
    let mut log = Log::default();
    for f in [0.0, 0.5, 0.51, 0.99, 1.01, 1.5, 3.0] {
        let delta = f * 2e-5;
        let h = 1.0 - delta;
        let cap = PI * h * h * (3.0 - h) / 3.0;
        let slack = if delta <= res { PI * delta } else { 0.0 };
        for turn in [0.0, -PI / 2.0] {
            let s = ball([0.0; 3], 1.0, turn);
            let bx = blk([-2.0, -2.0, -2.0], [4.0, 2.0 - delta, 4.0]);
            let vx = 16.0 * (2.0 - delta);
            let label = format!("poles delta {delta:e} turn {turn:.2}");
            for (op, want) in [
                (BooleanOp::Union, vs + vx - cap),
                (BooleanOp::Intersect, cap),
                (BooleanOp::Subtract, vs - cap),
            ] {
                if let Some(out) = log.ans(&label, &s, &bx, op) {
                    holds(&out, want, 1e-8, slack, &format!("{label} {op:?}"));
                }
            }
        }
    }
    log.expect(&[], strict);
}

/// Strict only: no defect is left, so the strict run asserts all a lenient twin did (the
/// lenient twin was dropped, research 87 QK6).
#[test]
fn a_box_face_beside_a_spheres_poles_cuts_its_cap_whole() {
    poles_cases(true);
}

/// The unit ball and a box `|z| <= 0.5`, `y <= -delta`: the face `y = -delta` runs beside the
/// seam meridian when the seam is at -y, across the ball's middle either way. The common part
/// is the ball's slab between the planes, less the side `y > -delta`.
fn seam_cases(strict: bool) {
    let res = 1e-5;
    let vs = 4.0 / 3.0 * PI;
    let mut log = Log::default();
    for f in [0.0, 0.5, 0.51, 0.99, 1.01, 3.0] {
        let delta = f * 2e-5;
        let common = ball_cut(1.0, -0.5, -delta) - ball_cut(1.0, 0.5, -delta);
        // the section y = 0 within |z| <= 0.5
        let section = 2.0 * (0.5 * 0.75_f64.sqrt() + (0.5_f64).asin());
        let slack = if delta <= res { section * delta } else { 0.0 };
        for turn in [0.0, -PI / 2.0] {
            let s = ball([0.0; 3], 1.0, turn);
            let bx = blk([-2.0, -2.0, -0.5], [4.0, 2.0 - delta, 1.0]);
            let vx = 4.0 * (2.0 - delta);
            let label = format!("seam delta {delta:e} turn {turn:.2}");
            for (op, want) in [
                (BooleanOp::Union, vs + vx - common),
                (BooleanOp::Intersect, common),
                (BooleanOp::Subtract, vs - common),
            ] {
                if let Some(out) = log.ans(&label, &s, &bx, op) {
                    holds(&out, want, 1e-8, slack, &format!("{label} {op:?}"));
                }
            }
        }
    }
    log.expect(&[], strict);
}

#[test]
fn a_box_face_beside_a_spheres_seam_cuts_its_slab() {
    seam_cases(true);
}

// ---------------------------------------------------------------------------------------
// Rims, walls and bores.

/// A boss on a cylinder's top face, its side a hair past the rim (1e-6, 1e-7), on it, or a
/// hair inside: the union is the cylinder and the whole boss, which meet only in the top face.
fn a_boss_a_hair_past_a_cylinders_rim_joins_cases(strict: bool) {
    let mut log = Log::default();
    for (r, h, br, bh) in [(5.0, 10.0, 1.2, 1.0), (0.5, 1000.0, 0.06, 0.1)] {
        for over in [1e-6, 1e-7, 0.0, -1e-6] {
            let label = format!("r {r} over {over:e}");
            let c = cyl([0.0; 3], r, h);
            let boss = cyl([r - br + over, 0.0, h], br, bh);
            if let Some(u) = log.ans(&label, &c, &boss, BooleanOp::Union) {
                let want = PI * (r * r * h + br * br * bh);
                holds(&u, want, 1e-9, 0.0, &label);
            }
        }
    }
    log.expect(&[], strict);
}

#[test]
fn a_boss_a_hair_past_a_cylinders_rim_joins() {
    a_boss_a_hair_past_a_cylinders_rim_joins_cases(false);
}

#[test]
#[ignore = "BO-defect: every union ends in Defect(LooseSpan) (boss a hair past the rim) or Defect(Trace) (on or inside it)"]
fn a_boss_a_hair_past_a_cylinders_rim_joins_whole() {
    a_boss_a_hair_past_a_cylinders_rim_joins_cases(true);
}

/// `v` turned `angle` about the unit axis `k` (Rodrigues).
fn turned(v: [f64; 3], k: [f64; 3], angle: f64) -> [f64; 3] {
    let (s, c) = angle.sin_cos();
    let dot = v[0] * k[0] + v[1] * k[1] + v[2] * k[2];
    let cross = [
        k[1] * v[2] - k[2] * v[1],
        k[2] * v[0] - k[0] * v[2],
        k[0] * v[1] - k[1] * v[0],
    ];
    core::array::from_fn(|i| v[i] * c + cross[i] * s + k[i] * dot * (1.0 - c))
}

/// A cylinder of radius 3.75 and height 11 less a bore of radius 2.4 through it whose axis is
/// tilted 1e-5 rad from the stock's, the pair placed on a general frame: each section of the
/// bore is an ellipse of area `pi 2.4^2 / cos 1e-5`. Four faces: the wall, the two annular caps
/// and the bore.
#[test]
fn a_nearly_axial_bore_through_a_cylinder() {
    let tilt: f64 = 1e-5;
    let n = 14.0_f64.sqrt();
    let (k, angle) = ([1.0 / n, 2.0 / n, 3.0 / n], 0.7);
    let o = [-22.0, 27.3, -43.3];
    let place = |p: [f64; 3]| {
        let q = turned(p, k, angle);
        [o[0] + q[0], o[1] + q[1], o[2] + q[2]]
    };
    let stock = cyl_on(
        &frame(
            place([0.0; 3]),
            turned([0.0, 0.0, 1.0], k, angle),
            turned([1.0, 0.0, 0.0], k, angle),
        ),
        3.75,
        11.0,
    );
    let (s, c) = tilt.sin_cos();
    let bore = cyl_on(
        &frame(
            place([0.0, 0.0, -1.0]),
            turned([s, 0.0, c], k, angle),
            turned([c, 0.0, -s], k, angle),
        ),
        2.4,
        13.0,
    );
    let mut log = Log::default();
    if let Some(out) = log.ans("bore", &stock, &bore, BooleanOp::Subtract) {
        let want = PI * 11.0 * (3.75 * 3.75 - 2.4 * 2.4 / c);
        holds(&out, want, 1e-9, 0.0, "bore");
        assert_eq!(out.faces().len(), 4);
    }
    log.expect(&[], true);
}

/// #17098's numbers: a block with a bore of radius 4.5 along z, cut by a pocket 2 deep ending
/// `s` short of the block's end face, from the block's bottom to 0.005 above the bore's axis,
/// its two sides tangent to the bore. The pocket takes its box less the bore's part of it,
/// the disc below the chord `h` above its centre. #17098's own shortfall is 1.524e-6.
///
/// PF3002 (12-10 sub-resolution ruling (a), (e)): a strip between the pocket's top and the
/// end face thinner than the resolution (1e-5) is absent, the pocket reaching the end face
/// (the pin's volume, taking the strip, `taken / 2 * s`, with the pocket); at the resolution
/// it stays. Until PF3002 the test kept the strip at 1.524e-6 (the volume the exact boxes
/// give; every shortfall ended in `Defect(LooseSpan)` instead). A strip that is absent is
/// recorded on the bore's end edge: a sampled accuracy (owing `BridgeGap`) below the resolution, raised with a
/// warning (ruling (d)). The strict twins also ask the full check for no finding. At exactly
/// the resolution the strip stays, but the bore's end circle is still read as lying on the
/// pocket's top (within the contact reach, not proved past it) in two pieces that are not
/// bridged, and the cut ends in `Defect(LooseSpan)`, as on main for every shortfall.
///
/// `inset` moves the pocket's left and right sides in by that much, into the bore
/// (bridge-review-1 F1): the bore's end circle then passes outside the pocket top's box near
/// its lowest point on each moved side, and the result's vertices there sit `sqrt(2 r dl)`
/// from the gap's point; the dropped strip must still be recorded.
fn a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(
    strict: bool,
    tops: &[f64],
    inset: (f64, f64),
) {
    let (cx, cy, r) = (-26.724_830_725_384_454, 4.363_269_403_785_069, 4.5);
    let bottom = -2.311_730_596_423_852;
    let (x0, x1) = (-31.224_830_725_366_328, -22.224_830_725_456_723);
    let (x0, x1) = (x0 + inset.0, x1 - inset.1);
    let top = bottom + 6.68;
    let (height, length) = (14.55, 26.0);
    let res = Document::default().resolution().contact().mm();
    let mut log = Log::default();
    let bk = blk([cx - 18.0, bottom, 0.0], [36.0, height, length]);
    let bore = cyl([cx, cy, -1.0], r, length + 2.0);
    let bored = log.ans("bore", &bk, &bore, BooleanOp::Subtract).unwrap();
    holds(
        &bored,
        36.0 * height * length - PI * r * r * length,
        1e-9,
        0.0,
        "bored",
    );
    let h = top - cy;
    // The bore's part of the pocket's section: the disc below the chord `h` above its centre,
    // each half out to the pocket's side `w` from the centre, `int_0^w min(h, q) + q` with
    // `q = sqrt(r^2 - x^2)` (`f` its integral), the chord meeting the circle at `a`.
    let f = |x: f64| (x * (r * r - x * x).max(0.0).sqrt() + r * r * (x / r).min(1.0).asin()) / 2.0;
    let a = (r * r - h * h).sqrt();
    let half = |w: f64| {
        let w = w.min(r);
        if w <= a {
            h * w + f(w)
        } else {
            h * a - f(a) + 2.0 * f(w)
        }
    };
    let below = half(cx - x0) + half(x1 - cx);
    let taken = ((x1 - x0) * (top - bottom) - below) * 2.0;
    for &z1 in tops {
        let s = length - z1;
        let label = format!("pocket short {s:.4e} inset {inset:?}");
        let pocket = blk([x0, bottom, z1 - 2.0], [x1 - x0, top - bottom, 2.0]);
        let Some(done) = log.done(&label, &bored, &pocket, BooleanOp::Subtract) else {
            continue;
        };
        let out = &done.body;
        // `s` is read off two heights, a rounding of theirs short of the resolution
        let absent = s < res - 1e-12;
        let strip = if absent { taken / 2.0 * s } else { 0.0 };
        holds(
            out,
            36.0 * height * length - PI * r * r * length - taken - strip,
            1e-9,
            0.0,
            &label,
        );
        // One solid: its shell and the outside's (not two lumps).
        assert_eq!(out.shells().len(), 2, "{label}: shells");
        assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 1, "{label}");
        let raised: Vec<_> = done.report.raised.iter().collect();
        assert_eq!(!raised.is_empty(), absent, "{label}: raised {raised:?}");
        for x in raised {
            let Entity::Edge(e) = x.entity else {
                panic!("{label}: {x:?}")
            };
            let rec = out.edge(e).unwrap().accuracy().unwrap();
            assert_eq!(
                rec.basis,
                Basis::Sampled {
                    owed: Owed::BridgeGap
                },
                "{label}"
            );
            assert!(
                rec.acc == x.after && x.after.length().mm() < res,
                "{label}: {x:?}"
            );
            assert!(
                done.report
                    .warnings
                    .iter()
                    .any(|w| w.entity == x.entity && w.kind == WarningKind::AccuracyRaised),
                "{label}: no warning for {x:?}"
            );
        }
        if strict {
            let full = full_findings(out);
            assert!(full.list.is_empty(), "{label}: {:?}", full.list);
        }
    }
    log.expect(&[], strict);
}

/// The pocket's tops a shortfall under the resolution short of the end face at 26 (#17098's
/// own, 25.999998476, 1.524e-6 short).
const POCKET_TOPS: [f64; 4] = [26.0 - 1e-9, 26.0 - 1e-7, 25.999_998_476, 26.0 - 9.9e-6];

#[test]
fn a_pocket_tangent_to_a_bore_just_past_its_axis_cuts() {
    a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(false, &POCKET_TOPS, (0.0, 0.0));
    a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(false, &[26.0 - 1e-5], (0.0, 0.0));
}

#[test]
fn a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_whole() {
    a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(true, &POCKET_TOPS, (0.0, 0.0));
}

#[test]
#[ignore = "BO-defect: a pocket exactly the resolution short of the end face ends in Defect(LooseSpan)"]
fn a_pocket_the_resolution_short_of_the_end_face_keeps_the_strip_whole() {
    a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(true, &[26.0 - 1e-5], (0.0, 0.0));
}

/// bridge-review-1 F1: the pocket of #17098 a hair under the end face (`1e-7`), one side
/// moved into the bore by `dl`, builds one solid, Full clean, at the strip-dropped volume, with
/// the dropped strip recorded: a sampled accuracy owing `BridgeGap` and a warning. Before the fix the build
/// matched the closed gap only to edges with an end near its point, found none (the moved
/// side meets the bore `sqrt(2 r dl)` away) and recorded nothing.
#[test]
fn a_pocket_moved_into_the_bore_on_one_side_records_the_dropped_strip() {
    for dl in [1e-6, 1e-7] {
        a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(true, &[26.0 - 1e-7], (dl, 0.0));
    }
}

/// As [`a_pocket_moved_into_the_bore_on_one_side_records_the_dropped_strip`], both sides
/// moved in: two gaps on the bore's one end edge, each recorded.
#[test]
fn a_pocket_moved_into_the_bore_on_both_sides_records_the_dropped_strip() {
    for dl in [1e-6, 1e-7] {
        a_pocket_tangent_to_a_bore_just_past_its_axis_cuts_cases(true, &[26.0 - 1e-7], (dl, dl));
    }
}

/// #16937: a block 40 x 20 x 60 less a hole of radius 8 about `(-20, -2)` touching its side
/// `y = -10` from inside along a line, then less a slot 18 deep and 8 high across that side.
/// The slot takes its box out of the block, hole and all.
#[test]
fn a_slot_across_a_hole_tangent_to_its_face_cuts() {
    let mut log = Log::default();
    let bk = blk([-40.0, -10.0, 0.0], [40.0, 20.0, 60.0]);
    let hole = cyl([-20.0, -2.0, -1.0], 8.0, 62.0);
    let want_block = 40.0 * 20.0 * 60.0 - PI * 64.0 * 60.0;
    if let Some(holed) = log.ans("hole", &bk, &hole, BooleanOp::Subtract) {
        holds(&holed, want_block, 1e-9, 0.0, "holed");
        let slot = blk([-50.0, -10.0, 24.0], [60.0, 18.0, 8.0]);
        if let Some(out) = log.ans("slot", &holed, &slot, BooleanOp::Subtract) {
            let want = want_block - 8.0 * (40.0 * 18.0 - PI * 64.0);
            holds(&out, want, 1e-9, 0.0, "slot");
        }
    }
    log.expect(&[], true);
}

/// The cone (or frustum) of radii `big`, `small` and height `h` lying on the plane `z = 0`
/// along a generator from the origin along +x, above the plane, its seam turned `turn` degrees
/// about its axis from the generator.
fn lying_cone(big: f64, small: f64, h: f64, turn: f64) -> Brep {
    let beta = ((big - small) / h).atan();
    let (sb, cb) = beta.sin_cos();
    // the axis tilts down by beta; `u` is the radial direction of the generator on the plane
    let a = [cb, 0.0, -sb];
    let u = [-sb, 0.0, -cb];
    let b = [big * sb, 0.0, big * cb];
    let x = turned(u, a, turn.to_radians());
    cone(
        &frame(b, a, x),
        [mm(big), mm(small)],
        mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A cone or frustum lying on a box's top face along a generator: the box less the cone is the
/// box, the cone less the box is the cone, and the union is both, two solids meeting along
/// the line (an edge of four fins, the top face slit along it: `BO31b`), for seams on and off
/// the touching line.
fn a_cone_lying_on_a_face_along_a_generator_touches_it_along_that_line_cases(strict: bool) {
    let mut log = Log::default();
    for (big, small, h, turn) in [
        (3.0_f64, 0.0_f64, 6.0_f64, 0.0_f64),
        (3.0, 0.0, 6.0, 30.0),
        (3.0, 0.0, 6.0, 137.0),
        (2.0, 0.0, 7.0, 61.0),
        (4.0, 2.0, 6.0, 0.0),
        (4.0, 2.0, 6.0, 137.0),
    ] {
        let vc = PI * h * (big * big + big * small + small * small) / 3.0;
        let label = format!("R {big} r {small} turn {turn}");
        let bx = blk([-5.0, -6.0, -4.0], [17.0, 12.0, 4.0]);
        let c = lying_cone(big, small, h, turn);
        for (a, b, op, want, name) in [
            (&bx, &c, BooleanOp::Subtract, 816.0, "box less cone"),
            (&c, &bx, BooleanOp::Subtract, vc, "cone less box"),
            (&bx, &c, BooleanOp::Union, 816.0 + vc, "union"),
        ] {
            if let Some(out) = log.ans(&format!("{label} {name}"), a, b, op) {
                holds(&out, want, 1e-8, 0.0, &format!("{label} {name}"));
                let solids = out.regions().filter(|r| r.is_solid()).count();
                assert_eq!(
                    solids,
                    if op == BooleanOp::Union { 2 } else { 1 },
                    "{label} {name}"
                );
            }
        }
    }
    // Before BO31b three unions were refused as non-manifold (both seams on the line, and
    // one placement off it): all are answered now.
    log.expect(&[], strict);
}

#[test]
fn a_cone_lying_on_a_face_along_a_generator_touches_it_along_that_line() {
    a_cone_lying_on_a_face_along_a_generator_touches_it_along_that_line_cases(false);
}

#[test]
fn a_cone_lying_on_a_face_along_a_generator_touches_it_along_that_line_whole() {
    a_cone_lying_on_a_face_along_a_generator_touches_it_along_that_line_cases(true);
}

/// The circular segment of a circle of radius `r` beyond a chord `e` from its centre.
fn segment(r: f64, e: f64) -> f64 {
    r * r * (e / r).acos() - e * (r * r - e * e).sqrt()
}

/// #18639: a box whose face lies `d` (below the resolution) inside the wall of a cylinder of
/// radius 1, or of radius 0.01 or 0.002, united in both orders: the union is both bodies, the
/// overlap the segment of height `d` (under 3e-8). The overlap is a lens no deeper than the
/// coincidence, a touch by the depth rule (04 SS4 thin lens), so the volume may be the sum of
/// the two: it is judged to the lens's volume, which is the segment times the unit length.
fn a_box_face_a_hair_inside_a_cylinder_wall_unites_cases(strict: bool) {
    let mut log = Log::default();
    for (r, d) in [
        (1.0, 1e-6),
        (1.0, 5e-6),
        (1.0, 9e-6),
        (0.01, 5e-6),
        (0.002, 5e-6),
    ] {
        let c = cyl([0.0; 3], r, 1.0);
        let bx = blk([r - d, -0.5, 0.0], [1.0, 1.0, 1.0]);
        let want = PI * r * r + 1.0 - segment(r, r - d);
        for (first, a, b) in [("cylinder", &c, &bx), ("box", &bx, &c)] {
            let label = format!("r {r} d {d:e} {first} first");
            if let Some(u) = log.ans(&label, a, b, BooleanOp::Union) {
                holds(&u, want, 1e-8, segment(r, r - d), &label);
            }
        }
    }
    log.expect(&WALL_REFUSED, strict);
}

/// All ten unions are built. At radius 1 and `d` 5e-6 a new loop's line, off the wall, has
/// its projection's exact pcurve (a ruling) where a fit aimed at half the zone missed (PF46).
const WALL_REFUSED: [&str; 0] = [];

/// Strict only: no defect is left, so the strict run asserts all a lenient twin did (the
/// lenient twin was dropped, XT12).
#[test]
fn a_box_face_a_hair_inside_a_cylinder_wall_unites_whole() {
    a_box_face_a_hair_inside_a_cylinder_wall_unites_cases(true);
}

/// #21104: a cylinder of radius 5 and length 50 lying along a block's top face, axis along x,
/// sunk 1e-5 (the resolution) into it, its seam on the contact line, united in both orders:
/// the block and the cylinder less their overlap, 40 times the segment of height 1e-5.
#[test]
fn a_cylinder_sunk_the_resolution_on_its_seam_unites() {
    let (d, r) = (1e-5, 5.0);
    let mut log = Log::default();
    let bk = blk([0.0; 3], [40.0, 30.0, 10.0]);
    let c = cyl_on(
        &frame(
            [-5.0, 15.0, 10.0 + r - d],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, -1.0],
        ),
        r,
        50.0,
    );
    let want = 12000.0 + 1250.0 * PI - 40.0 * segment(r, r - d);
    for (first, a, b) in [("cylinder", &c, &bk), ("block", &bk, &c)] {
        let label = format!("{first} first");
        if let Some(u) = log.ans(&label, a, b, BooleanOp::Union) {
            holds(&u, want, 1e-9, 0.0, &label);
        }
    }
    log.expect(&[], true);
}

// ---------------------------------------------------------------------------------------
// Arcs against a coplanar box face.

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The profile (0, 0), (10, 0), (10, 10), the arc about `c` of radius `r` to `deg` degrees,
/// then back along `y = top` to x = 0, extruded 10 along z and united with the box
/// `x` in [5, 10], `y` in [-5, 20]. The arc starts at (10, 10); where it bows past `x = 10` it
/// keeps its segment beyond the chord there. Truth: the box (125 per unit height), the
/// rectangle `x < 5` under `top`, and that segment.
fn arc_union(log: &mut Log, label: &str, c: [f64; 2], r: f64, deg: f64) {
    let (s, k) = deg.to_radians().sin_cos();
    let end = p2(c[0] + r * k, c[1] + r * s);
    let doc = Document::default();
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(10.0, 0.0)),
        Segment::line(p2(10.0, 0.0), p2(10.0, 10.0)),
        Segment::arc(p2(c[0], c[1]), p2(10.0, 10.0), end, Sense::Forward),
        Segment::line(end, p2(0.0, end.y)),
        Segment::line(p2(0.0, end.y), p2(0.0, 0.0)),
    ];
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let prism = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let bx = blk([5.0, -5.0, 0.0], [5.0, 25.0, 10.0]);
    let beyond = if c[0] + r > 10.0 {
        let alpha = ((10.0 - c[0]) / r).acos();
        r * r / 2.0 * (2.0 * alpha - (2.0 * alpha).sin())
    } else {
        0.0
    };
    let want = 10.0 * (125.0 + 5.0 * end.y + beyond);
    if let Some(u) = log.ans(label, &prism, &bx, BooleanOp::Union) {
        holds(&u, want, 1e-9, 0.0, label);
    }
}

/// An arc tangent to the coplanar face `x = 10` at its start, an arc bowing 4e-5 or 1e-3 past
/// it, and the reported placement of an arc grazing it (bowing 2.6e-7, below the resolution): each
/// union is the closed form, the bow's segment kept.
fn arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join_cases(strict: bool) {
    let mut log = Log::default();
    arc_union(&mut log, "tangent", [5.0, 10.0], 5.0, 36.0);
    for b in [4e-5_f64, 1e-3] {
        let r: f64 = 5.0;
        let alpha = (1.0 - b / r).acos();
        arc_union(
            &mut log,
            &format!("bowing {b:e}"),
            [10.0 - r + b, 10.0 + r * alpha.sin()],
            r,
            36.0,
        );
    }
    arc_union(
        &mut log,
        "grazing",
        [5.003_150_514_408_299, 10.001_605_029_505_038],
        4.996_849_743_366_094,
        36.032_894_179_707_97,
    );
    log.expect(&[], strict);
}

#[test]
fn arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join() {
    arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join_cases(false);
}

#[test]
fn arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join_whole() {
    arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join_cases(true);
}

// ---------------------------------------------------------------------------------------
// A union that seals a void.

/// WR-265's cup and lid: a cube of 100 hollowed to an open cup (walls and floor 10), joined in
/// either order with a lid over its top 10, closes the cavity 80 x 80 x 80: one solid region
/// bounded by two shells, the outer one and the cavity's, of volume `100^3 - 80^3`.
#[test]
fn a_lid_on_a_cup_seals_its_cavity() {
    let cube = blk([0.0; 3], [100.0; 3]);
    let hollow = blk([10.0; 3], [80.0, 80.0, 100.0]);
    let cup = run(&cube, &hollow, BooleanOp::Subtract).unwrap();
    holds(&cup, 1e6 - 80.0 * 80.0 * 90.0, 1e-12, 0.0, "cup");
    let lid = blk([0.0, 0.0, 90.0], [100.0, 100.0, 10.0]);
    for (first, a, b) in [("cup", &cup, &lid), ("lid", &lid, &cup)] {
        let u = run(a, b, BooleanOp::Union).unwrap();
        holds(&u, 1e6 - 80.0 * 80.0 * 80.0, 1e-12, 0.0, first);
        let solid: Vec<_> = u.regions().filter(|r| r.is_solid()).collect();
        assert_eq!(solid.len(), 1, "{first} first: solids");
        assert_eq!(solid[0].shells().count(), 2, "{first} first: shells");
    }
}
