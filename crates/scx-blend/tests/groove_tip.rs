// Written for solidcorex. Apache-2.0.
//! The equal chamfer of both rims of a V-groove cut into a ball, whose rims close in a tip at
//! each end of the groove's root (row `PF6109`, ruling D95 F pending, review 1220zzME): each
//! rim's D59 section run on round its whole circle, kept on its side of the walls' bisector
//! plane `x = 0`, the union cut. Where the bevels meet past the tips that is the long mitre
//! the blend builds today (option A); where they never meet (`s` above `s* = 1.408929439` at
//! the report's groove) each runs on round the ball and closes on itself, warned. The ball is
//! of radius 10 about the origin; the groove's walls lean `half` degrees from vertical either
//! side of `x = 0` and meet in the root along `y` at height `zA` (the case lab's
//! `groove_tip_in_sphere`).
//!
//! Every volume is the closed form's: the ball less the groove (an integral of the strip
//! `|x| < tan(half) (z - zA)` across the disc at each height) less twice the right rim's
//! removal, the shell `L(q) <= r <= sqrt(100 - (q - b)^2)` with `x >= 0` over `0 <= q <= Q`
//! and the whole turn (reviews 1220zzMB, zzME), done by Gauss-Legendre quadrature
//! independently of the kernel (two refinements agree to 1e-8 mm3; t2's figures agree to
//! their last place). The tolerance is the figures' last place (1e-6 mm3) with that
//! quadrature's error.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, GrooveTipError, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The closed form's figures are given to 1e-6 mm3, and its quadrature holds to 2e-8.
const TOL: f64 = 1.1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_settings(&Settings::new(), f)
}

fn with_settings<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with(|cx| boolean(a, b, o, cx).unwrap().body)
}

fn block(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    made::block(&f, [mm(40.0), mm(30.0), mm(40.0)], &Document::default())
        .unwrap()
        .body
}

/// The ball, the two walls' half-spaces (as blocks) and the grooved ball.
fn grooved(half: f64, za: f64) -> (Brep, Brep) {
    grooved_on(half, za, Vec3::Z, Vec3::X)
}

/// [`grooved`] on a ball whose parameter frame has the poles along `z` and the seam towards
/// `x`.
fn grooved_on(half: f64, za: f64, z: Vec3, x: Vec3) -> (Brep, Brep) {
    grooved_at(half, [0.0, za], z, x)
}

/// [`grooved_on`] with the root along `y` through `x = root[0]`, `z = root[1]`.
fn grooved_at(half: f64, root: [f64; 2], z: Vec3, x: Vec3) -> (Brep, Brep) {
    let [rx, za] = root;
    let doc = Document::default();
    let ball = made::sphere(&Frame::new(Point3::ORIGIN, z, x).unwrap(), mm(10.0), &doc)
        .unwrap()
        .body;
    let (s, c) = fmath::sin_cos(half.to_radians());
    let wa = block(
        [rx - 40.0 * c, -15.0, za + 40.0 * s],
        [s, 0.0, c],
        [c, 0.0, -s],
    );
    let wb = block([rx, -15.0, za], [-s, 0.0, c], [c, 0.0, s]);
    let groove = op(&wa, &wb, BooleanOp::Intersect);
    (op(&ball, &groove, BooleanOp::Subtract), wa)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rims: the edges between the ball's face and a wall (the faces on a plane), those on
/// the wall `x < 0` first when `left_first`.
fn rims(body: &Brep, left_first: bool) -> (Vec<EdgeId>, Vec<EdgeId>) {
    let (mut left, mut right) = (Vec::new(), Vec::new());
    for e in body.edges() {
        let kinds: Vec<bool> = e
            .fins()
            .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
            .collect();
        // one fin on the ball and one on a wall: not the ball's seam (two on the ball) nor its
        // pole (one fin, collapsed)
        if kinds.len() != 2 || kinds.iter().filter(|&&k| k).count() != 1 {
            continue;
        }
        let x = e.start().point().x + e.end().point().x;
        let mid = match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                curve.point(interval.min() + 0.5 * interval.length()).x
            }
            scx_brep::EdgeShape::Collapsed => x,
        };
        if mid < 0.0 {
            left.push(e.id());
        } else {
            right.push(e.id());
        }
    }
    if left_first {
        (left, right)
    } else {
        (right, left)
    }
}

fn chamfer(body: &Brep, edges: Vec<EdgeId>, s: f64) -> Result<Blended, InsertError> {
    chamfer_under(&Settings::new(), body, edges, s)
}

/// [`chamfer`] under `settings` (its proofs).
fn chamfer_under(
    settings: &Settings,
    body: &Brep,
    edges: Vec<EdgeId>,
    s: f64,
) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    }];
    with_settings(settings, |cx| blend(body, &asks, cx))
}

/// `made` a solid that `Scope::Full` finds clean and whose contract holds with manifold
/// contacts (every vertex's faces in one piece).
fn sound(made: &Brep, what: &str) {
    with(|cx| {
        let rep = scx_check::check(made, cx, Scope::Full).unwrap();
        assert_eq!(rep.class, Class::Solid, "{what}");
        assert!(rep.is_clean(), "{what}: {:?} {:?}", rep.list, rep.undecided);
        scx_check::contract(made, cx, Contacts::Manifold).unwrap();
    });
}

/// Both rims of the groove `half`, `za` chamfered `s`, checked a sound solid with no
/// finding, and the chamfer's warnings.
fn both_warned(
    half: f64,
    za: f64,
    s: f64,
    left_first: bool,
    ball: (Vec3, Vec3),
) -> (Brep, Vec<Warning>) {
    let (body, _) = grooved_on(half, za, ball.0, ball.1);
    let (a, b) = rims(&body, left_first);
    assert!(!a.is_empty() && !b.is_empty());
    let done = chamfer(&body, [a, b].concat(), s)
        .unwrap_or_else(|e| panic!("{half} {za} {s}: {e:?}"))
        .done;
    let made = done.body;
    sound(&made, &format!("{half} {za} {s}"));
    (made, done.report.warnings)
}

/// [`both_warned`]'s body, on the ball's usual frame.
fn both(half: f64, za: f64, s: f64, left_first: bool) -> Brep {
    both_warned(half, za, s, left_first, (Vec3::Z, Vec3::X)).0
}

/// The warnings that a chamfer ran round, each with the point it names.
fn ran_round(w: &[Warning]) -> Vec<(Entity, [f64; 3])> {
    w.iter()
        .filter_map(|w| match w.kind {
            WarningKind::ChamferRanRound { at } => Some((w.entity, at.map(Mm::mm))),
            _ => None,
        })
        .collect()
}

/// How near edge `e`'s curve passes `p`: the nearest of 2049 samples, refined.
fn edge_near(b: &Brep, e: EdgeId, p: [f64; 3]) -> f64 {
    let p = Point3::new(p[0], p[1], p[2]);
    let edge = b.edge(e).unwrap();
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        return f64::INFINITY;
    };
    let gap = |t: f64| (curve.point(t) - p).length();
    let (lo, step) = (interval.min(), interval.length() / 2048.0);
    let best = (0..=2048)
        .map(|i| lo + step * f64::from(i))
        .min_by(|&a, &b| gap(a).total_cmp(&gap(b)))
        .unwrap();
    // refined within a step either side by golden section
    let (mut a, mut b) = ((best - step).max(lo), (best + step).min(interval.max()));
    for _ in 0..80 {
        let (c, d) = (b - 0.618 * (b - a), a + 0.618 * (b - a));
        if gap(c) <= gap(d) {
            b = d;
        } else {
            a = c;
        }
    }
    gap(best).min(gap(0.5 * (a + b)))
}

/// The report's groove (half 5, zA 6.15): below `s*` the bevels meet past the tips, the
/// long mitre (s 1.2 and 1.3, today's volumes, no warning); above it (s 1.5) each runs on
/// round the ball and closes on itself, warned at the far side. Through `s*` the volume is
/// continuous (zzME), the two rails just touching the bisector at the south pole there: a
/// tangency, so no warning at `s*` itself.
#[test]
fn the_report_groove_runs_on_round_the_ball_past_s_star() {
    // s* = R (asin(b / R) + half), b = zA sin(half): the size at which the rails touch the
    // bisector (zzME), 1.40892943861855 here
    let h = 5.0_f64.to_radians();
    let s_star = 10.0 * (fmath::asin(6.15 * fmath::sin(h) / 10.0) + h);
    assert!((s_star - 1.408_929_438_618_55).abs() < 1e-12, "{s_star}");
    for (s, want, wraps) in [
        (1.2, 4_137.605_635_731, false),
        (1.3, 4_129.415_239_005, false),
        (s_star - 1e-5, 4_119.315_027_921, false),
        (s_star, 4_119.314_039_036, false),
        (1.5, 4_109.790_782_095, true),
    ] {
        let (b, w) = both_warned(5.0, 6.15, s, false, (Vec3::Z, Vec3::X));
        let got = vol(&b);
        assert!((got - want).abs() <= TOL, "s {s}: {got} against {want}");
        assert_eq!(
            ran_round(&w).len(),
            if wraps { 2 } else { 0 },
            "s {s}: {w:?}"
        );
    }
}

/// Just past s* the bevels run round, their rails `d` either side of the bisector: a strip of
/// the two cones' material about `2 d` wide is left between the ball's two pieces, and the
/// ball's far point (0, 0, -10) is cut away. It builds on every frame of the ball, its
/// parametric pole in the strip ((0, 0, -10)), by the strip's end ((0, -10, 0)) or far
/// (oblique; PF6263: two pieces of one sphere by its pole read piece by piece of latitude):
/// Full clean with manifold contacts, at the closed form's volume, and both closings warned
/// at both sizes (D95, the zzME addendum, review 1221zzPP: the rails stand apart, `2 d`
/// across, however thin), each on its own rail's edge (a cone to ball edge) at its own
/// closure, opposite in `x`. Either pick order, Sample and Prove. The one exception is row
/// PF6219, `d` one zone (1e-5) with the pole in the strip: the Boolean keeps the pole with
/// both rails through it, and the cut is refused as broken there, never the unsound body.
///
/// The volumes are review 1221zzPP's direct integration (zzME's coordinates: the right
/// half's disc of radius `L(q)` up to `Q` and `sqrt(R^2 - (q - b)^2)` past it, each clipped at
/// `D = (b - q) cot a` (area `r^2 acos(D / r) - D sqrt(r^2 - D^2)`), integrated in `q` over
/// `0..b + R` split at `Q` and `D = +-r`, doubled; Gauss-Legendre orders 32, 64 and 128
/// agree to the digits given). They stand 4e-8 mm3 above this file's other closed-form
/// figures at the neighbouring sizes, inside `TOL`.
#[test]
fn just_past_s_star_the_report_groove_runs_round() {
    let h = 5.0_f64.to_radians();
    let s_star = 10.0 * (fmath::asin(6.15 * fmath::sin(h) / 10.0) + h);
    let oblique = (Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, -1.0, 0.0));
    let pole = |z: Vec3| Point3::ORIGIN - z * 10.0;
    for (d, want, wraps) in [(1e-5, 4_119.313_050_178, 2), (2e-5, 4_119.312_061_268, 2)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new().with_proofs(proofs);
            for left_first in [false, true] {
                for ball in [(Vec3::Z, Vec3::X), (Vec3::Y, Vec3::Z), oblique] {
                    let what = format!("{d} {proofs:?} {left_first} {ball:?}");
                    let (body, _) = grooved_on(5.0, 6.15, ball.0, ball.1);
                    let (a, b) = rims(&body, left_first);
                    let got = chamfer_under(&settings, &body, [a, b].concat(), s_star + d);
                    // PF6219 at one zone on the frame whose pole is in the strip (pole-sphere-2)
                    let pinch = d < 1.5e-5 && ball.0 == Vec3::Z;
                    if !pinch {
                        let done = got.unwrap_or_else(|e| panic!("{what}: {e:?}")).done;
                        sound(&done.body, &what);
                        let v = vol(&done.body);
                        assert!((v - want).abs() <= TOL, "{what}: {v} against {want}");
                        let mut w = ran_round(&done.report.warnings);
                        assert_eq!(w.len(), wraps, "{what}: {w:?}");
                        w.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]));
                        let edges: Vec<EdgeId> = w
                            .iter()
                            .map(|(entity, _)| match entity {
                                Entity::Edge(e) => *e,
                                _ => panic!("{what}: not on an edge: {entity:?}"),
                            })
                            .collect();
                        assert_ne!(edges[0], edges[1], "{what}: one edge for both");
                        for (i, (&e, &(_, at))) in edges.iter().zip(&w).enumerate() {
                            // its own closure, `d` off the bisector on its own side (the left
                            // one first), at the far side
                            let side = if i == 0 { -1.0 } else { 1.0 };
                            assert!(
                                (at[0] - side * d).abs() <= 1e-9
                                    && at[1].abs() <= 1e-9
                                    && at[2] <= -9.999_99,
                                "{what}: {at:?}"
                            );
                            // on its own rail: a cone to ball edge through that closure, and
                            // passing no nearer the other closure than the rails' separation
                            let faces: Vec<_> = done
                                .body
                                .edge(e)
                                .unwrap()
                                .fins()
                                .map(|f| done.body.face(f.face).unwrap().surface().clone())
                                .collect();
                            assert!(
                                faces.iter().any(|f| matches!(f, Surface::Cone(_)))
                                    && faces.iter().any(|f| matches!(f, Surface::Sphere(_))),
                                "{what}: not a rail"
                            );
                            let own = edge_near(&done.body, e, at);
                            assert!(own <= 1e-7, "{what}: the rail passes {own} from {at:?}");
                            let other = edge_near(&done.body, e, w[1 - i].1);
                            assert!(other >= d, "{what}: the rail passes {other} from the other");
                        }
                        continue;
                    }
                    let Err(InsertError::GrooveTip { cause, .. }) = got else {
                        panic!(
                            "{what}: not refused: {:?}",
                            got.map(|m| m.done.report.warnings)
                        );
                    };
                    match cause {
                        GrooveTipError::Broken { at } => {
                            assert!((at - pole(ball.0)).length() <= 1e-9, "{what}: {at:?}");
                        }
                        _ => panic!("{what}: {cause:?}"),
                    }
                }
            }
        }
    }
}

/// The warning at s 1.5 names each rim's closing rail and the point it closes at,
/// (+-0.091069, 0, -9.999585) (zzME), whichever rim is picked first and wherever the ball's
/// parameter seam lies.
#[test]
fn a_bevel_run_round_is_warned_where_its_rail_closes() {
    for (left_first, ball) in [
        (false, (Vec3::Z, Vec3::X)),
        (true, (Vec3::Z, Vec3::X)),
        (false, (Vec3::Y, Vec3::Z)),
        (true, (Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, -1.0, 0.0))),
    ] {
        let (b, w) = both_warned(5.0, 6.15, 1.5, left_first, ball);
        let mut got = ran_round(&w);
        got.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]));
        assert_eq!(got.len(), 2, "{w:?}");
        for ((entity, at), x) in got.into_iter().zip([-0.091_069, 0.091_069]) {
            let want = [x, 0.0, -9.999_585];
            assert!(
                at.iter().zip(want).all(|(a, w)| (a - w).abs() <= 1e-6),
                "{at:?} against {want:?}"
            );
            let Entity::Edge(e) = entity else {
                panic!("not on an edge: {entity:?}");
            };
            let d = edge_near(&b, e, at);
            assert!(d <= 1e-4, "the rail passes {d} from {at:?}");
        }
        // behind, the two cones trim each other on the bisector: their crease runs down
        // `x = 0` to (0, 0, -9.893276) (zzME)
        let crease = b
            .edges()
            .filter(|e| {
                let f: Vec<_> = e.fins().map(|f| f.face).collect();
                f.len() == 2
                    && f[0] != f[1]
                    && f.iter()
                        .all(|&f| matches!(b.face(f).unwrap().surface(), Surface::Cone(_)))
            })
            .map(|e| edge_near(&b, e.id(), [0.0, 0.0, -9.893_276]))
            .fold(f64::INFINITY, f64::min);
        assert!(crease <= 1e-5, "no crease to the rear: {crease}");
    }
}

/// The long mitre is today's wherever the bevels meet (zzMB's A by its section integral):
/// the grooves of half 10, 20, 30 and 45, none warned.
#[test]
fn where_the_bevels_meet_the_long_mitre_is_unchanged() {
    for (half, za, s, want) in [
        (45.0, 8.0, 0.3, 4_162.750_418_861),
        (30.0, 8.0, 1.0, 4_160.649_318_701),
        (10.0, 8.0, 0.3, 4_182.861_817_335),
        (20.0, 7.0, 0.3, 4_161.462_411_030),
        (20.0, 7.0, 1.0, 4_145.513_904_740),
        (20.0, 7.0, 1.2, 4_137.369_374_189),
    ] {
        let (b, w) = both_warned(half, za, s, false, (Vec3::Z, Vec3::X));
        let got = vol(&b);
        assert!(
            (got - want).abs() <= TOL,
            "half {half} zA {za} s {s}: {got} against {want}"
        );
        assert!(ran_round(&w).is_empty(), "half {half} zA {za} s {s}: {w:?}");
    }
}

/// The picks' order does not matter: the left rim asked first builds the same body.
#[test]
fn the_rims_picked_in_either_order_build_one_body() {
    let a = vol(&both(5.0, 6.15, 1.5, false));
    let b = vol(&both(5.0, 6.15, 1.5, true));
    assert!((a - b).abs() <= TOL, "{a} against {b}");
}

/// One rim chamfered is not a closing groove's two: the other wall keeps its rim whole, and
/// nothing past the bisector is cut on its side.
#[test]
fn one_rim_chamfered_keeps_the_opposite_wall() {
    let (body, _) = grooved(45.0, 8.0);
    let (right, left) = rims(&body, false);
    let b = chamfer(&body, right, 0.3).unwrap().done.body;
    let (_, left_after) = rims(&b, false);
    assert!(left_after.len() >= left.len(), "{left_after:?}");
    let v = vol(&b);
    assert!(v > 4_162.750_418_861 && v < 4_163.769_340_424_968, "{v}");
}

/// A chamfer of both rims run as one budget: the construction's steps share one allowance,
/// so a limit one unit short of their total stops it, though each step alone is well inside
/// it (the cut has eight steps, the union and the subtraction among them).
#[test]
fn the_cut_runs_on_one_allowance() {
    let (body, _) = grooved(5.0, 6.15);
    let (a, b) = rims(&body, false);
    let asks = [BlendAsk {
        edges: [a, b].concat(),
        size: Size::Chamfer(Chamfer::Equal(mm(1.5))),
        section: Section::Chord,
    }];
    let work = with(|cx| blend(&body, &asks, cx)).unwrap().done.report.work;
    assert!(work > 8, "{work}");
    let short = with_settings(&Settings::new().with_budget(work - 1), |cx| {
        blend(&body, &asks, cx)
    });
    assert!(
        matches!(short, Err(InsertError::Exhausted(_))),
        "{work}: {:?}",
        short.map(|m| m.done.report.work)
    );
    let enough = with_settings(&Settings::new().with_budget(work), |cx| {
        blend(&body, &asks, cx)
    });
    assert_eq!(enough.unwrap().done.report.work, work);
    // a caller metering the route sees its work once: the Booleans' (which meter their own
    // budgets) noted in the scratch as well, the outer allowance down by `work` exactly
    let outer = with(|cx| {
        let mut budget = Budget::new(10 * work);
        let made = cx.metered(&mut budget, |cx| blend(&body, &asks, cx));
        assert_eq!(made.unwrap().done.report.work, work);
        budget.remaining()
    });
    assert_eq!(outer, 9 * work);
}

/// A groove or chamfer the cut does not take: not built by it (no run round warned, no
/// refusal of its own), whatever the blend makes of it.
fn not_the_cut(body: &Brep, s: f64) {
    let (a, b) = rims(body, false);
    assert!(!a.is_empty() && !b.is_empty());
    match chamfer(body, [a, b].concat(), s) {
        Ok(m) => assert!(ran_round(&m.done.report.warnings).is_empty()),
        Err(e) => assert!(!matches!(e, InsertError::GrooveTip { .. }), "{e:?}"),
    }
}

/// The groove's root moved off the ball's centre (to `x = 1`, `z = 7`, half 20, s 1): the
/// walls' bisector `x = 1` no longer holds the centre, the cones meet off it (zzNS: trimmed
/// there a planar strip 0.053 wide would stay), so the cut does not apply.
#[test]
fn a_groove_off_the_centre_is_not_trimmed_on_its_bisector() {
    let (body, _) = grooved_at(20.0, [1.0, 7.0], Vec3::Z, Vec3::X);
    not_the_cut(&body, 1.0);
}

/// An opening at the rear through where the bevels would close (the ball flattened at
/// `z = -9.5`): the part is no longer an isolated grooved ball, a bevel run round would meet
/// the opening, so the cut does not apply.
#[test]
fn a_rear_opening_keeps_the_cut_from_running_round() {
    let (body, _) = grooved(5.0, 6.15);
    let flat = block([-20.0, -15.0, -49.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let body = op(&body, &flat, BooleanOp::Subtract);
    not_the_cut(&body, 1.5);
}
