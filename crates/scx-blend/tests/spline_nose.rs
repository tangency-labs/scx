// Written for solidcorex. Apache-2.0.
//! PF6136: a round that ends where a curved nose meets a wall along a line ends on the nose's
//! tangent plane along that line, whatever the nose is written as (t2 1220zzLY B).
//!
//! **The body.** A block `x` 0..100, `y` 10..40, `z` 0..40 whose front `y = 10` below `z = 20`
//! is a nose from `(y, z) = (10, 20)` round to `(10, 0)`, so the face `y = 10` above `z = 20`
//! is a notch wall meeting the nose along the line `y = 10, z = 20` (the junction). The nose
//! is a natural cubic spline through points of the half-round of radius 10 about `(10, 10)`
//! (the points a fit within 1e-4 mm keeps: the lab case `cylinder_out_of_nowhere` with its
//! nose drawn as a fitted spline), or an arc tilted `θ` at the junction. The round `r2` is of
//! the vertical edge between the end cap `x = 100` and the wall, which ends at the junction.
//!
//! **Truth.** Behind the wall (`u = y - 10 > 0`) no face of the body lies below the round, so
//! its end is the nose's tangent plane along the junction: height `20 + u tan θ`, `θ` the
//! nose's slope there (the across edge's tangent at the vertex). The round takes the
//! quarter-round corner `k r2²` (`k = 1 - π/4`) from `z = 20` to 40, less the wedge between
//! that plane and `z = 20` over the corner's footprint. The footprint's first moment in `u`
//! is `∫₀ʳ u (r - √(2ru - u²)) du = (5/6 - π/4) r³` (t2 1220zzLY B), so the round removes
//! `20 k r2² - (5/6 - π/4) r2³ tan θ` from the unrounded body. At `θ = 0` that is the flat
//! ledge of row PF6133 (zzLT). The spline's `θ` is its own (2.53e-3 rad here: a position fit
//! fixes no derivative), so its volume is within the fit's area bound of the analytic ledge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, GeomError, InsertError, RollWhy, Size,
    SurfaceExtension, Voids, blend_with,
};
use scx_bodyq::{PointClass, classify_point, faces_at};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, RegionId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `1 - π/4`: a quarter-round corner's section over the radius squared.
const K: f64 = 1.0 - PI / 4.0;

/// `5/6 - π/4`: the corner's footprint's first moment from the wall over the radius cubed.
const MOMENT: f64 = 5.0 / 6.0 - PI / 4.0;

/// The angles (degrees about `(y, z) = (10, 10)`) of the points a fit within 1e-4 mm keeps
/// of the half-round, from its top `(10, 20)` to `180°`; the lower half mirrors them.
const KEPT: [f64; 18] = [
    90.0, 90.5, 91.0, 92.25, 93.5, 95.5, 98.75, 104.0, 106.75, 111.25, 120.5, 127.0, 134.75, 138.0,
    147.75, 157.75, 169.25, 180.0,
];

fn nose_points() -> Vec<Point2> {
    let up = KEPT.iter().copied();
    let down = KEPT.iter().rev().skip(1).map(|a| 360.0 - a);
    up.chain(down)
        .map(|a: f64| {
            let t = a.to_radians();
            Point2::new(10.0 + 10.0 * t.cos(), 10.0 + 10.0 * t.sin())
        })
        .collect()
}

/// The spline's pieces from the junction `(10, 20)` round to `(10, 0)`.
fn spline_pieces() -> Vec<[Point2; 4]> {
    fit_beziers(&nose_points(), Closure::Open).unwrap()
}

/// The nose's slope at the junction, `tan θ`, as the height the tangent line gains per unit
/// into the footprint (positive: the end rises behind the wall): the first piece's first leg.
fn spline_tan() -> f64 {
    let [a, c1, ..] = spline_pieces()[0];
    (c1.y - a.y) / (c1.x - a.x)
}

/// The nose a natural cubic spline through [`nose_points`]; `reversed` writes its pieces and
/// the outline the other way round (the same solid, every curve's parameter reversed).
fn spline_nosed(reversed: bool) -> Brep {
    let nose = spline_pieces()
        .into_iter()
        .map(|[a, c1, c2, b]| Segment::cubic(a, c1, c2, b))
        .collect();
    nosed(nose, reversed)
}

/// The nose an arc from `(10, 20)` to `(10, 0)` about `(10 + 10 tan θ, 10)`: tilted `θ`
/// (degrees) at the junction, `tan θ` its slope into the footprint.
fn arc_nosed(tilt: f64) -> Brep {
    let s = 10.0 * tilt.to_radians().tan();
    let arc = Segment::arc(
        Point2::new(10.0 + s, 10.0),
        Point2::new(10.0, 20.0),
        Point2::new(10.0, 0.0),
        Sense::Forward,
    );
    nosed(vec![arc], false)
}

fn nosed(nose: Vec<Segment>, reversed: bool) -> Brep {
    nosed_with(nose, reversed, vec![])
}

fn nosed_with(nose: Vec<Segment>, reversed: bool, holes: Vec<Vec<Segment>>) -> Brep {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let mut segs = vec![
        Segment::line(p(10.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 40.0)),
        Segment::line(p(40.0, 40.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(10.0, 20.0)),
    ];
    segs.extend(nose);
    if reversed {
        segs = segs.iter().rev().map(Segment::reversed).collect();
    }
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(segs, holes, cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(100.0)), cx)
            .unwrap()
            .body
    })
}

fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.min() + 0.5 * interval.length()) - p).length()
                }
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn end_round(b: &Brep, r2: f64) -> Result<Brep, InsertError> {
    end_round_in(Settings::new(), b, r2)
}

/// [`end_round`] of the body's exact NURBS twin, no face read as a plane or a cylinder.
fn twin_round(b: &Brep, r2: f64) -> Result<Brep, InsertError> {
    let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    end_round_in(twin_settings(), &twin, r2)
}

fn twin_settings() -> Settings {
    Settings::new().with_geometry_promotion_disabled(true)
}

fn end_round_in(settings: Settings, b: &Brep, r2: f64) -> Result<Brep, InsertError> {
    let e = edge_at(b, [100.0, 10.0, 30.0]);
    round_edge(settings, b, e, r2, SurfaceExtension::default())
}

fn round_edge(
    settings: Settings,
    b: &Brep,
    e: EdgeId,
    r2: f64,
    surface_extension: SurfaceExtension,
) -> Result<Brep, InsertError> {
    let opts = BlendOptions {
        surface_extension,
        ..BlendOptions::default()
    };
    round_with(settings, b, e, r2, &opts)
}

fn round_with(
    settings: Settings,
    b: &Brep,
    e: EdgeId,
    r2: f64,
    opts: &BlendOptions,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r2)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], opts, &mut cx).map(|m| m.done.body)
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

fn class(b: &Brep, p: Point3) -> PointClass {
    classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn inside(b: &Brep, p: [f64; 3]) -> bool {
    match class(b, Point3::new(p[0], p[1], p[2])) {
        PointClass::In(r) => r != RegionId::OUTSIDE,
        other => panic!("{p:?}: {other:?}"),
    }
}

/// The height of the solid's top over `(x, y)` below `z = 30`, by bisection on the point
/// classifier to 30 / 2^40 mm.
fn top_at(b: &Brep, x: f64, y: f64) -> f64 {
    let (mut lo, mut hi) = (5.0, 30.0);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        match class(b, Point3::new(x, y, mid)) {
            PointClass::In(r) if r != RegionId::OUTSIDE => lo = mid,
            PointClass::In(_) => hi = mid,
            _ => return mid,
        }
    }
    0.5 * (lo + hi)
}

/// The round's volume against the unrounded body: `20 k r²` less the tangent plane's wedge.
fn removed(r2: f64, tan: f64) -> f64 {
    20.0 * K * r2 * r2 - MOMENT * r2.powi(3) * tan
}

/// Asserts the round `r2` of `b`, whose nose has slope `tan` at the junction: a clean solid
/// at `Scope::Full`, its volume the tangent-plane end's, its end at the tangent plane's
/// height over the footprint, and a plane face through the junction's end tangent to the nose.
fn assert_tangent_end(b: &Brep, r2: f64, tan: f64, what: &str) {
    let out = end_round(b, r2).unwrap_or_else(|e| panic!("{what} r2 {r2}: {e}"));
    assert_ends_on(b, &out, r2, tan, what);
}

fn assert_ends_on(b: &Brep, out: &Brep, r2: f64, tan: f64, what: &str) {
    let base = vol(b);
    let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what} r2 {r2}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what} r2 {r2}");
    let want = base - removed(r2, tan);
    let v = vol(out);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what} r2 {r2}: volume {v:.9} against {want:.9} ({:+.3e})",
        v - want
    );
    // the end's height a little in from the end cap, across the footprint
    for f in [0.25, 0.5, 0.75] {
        let u = f * r2;
        let z = top_at(out, 99.999, 10.0 + u);
        let want = 20.0 + u * tan;
        assert!(
            // the classifier answers on within the resolution (5e-6) of the boundary: the
            // plane itself is checked to 1e-9 below
            (z - want).abs() <= 2e-5,
            "{what} r2 {r2}: height {z:.9} at u {u}, want {want:.9}"
        );
    }
    // the cap: a plane through the junction's end, tangent to the nose there
    let n = Vec3::new(0.0, -tan, 1.0);
    let n = n * (1.0 / n.length());
    let v0 = Point3::new(100.0, 10.0, 20.0);
    let cap = out.faces().any(|f| match f.surface() {
        Surface::Plane(p) => {
            let m = p.frame().z().as_vec();
            m.cross(n).length() <= 1e-9 && (v0 - p.frame().origin()).dot(m).abs() <= 1e-9
        }
        _ => false,
    });
    assert!(
        cap,
        "{what} r2 {r2}: no cap tangent to the nose at the junction"
    );
}

#[test]
fn the_spline_nose_ends_on_its_tangent_plane() {
    let tan = spline_tan();
    // the measured tilt of the fit's end (no allowance: the plane is the nose's own)
    assert!((tan - 2.530e-3).abs() <= 1e-6, "tan {tan:.6e}");
    let b = spline_nosed(false);
    let failed: Vec<f64> = [3.0, 9.0, 12.0, 20.0]
        .into_iter()
        .filter(|&r2| {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                assert_tangent_end(&b, r2, tan, "spline");
            }))
            .is_err()
        })
        .collect();
    assert!(failed.is_empty(), "r2 failed: {failed:?}");
}

#[test]
fn the_spline_nose_is_within_its_fit_of_the_analytic_ledge() {
    // the fit keeps the nose within 1e-4 mm of the half-round: the section's area within
    // its length times that, the volume within 100 times it; the tangent plane's wedge is
    // the rest
    let fit = 100.0 * PI * 10.0 * 1e-4;
    let b = spline_nosed(false);
    for r2 in [3.0, 9.0] {
        let out = end_round(&b, r2).unwrap();
        let ledge = 140_000.0 - 200.0 * K * 100.0 - 20.0 * K * r2 * r2;
        let wedge = MOMENT * r2.powi(3) * spline_tan();
        let v = vol(&out);
        assert!(
            (v - ledge).abs() <= fit + wedge,
            "r2 {r2}: {v:.9} against the ledge {ledge:.9}"
        );
    }
    // t2 zzLT's local check, at r2 9: the end at the plane, not the cylinder's dip
    let out = end_round(&b, 9.0).unwrap();
    assert!(inside(&out, [99.0, 14.0, 19.5]));
    assert!(!inside(&out, [99.0, 14.0, 20.5]));
}

#[test]
fn the_spline_nose_written_backwards_ends_the_same() {
    let tan = spline_tan();
    assert_tangent_end(&spline_nosed(true), 9.0, tan, "spline reversed");
}

#[test]
fn a_tilted_nose_ends_on_its_tangent_plane_at_every_tilt() {
    // zero (the ledge), the spline's measured tilt both ways, either side of 0.5°, and
    // a deliberate draft both ways: one law, no threshold
    let failed: Vec<f64> = [0.0_f64, 0.145, -0.145, 0.4, 0.6, -0.6, 5.0, -5.0]
        .into_iter()
        .filter(|&tilt| {
            let tan = tilt.to_radians().tan();
            std::panic::catch_unwind(|| {
                assert_tangent_end(&arc_nosed(tilt), 9.0, tan, &format!("arc tilted {tilt}°"));
            })
            .is_err()
        })
        .collect();
    assert!(failed.is_empty(), "tilts failed: {failed:?}");
}

/// `∫ (r - √(2ru - u²)) f(u) du` over `a..b`: `f` over the round's corner, `u` its depth
/// behind the wall, by Simpson in the round's angle (its integrand is smooth there).
fn over_corner(r: f64, a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let at = |u: f64| (1.0 - u / r).clamp(-1.0, 1.0).acos();
    let (t0, t1) = (at(a), at(b));
    let n = 4000;
    let h = (t1 - t0) / f64::from(n);
    let g = |t: f64| r * (1.0 - t.sin()) * f(r * (1.0 - t.cos())) * r * t.sin();
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * g(t0 + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

fn clean(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full))
        .unwrap()
        .is_clean()
}

/// What differs in `out`, the round of `b` that should take `want`: nothing, or a line.
fn against(b: &Brep, out: Result<Brep, InsertError>, want: f64) -> Option<String> {
    match out {
        Err(e) => Some(format!("{e}, not {want:.6}")),
        Ok(out) => {
            let (took, clean) = (vol(b) - vol(&out), clean(&out));
            (!clean || (took - want).abs() > 1e-6 * want)
                .then(|| format!("took {took:.6}, not {want:.6}, clean {clean}"))
        }
    }
}

/// The arc nose tilted up to 10 degrees either way under rounds of 5 to 20, the block's own
/// faces and its exact nets: each takes the tangent plane's closed form and checks clean.
#[test]
fn a_tilted_nose_takes_every_round_on_faces_and_on_nets() {
    let mut off = Vec::new();
    for tilt in [-10.0_f64, -5.0, -1.0, 0.0, 1.0, 2.5, 5.0, 7.5, 10.0] {
        let (b, tan) = (arc_nosed(tilt), tilt.to_radians().tan());
        for r in [5.0, 9.0, 12.0, 20.0] {
            let want = removed(r, tan);
            for (what, out) in [("faces", end_round(&b, r)), ("nets", twin_round(&b, r))] {
                off.extend(against(&b, out, want).map(|m| format!("{tilt} r {r} {what}: {m}")));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A slot along the block behind the wall, `y` 12..16, `z` 18..22, crosses the tangent plane
/// `z = 20` inside the round's footprint. The round takes its corner above the plane from what
/// the slot left, and the slot runs on through the round and its end.
#[test]
fn a_slot_through_the_end_stays() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let mut off = Vec::new();
    let arc = Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward);
    let nose = spline_pieces()
        .into_iter()
        .map(|[a, c1, c2, b]| Segment::cubic(a, c1, c2, b))
        .collect();
    for (what, nose, tan) in [("arc", vec![arc], 0.0), ("spline", nose, spline_tan())] {
        let slot = vec![
            Segment::line(p(12.0, 18.0), p(16.0, 18.0)),
            Segment::line(p(16.0, 18.0), p(16.0, 22.0)),
            Segment::line(p(16.0, 22.0), p(12.0, 22.0)),
            Segment::line(p(12.0, 22.0), p(12.0, 18.0)),
        ];
        let b = nosed_with(nose, false, vec![slot]);
        // the slot's part of the corner, from the plane up to its roof, was gone already
        for r in [1.5_f64, 3.0, 9.0] {
            let gone = over_corner(r, r.min(2.0), r.min(6.0), |u| 2.0 - u * tan);
            let want = removed(r, tan) - gone;
            off.extend(against(&b, end_round(&b, r), want).map(|m| format!("{what} r {r}: {m}")));
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// `b` less the box from `lo` to `hi`.
fn less_box(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    with_cx(|cx| {
        let at = Point3::new(lo[0], lo[1], lo[2]);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
        let hole = scx_make::block(&frame, size, cx).unwrap().body;
        let out = boolean(b, &hole, BooleanOp::Subtract, cx).unwrap().body;
        assert!(vol(&out) < vol(b) && clean(&out));
        out
    })
}

/// A sealed hollow the round's end opens, across the ledge's plane, and one inside the corner it
/// takes away: opened into the round, which takes its integral less what the hollow had of it,
/// or with cavities kept refused as breaking through, whatever the end's own cut may open.
#[test]
fn a_sealed_hollow_in_the_corner_is_opened_or_refused() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let arc = Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward);
    let b = nosed(vec![arc], false);
    // from 1 behind the wall to where the round is 1 deep, over the 2 above the ledge
    let far = 9.0 - 17.0_f64.sqrt();
    let across = 2.0 * (over_corner(9.0, 1.0, far, |_| 1.0) - (far - 1.0));
    for (what, lo, hi, had) in [
        (
            "across the end",
            [93.0, 11.0, 18.0],
            [99.0, 16.0, 22.0],
            across,
        ),
        ("in the corner", [98.5, 10.5, 25.0], [99.5, 11.5, 27.0], 2.0),
        (
            "in the corner at its end",
            [98.5, 10.5, 19.0],
            [99.5, 11.5, 21.0],
            1.0,
        ),
    ] {
        let hollow = less_box(&b, lo, hi);
        let want = removed(9.0, 0.0) - had;
        assert_eq!(
            against(&hollow, end_round(&hollow, 9.0), want),
            None,
            "{what}"
        );
        let kept = BlendOptions {
            voids: Voids::Keep,
            ..BlendOptions::default()
        };
        let e = edge_at(&hollow, [100.0, 10.0, 30.0]);
        let out = round_with(Settings::new(), &hollow, e, 9.0, &kept);
        assert!(
            matches!(out, Err(InsertError::BreaksThrough(_))),
            "{what}: {:?}",
            out.map(|o| vol(&hollow) - vol(&o))
        );
    }
}

/// The rounds `asks` (edge and radius) of `b`, one ask each, in that order, cavities kept.
fn rounds(b: &Brep, asks: &[(EdgeId, f64)]) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let opts = BlendOptions {
        voids: Voids::Keep,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &asks, &opts, cx)).map(|m| m.done.body)
}

/// The slot the round's end on the nose passes, beside the round of the block's back edge. That
/// round reaches a sealed hollow, kept: refused as it is alone, in either order. Over a pocket open at
/// the top the two are what they take, less what the pocket had.
#[test]
fn a_slot_at_one_end_lets_no_other_round_open_a_hollow() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let arc = Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward);
    let slot = vec![
        Segment::line(p(12.0, 18.0), p(16.0, 18.0)),
        Segment::line(p(16.0, 18.0), p(16.0, 22.0)),
        Segment::line(p(16.0, 22.0), p(12.0, 22.0)),
        Segment::line(p(12.0, 22.0), p(12.0, 18.0)),
    ];
    let whole = nosed_with(vec![arc], false, vec![slot]);
    let asks = |b: &Brep| {
        let near = (edge_at(b, [100.0, 10.0, 30.0]), 3.0);
        let far = (edge_at(b, [100.0, 40.0, 20.0]), 9.0);
        [[near, far], [far, near]]
    };
    let b = less_box(&whole, [93.0, 33.0, 10.0], [98.0, 38.0, 20.0]);
    for pair in asks(&b) {
        for asked in [&pair[..], &pair[..1], &pair[1..]] {
            let out = rounds(&b, asked);
            if asked.iter().any(|(_, r)| *r > 3.0) {
                assert!(
                    matches!(out, Err(InsertError::BreaksThrough(_))),
                    "{asked:?}: {:?}",
                    out.map(|o| vol(&o))
                );
            } else {
                assert!(clean(&out.unwrap()));
            }
        }
    }
    let b = less_box(&whole, [93.0, 33.0, 30.0], [98.0, 38.0, 40.0]);
    let near = removed(3.0, 0.0) - over_corner(3.0, 2.0, 3.0, |_| 2.0);
    let part = |u: f64| 0.5 * (u * (81.0 - u * u).sqrt() + 81.0 * (u / 9.0).asin());
    // the pocket's corner past the arc about (91, 31), over its 10 of height
    let from = 32.0_f64.sqrt();
    let had = 10.0 * (7.0 * (7.0 - from) - (part(7.0) - part(from)));
    let want = near + 40.0 * (1.0 - PI / 4.0) * 81.0 - had;
    for pair in asks(&b) {
        assert_eq!(against(&b, rounds(&b, &pair), want), None);
    }
}

/// A slot along the block through the ledge, its roof sloping, however far up the round it runs:
/// one opening, cut with the end. The round takes its corner less what the slot had.
#[test]
fn a_long_slot_through_the_end_stays() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let arc = Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward);
    let mut off = Vec::new();
    for [za, zb] in [[25.0, 39.0], [39.0, 25.0], [39.9, 39.5]] {
        let slot = vec![
            Segment::line(p(12.0, 18.0), p(16.0, 18.0)),
            Segment::line(p(16.0, 18.0), p(16.0, zb)),
            Segment::line(p(16.0, zb), p(12.0, za)),
            Segment::line(p(12.0, za), p(12.0, 18.0)),
        ];
        let b = nosed_with(vec![arc], false, vec![slot]);
        let roof = |u: f64| za + (zb - za) * (u - 2.0) / 4.0 - 20.0;
        let want = removed(9.0, 0.0) - over_corner(9.0, 2.0, 6.0, roof);
        off.extend(against(&b, end_round(&b, 9.0), want).map(|m| format!("{za} {zb}: {m}")));
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The block's top sloping down behind the wall, `z = 50 - y`, so the round's far end is cut at a
/// slant: a slot whose roof stops 0.5 under it, and one open through it. Both are the corner less
/// what the slot had.
#[test]
fn a_slot_under_or_through_a_slanted_far_end_stays() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let arc = || Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward);
    let lines = |at: &[[f64; 2]]| -> Vec<Segment> {
        at.windows(2)
            .map(|w| Segment::line(p(w[0][0], w[0][1]), p(w[1][0], w[1][1])))
            .collect()
    };
    let mut outline = lines(&[
        [10.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [10.0, 40.0],
        [10.0, 20.0],
    ]);
    outline.push(arc());
    let slot = lines(&[
        [12.0, 18.0],
        [16.0, 18.0],
        [16.0, 33.5],
        [12.0, 37.5],
        [12.0, 18.0],
    ]);
    let b = along_in(outline, vec![slot], &x_frame());
    let want = over_corner(9.0, 0.0, 9.0, |u| 20.0 - u) - over_corner(9.0, 2.0, 6.0, |u| 19.5 - u);
    assert_eq!(against(&b, end_round(&b, 9.0), want), None);

    let mut outline = lines(&[
        [10.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [16.0, 34.0],
        [16.0, 18.0],
        [12.0, 18.0],
        [12.0, 38.0],
        [10.0, 40.0],
        [10.0, 20.0],
    ]);
    outline.push(arc());
    let b = along_x(outline);
    let down = |u: f64| 20.0 - u;
    let want = over_corner(9.0, 0.0, 9.0, down) - over_corner(9.0, 2.0, 6.0, down);
    assert_eq!(against(&b, end_round(&b, 9.0), want), None);
}

/// The slot the ledge goes through, and a pocket from the back whose corner touches the slot's
/// roof at one point, on the round. The two rims share that vertex alone, so the pocket is not
/// part of the ledge's opening: refused, as it is a millimetre further up.
#[test]
fn an_opening_that_touches_the_ledge_s_at_a_point_is_another() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let arc = Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward);
    let slot = vec![
        Segment::line(p(12.0, 18.0), p(16.0, 18.0)),
        Segment::line(p(16.0, 18.0), p(16.0, 22.0)),
        Segment::line(p(16.0, 22.0), p(12.0, 22.0)),
        Segment::line(p(12.0, 22.0), p(12.0, 18.0)),
    ];
    let b = nosed_with(vec![arc], false, vec![slot]);
    // on the round of 9 about (91, 19), 4 behind the wall
    let x = 91.0 + 56.0_f64.sqrt();
    for up in [0.0, 1.0] {
        let b = with_cx(|cx| {
            // a cube of side 1.5 standing on its corner
            let (z, x_axis) = (Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, -1.0, 0.0));
            let turn = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x_axis).unwrap();
            let [a, b1] = [turn.x().as_vec(), turn.y().as_vec()];
            let z = turn.z().as_vec();
            // the cube's edges in the frame that stands its diagonal up
            let up_right = |v: Vec3| Vec3::new(v.dot(a), v.dot(b1), v.dot(z));
            let tip = Point3::new(x, 14.0, 22.0 + up);
            let cube = Frame::new(
                tip,
                up_right(Vec3::new(0.0, 0.0, 1.0)),
                up_right(Vec3::new(1.0, 0.0, 0.0)),
            )
            .unwrap();
            let cube = scx_make::block(&cube, [mm(1.5); 3], cx).unwrap().body;
            boolean(&b, &cube, BooleanOp::Subtract, cx).unwrap().body
        });
        let b = less_box(&b, [x - 0.3, 14.0, 23.0 + up], [x + 0.3, 41.0, 23.6 + up]);
        let out = end_round(&b, 9.0);
        assert!(
            matches!(
                out,
                Err(InsertError::Unrolled {
                    why: RollWhy::Blocked { .. },
                    ..
                })
            ),
            "{up}: {:?}",
            out.map(|o| vol(&b) - vol(&o))
        );
    }
}

/// The nose a spline through points of an ellipse (half axes 8 and `√(100 / 0.609375)` about
/// `(15, 10)`), steep at the wall: the round ends on the spline's own tangent there, and past
/// 15.6 behind the wall that plane has climbed out through the block's top.
#[test]
fn a_spline_oval_ends_on_its_own_tangent() {
    let tall = f64::sqrt(100.0 / 0.609_375);
    let from = f64::atan2(10.0 / tall, -5.0 / 8.0);
    let mut points: Vec<Point2> = (0..=48)
        .map(|i| {
            let part = (1.0 - (PI * f64::from(i) / 48.0).cos()) / 2.0;
            let t = from + (2.0 * PI - 2.0 * from) * part;
            Point2::new(15.0 + 8.0 * t.cos(), 10.0 + tall * t.sin())
        })
        .collect();
    points[0] = Point2::new(10.0, 20.0);
    points[48] = Point2::new(10.0, 0.0);
    let pieces = fit_beziers(&points, Closure::Open).unwrap();
    let [a, c1, ..] = pieces[0];
    let tan = (c1.y - a.y) / (c1.x - a.x);
    let nose = pieces
        .into_iter()
        .map(|[a, c1, c2, b]| Segment::cubic(a, c1, c2, b))
        .collect();
    let b = nosed(nose, false);
    let mut off = Vec::new();
    for r in [3.0_f64, 9.0, 15.5, 15.6, 17.0, 19.5, 24.0] {
        let want = over_corner(r, 0.0, r.min(20.0 / tan), |u| 20.0 - u * tan);
        off.extend(against(&b, end_round(&b, r), want).map(|m| format!("r {r}: {m}")));
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The `(y, z)` profile `segs` swept along `x` from 0 to 100.
fn along_x(segs: Vec<Segment>) -> Brep {
    along_in(segs, vec![], &x_frame())
}

fn along_in(segs: Vec<Segment>, holes: Vec<Vec<Segment>>, frame: &Frame) -> Brep {
    with_cx(|cx| {
        let region = Region::new(segs, holes, cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, frame, Span::new(mm(0.0), mm(100.0)), cx)
            .unwrap()
            .body
    })
}

fn x_frame() -> Frame {
    let x = Vec3::new(1.0, 0.0, 0.0);
    Frame::new(Point3::new(0.0, 0.0, 0.0), x, Vec3::new(0.0, 1.0, 0.0)).unwrap()
}

/// A block from `y = wall` to `y = back`, its top at `z = 40`, standing on a log of radius
/// `big` along `x` (axis `y = z = 0`) that ends flush with it.
fn on_log(big: f64, wall: f64, back: f64) -> Brep {
    along_x(log_profile(big, wall, back))
}

fn log_profile(big: f64, wall: f64, back: f64) -> Vec<Segment> {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let foot = |y: f64| p(y, (big * big - y * y).sqrt());
    vec![
        Segment::arc(p(0.0, 0.0), foot(wall), foot(back), Sense::Forward),
        Segment::line(foot(back), p(back, 40.0)),
        Segment::line(p(back, 40.0), p(wall, 40.0)),
        Segment::line(p(wall, 40.0), foot(wall)),
    ]
}

/// Each choice's own end behind the wall: the tangent line at the wall, or the log's circle.
#[test]
fn a_block_on_a_log_ends_as_picked() {
    let mut off = Vec::new();
    for (big, wall, back) in [(20.0, -10.0, 15.0), (20.0, 5.0, 19.0), (10.0, -8.0, 9.0)] {
        let b = on_log(big, wall, back);
        let z0 = f64::sqrt(big * big - wall * wall);
        let e = edge_at(&b, [100.0, wall, 0.5 * (z0 + 40.0)]);
        for r in [3.0, 5.0, 8.0, 9.0, 12.0, 15.0, 16.0] {
            if r >= back - wall {
                continue;
            }
            for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
                let end = |u: f64| match law {
                    SurfaceExtension::Follow => (big * big - (wall + u).powi(2)).sqrt(),
                    _ => z0 - u * wall / z0,
                };
                let want = over_corner(r, 0.0, r, |u| 40.0 - end(u));
                let out = round_edge(Settings::new(), &b, e, r, law);
                // Follow has no closed form for a wide round's cut by the log yet (row PF7203):
                // refused by name there, never the other end
                let small = match (big > 15.0, wall < 0.0) {
                    (true, true) => r <= 12.0,
                    (true, false) => r <= 8.0,
                    (false, _) => r <= 5.0,
                };
                if law == SurfaceExtension::Follow
                    && !small
                    && let Err(e) = &out
                {
                    assert_eq!(
                        e.kind(),
                        ErrorKind::Unsupported,
                        "log {big} wall {wall} r {r}: {e}"
                    );
                    continue;
                }
                off.extend(
                    against(&b, out, want)
                        .map(|m| format!("log {big} wall {wall} r {r} {law:?}: {m}")),
                );
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The same block, sides at `y = ±10` down to `z = 0`, and a whole log sticking out past its
/// end by `ext`: the log is there on both sides of the rounded edge's end, so the round lands
/// on it under either choice.
#[test]
fn a_log_that_sticks_out_is_the_end_under_either_choice() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let mut off = Vec::new();
    for ext in [0.01, 25.0] {
        let block = along_x(vec![
            Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
            Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
            Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
        ]);
        let b = with_cx(|cx| {
            let log = scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0 + ext), cx).unwrap();
            boolean(&block, &log.body, BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let e = edge_at(&b, [100.0, -10.0, 0.5 * (300.0_f64.sqrt() + 40.0)]);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let twin_e = edge_at(&twin, [100.0, -10.0, 0.5 * (300.0_f64.sqrt() + 40.0)]);
        // the last figure of each is what solidcore removes too
        for (r, pin) in [(3.0, 43.1107), (9.0, 378.1610), (16.0, 1171.1889)] {
            let want = over_corner(r, 0.0, r, |u| 40.0 - (400.0 - (u - 10.0).powi(2)).sqrt());
            assert!((want - pin).abs() < 1e-4, "{want} {pin}");
            for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
                let out = round_edge(Settings::new(), &b, e, r, law);
                off.extend(against(&b, out, want).map(|m| format!("ext {ext} r {r} {law:?}: {m}")));
                let out = round_edge(twin_settings(), &twin, twin_e, r, law);
                off.extend(
                    against(&twin, out, want)
                        .map(|m| format!("twin, ext {ext} r {r} {law:?}: {m}")),
                );
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The nose carried on: `z = 10 + √(R² - (y - c)²)` behind the wall, on noses the default ends
/// flat, level ones included. Past the nose's far side there is no surface to follow.
#[test]
fn a_nose_is_followed_where_it_is_picked() {
    let mut off = Vec::new();
    for tilt in [0.0_f64, 5.0, -5.0] {
        let s = 10.0 * tilt.to_radians().tan();
        let big = 10.0_f64.hypot(s);
        let b = arc_nosed(tilt);
        let e = edge_at(&b, [100.0, 10.0, 30.0]);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let te = edge_at(&twin, [100.0, 10.0, 30.0]);
        for r in [3.0, 9.0] {
            let want = over_corner(r, 0.0, r, |u| 30.0 - (big * big - (u - s).powi(2)).sqrt());
            let out = round_edge(Settings::new(), &b, e, r, SurfaceExtension::Follow);
            // the net carried on past its own edge is the nose carried on
            let netted = round_edge(twin_settings(), &twin, te, r, SurfaceExtension::Follow);
            off.extend(
                against(&twin, netted, want).map(|m| format!("twin, tilt {tilt} r {r}: {m}")),
            );
            // the wide one's loop on the nose stands open by a turn (row PF7203)
            if r == 9.0 && matches!(&out, Err(InsertError::EndTurnsRound { .. })) {
                continue;
            }
            off.extend(against(&b, out, want).map(|m| format!("tilt {tilt} r {r}: {m}")));
            // the end from before the choice (row PF9502): flat on the level nose alone, nets too
            let before = SurfaceExtension::FollowUnlessLevel;
            let out = round_edge(Settings::new(), &b, e, r, before);
            let netted = round_edge(twin_settings(), &twin, te, r, before);
            if tilt == 0.0 {
                let flat = 20.0 * K * r * r;
                off.extend(against(&b, out, flat).map(|m| format!("before, r {r}: {m}")));
                off.extend(against(&twin, netted, flat).map(|m| format!("before, net {r}: {m}")));
            } else {
                off.extend(against(&b, out, want).map(|m| format!("before, {tilt} r {r}: {m}")));
                off.extend(
                    against(&twin, netted, want).map(|m| format!("before, twin {tilt} r {r}: {m}")),
                );
            }
        }
        // a hole in the nose keeps its place beside the round's end
        let bored = less_box(&b, [60.0, -20.0, 8.0], [70.0, 6.0, 12.0]);
        let e3 = edge_at(&bored, [100.0, 10.0, 30.0]);
        let want = over_corner(3.0, 0.0, 3.0, |u| {
            30.0 - (big * big - (u - s).powi(2)).sqrt()
        });
        let out = round_edge(Settings::new(), &bored, e3, 3.0, SurfaceExtension::Follow);
        off.extend(against(&bored, out, want).map(|m| format!("bored, tilt {tilt}: {m}")));
        let out = round_edge(Settings::new(), &b, e, 12.0, SurfaceExtension::Follow);
        if out.is_ok() {
            off.push(format!("tilt {tilt} r 12: built past the nose"));
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The height of an end behind the wall, by the distance from the wall.
type Height = Box<dyn Fn(f64) -> f64>;

fn chamfer_edge(
    settings: &Settings,
    b: &Brep,
    e: EdgeId,
    d: f64,
    surface_extension: SurfaceExtension,
) -> Result<Brep, InsertError> {
    chamfer_said(settings, b, e, d, surface_extension).map(|(out, said)| {
        assert!(said.is_empty(), "{said:?}");
        out
    })
}

/// The chamfer, and what it warns of.
fn chamfer_said(
    settings: &Settings,
    b: &Brep,
    e: EdgeId,
    d: f64,
    surface_extension: SurfaceExtension,
) -> Result<(Brep, Vec<WarningKind>), InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let opts = BlendOptions {
        surface_extension,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|m| {
        // what a run says it sampled or decided is no word on the choice
        let said = |w: &Warning| {
            !matches!(
                w.kind,
                WarningKind::Decided { .. } | WarningKind::Sampled { .. }
            )
        };
        let warnings = m.done.report.warnings.iter().filter(|w| said(w));
        let kinds = warnings.map(|w| w.kind).collect();
        (m.done.body, kinds)
    })
}

/// The choice is a round's (Brett D120): a chamfer's body is the same to the last bit, or refused the same,
/// under either. On a level nose it ends flat, as the round does (row PF6133); on a tilted nose or a
/// log it ends on the face carried on, `int (d - u)(40 - z(u)) du`, where a round ends on the tangent
/// plane.
#[test]
fn a_chamfer_does_not_read_the_choice() {
    // (name, body, the edge's middle, the end's height behind the wall)
    let mut bodies: Vec<(String, Brep, [f64; 3], Height)> = Vec::new();
    for tilt in [0.0_f64, 5.0, -5.0] {
        let s = 10.0 * tilt.to_radians().tan();
        let big = 10.0_f64.hypot(s);
        let end = move |u: f64| {
            if s == 0.0 {
                20.0
            } else {
                10.0 + (big * big - (u - s).powi(2)).sqrt()
            }
        };
        bodies.push((
            format!("nose {tilt}"),
            arc_nosed(tilt),
            [100.0, 10.0, 30.0],
            Box::new(end),
        ));
    }
    bodies.push((
        "log".into(),
        on_log(20.0, -10.0, 15.0),
        [100.0, -10.0, 0.5 * (300.0_f64.sqrt() + 40.0)],
        Box::new(|u| (400.0 - (u - 10.0).powi(2)).sqrt()),
    ));
    let mut off = Vec::new();
    for (name, b, at, end) in &bodies {
        let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for (net, b, set) in [(false, b, Settings::new()), (true, &twin, twin_settings())] {
            let e = edge_at(b, *at);
            for d in [3.0, 5.0] {
                let what = format!("{name}, net {net}, {d}");
                let [t, f] = [SurfaceExtension::Tangent, SurfaceExtension::Follow]
                    .map(|law| chamfer_edge(&set, b, e, d, law));
                match (&t, &f) {
                    (Ok(t), Ok(f)) => assert_eq!(written(t), written(f), "{what}"),
                    (Err(t), Err(f)) => assert_eq!(t.to_string(), f.to_string(), "{what}"),
                    _ => panic!("{what}: {:?} and {:?}", t.err(), f.err()),
                }
                let n = 2000;
                let want = (0..n)
                    .map(|i| {
                        let u = d * (f64::from(i) + 0.5) / f64::from(n);
                        (d - u) * (40.0 - end(u)) * d / f64::from(n)
                    })
                    .sum();
                // a net ends at its own edge: nothing to carry on, refused as before the choice
                if net && !name.ends_with(" 0") && t.is_err() {
                    continue;
                }
                off.extend(against(b, t, want).map(|m| format!("{what}: {m}")));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// Two rules on one chamfer: its feet are held to the distances asked (row PF1992), one of them
/// along a wall that bends, and it ends as a chamfer does where the face under it stops at the
/// wall: flat on a level nose, on a log carried on, under either choice.
///
/// The block's end is a cylinder of 30 about a vertical axis at `x = 60`, 18 behind the wall `y = w`,
/// which it meets in the chamfered edge at `x = 84`. Truth, outside the kernel: the area between the
/// wall's line, the arc and the chord from `(84 - d, w)` to the arc's point `d` along it, each
/// strip in `y` times the height from the end's face up to 40.
#[test]
fn a_chamfer_on_a_bent_wall_keeps_its_distances_over_a_nose_and_a_log() {
    let mut off = Vec::new();
    let level: Height = Box::new(|_| 20.0);
    let log: Height = Box::new(|y| (400.0 - y * y).sqrt());
    for (name, b, w, low, end) in [
        ("nose", arc_nosed(0.0), 10.0, 20.0, level),
        (
            "log",
            on_log(20.0, -10.0, 15.0),
            -10.0,
            300.0_f64.sqrt(),
            log,
        ),
    ] {
        let b = with_cx(|cx| {
            let at = Frame::new(Point3::new(60.0, w + 18.0, -30.0), Vec3::Z, Vec3::X).unwrap();
            let round = scx_make::cylinder(&at, mm(30.0), mm(100.0), cx)
                .unwrap()
                .body;
            boolean(&b, &round, BooleanOp::Intersect, cx).unwrap().body
        });
        let e = edge_at(&b, [84.0, w, 0.5 * (low + 40.0)]);
        for d in [3.0, 5.0] {
            // the foot on the arc, from the axis, `d` on from the edge at (24, -18)
            let turn = (-18.0_f64).atan2(24.0) + d / 30.0;
            let (x, y) = (30.0 * turn.cos(), 30.0 * turn.sin());
            let (n, deep) = (20_000, y + 18.0);
            let want: f64 = (0..n)
                .map(|i| {
                    let u = deep * (f64::from(i) + 0.5) / f64::from(n);
                    let arc = (900.0 - (u - 18.0).powi(2)).sqrt();
                    let chord = 24.0 - d + (x - 24.0 + d) * u / deep;
                    (arc - chord) * (40.0 - end(w + u)) * deep / f64::from(n)
                })
                .sum();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
                    let out = chamfer_edge(&Settings::new().with_proofs(proofs), &b, e, d, law);
                    let what = format!("{name}, {d}, {proofs:?}, {law:?}");
                    off.extend(against(&b, out, want).map(|m| format!("{what}: {m}")));
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The part turned and moved, nothing about it upright, level or near the origin: the same
/// volume taken, either choice, both modes, and by the exact NURBS twin.
#[test]
fn a_turned_and_moved_log_ends_as_picked() {
    let mut off = Vec::new();
    let x = Vec3::new(0.48, 0.64, 0.6);
    let y = Vec3::new(-0.8, 0.6, 0.0);
    let o = Point3::new(2000.0, -700.0, 300.0);
    let frame = Frame::new(o, x, y).unwrap();
    let up = x.cross(y);
    let (big, wall) = (20.0_f64, -10.0_f64);
    let b = along_in(log_profile(big, wall, 15.0), vec![], &frame);
    let z0 = (big * big - wall * wall).sqrt();
    let at = o + x * 100.0 + y * wall + up * (0.5 * (z0 + 40.0));
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let e = edge_at(&b, [at.x, at.y, at.z]);
    let te = edge_at(&twin, [at.x, at.y, at.z]);
    for r in [3.0, 9.0, 16.0] {
        for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
            let want = over_corner(r, 0.0, r, |u| match law {
                SurfaceExtension::Follow => 40.0 - (big * big - (wall + u).powi(2)).sqrt(),
                _ => 40.0 - z0 + u * wall / z0,
            });
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let out = round_edge(Settings::new().with_proofs(proofs), &b, e, r, law);
                // the wide round's cut by the log is not traced far from the origin (row PF7203)
                if law == SurfaceExtension::Follow
                    && r == 16.0
                    && matches!(&out, Err(e) if e.kind() == ErrorKind::Unsupported)
                {
                    continue;
                }
                off.extend(
                    against(&b, out, want).map(|m| format!("r {r} {law:?} {proofs:?}: {m}")),
                );
            }
            // a net ends at its own edge: only the tangent plane goes on from it
            if law == SurfaceExtension::Tangent {
                let out = round_edge(twin_settings(), &twin, te, r, law);
                off.extend(against(&twin, out, want).map(|m| format!("twin r {r}: {m}")));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// `(y, z)` profiles about the foot `(0, 20)` of a wall leaning `lean` per unit of height,
/// top at `z = 40`, the face in front an arc of slope `t` at the foot, curving down or up.
fn foot_profile(lean: f64, t: f64, up: bool) -> Vec<Segment> {
    let p = |y: f64, z: f64| Point2::new(y, z);
    // the centre, 12 from the foot square to the slope; the arc ends 30 degrees on, in front
    let q = t.atan();
    let side = if up { 1.0 } else { -1.0 };
    let c = p(-12.0 * side * q.sin(), 20.0 + 12.0 * side * q.cos());
    let a = 30.0_f64.to_radians();
    let on = |a: f64| {
        let v = -side * std::f64::consts::FRAC_PI_2 + q - side * a;
        p(c.x + 12.0 * v.cos(), c.y + 12.0 * v.sin())
    };
    let far = on(a);
    let sense = if up { Sense::Reversed } else { Sense::Forward };
    vec![
        Segment::arc(c, p(0.0, 20.0), far, sense),
        Segment::line(far, p(far.x, 0.0)),
        Segment::line(p(far.x, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(30.0, 40.0)),
        Segment::line(p(30.0, 40.0), p(20.0 * lean, 40.0)),
        Segment::line(p(20.0 * lean, 40.0), p(0.0, 20.0)),
    ]
}

/// Leaning walls over faces that fall away or rise in front of them, each slope both ways: the
/// section is square to the leaning edge, the end on the face's own tangent plane.
#[test]
fn a_leaning_wall_s_round_ends_on_the_tangent_plane() {
    let mut off = Vec::new();
    for lean in [0.0_f64, 0.3, -0.3] {
        for t in [0.0, 0.2, -0.2] {
            for up in [false, true] {
                let b = along_x(foot_profile(lean, t, up));
                let l = 1.0_f64.hypot(lean);
                let (e, n) = ([lean / l, 1.0 / l], [1.0 / l, -lean / l]);
                let edge = edge_at(&b, [100.0, 10.0 * lean, 30.0]);
                for r in [3.0, 9.0] {
                    let want = over_corner(r, 0.0, r, |u| {
                        let top = (20.0 - u * n[1]) / e[1];
                        top - u * (e[0] + t * e[1]) / (n[0] + t * n[1])
                    });
                    let out = round_edge(Settings::new(), &b, edge, r, SurfaceExtension::Tangent);
                    off.extend(
                        against(&b, out, want)
                            .map(|m| format!("lean {lean} slope {t} up {up} r {r}: {m}")),
                    );
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A post between two logs, both ends of the rounded edge on one: each end its own plane, at
/// either end cap of the part.
#[test]
fn both_ends_of_an_edge_end_on_their_own_planes() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let z0 = 300.0_f64.sqrt();
    let b = along_x(vec![
        Segment::arc(p(0.0, 0.0), p(-10.0, z0), p(10.0, z0), Sense::Forward),
        Segment::line(p(10.0, z0), p(10.0, 60.0 - z0)),
        Segment::arc(
            p(0.0, 60.0),
            p(10.0, 60.0 - z0),
            p(-10.0, 60.0 - z0),
            Sense::Forward,
        ),
        Segment::line(p(-10.0, 60.0 - z0), p(-10.0, z0)),
    ]);
    let mut off = Vec::new();
    for x in [0.0, 100.0] {
        let e = edge_at(&b, [x, -10.0, 30.0]);
        for r in [3.0, 9.0] {
            let want = over_corner(r, 0.0, r, |u| 60.0 - 2.0 * (z0 + u * 10.0 / z0));
            let out = round_edge(Settings::new(), &b, e, r, SurfaceExtension::Tangent);
            off.extend(against(&b, out, want).map(|m| format!("x {x} r {r}: {m}")));
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A falling end that runs into a pocket along the block: the pocket stays, the round takes
/// what is there above its plane.
#[test]
fn an_end_falling_into_a_pocket_leaves_it() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let pocket = vec![
        Segment::line(p(8.0, 14.0), p(11.0, 14.0)),
        Segment::line(p(11.0, 14.0), p(11.0, 18.0)),
        Segment::line(p(11.0, 18.0), p(8.0, 18.0)),
        Segment::line(p(8.0, 18.0), p(8.0, 14.0)),
    ];
    let b = along_in(log_profile(20.0, 5.0, 19.0), vec![pocket], &x_frame());
    let z0 = 375.0_f64.sqrt();
    let end = |u: f64| z0 - u * 5.0 / z0;
    let e = edge_at(&b, [100.0, 5.0, 0.5 * (z0 + 40.0)]);
    // the plane meets the pocket's roof, z = 18, at this depth
    let into = (z0 - 18.0) * z0 / 5.0;
    let want = over_corner(9.0, 0.0, 9.0, |u| 40.0 - end(u))
        - over_corner(9.0, into, 6.0, |u| 18.0 - end(u));
    let out = round_edge(Settings::new(), &b, e, 9.0, SurfaceExtension::Tangent);
    assert_eq!(against(&b, out, want), None);
}

/// The same falling end and pocket, beside the round of the block's back edge: the two take what
/// each takes. Where that round runs into a pocket of its own, open at the top, it meets walls
/// that are not the falling end's, and the two are refused in either order.
#[test]
fn a_pocket_at_one_end_lets_no_other_round_into_another() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let pocket = vec![
        Segment::line(p(8.0, 14.0), p(11.0, 14.0)),
        Segment::line(p(11.0, 14.0), p(11.0, 18.0)),
        Segment::line(p(11.0, 18.0), p(8.0, 18.0)),
        Segment::line(p(8.0, 18.0), p(8.0, 14.0)),
    ];
    let b = along_in(log_profile(20.0, 5.0, 19.0), vec![pocket], &x_frame());
    let asks = |b: &Brep| {
        let near = (
            edge_at(b, [100.0, 5.0, 0.5 * (375.0_f64.sqrt() + 40.0)]),
            9.0,
        );
        let far = (
            edge_at(b, [100.0, 19.0, 0.5 * (39.0_f64.sqrt() + 40.0)]),
            4.0,
        );
        [[near, far], [far, near]]
    };
    let took = |asked: &[(EdgeId, f64)]| {
        let out = rounds(&b, asked).unwrap();
        assert!(clean(&out));
        vol(&b) - vol(&out)
    };
    for pair in asks(&b) {
        let want = took(&pair[..1]) + took(&pair[1..]);
        assert!((took(&pair) - want).abs() < 1e-6 * want);
    }
    let b = less_box(&b, [96.0, 15.5, 30.0], [99.0, 18.0, 40.0]);
    for pair in asks(&b) {
        let out = rounds(&b, &pair);
        assert!(
            matches!(
                out,
                Err(InsertError::Unrolled {
                    why: RollWhy::Blocked { .. },
                    ..
                })
            ),
            "{pair:?}: {:?}",
            out.map(|o| vol(&b) - vol(&o))
        );
    }
}

/// A foot face whose slope changes along the wall (a cone under a flat wall): no one plane goes
/// straight on from it, and the ruled surface that does is not built yet. The round ends on the
/// cone carried on under either choice, one body to the last bit, its volume the integral of the
/// corner over the cone; the tangent choice says so on the edge.
#[test]
fn a_foot_of_changing_slope_is_followed_and_said() {
    let simpson = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let h = (b - a) / 400.0;
        let at = |i: i32| {
            f64::from(if i == 0 || i == 400 {
                1
            } else {
                2 + 2 * (i % 2)
            })
        };
        (0..=400)
            .map(|i| at(i) * f(a + h * f64::from(i)))
            .sum::<f64>()
            * h
            / 3.0
    };
    let p = |y: f64, z: f64| Point2::new(y, z);
    let block = along_x(vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
        Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
    ]);
    let mut off = Vec::new();
    for (r0, r1) in [
        (20.0_f64, 21.0_f64),
        (20.0, 25.0),
        (20.0, 30.0),
        (25.0, 20.0),
    ] {
        let b = with_cx(|cx| {
            let cone = scx_make::cone(&x_frame(), [mm(r0), mm(r1)], mm(100.0), cx).unwrap();
            boolean(&block, &cone.body, BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let at = [100.0, -10.0, 0.5 * ((r1 * r1 - 100.0).sqrt() + 40.0)];
        for r in [3.0, 9.0] {
            let want = simpson(0.0, PI / 2.0, &|t: f64| {
                let y = r * (1.0 - t.cos()) - 10.0;
                let height = |x: f64| {
                    let big = r0 + (r1 - r0) * x / 100.0;
                    40.0 - (big * big - y * y).sqrt()
                };
                r * t.sin() * simpson(100.0 - r * (1.0 - t.sin()), 100.0, &height)
            });
            for (body, set) in [(&b, Settings::new()), (&twin, twin_settings())] {
                let e = edge_at(body, at);
                let told = |choice| {
                    let opts = BlendOptions {
                        surface_extension: choice,
                        ..BlendOptions::default()
                    };
                    let ask = BlendAsk {
                        edges: vec![e],
                        size: Size::Radius(mm(r)),
                        section: Section::Circle,
                    };
                    let doc = Document::default();
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
                    let made = blend_with(body, &[ask], &opts, &mut cx).unwrap();
                    let said = made
                        .done
                        .report
                        .warnings
                        .iter()
                        .filter(|w| {
                            w.entity == Entity::Edge(e)
                                && matches!(
                                    w.kind,
                                    WarningKind::PickNotHonoured {
                                        why: NotHonoured::EndFollowsFace { .. }
                                    }
                                )
                        })
                        .count();
                    (made.done.body, said)
                };
                let (tangent, said) = told(SurfaceExtension::Tangent);
                let (follow, unsaid) = told(SurfaceExtension::Follow);
                assert_eq!((said, unsaid), (1, 0), "cone {r0}-{r1} r {r}");
                assert_eq!(written(&tangent), written(&follow), "cone {r0}-{r1} r {r}");
                off.extend(
                    against(body, Ok(tangent), want).map(|x| format!("cone {r0}-{r1} r {r}: {x}")),
                );
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The geometry of `b`, every number in its shortest exact form.
fn written(b: &Brep) -> Vec<String> {
    b.vertices()
        .map(|v| format!("{:?} {:?}", v.id(), v.point()))
        .chain(
            b.edges()
                .map(|e| format!("{:?} {:?} {:?}", e.id(), e.ends(), e.shape())),
        )
        .chain(b.faces().map(|f| {
            let uses: Vec<_> = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| format!("{:?} {:?}", u.edge().id(), u.geom()))
                .collect();
            format!("{:?} {:?} {uses:?}", f.id(), f.surface())
        }))
        .collect()
}

/// The exact NURBS twins of the drafted and the fitted nose end on the same plane: it is read
/// from the nose's surface as stored.
#[test]
fn the_nurbs_twins_of_the_tilted_noses_end_the_same() {
    let mut off = Vec::new();
    for (what, b, tan) in [
        ("spline", spline_nosed(false), spline_tan()),
        ("arc 5 deg", arc_nosed(5.0), 5.0_f64.to_radians().tan()),
    ] {
        for r2 in [3.0, 9.0, 12.0, 20.0] {
            match twin_round(&b, r2) {
                Ok(out) => assert_ends_on(&b, &out, r2, tan, &format!("{what} twin")),
                Err(e) => off.push(format!("{what} r2 {r2}: {e}")),
            }
        }
    }
    assert!(off.is_empty(), "refused: {off:#?}");
}

/// A round wider than its 16 mm block, on a plain foot and on the flush log (Brett, D120: built,
/// not refused). Rolled past the far edge, it takes all of the block's end the ball does not
/// fill; keeping that edge, the ball touches it and the wall, its centre `16` behind the wall's
/// far side as before and `√(r² - (r - 16)²)` short of the end. The figures on the plain foot
/// are solidcore's too.
#[test]
fn a_round_wider_than_the_block_builds() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let plain = along_x(vec![
        Segment::line(p(-8.0, 6.0), p(8.0, 6.0)),
        Segment::line(p(8.0, 6.0), p(8.0, 40.0)),
        Segment::line(p(8.0, 40.0), p(-8.0, 40.0)),
        Segment::line(p(-8.0, 40.0), p(-8.0, 6.0)),
    ]);
    let log = on_log(10.0, -8.0, 8.0);
    let mut off = Vec::new();
    for (r, rolled, kept) in [(18.0, 2361.5306, 2300.8985), (27.0, 5032.3715, 3758.1363)] {
        for (b, foot, tan) in [(&plain, 6.0, 0.0), (&log, 6.0, 4.0 / 3.0)] {
            for (law, pin) in [
                (EdgeOverflow::RollPast, rolled),
                (EdgeOverflow::KeepEdges, kept),
            ] {
                // the ball's reach from the end cap at the far side, off the round's corner
                let gap = match law {
                    EdgeOverflow::RollPast => 0.0,
                    _ => r - f64::sqrt(r * r - (r - 16.0) * (r - 16.0)),
                };
                let high = |u: f64| 40.0 - foot - u * tan;
                let want =
                    over_corner(r, 0.0, 16.0, high) - gap * (16.0 * (40.0 - foot) - 128.0 * tan);
                if tan == 0.0 {
                    assert!(
                        (want - pin).abs() < 1e-3,
                        "r {r} {law:?}: {want}, solidcore {pin}"
                    );
                }
                let opts = BlendOptions {
                    edge_overflow: law,
                    ..BlendOptions::default()
                };
                let e = edge_at(b, [100.0, -8.0, 0.5 * (foot + 40.0)]);
                let out = round_with(Settings::new(), b, e, r, &opts);
                off.extend(against(b, out, want).map(|m| format!("foot {tan} r {r} {law:?}: {m}")));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A nose still rising at the wall: its tangent plane climbs out through the block's top
/// inside a wide round, which then takes the corner only as far back as the plane is below
/// the top (Brett, D120).
#[test]
fn an_end_climbing_out_through_the_top_builds() {
    let mut off = Vec::new();
    for tilt in [48.0_f64, 52.0] {
        let tan = tilt.to_radians().tan();
        let b = arc_nosed(tilt);
        for r in [9.0, 15.0, 17.0, 19.5, 24.0] {
            let want = over_corner(r, 0.0, r.min(20.0 / tan), |u| 20.0 - u * tan);
            off.extend(against(&b, end_round(&b, r), want).map(|m| format!("{tilt} r {r}: {m}")));
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// How many ends of the round of `e` the result says follow a face against the choice.
fn followed_ends(settings: &Settings, b: &Brep, e: EdgeId, r: f64, law: SurfaceExtension) -> usize {
    let opts = BlendOptions {
        surface_extension: law,
        ..BlendOptions::default()
    };
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(b, &[ask], &opts, &mut cx).unwrap();
    let ends = made.done.report.warnings.iter().filter(|w| {
        w.entity == Entity::Edge(e)
            && matches!(
                w.kind,
                WarningKind::PickNotHonoured {
                    why: NotHonoured::EndFollowsFace { .. }
                }
            )
    });
    ends.count()
}

/// A block and a log each stored as nets and joined: the end faces stay two nets on one plane,
/// and the round ends on the tangent plane as on one face (row PF7373). Nothing is said there,
/// where following is the pick, or where the log sticks out under the round.
#[test]
fn an_end_as_picked_says_nothing() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let block = along_x(vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
        Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
    ]);
    let log = |long: f64| {
        with_cx(|cx| scx_make::cylinder(&x_frame(), mm(20.0), mm(long), cx))
            .unwrap()
            .body
    };
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let join = |s: &Settings, a: &Brep, b: &Brep| {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, s, &mut scratch, &stop, &NoTrace);
        boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
    };
    let (tangent, follow) = (SurfaceExtension::Tangent, SurfaceExtension::Follow);
    let nets = join(&twin_settings(), &twin(&block), &twin(&log(100.0)));
    let plain = join(&Settings::new(), &block, &log(100.0));
    let out = join(&Settings::new(), &block, &log(125.0));
    for (what, set, b, law, ends) in [
        ("nets", twin_settings(), &nets, tangent, 0),
        ("nets, picked", twin_settings(), &nets, follow, 0),
        ("plain", Settings::new(), &plain, tangent, 0),
        ("plain, picked", Settings::new(), &plain, follow, 0),
        ("sticks out", Settings::new(), &out, tangent, 0),
    ] {
        let e = edge_at(b, [100.0, -10.0, 0.5 * (300.0_f64.sqrt() + 40.0)]);
        assert_eq!(followed_ends(&set, b, e, 3.0, law), ends, "{what}");
    }
}

/// The joined block and log stored as nets, the round of 9 following the log as picked: the corner
/// down to the log, and nothing to say.
#[test]
fn a_wide_round_that_follows_a_net_as_picked_says_nothing() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let block = along_x(vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
        Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
    ]);
    let joined = with_cx(|cx| {
        let log = scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0), cx).unwrap();
        boolean(&block, &log.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let nets = scx_bodyq::nurbs_twin(&joined, &[]).unwrap().body;
    let e = edge_at(&nets, [100.0, -10.0, 0.5 * (300.0_f64.sqrt() + 40.0)]);
    let follow = SurfaceExtension::Follow;
    let want = over_corner(9.0, 0.0, 9.0, |u| {
        40.0 - (400.0 - (u - 10.0) * (u - 10.0)).sqrt()
    });
    let out = round_edge(twin_settings(), &nets, e, 9.0, follow);
    assert_eq!(against(&nets, out, want), None);
    assert_eq!(followed_ends(&twin_settings(), &nets, e, 9.0, follow), 0);
}

/// The wall slants across the log, so it meets the log in a curve and no one plane goes straight on
/// from there: the round follows the log, and says so where that was not the pick. The same end with
/// the log's seam at the vertex is `end_notes`' own test.
#[test]
fn a_followed_end_under_a_slanted_wall_is_said() {
    let z = 300.0_f64.sqrt();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let plan = [[0.0, -5.0], [100.0, -10.0], [100.0, 10.0], [0.0, 10.0]];
    let sides = (0..4)
        .map(|i| {
            let ([a, b], [c, d]) = (plan[i], plan[(i + 1) % 4]);
            Segment::line(p(a, b), p(c, d))
        })
        .collect();
    let block = with_cx(|cx| {
        let up = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &up, Span::new(mm(0.0), mm(40.0)), cx)
            .unwrap()
            .body
    });
    let log = with_cx(|cx| {
        scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0), cx)
            .unwrap()
            .body
    });
    let b = with_cx(|cx| boolean(&block, &log, BooleanOp::Union, cx).unwrap().body);
    let e = edge_at(&b, [100.0, -10.0, 0.5 * (z + 40.0)]);
    let ends = |law| followed_ends(&Settings::new(), &b, e, 3.0, law);
    assert_eq!(ends(SurfaceExtension::Tangent), 1);
    assert_eq!(ends(SurfaceExtension::Follow), 0);
}

/// A block on a log with every face a net, stored so after they are joined or before: the round
/// ends on the log's tangent plane at every size, as on the solids, or on the log where that is the pick
/// (rows PF7373, PF7673), and a chamfer on the log (row PF7884). Joined before, the
/// log's face is part of a longer net; joined after, the block's end and the log's are two faces
/// on one plane and the round ends where they part. With the log's cut at the top, inside the block,
/// a round of over 10 that follows it runs on across the cut, off the face (row PF5973).
#[test]
fn a_block_and_log_of_nets_end_as_the_solids_do() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let block = along_x(vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
        Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
    ]);
    let log = with_cx(|cx| {
        scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0), cx)
            .unwrap()
            .body
    });
    let turned = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
    let cut_at_the_top = with_cx(|cx| {
        scx_make::cylinder(&turned, mm(20.0), mm(100.0), cx)
            .unwrap()
            .body
    });
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let join = |s: &Settings, a: &Brep, b: &Brep| {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, s, &mut scratch, &stop, &NoTrace);
        boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
    };
    let z = 300.0_f64.sqrt();
    let mut off = Vec::new();
    for (what, b, faces) in [
        (
            "joined, then nets",
            twin(&join(&Settings::new(), &block, &log)),
            6,
        ),
        (
            "nets, then joined",
            join(&twin_settings(), &twin(&block), &twin(&log)),
            8,
        ),
        (
            "nets cut at the top, then joined",
            join(&twin_settings(), &twin(&block), &twin(&cut_at_the_top)),
            8,
        ),
    ] {
        assert_eq!(b.faces().count(), faces, "{what}");
        let e = edge_at(&b, [100.0, -10.0, 0.5 * (z + 40.0)]);
        for r in [3.0, 9.0, 13.0, 16.0] {
            for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
                let want = over_corner(r, 0.0, r, |u| match law {
                    SurfaceExtension::Follow => 40.0 - (400.0 - (u - 10.0).powi(2)).sqrt(),
                    _ => 40.0 - z - u * 10.0 / z,
                });
                for (read, set) in [(true, Settings::new()), (false, twin_settings())] {
                    let out = round_edge(set, &b, e, r, law);
                    off.extend(
                        against(&b, out, want)
                            .map(|m| format!("{what} r {r} {law:?}, read {read}: {m}")),
                    );
                }
            }
        }
        // a chamfer ends on the log under either choice, however far its rail's trace runs past the
        // vertex: from 6 up it reached the block's lower edge, and the end was a flat one, 848.371365
        // taken at 9 for 866.708520 (row PF7884)
        // Joined first, the log is one net whose two ends face each other over the block: past the
        // log's top, and nearer its other end, from 11 up (row PF8900)
        for d in [5.0, 6.0, 9.0, 11.0, 16.0, 19.4] {
            let n = 20_000;
            let want: f64 = (0..n)
                .map(|i| {
                    let u = d * (f64::from(i) + 0.5) / f64::from(n);
                    (d - u) * (40.0 - (400.0 - (u - 10.0).powi(2)).sqrt()) * d / f64::from(n)
                })
                .sum();
            for (read, proofs, law) in [
                (true, Proofs::Prove, SurfaceExtension::Tangent),
                (false, Proofs::Sample, SurfaceExtension::Follow),
            ] {
                let set = if read {
                    Settings::new()
                } else {
                    twin_settings()
                };
                let out = chamfer_edge(&set.with_proofs(proofs), &b, e, d, law);
                off.extend(
                    against(&b, out, want)
                        .map(|m| format!("{what} chamfer {d} {law:?}, read {read}: {m}")),
                );
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The support split at the vertex, a chamfer's rail across it that all but grazes the end or misses
/// it (rows PF7673 and PF7884, t2 1283Q and 1288V): a wide block over a log, its near wall `w` off the
/// log's axis, so the rail of a chamfer of `w + 20` just touches the log carried on. A hair under
/// that it crosses the log and is back out of it 1.3 to 0.03 further, less than a step of the search;
/// past it nothing ends the blend. Missed, the end was a flat one: 7603.489651 for 9615.476389 at
/// 29.99 with the wall 10 off. The nearer the wall to the axis, the nearer to square the log meets
/// the edge, and a flat end is no more right for it. As solids the support is one face, and
/// the answers are the same.
///
/// So they are where the solids are joined first and stored as nets then, the log one net that ends
/// at the walls (row PF9053): from the log's top on, the side edge ran on by an angle its net does not
/// go on by, and near the limit the net was carried on too short. There a chamfer closer to the limit
/// than the net is known to is refused by name. A net is no cylinder to the rule that tells whether a
/// blend still reaches both its faces past a wall turned out, so each says it is not told (row PF9124).
#[test]
fn a_chamfer_that_all_but_grazes_the_end_past_a_split_support_ends_on_it() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let log = with_cx(|cx| {
        scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0), cx)
            .unwrap()
            .body
    });
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let mut off = Vec::new();
    // the end's normal is 10 degrees off the edge with the wall 3.473 off the axis
    for (w, sizes) in [
        (10.0, &[16.0, 29.9, 29.99, 29.999_99, 31.0][..]),
        (3.6, &[6.0, 23.0, 23.59, 24.6]),
        (3.4, &[23.39, 24.4]),
        (2.0, &[21.5, 21.99, 23.0]),
        (0.01, &[20.0, 21.0]),
    ] {
        let block = along_x(vec![
            Segment::line(p(-w, -30.0), p(50.0, -30.0)),
            Segment::line(p(50.0, -30.0), p(50.0, 40.0)),
            Segment::line(p(50.0, 40.0), p(-w, 40.0)),
            Segment::line(p(-w, 40.0), p(-w, -30.0)),
        ]);
        let whole = with_cx(|cx| boolean(&block, &log, BooleanOp::Union, cx).unwrap().body);
        let set = twin_settings();
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let split = boolean(&twin(&block), &twin(&log), BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let foot = (400.0 - w * w).sqrt();
        let net = twin(&whole);
        for (what, b) in [("split", &split), ("one face", &whole), ("one net", &net)] {
            let e = edge_at(b, [100.0, -w, 0.5 * (foot + 40.0)]);
            for &d in sizes {
                let n = 200_000;
                let want: f64 = (0..n)
                    .map(|i| {
                        let u = d * (f64::from(i) + 0.5) / f64::from(n);
                        (d - u) * (40.0 - (400.0 - (u - w).powi(2)).sqrt()) * d / f64::from(n)
                    })
                    .sum();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let set = Settings::new().with_proofs(proofs);
                    let out = chamfer_said(&set, b, e, d, SurfaceExtension::Follow);
                    let net = what == "one net";
                    let what = format!("{what}, wall {w}, chamfer {d} {proofs:?}");
                    // no cylinder ends it there, so what it reaches is not told (row PF9124)
                    let out = out.map(|(out, said)| {
                        let want = [WarningKind::BlendContactsUnread];
                        assert_eq!(said, want[..usize::from(net)], "{what}");
                        out
                    });
                    if d > w + 20.0 || what.starts_with("one net") && d > w + 20.0 - 2e-5 {
                        let refused = |k| matches!(k, ErrorKind::Refused | ErrorKind::Unsupported);
                        if !matches!(&out, Err(e) if refused(e.kind())) {
                            let took = out.map(|o| vol(b) - vol(&o));
                            off.push(format!("{what}: {took:?}, not refused"));
                        }
                        continue;
                    }
                    off.extend(against(b, out, want).map(|m| format!("{what}: {m}")));
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// The block and log of [`a_block_and_log_of_nets_end_as_the_solids_do`], joined and stored as nets,
/// a chamfer one zone short of the block's width (row PF8900): it comes round, over the log's net carried
/// on, to that net's other end, where a net does not close. Refused naming a size, and that size builds;
/// on the solids, whose log is a whole cylinder, it builds.
#[test]
fn a_chamfer_that_closes_a_net_on_itself_names_the_size_that_fits() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let block = along_x(vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
        Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
    ]);
    let log = with_cx(|cx| {
        scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0), cx)
            .unwrap()
            .body
    });
    let solid = with_cx(|cx| boolean(&block, &log, BooleanOp::Union, cx).unwrap().body);
    let net = scx_bodyq::nurbs_twin(&solid, &[]).unwrap().body;
    let at = [100.0, -10.0, 0.5 * (300.0_f64.sqrt() + 40.0)];
    let want = |d: f64| {
        let n = 200_000;
        (0..n)
            .map(|i| {
                let u = d * (f64::from(i) + 0.5) / f64::from(n);
                (d - u) * (40.0 - (400.0 - (u - 10.0).powi(2)).sqrt()) * d / f64::from(n)
            })
            .sum::<f64>()
    };
    let wide = 19.999_99;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let set = Settings::new().with_proofs(proofs);
        let cut =
            |b: &Brep, d: f64| chamfer_edge(&set, b, edge_at(b, at), d, SurfaceExtension::Tangent);
        assert_eq!(against(&solid, cut(&solid, wide), want(wide)), None);
        let fits = match cut(&net, wide) {
            Err(InsertError::Geom {
                cause: GeomError::PastSideEdge { fits, .. },
                ..
            }) => fits,
            other => panic!("{proofs:?}: {:?}", other.map(|o| vol(&net) - vol(&o))),
        };
        assert!(fits > 19.9 && fits < wide, "{proofs:?}: {fits}");
        assert_eq!(against(&net, cut(&net, fits), want(fits)), None);
    }
}

/// A bar 3 deep whose top is one net, the curve `(t + a t^2 (1 - 2t/3), 5 t^2 (t - 0.54)(t - 1.5))` with
/// `a = 1.5 / 0.54^2`, `t` in 0..1, drawn along `y` (t2 1299C). A blend of 1.5 on its upright edge at the
/// curve's start has a rail end at `(1.5, 0, 0)`, which the top holds at `t = 0.54`; carried on past its far
/// end it comes there again, at 1.5. The blend ends on the top itself, as one of 1.2 does, also where a
/// vertex splits the side edge at that place.
#[test]
fn a_blend_on_a_net_that_comes_back_past_its_far_end_ends_on_the_net() {
    let t = 0.54;
    let a = 1.5 / (t * t);
    let x = move |u: f64| u + a * u * u * (1.0 - 2.0 * u / 3.0);
    let z = move |u: f64| 5.0 * u * u * (u - t) * (u - 1.5);
    let p = Point2::new;
    let end = p(x(1.0), z(1.0));
    let curve = [
        p(0.0, 0.0),
        p(0.25, 0.0),
        p(0.5 + a / 6.0, 1.25 * t),
        p(0.75 + a / 3.0, 5.0 * (3.0 * t / 4.0 - (t + 1.5) / 4.0)),
        end,
    ];
    let back: Vec<Point2> = curve.iter().rev().copied().collect();
    let segs = vec![
        Segment::line(p(0.0, -10.0), p(end.x, -10.0)),
        Segment::line(p(end.x, -10.0), end),
        Segment::bezier(&back).unwrap(),
        Segment::line(p(0.0, 0.0), p(0.0, -10.0)),
    ];
    let out = Vec3::new(0.0, -1.0, 0.0);
    let at = Frame::new(Point3::ORIGIN, out, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let bar = with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &at, Span::new(mm(-3.0), mm(0.0)), cx)
            .unwrap()
            .body
    });
    let whole = scx_bodyq::nurbs_twin(&bar, &[]).unwrap().body;
    // the front side edge, cut where the rail of 1.5 comes to it
    let split = {
        let e = edge_at(&whole, [x(0.5), 0.0, z(0.5)]);
        let EdgeShape::Curve { curve, interval } = whole.edge(e).unwrap().shape().clone() else {
            panic!("no curve")
        };
        let past = |s: f64| curve.point(s).x > 1.5;
        let (mut lo, mut hi) = (interval.min(), interval.max());
        let up = past(hi);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if past(mid) == up { hi = mid } else { lo = mid }
        }
        with_cx(|cx| scx_local::split_edge(&whole, e, lo, cx).unwrap().done.body)
    };
    // the top's height over a place `d` from the edge
    let height = |d: f64| {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if x(mid) > d { hi = mid } else { lo = mid }
        }
        10.0 + z(lo)
    };
    let mut off = Vec::new();
    for (what, b) in [("whole", &whole), ("split", &split)] {
        let e = edge_at(b, [0.0, 0.0, -5.0]);
        for d in [1.2, 1.5] {
            let n = 20_000;
            let cut: f64 = (0..n)
                .map(|i| {
                    let u = d * (f64::from(i) + 0.5) / f64::from(n);
                    (d - u) * height(u) * d / f64::from(n)
                })
                .sum();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let set = twin_settings().with_proofs(proofs);
                let what = format!("{what}, {d} {proofs:?}");
                let out = chamfer_edge(&set, b, e, d, SurfaceExtension::Follow);
                off.extend(against(b, out, cut).map(|m| format!("{what}, chamfer: {m}")));
                let out = round_edge(set, b, e, d, SurfaceExtension::Follow);
                let want = over_corner(d, 0.0, d, height);
                off.extend(against(b, out, want).map(|m| format!("{what}, round: {m}")));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A block on a log that sticks out under it, its end face or its wall split along a line from the
/// foot of the rounded edge up across it: the support is two faces on one plane that part at the
/// vertex, and the log is there under the whole round. A round of 16 across a split end lands on the
/// log under either choice, as where the support is one face
/// ([`a_log_that_sticks_out_is_the_end_under_either_choice`]): following is not refused for the split
/// (row PF7373). The other rounds, whose rail runs over the split, build so or are refused by name.
#[test]
fn a_split_support_on_a_log_that_sticks_out_ends_on_the_log() {
    let z = 300.0_f64.sqrt();
    let foot = Point3::new(100.0, -10.0, z);
    let p = |y: f64, z: f64| Point2::new(y, z);
    let block = along_x(vec![
        Segment::line(p(-10.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(-10.0, 40.0)),
        Segment::line(p(-10.0, 40.0), p(-10.0, 0.0)),
    ]);
    let mut off = Vec::new();
    for ext in [0.01, 25.0] {
        let plain = with_cx(|cx| {
            let log = scx_make::cylinder(&x_frame(), mm(20.0), mm(100.0 + ext), cx).unwrap();
            boolean(&block, &log.body, BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        // a point of the face to split, and the cutting plane's normal
        for (what, on, across) in [
            ("end", [100.0, 0.0, 35.0], Vec3::new(0.0, z - 40.0, 20.0)),
            ("wall", [50.0, -10.0, 35.0], Vec3::new(40.0 - z, 0.0, 100.0)),
        ] {
            let on = Point3::new(on[0], on[1], on[2]);
            let faces = faces_at(&plain, on, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let along = if what == "end" { Vec3::X } else { Vec3::Y };
            let tool = Surface::Plane(Plane::new(Frame::new(foot, across, along).unwrap()));
            let b = with_cx(|cx| {
                split_faces(&plain, &[faces[0].1], &[Tool::Surface(&tool)], cx)
                    .unwrap()
                    .body
            });
            let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            for (kind, set, b) in [
                ("solids", Settings::new(), &b),
                ("nets", twin_settings(), &twin),
            ] {
                let e = edge_at(b, [100.0, -10.0, 0.5 * (z + 40.0)]);
                let ends = b.edge(e).unwrap().ends();
                let at_foot = ends
                    .into_iter()
                    .filter_map(|v| b.vertex(v))
                    .find(|v| v.point().distance(foot) < 1e-4)
                    .unwrap();
                assert_eq!(at_foot.edges().count(), 4, "{what}: split at the foot");
                for r in [3.0, 9.0, 16.0] {
                    let want =
                        over_corner(r, 0.0, r, |u| 40.0 - (400.0 - (u - 10.0).powi(2)).sqrt());
                    for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
                        let out = round_edge(set, b, e, r, law);
                        let built = what == "end" && kind == "solids" && r > 9.0;
                        if !built
                            && matches!(&out, Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported))
                        {
                            continue;
                        }
                        off.extend(against(b, out, want).map(|m| {
                            format!("{what} split, {kind}, ext {ext} r {r} {law:?}: {m}")
                        }));
                    }
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}
