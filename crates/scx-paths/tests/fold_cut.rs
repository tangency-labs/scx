// Written for solidcorex. Apache-2.0.
//! PF2591 (a): a circle swept round an elliptic hole's top rim, wider than the rim's tightest
//! bend (SolidCraft's `sweep_options_tests` holed block: a 40 x 30 x 10 block, an ellipse of
//! semi-axes 12 and 5 cut through it, the rim's least radius of curvature 5^2 / 12), cut from
//! the block: the pin's curve sweep builds the folded walls and its boolean shrinks the
//! result's folding faces (`shrink_folded_faces`), here `SweepFold::Allow` and
//! `combine_folded`. SolidCraft's own radius, 2.5, and 2.2 are past the bend; at 2.5 the cut's
//! intersection runs along a knot line of the tube (PF2601), on the closed rim and on a half
//! rim from the minor axis.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{MakeError, Refusal};
use scx_make::{PathFrame, Shape, Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PointPath, SweepFold, combine_folded, edge_segs,
    sweep_point_path_with,
};
use scx_planar::{Region, Segment};

const A: f64 = 12.0;
const B: f64 = 5.0;
const H: f64 = 10.0;

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn block() -> Brep {
    block_split([Point2::new(A, 0.0), Point2::new(-A, 0.0)])
}

/// The holed block, its hole's ellipse in two halves meeting at `ends`.
fn block_split(ends: [Point2; 2]) -> Brep {
    let doc = Document::default();
    let corners = [[-20.0, -15.0], [20.0, -15.0], [20.0, 15.0], [-20.0, 15.0]];
    let outer: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let c = Point2::new(0.0, 0.0);
    let hole: Vec<Segment> = (0..2)
        .map(|i| {
            Segment::ellipse(
                c,
                Vec2::new(A, 0.0),
                B / A,
                [ends[i], ends[(i + 1) % 2]],
                Sense::Reversed,
            )
        })
        .collect();
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(H)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The hole's top rim, the two half ellipses at z = H, as one closed path starting at (A, 0, H).
fn rim(body: &Brep) -> Vec<PathSeg> {
    rim_halves(body).concat()
}

/// The hole's top rim's two half ellipses, the first starting at (A, 0, H).
fn rim_halves(body: &Brep) -> Vec<Vec<PathSeg>> {
    let mut halves: Vec<Vec<PathSeg>> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (p.z - H).abs() < 1e-9 && p.x.abs() < A + 0.01 && p.y.abs() < B + 0.01
        })
        .map(|e| edge_segs(body, e.id()).unwrap())
        .collect();
    assert_eq!(halves.len(), 2);
    let end = |s: &[PathSeg]| s.last().unwrap().end();
    let start = |s: &[PathSeg]| s.first().unwrap().start();
    if (end(&halves[0]) - start(&halves[1])).length() > 1e-9 {
        halves.swap(0, 1);
    }
    assert!(
        (end(&halves[0]) - start(&halves[1])).length() < 1e-9,
        "the halves do not meet"
    );
    halves
}

/// The circle of radius `r` swept round the rim by `fold`, combined with the block by `op`:
/// the volume removed, or why not.
fn rim_sweep(r: f64, fold: SweepFold, op: BooleanOp) -> Result<f64, PathSweepCause> {
    let body = block();
    let segs = rim(&body);
    path_sweep(&body, segs, r, fold, op, scx_check::Scope::Import)
}

/// The circle of radius `r` swept along `segs` from their start by `fold`, combined with
/// `body` by `op`, the result passing the check at `scope`: the volume removed, or why not.
fn path_sweep(
    body: &Brep,
    segs: Vec<PathSeg>,
    r: f64,
    fold: SweepFold,
    op: BooleanOp,
    scope: scx_check::Scope,
) -> Result<f64, PathSweepCause> {
    let doc = Document::default();
    let whole = volume(body);
    let (at, t) = segs[0].along(0.0).unwrap();
    let plane = Frame::new(at, t, Vec3::Z).unwrap();
    let region = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let f = PathFrame::Shaped(Shape::PLAIN);
    let made = sweep_point_path_with(
        &region,
        &plane,
        &path,
        &f,
        fold,
        cx,
        &mut Budget::unlimited(),
    )?;
    let out = combine_folded(body, &made, op, cx)?;
    let report = scx_check::check(&out.body, cx, scope).unwrap();
    assert!(report.list.is_empty(), "r {r}: {:?}", report.list);
    Ok(whole - volume(&out.body))
}

/// The rim's least radius of curvature, at (+-12, 0).
const BEND: f64 = B * B / A;

/// A circle inside the bend cuts by the plain route; one wider than it, allowed to fold, cuts
/// round it, the result's folding face shrunk and the block passing the check. The wider cut
/// removes more (each section of the narrower circle lies in the wider one's) and no more than
/// the material within its radius of the rim: the band of the top face within `r` outside
/// the ellipse, `r` deep, whose area by Steiner's formula is `P r + pi r^2`, the ellipse's
/// perimeter `P` at most `pi sqrt(2 (a^2 + b^2))` (SolidCraft's bounds).
#[test]
fn a_circle_wider_than_a_rims_tightest_bend_cuts_round_it() {
    let inside = rim_sweep(2.0, SweepFold::Refuse, BooleanOp::Subtract).unwrap();
    let r = 2.2;
    assert!(r > BEND);
    let wider = rim_sweep(r, SweepFold::Allow, BooleanOp::Subtract).unwrap();
    let perimeter = PI * (2.0 * (A * A + B * B)).sqrt();
    let reach = r * (perimeter * r + PI * r * r);
    assert!(
        inside > 0.0 && wider > inside && wider <= reach,
        "radius 2 removes {inside}, radius {r} removes {wider}, at most {reach}"
    );
}

/// The same sweep without leave to fold is refused naming the bend; with it, a join (which
/// would keep the fold) is refused naming the fold: its piece, radius, reach, and the side
/// towards the bend's centre, at the rim's tight end (12, 0, 10) towards -x.
#[test]
fn a_kept_fold_is_refused_naming_it() {
    let r = 2.2;
    let plain = rim_sweep(r, SweepFold::Refuse, BooleanOp::Subtract).unwrap_err();
    let PathSweepCause::Make(MakeError::Refused(Refusal::TightArc { radius, reach, .. })) = plain
    else {
        panic!("{plain:?}");
    };
    assert!((radius - BEND).abs() < 1e-9 && reach == r, "{plain:?}");
    let join = rim_sweep(r, SweepFold::Allow, BooleanOp::Union).unwrap_err();
    let PathSweepCause::Folds(fold) = join else {
        panic!("{join:?}");
    };
    assert!(
        (fold.radius - BEND).abs() < 1e-9 && fold.reach == r,
        "{fold:?}"
    );
    assert!(
        (fold.at - Point3::new(A, 0.0, H)).length() < 1e-9,
        "{fold:?}"
    );
    let toward = fold.toward.unwrap();
    assert!(
        (toward - Vec3::new(-1.0, 0.0, 0.0)).length() < 1e-9,
        "{fold:?}"
    );
}

/// The ellipse's perimeter, `integral of sqrt(a^2 sin^2 t + b^2 cos^2 t)` over a turn, by the
/// midpoint rule, which for a smooth periodic integrand converges geometrically: 4096
/// points leave it at rounding.
fn perimeter() -> f64 {
    let n = 4096_u32;
    let h = 2.0 * PI / f64::from(n);
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * h;
            {
                let (s, c) = (fmath::sin(t), fmath::cos(t));
                (A * A * s * s + B * B * c * c).sqrt()
            }
        })
        .sum::<f64>()
        * h
}

/// The material a circle of radius `r` swept round the whole rim removes (the circle's
/// sweep is the set of points within `r` of the rim, as each point's nearest rim point
/// sees it square to the rim): at depth `h` below the top, the band within
/// `rho = sqrt(r^2 - h^2)` outside the convex ellipse, of area `P rho + pi rho^2`
/// (Steiner), so `P pi r^2 / 4 + 2 pi r^3 / 3` in all. The fold lies inside the hole, in
/// no material.
fn band(r: f64) -> f64 {
    perimeter() * PI * r * r / 4.0 + 2.0 * PI * r * r * r / 3.0
}

/// How far a cut's removed volume may stand from [`band`]: the tube's skin is fitted within
/// the resolution's approximation tolerance of the swept circle, over at most its area
/// `2 pi r P` (`part` of it for part of the rim), and each of the two masses is stated to
/// a relative 1e-9 of the block's volume.
fn allowance(r: f64, part: f64) -> f64 {
    let approx = Document::default().resolution().approx().mm();
    approx * 2.0 * PI * r * perimeter() * part + 2.0 * 1e-9 * volume(&block())
}

/// SolidCraft's radius, 2.5, round the closed rim (PF2601): the cut's intersection with the
/// hole's wall is the tube's lowest line, a knot line of its rational circle sections, which
/// the fitted skin follows within rounding of the wall. It cuts, the result passes the full
/// check, and the volume removed is the closed form's.
#[test]
fn solidcrafts_radius_cuts_round_the_closed_rim_to_the_band() {
    let r = 2.5;
    let body = block();
    let segs = rim(&body);
    let removed = path_sweep(
        &body,
        segs,
        r,
        SweepFold::Allow,
        BooleanOp::Subtract,
        scx_check::Scope::Full,
    )
    .unwrap();
    let truth = band(r);
    assert!(
        (removed - truth).abs() <= allowance(r, 1.0),
        "removed {removed}, the band {truth}"
    );
}

/// The same radius along each half of a rim cut at the minor axis, (0, +-5): an open sweep
/// whose end cap sits beside the knot line (PF2601's second refusal, at (0.15, 5, 7.5)).
/// Each half removes half the band: a material point's nearest rim point lies on its own
/// side of the minor axis (the ellipse is convex), and the caps lie in the plane x = 0.
#[test]
fn solidcrafts_radius_cuts_along_each_half_rim_to_half_the_band() {
    let r = 2.5;
    let body = block_split([Point2::new(0.0, B), Point2::new(0.0, -B)]);
    let truth = band(r) / 2.0;
    for half in rim_halves(&body) {
        let removed = path_sweep(
            &body,
            half,
            r,
            SweepFold::Allow,
            BooleanOp::Subtract,
            scx_check::Scope::Full,
        )
        .unwrap();
        assert!(
            (removed - truth).abs() <= allowance(r, 0.5),
            "removed {removed}, half the band {truth}"
        );
    }
}
