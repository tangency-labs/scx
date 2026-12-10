// Written for solidcorex. Apache-2.0.
//! PF2591 (a): a circle swept round an elliptic hole's top rim, wider than the rim's tightest
//! bend (SolidCraft's `sweep_options_tests` holed block: a 40 x 30 x 10 block, an ellipse of
//! semi-axes 12 and 5 cut through it, the rim's least radius of curvature 5^2 / 12), cut from
//! the block: the pin's curve sweep builds the folded walls and its boolean shrinks the
//! result's folding faces (`shrink_folded_faces`), here `SweepFold::Allow` and
//! `combine_folded`. SolidCraft's own radius, 2.5, fails in the boolean's surface intersection
//! (PF2601); 2.2 is past the bend as well.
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
    let doc = Document::default();
    let corners = [[-20.0, -15.0], [20.0, -15.0], [20.0, 15.0], [-20.0, 15.0]];
    let outer: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let c = Point2::new(0.0, 0.0);
    let ends = [Point2::new(A, 0.0), Point2::new(-A, 0.0)];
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
    halves.concat()
}

/// The circle of radius `r` swept round the rim by `fold`, combined with the block by `op`:
/// the volume removed, or why not.
fn rim_sweep(r: f64, fold: SweepFold, op: BooleanOp) -> Result<f64, PathSweepCause> {
    let doc = Document::default();
    let body = block();
    let whole = volume(&body);
    let segs = rim(&body);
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
    let out = combine_folded(&body, &made, op, cx)?;
    let report = scx_check::check(&out.body, cx, scx_check::Scope::Import).unwrap();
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
