// Written for solidcorex. Apache-2.0.
//! A post whose upright edges are cubics that are its corners' lines as far as the post goes, and turn
//! away above its top (PF11936), as a trim fitted to its own run does. Its top moved up meets such a
//! curve where it has left both walls: the corner is where the three faces meet, not there.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{Motion, move_faces};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The post 6 x 4 x 10 on the origin and its top. The first `turned` of its uprights run on 10 past
/// both ends of the post, and go off by `by` from there on; `held` is what they record, if anything.
fn post(turned: usize, by: Vec3, held: Option<f64>) -> (Brep, FaceId) {
    let made = block(
        &Frame::WORLD,
        [mm(6.0), mm(4.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let mut seen = 0;
    let body = turned_away(&made, by, held, |_| {
        seen += 1;
        seen <= turned
    });
    let top = top_of(&body);
    (body, top)
}

/// `made`, 10 high, with its uprights that `pick` takes by their feet turned away by `by` past both
/// ends.
fn turned_away(
    made: &Brep,
    by: Vec3,
    held: Option<f64>,
    mut pick: impl FnMut(Point3) -> bool,
) -> Brep {
    let mut d = made.edit();
    for e in made.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a block's edge is a line");
        };
        let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
        if (p.z - q.z).abs() < 1.0 || !pick(p) {
            continue;
        }
        // knots at the ends of the post and halfway up it and past it
        let knots = [
            -10.0_f64, -10.0, -10.0, -10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 20.0, 20.0, 20.0,
        ];
        let way = (q - p) * 0.1;
        let points = (0..9)
            .map(|i| {
                let at = p + way * ((knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0);
                let past = knots[i] >= 10.0 || knots[i + 4] <= 0.0;
                (if past { at + by } else { at }).to_array()
            })
            .collect();
        let along = |t: &f64| interval.min() + t * 0.1 * (interval.max() - interval.min());
        let knots = knots.iter().map(along).collect();
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let geom = d.edge_mut(e.id()).unwrap();
        geom.shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval: *interval,
        };
        geom.accuracy = held.map(|h| {
            Arc::new(Recorded {
                acc: Accuracy::new(mm(h)).unwrap(),
                basis: Basis::Measured,
            })
        });
    }
    let made = d.finish(&Document::default()).map_err(|u| u.cause);
    made.unwrap().0
}

/// The top of a post 10 high.
fn top_of(body: &Brep) -> FaceId {
    let top = |s: &Surface| match s {
        Surface::Plane(p) => {
            let f = p.frame();
            f.z().as_vec().z.abs() > 0.5 && (f.origin().z - 10.0).abs() < 1e-9
        }
        _ => false,
    };
    body.faces().find(|f| top(f.surface())).unwrap().id()
}

/// The top moved by 2 and by -2: a block 6 x 4 as high as that, Full clean.
fn moves(turned: usize, by: Vec3, held: Option<f64>) {
    let (body, top) = post(turned, by, held);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [2.0, -2.0] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("{turned} turned, {held:?} held, by {d}, {proofs:?}");
            let made = move_faces(&body, &[top], Motion::Translate(Vec3::Z * d), &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let full = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                full.list.is_empty() && full.undecided.is_empty(),
                "{what}: {:?} open {:?}",
                full.list,
                full.undecided
            );
            let v = scx_mass::volume(
                &made,
                scx_mass::RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!((v - 24.0 * (10.0 + d)).abs() <= 1e-8, "{what}: {v}");
        }
    }
}

#[test]
fn a_top_moved_past_where_a_trim_was_fitted_meets_the_walls() {
    for turned in [1, 4] {
        moves(turned, Vec3::new(0.3, 0.2, 0.0), Some(1e-7));
    }
}

#[test]
fn so_does_one_whose_trim_records_nothing() {
    for turned in [1, 4] {
        moves(turned, Vec3::new(0.3, 0.2, 0.0), None);
    }
}

/// Uprights that drift off by less than the resolution above the post: the new corners are where the
/// walls and the top meet, not on the drifting curves, and the uprights run on along the walls.
#[test]
fn a_trim_that_drifts_past_its_run_is_not_followed() {
    let (body, top) = post(4, Vec3::new(6e-6, 5e-6, 0.0), None);
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = move_faces(&body, &[top], Motion::Translate(Vec3::Z * 8.0), &mut cx)
            .unwrap()
            .body;
        let off = |p: Point3| (p.x.min(6.0 - p.x).abs()).max(p.y.min(4.0 - p.y).abs());
        for e in made.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("an edge has a curve");
            };
            let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
            if (p.z - q.z).abs() < 1.0 {
                continue;
            }
            for i in 0..=20 {
                let t = f64::from(i) / 20.0;
                let at = curve.point(interval.min() + t * (interval.max() - interval.min()));
                assert!(off(at) <= 1e-6, "{proofs:?}: {at:?}");
            }
        }
    }
}

/// The other half of the preference: where a wall runs into a round, no section crosses the other
/// face at the corner, it only touches it. An upright that stands 5e-6 off both there, between a
/// tenth of the tolerance and all of it, still places the corner; one 3e-5 off does not.
#[test]
fn a_trim_within_the_tolerance_places_a_corner_no_section_crosses() {
    let doc = Document::default();
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(5.0, 1.0), p(5.0, 0.0), p(6.0, 1.0), Sense::Forward),
        Segment::line(p(6.0, 1.0), p(6.0, 4.0)),
        Segment::line(p(6.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    let made = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
    let made = made.unwrap().body;
    let joint = |p: Point3| (p.x - 5.0).abs() < 1e-9 && p.y.abs() < 1e-9;
    let level = 24.0 - (1.0 - std::f64::consts::FRAC_PI_4);
    for off in [5e-6, 3e-5] {
        // 2 past the post the cubic has gone 0.016 of its way off
        let body = turned_away(&made, Vec3::new(0.0, off / 0.016, 0.0), None, joint);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let up = Motion::Translate(Vec3::Z * 2.0);
            let moved = move_faces(&body, &[top_of(&body)], up, &mut cx);
            let Ok(moved) = moved else {
                assert!(off > 1e-5, "{proofs:?} refused");
                continue;
            };
            let moved = moved.body;
            let full = scx_check::check(&moved, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                full.list.is_empty() && full.undecided.is_empty(),
                "{full:?}"
            );
            let near = Point3::new(5.0, 0.0, 12.0);
            let corner = moved.vertices().map(|v| v.point().distance(near));
            let corner = corner.fold(f64::INFINITY, f64::min);
            assert!(corner <= 1e-5, "{off} {proofs:?}: {corner}");
            assert_eq!(
                off < 1e-5,
                (corner - off).abs() < 1e-9,
                "{proofs:?}: {corner}"
            );
            let bar = scx_mass::RelAccuracy::new(1e-10).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = scx_mass::volume(&moved, bar, &mut scratch, &mut budget, &Stop::new());
            let v = v.unwrap().value;
            assert!((v - 12.0 * level).abs() <= 1e-3, "{proofs:?}: {v}");
        }
    }
}
