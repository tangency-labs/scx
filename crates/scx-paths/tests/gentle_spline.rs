// Written for solidcorex. Apache-2.0.
//! A section with straight sides swept along a spline that hardly bends (scx#3826). Its walls are flat to
//! within the resolution, the one along the bend sooner than its neighbours, and the edge between two
//! such keeps its curve: a wall is a plane only where that curve lies on it for the writer.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_make::{PathFrame, Shape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSweepCause, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The triangle (0, 0), (1.5, 0), (0, 1.5) along the spline through (0, 0, 0), (5, s, 0) and
/// (10, 4 s, 0), of the radius `12.5 / s`.
fn swept(radius: f64, proofs: Proofs) -> Result<Brep, PathSweepCause> {
    let sag = 12.5 / radius;
    let fit = [[0.0, 0.0], [5.0, sag], [10.0, 4.0 * sag]].map(|[x, y]| Point3::new(x, y, 0.0));
    let pieces = vec![PathPiece::Spline {
        fit: fit.to_vec(),
        reversed: false,
    }];
    along(&PointPath { pieces }, proofs)
}

/// The triangle along `path`.
fn along(path: &PointPath, proofs: Proofs) -> Result<Brep, PathSweepCause> {
    let along = path.segs().unwrap().first().unwrap().tangents().unwrap().0;
    let at = [[0.0, 0.0], [1.5, 0.0], [0.0, 1.5]].map(|[x, y]| Point2::new(x, y));
    let next = at.iter().cycle().skip(1);
    let sides = at.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
    let doc = Document::default();
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, along, Vec3::Z).unwrap();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (frame, mut budget) = (PathFrame::Shaped(Shape::PLAIN), Budget::unlimited());
    Ok(sweep_point_path(&region, &plane, path, &frame, &mut cx, &mut budget)?.body)
}

/// Every radius builds, with how many of the five faces are planes: the two ends, and of the three walls
/// those whose curves lie on theirs.
#[test]
fn a_triangle_along_a_spline_that_hardly_bends() {
    let mut failed = Vec::new();
    for radius in [
        1e4, 1e5, 2e5, 3e5, 4e5, 5e5, 6e5, 8e5, 1e6, 1.2e6, 1.4e6, 1.5e6, 2e6, 5e6, 1e8,
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = match swept(radius, proofs) {
                Ok(body) => body,
                Err(e) => {
                    failed.push(format!("{radius} {proofs:?}: {e:?}"));
                    continue;
                }
            };
            let flat = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)));
            let flat = flat.count();
            // as they were before: none of the walls beside a curve off them, all of a straight one's
            if (radius <= 4e5 && flat != 3) || (radius >= 1.5e6 && flat != body.faces().len()) {
                failed.push(format!("{radius} {proofs:?}: {flat} planes"));
            }
            let (doc, settings, stop) = (
                Document::default(),
                Settings::new().with_proofs(Proofs::Prove),
                Stop::new(),
            );
            let mut scratch = Scratch::new();
            let report = {
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                check(&body, &mut cx, Scope::Full).unwrap()
            };
            let open = proofs == Proofs::Prove && !report.undecided.is_empty();
            if !report.list.is_empty() || open || report.class != Class::Solid {
                failed.push(format!(
                    "{radius} {proofs:?}: {:?} {:?} {:?}",
                    report.class, report.list, report.undecided
                ));
            }
            let accuracy = RelAccuracy::new(1e-10).unwrap();
            let got = volume(
                &body,
                accuracy,
                &mut scratch,
                &mut Budget::unlimited(),
                &stop,
            );
            let got = got.unwrap().value;
            // The area times the length, less what the bend takes off a section within 1.5 of the path. A
            // wall that is a plane may be off by the resolution, over the walls' area at most.
            let walls = 10.0 * (3.0 + 1.5 * 2_f64.sqrt());
            if (got - 11.25).abs() > 11.25 * 1.5 / radius + 1e-5 * walls {
                failed.push(format!("{radius} {proofs:?}: {got}"));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A straight path keeps its planes, drawn as a line and as a spline.
#[test]
fn a_triangle_along_a_straight_path_has_planes_alone() {
    let on = |x: f64| Point3::new(x, 0.0, 0.0);
    let fit = vec![on(0.0), on(5.0), on(10.0)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for piece in [
            PathPiece::Polyline(vec![on(0.0), on(10.0)]),
            PathPiece::Spline {
                fit: fit.clone(),
                reversed: false,
            },
        ] {
            let what = format!("{piece:?} {proofs:?}");
            let pieces = vec![piece];
            let body =
                along(&PointPath { pieces }, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let plane = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
            assert!(body.faces().all(plane), "{what}");
        }
    }
}
