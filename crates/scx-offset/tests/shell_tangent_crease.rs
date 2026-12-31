// Written for solidcorex. Apache-2.0.
//! A crease creased at both ends and tangent inside it, without turning (row PF3961,
//! SolidCraft's forms prototype: two patches of a form crease by about 3 degrees at the
//! corners and are tangent at their inner knots). A smooth loft of a house-shaped pentagon
//! whose roof flattens at the middle section: the side faces either side of the roof's ridge
//! crease convex at the bottom and the top and are tangent at the middle, and the turn about
//! the ridge keeps its sign. Shelled closed inward, their offsets cross along the crease but
//! touch at the middle, where the section across it is singular; the meet starts there,
//! carried, and is solved at stations both ways (PF2468's route), owing
//! `Owed::CreaseStations`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::Segment;

const HEIGHT: f64 = 20.0;
const WALL: f64 = 1.0;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A 20 square with a roof of height `roof` over its far side, at height `z`
/// (counter-clockwise from above; `roof` 0 leaves the ridge's corner straight).
fn house(roof: f64, z: f64) -> Section {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [10.0, 20.0 + roof],
        [0.0, 20.0],
    ];
    let n = pts.len();
    let segments = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Section::new(frame, segments)
}

/// The house lofted smooth through its bottom, a middle with a flat roof and its top.
fn ridge() -> Brep {
    let sections = [
        house(3.0, 0.0),
        house(0.0, 0.5 * HEIGHT),
        house(3.0, HEIGHT),
    ];
    loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges of `b` met at stations.
fn met(b: &Brep) -> Vec<[FaceId; 2]> {
    let warned = scx_brep::op::sampled_warnings(b);
    b.edges()
        .filter(|e| {
            warned.iter().any(|w| {
                w.entity == Entity::Edge(e.id())
                    && matches!(
                        w.kind,
                        scx_brep::op::WarningKind::Sampled {
                            owed: Owed::CreaseStations
                        }
                    )
            })
        })
        .filter_map(|e| {
            let f: Vec<FaceId> = e.uses().map(|u| u.face().id()).collect();
            Some([*f.first()?, *f.get(1)?])
        })
        .collect()
}

/// The loft shells closed inward: two shells, the ridge met at stations, and the Full check
/// finds nothing wrong (it leaves undecided only the pair either side of the ridge, which
/// touch at the middle).
#[test]
fn a_ridge_creased_at_its_ends_and_tangent_between_shells_inward() {
    let b = ridge();
    let out = with_cx(|cx| shell(&b, &[], Length::from_mm(-WALL), Join::Extend, cx))
        .unwrap()
        .body;
    // the cavity is a second solid's shell (its void and its face sides, as the body's)
    assert_eq!(out.shells().count(), 2 * b.shells().count());
    assert_eq!(out.faces().count(), 2 * b.faces().count());
    assert_eq!(out.edges().count(), 2 * b.edges().count());
    let met = met(&out);
    assert!(!met.is_empty(), "the ridge is met at stations");
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    for u in &found.undecided {
        let pair = match u {
            scx_check::Undecided::FacesCross { a, b, .. }
            | scx_check::Undecided::SsiRefused { a, b, .. } => [*a, *b],
            other => panic!("{other:?}"),
        };
        assert!(
            met.iter().any(|m| *m == pair || [m[1], m[0]] == pair),
            "{u:?} is not across a crease met at stations"
        );
    }
    // The pin's shell of the same loft (1dd23931a8, degree 2 across the three sections):
    // 14 faces, valid, and this volume. The cavity's walls stand within the approximation
    // tolerance (5e-6) of the exact offsets, over less than 2600 mm2 of wall (the loft's own
    // faces: about 85 x 20 round the sides, 430 at each end), so the volumes agree within
    // 5e-6 x 2600.
    let pin = 2_230.748_706_630_4;
    let v = vol(&out);
    assert!((v - pin).abs() <= 5e-6 * 2600.0, "{v} != {pin}");
}

/// The loft shelled closed outward (+1, PF3961 fix round): the ridge's offsets now meet
/// outside it, and the meet's cubic bends sharply between its stations just past the crease's
/// start, beside the joint there (1.06e-5 off the offsets at t = -0.001, where the odd
/// stations read 4.4e-6). Its record is read densely against the offsets, so it covers
/// that: the Full check finds nothing wrong (the record was 9.4e-6 and the edge
/// `EdgeOffFace` 1.007e-5 past the zone), and the edge lies within its record of both faces
/// at every one of 4000 points along it. The pin refuses this shell (1dd23931a8: its
/// surface approximation ends 4.8e-5 off), so there is no pin volume.
#[test]
fn a_ridge_creased_at_its_ends_and_tangent_between_shells_outward_within_its_record() {
    let b = ridge();
    let out = with_cx(|cx| shell(&b, &[], Length::from_mm(WALL), Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(out.shells().count(), 2 * b.shells().count());
    assert_eq!(out.faces().count(), 2 * b.faces().count());
    let met = met(&out);
    assert!(!met.is_empty(), "the ridge is met at stations");
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    for u in &found.undecided {
        let pair = match u {
            scx_check::Undecided::FacesCross { a, b, .. }
            | scx_check::Undecided::SsiRefused { a, b, .. } => [*a, *b],
            other => panic!("{other:?}"),
        };
        assert!(
            met.iter().any(|m| *m == pair || [m[1], m[0]] == pair),
            "{u:?} is not across a crease met at stations"
        );
    }
    // every met edge lies within its record of both its faces, read far more densely than
    // the stations
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let mut checked = 0;
    for e in out.edges() {
        let ends: Vec<FaceId> = e.uses().map(|u| u.face().id()).collect();
        if !met.iter().any(|m| m[..] == ends[..]) {
            continue;
        }
        let acc = e.accuracy().unwrap().acc.length().mm();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a met edge is a curve")
        };
        for u in e.uses() {
            let s = u.face().surface();
            for k in 0..=4000 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4000.0;
                let p = curve.point(t);
                let d = s
                    .invert(p, None, None, &mut budget, &stop)
                    .unwrap()
                    .foot()
                    .distance;
                assert!(d <= acc, "{:?} at {t}: {d:e} off, record {acc:e}", e.id());
            }
        }
        checked += 1;
    }
    assert!(checked > 0);
}
