// Written for solidcorex. Apache-2.0.
//! A ruled loft whose crease turns from concave to convex partway up, shelled open at its top
//! (row PF2468, SolidCraft's lofts of two random polygons): a vertex of the bottom polygon
//! that turns right and the same vertex of the top one turning left leave the two side faces
//! at their ruling tangent at one point inside it. Their offsets touch there, so the nets'
//! section is not certified near it; the crease is met on the exact offsets, station by
//! station from that point both ways (PF1511's route), and owes `Owed::CreaseStations`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId};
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

const HEIGHT: f64 = 40.0;
const WALL: f64 = 2.0;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A closed polygon at height `z`, its corners in order (counter-clockwise from above).
fn polygon(pts: &[[f64; 2]], z: f64) -> Section {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let n = pts.len();
    let segments = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Section::new(frame, segments)
}

/// A square 30 wide with a dent at the middle of its far side at the bottom (`(15, 27)`, a
/// concave corner) and a bump there at the top (`(15, 34)`, convex), lofted ruled: the side
/// faces either side of that corner's ruling are tangent at one point of it, a quarter of the
/// way up or so, where the turn about the ruling (`-90` at the bottom, `+120` at the top)
/// changes sign. With the top face.
fn turning() -> (Brep, FaceId) {
    let bottom = polygon(
        &[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 30.0],
            [15.0, 27.0],
            [0.0, 30.0],
        ],
        0.0,
    );
    let top = polygon(
        &[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 30.0],
            [15.0, 34.0],
            [0.0, 30.0],
        ],
        HEIGHT,
    );
    let made = loft(
        &[bottom, top],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (made.body, made.faces.end.unwrap())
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

/// The loft shells, open at its top, with the turning crease met at stations.
#[test]
fn a_loft_whose_crease_turns_convex_partway_up_shells() {
    let (b, top) = turning();
    let out = with_cx(|cx| shell(&b, &[top], Length::from_mm(-WALL), Join::Extend, cx))
        .unwrap()
        .body;
    let owed: Vec<Entity> = scx_brep::op::sampled_warnings(&out)
        .into_iter()
        .filter(|w| {
            matches!(
                w.kind,
                scx_brep::op::WarningKind::Sampled {
                    owed: Owed::CreaseStations
                }
            )
        })
        .map(|w| w.entity)
        .collect();
    assert!(!owed.is_empty(), "the turning crease is met at stations");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    // The pin's shell of the same loft (ba1011fe0d, certify on and off alike): 13 faces and
    // this volume. The cavity's walls stand within the approximation tolerance (5e-6) of the
    // exact offsets, over less than 7000 mm2 of wall (the loft's own faces: 121 x 40 round
    // the sides, 900 across the bottom), so the volumes agree within 5e-6 x 7000.
    let pin = 10_263.383_546_714_389;
    let v = vol(&out);
    assert!((v - pin).abs() <= 5e-6 * 7000.0, "{v} != {pin}");
    assert_eq!(out.faces().count(), 13);
}

/// The Full check finds nothing wrong with the shell; it leaves undecided only the pair of
/// cavity faces either side of the crease met at stations, which touch where the crease turns
/// (their crossing is not settled there; the meet owes its proof, `Owed::CreaseStations`).
#[test]
fn the_shell_of_the_turning_crease_checks_but_for_the_touching_pair() {
    let (b, top) = turning();
    let out = with_cx(|cx| shell(&b, &[top], Length::from_mm(-WALL), Join::Extend, cx))
        .unwrap()
        .body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(found.list.is_empty(), "{:?}", found.list);
    let met: Vec<[FaceId; 2]> = out
        .edges()
        .filter(|e| {
            scx_brep::op::sampled_warnings(&out).iter().any(|w| {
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
        .collect();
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
}
