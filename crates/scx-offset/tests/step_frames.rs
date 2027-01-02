// Written for solidcorex. Apache-2.0.
//! A step's tread offset past its top, read the same in any frame (row PF4079).
//!
//! The L-section bar of `step_landing` with its riser 3 zones tall, its tread offset up past
//! the top by 1.5 to 8 zones, or its top offset down past the tread as far. The replacement
//! refuses (the tread passes the top) and the planar winding route builds the step's eight
//! faces, the riser turned over. In the world frame that was exact; turned and moved, the
//! riser's edges and the side faces' edges along them were read as crossing at an angle no
//! wider than their rounding, cutting a piece under the zone (a `FeatureRemoved` warning
//! with nothing removed), and a piece read on the seam where the tread and top project one
//! over the other was counted on neither side (`TopologyChanges`). Every frame now builds
//! the world frame's body: eight faces, no record, the volume to rounding, and the riser said
//! to be used up where the top comes down past the tread.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_brep::op::WarningKind;
use scx_brep::{Brep, Document, Entity};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{extrude_xy, face_at, mm, polygon, sound, vol, with_cx};

/// The frames the step is read in: the world, turned 0.7 about `(1, 2, 3)` and moved, turned
/// about an axis off the origin, turned about `(1, 1, 1)`, and turned and moved about 8e3 out.
fn frames() -> Vec<(&'static str, Affine)> {
    let o = Point3::new(0.0, 0.0, 0.0);
    let turn = Affine::rotation(o, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    vec![
        ("world", Affine::IDENTITY),
        (
            "turned",
            Affine::translation(Vec3::new(3.0, -2.0, 5.0)) * turn,
        ),
        ("turned at the origin", turn),
        (
            "turned and moved",
            Affine::translation(Vec3::new(10.0, 20.0, 30.0)) * turn,
        ),
        (
            "turned about an axis off the origin",
            Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 0.0, 1.0), 0.7).unwrap(),
        ),
        (
            "turned about (1, 1, 1)",
            Affine::translation(Vec3::new(1.0, 2.0, 3.0))
                * Affine::rotation(o, Vec3::new(1.0, 1.0, 1.0), 0.7).unwrap(),
        ),
        ("far", Affine::translation(Vec3::new(8e3, -5e3, 3e3)) * turn),
    ]
}

fn mapped(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn at(a: &Affine, p: [f64; 3]) -> [f64; 3] {
    a.apply(Point3::new(p[0], p[1], p[2])).to_array()
}

#[test]
fn a_tread_offset_past_its_top_builds_the_same_step_in_every_frame() {
    let zone = Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let bar = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    for (name, a) in frames() {
        let b = mapped(&bar, &a);
        let tread = face_at(&b, at(&a, [15.0, 10.0, 5.0]));
        let topf = face_at(&b, at(&a, [5.0, top, 5.0]));
        let riser = Entity::Face(face_at(&b, at(&a, [10.0, 10.0 + 1.5 * zone, 5.0])));
        // past by k zones: the tread up by 3 + k, or the top down as far
        for k in [1.5, 2.0, 3.0, 5.0, 8.0] {
            let d = (3.0 + k) * zone;
            for (what, face, dist, truth) in [
                (
                    "tread up",
                    tread,
                    d,
                    10.0 * (20.0 * (10.0 + d) + 10.0 * (top - 10.0 - d)),
                ),
                (
                    "top down",
                    topf,
                    -d,
                    10.0 * (20.0 * 10.0 + 10.0 * (top - 10.0 - d)),
                ),
            ] {
                let case = format!("{name}: {what} past by {k} zones");
                let done = with_cx(|cx| offset_faces(&b, &[(face, mm(dist))], Join::Extend, cx))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                // The top goes down on its own footprint: the riser is used up at the tread, and
                // the wall below it is the cut's (row PF7500). The tread going up turns the
                // riser over, which stays. The face passed is left standing, k zones off (row
                // PF8520).
                let (left, rest): (Vec<_>, Vec<_>) = done
                    .report
                    .warnings
                    .iter()
                    // So close to the end that no point tells what is left there.
                    .filter(|w| w.kind != WarningKind::EndNotDecided)
                    .partition(|w| matches!(w.kind, WarningKind::LeftStanding { .. }));
                let passed = if dist < 0.0 { tread } else { topf };
                let off = |w: &scx_brep::op::Warning| match w.kind {
                    WarningKind::LeftStanding {
                        above, passed: p, ..
                    } => p == passed && (above.mm() + dist.signum() * k * zone).abs() < 1e-9,
                    _ => false,
                };
                assert!(left.len() == 1 && off(left[0]), "{case}: {left:?}");
                let used = rest.iter().map(|w| match w.kind {
                    WarningKind::FaceUsedUp {
                        after: Some(after),
                        others: 0,
                        ..
                    } if (after.mm() - 3.0 * zone).abs() < 1e-9 => w.entity,
                    _ => panic!("{case}: {w:?}"),
                });
                let want: &[Entity] = if dist < 0.0 { &[riser] } else { &[] };
                assert_eq!(used.collect::<Vec<_>>(), want, "{case}");
                assert!(
                    done.body.removed().is_empty(),
                    "{case}: {:?}",
                    done.body.removed()
                );
                assert_eq!(done.body.faces().len(), 8, "{case}");
                sound(&case, &done.body);
                let v = vol(&done.body);
                assert!(
                    ((v - truth) / truth).abs() < 1e-10,
                    "{case}: {v} against {truth}"
                );
            }
        }
    }
}
