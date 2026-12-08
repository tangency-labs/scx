// Written for solidcorex. Apache-2.0.
//! Gap closure (research 72 §14.17, MA2): a body whose trims carry a recorded accuracy
//! ([`scx_testkit::bodies::loose`]) is measured with each such use closed onto its edge's
//! curve, so it holds its closed form where the same body unclosed leaks to first order in
//! the gap; a use with none costs nothing.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, Draft, FaceId};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_testkit::bodies::{Invariant, Kind, broken, loose};
use scx_testkit::solid;

/// `draft` finished.
fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `draft` finished under a resolution that covers its gaps, with every recorded accuracy
/// forgotten: the same pcurves, read as exact (what a measure with no closure would see).
fn open(d: Draft) -> Brep {
    let res = Resolution::new(Length::from_mm(0.1)).unwrap();
    unclosed(d)
        .finish(&Document::with_resolution(res))
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn unclosed(mut d: Draft) -> Draft {
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        for lp in &mut d.face_mut(f).unwrap().loops {
            for u in &mut lp.uses {
                u.bound = None;
            }
        }
    }
    d
}

fn measure(b: &Brep, acc: f64, about: Point3) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(acc).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn vol(b: &Brep, acc: f64) -> (f64, u64) {
    let mut budget = Budget::unlimited();
    let v = volume(
        b,
        RelAccuracy::new(acc).unwrap(),
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    (v.value, budget.used())
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// A block of unit sides with every pcurve 0.02 off its edge: closed it is the unit block
/// to rounding (the strips and fans lie in each face's plane, so close the faces to the
/// edges exactly), unclosed it is 1.5 percent out, and its first moments differ with
/// the reference.
#[test]
fn a_loose_block_closes_to_its_closed_form() {
    let want = solid::block(1.0, 1.0, 1.0).unwrap();
    for offset in [1e-2, 2e-2, 1e-4] {
        let d = loose(Kind::Block, 0, 1, offset).unwrap();
        let open = open(d.clone());
        let closed = finish(d);
        let m = measure(&closed, 1e-9, ORIGIN);
        let miss = (m.volume - want.moments.volume).abs();
        assert!(
            miss <= 1e-12,
            "offset {offset}: volume {} miss {miss:e}",
            m.volume
        );
        for i in 0..3 {
            let f = [m.first.x, m.first.y, m.first.z][i];
            assert!((f - want.moments.first[i]).abs() <= 1e-12, "first {i}: {f}");
        }
        let s = m.second;
        let got = [[s.xx, s.xy, s.zx], [s.xy, s.yy, s.yz], [s.zx, s.yz, s.zz]];
        for i in 0..3 {
            for j in 0..3 {
                let miss = (got[i][j] - want.moments.second[i][j]).abs();
                assert!(miss <= 1e-12, "second {i}{j}: miss {miss:e}");
            }
        }
        // The same body unclosed leaks to first order in the gap.
        let leak = (measure(&open, 1e-9, ORIGIN).volume - 1.0).abs();
        assert!(leak >= 0.5 * offset, "offset {offset}: leak {leak:e}");
        // The origin does not matter once closed.
        let far = measure(&closed, 1e-9, Point3::new(5.0, -7.0, 3.0));
        assert!((far.volume - 1.0).abs() <= 1e-12);
    }
}

/// An edge recorded on one of its uses is closed on both: the loose block with every second
/// record forgotten is still the unit block, from any origin. Closed on the recorded uses
/// alone it would leak to first order in the gap.
#[test]
fn an_edge_recorded_on_one_side_is_closed_on_both() {
    let offset = 1e-2;
    let mut d = loose(Kind::Block, 0, 1, offset).unwrap();
    let mut seen = std::collections::BTreeSet::new();
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            if !seen.insert(u.edge) {
                u.bound = None;
            }
        }
    }
    let res = Resolution::new(Length::from_mm(0.1)).unwrap();
    let (b, _) = d
        .finish(&Document::with_resolution(res))
        .map_err(|u| u.cause)
        .unwrap();
    for about in [ORIGIN, Point3::new(5.0, -7.0, 3.0)] {
        let v = measure(&b, 1e-9, about).volume;
        assert!((v - 1.0).abs() <= 1e-12, "{v}");
    }
}

/// An edge whose record is on itself alone is closed on its uses (PF1581): a Sampled curve's
/// deviation is recorded on its edge and covers both pcurves' images (BO40a), which carry no
/// bound of their own and may stand up to the zone off the curve. The loose block, its uses
/// within the zone and each use's bound moved onto its edge, is the unit block from any
/// reference. With the edges' records ignored (main before PF1581, here the same body with
/// them cleared) its volume leaks to first order in the gap and moves with the reference: by
/// 6.0e-4 for the block and 2.0e-3 for the cylinder over these references, at a gap of 5e-6.
#[test]
fn an_edge_recorded_on_itself_alone_is_closed() {
    let offset = 5e-6;
    let edge_only = |kind: Kind, keep: bool| {
        let mut d = loose(kind, 0, 2, offset).unwrap();
        // The top face's pcurves put back on their edges, so the gaps are not alike top and
        // bottom and the faces' area vectors do not cancel along `z`, which the volume's
        // flux reads.
        let exact = loose(kind, 0, 2, 0.0).unwrap();
        let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
        let top = *faces
            .iter()
            .max_by(|&&a, &&b| {
                // The lowest of the face's pcurves' starts.
                let z = |f| {
                    let face = exact.face(f).unwrap();
                    face.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .filter_map(|u| match u.geom() {
                            scx_brep::UseGeom::Pcurve { curve, interval } => {
                                Some(face.surface().point(curve.point(interval.min())).z)
                            }
                            scx_brep::UseGeom::Point(_) => None,
                        })
                        .fold(f64::INFINITY, f64::min)
                };
                z(a).total_cmp(&z(b))
            })
            .unwrap();
        d.face_mut(top).unwrap().loops = exact.face(top).unwrap().record().loops.clone();
        let mut on_edge = std::collections::BTreeMap::new();
        for f in faces {
            for u in d
                .face_mut(f)
                .unwrap()
                .loops
                .iter_mut()
                .flat_map(|l| &mut l.uses)
            {
                if let Some(b) = u.bound.take() {
                    let w: &mut f64 = on_edge.entry(u.edge).or_insert(0.0);
                    *w = w.max(b.acc.reveal_length().mm());
                }
            }
        }
        for (&e, &w) in &on_edge {
            d.edge_mut(e).unwrap().accuracy = keep.then(|| {
                std::sync::Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(w)).unwrap(),
                    basis: Basis::Measured,
                })
            });
        }
        let b = finish(d);
        assert!(b.faces().all(|f| {
            f.loops()
                .flat_map(|l| l.uses())
                .all(|u| u.bound().is_none())
        }));
        assert!(b.edges().all(|e| e.accuracy().is_some() == keep));
        b
    };
    let abouts = [
        ORIGIN,
        Point3::new(5.0, -7.0, 3.0),
        Point3::new(-40.0, 25.0, 60.0),
    ];
    for (kind, want) in [
        (Kind::Block, solid::block(1.0, 1.0, 1.0).unwrap()),
        (Kind::Cylinder, solid::cylinder(1.0, 2.0).unwrap()),
    ] {
        let want = want.moments.volume;
        let name = kind.name();
        let unread = edge_only(kind, false);
        let leaks: Vec<f64> = abouts
            .iter()
            .map(|&about| measure(&unread, 1e-12, about).volume - want)
            .collect();
        let spread = leaks.iter().fold(f64::NEG_INFINITY, |m, &l| m.max(l))
            - leaks.iter().fold(f64::INFINITY, |m, &l| m.min(l));
        assert!(spread >= 10.0 * offset, "{name}: {leaks:?}");
        let b = edge_only(kind, true);
        for about in abouts {
            let m = measure(&b, 1e-12, about);
            let miss = (m.volume - want).abs();
            assert!(miss <= 1e-12, "{name} about {about:?}: miss {miss:e}");
            assert!(m.error.volume <= 1e-8, "{name}: {:e}", m.error.volume);
        }
    }
}

/// A gap wider than its edge's records shows in the error: each edge of the loose block
/// recorded at 1e-6 on one use and, at `offset`, at nothing on the other. The closure still
/// meets at the edges, but the error holds the tube of the width it found, not of the record.
#[test]
fn a_gap_wider_than_its_record_widens_the_error() {
    let offset = 1e-2;
    let one_sided = |record: f64| {
        let mut d = loose(Kind::Block, 0, 1, offset).unwrap();
        let mut seen = std::collections::BTreeSet::new();
        let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
        for f in faces {
            for u in d
                .face_mut(f)
                .unwrap()
                .loops
                .iter_mut()
                .flat_map(|l| &mut l.uses)
            {
                u.bound = seen.insert(u.edge).then(|| {
                    std::sync::Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(record)).unwrap(),
                        basis: Basis::Measured,
                    })
                });
            }
        }
        let res = Resolution::new(Length::from_mm(0.1)).unwrap();
        d.finish(&Document::with_resolution(res))
            .map_err(|u| u.cause)
            .unwrap()
            .0
    };
    let told = measure(&one_sided(2.0 * offset), 1e-9, ORIGIN);
    let untold = measure(&one_sided(1e-6), 1e-9, ORIGIN);
    // The 24 uses' tubes: a unit length each, at most a unit from the reference.
    let tube = std::f64::consts::PI * offset * offset;
    assert!(untold.error.volume >= tube, "{:e}", untold.error.volume);
    assert!(told.error.volume >= untold.error.volume);
    assert!((untold.volume - 1.0).abs() <= untold.error.volume);
}

/// The pin's `a_cubes_strips_close_in_one_piece_per_edge_use`: on a cube each strip is
/// polynomial of degree at most 4 along its use, which the 7-point Kronrod rule integrates
/// in one piece, so the closure adds 7 evaluations per use and nothing else.
#[test]
fn a_cubes_strips_close_in_one_piece_per_edge_use() {
    let d = loose(Kind::Block, 0, 1, 1e-2).unwrap();
    let closed = finish(d.clone());
    let open = open(d);
    let (_, with) = vol(&closed, 1e-9);
    let (_, without) = vol(&open, 1e-9);
    // 6 faces x 4 uses, 7 evaluations each.
    assert_eq!(with - without, 24 * 7);
}

/// A use with no recorded accuracy costs nothing: a valid body's work is the same with the
/// closure in (the pin's gap closure had no such case: it closed every face).
#[test]
fn an_exact_body_pays_nothing() {
    let d = scx_testkit::bodies::generate(Kind::Block, 0, 1)
        .unwrap()
        .draft;
    let b = finish(d);
    // 6 faces x 4 uses' Green integrals only, each straight use on its plane one 3-point
    // Gauss piece over inner ones of one piece each (PF56, pin #23863; 378 with PF958's
    // 5-point inner rule, 798 with MA1's 15-point one).
    assert_eq!(vol(&b, 1e-9).1, 126);
}

/// A cylinder and a cone (with its apex pole) whose lines and circles are off their edges
/// (the walls' lines by an arc, the caps' circles by their radius): the closed volume is
/// within its stated error of the closed form and far nearer than the unclosed; the error
/// includes the tube the closure cannot count. (A cone's trims are held to the resolution
/// by `finish` at its poles, so its offset is smaller.)
#[test]
fn a_loose_curved_body_holds_within_its_stated_error() {
    for (kind, want, offset) in [
        (Kind::Cylinder, solid::cylinder(1.0, 2.0).unwrap(), 1e-3),
        (Kind::Cone, solid::cone(1.0, 0.0, 1.0).unwrap(), 1e-5),
    ] {
        let d = loose(kind, 0, 2, offset).unwrap();
        let open = open(d.clone());
        let closed = finish(d);
        let m = measure(&closed, 1e-9, ORIGIN);
        let miss = (m.volume - want.moments.volume).abs();
        let leak = (measure(&open, 1e-9, ORIGIN).volume - want.moments.volume).abs();
        let name = kind.name();
        assert!(
            miss <= m.error.volume,
            "{name}: miss {miss:e} not covered by {:e}",
            m.error.volume
        );
        assert!(miss <= 1e-12, "{name}: miss {miss:e}");
        assert!(leak >= 0.1 * offset, "{name}: unclosed leak {leak:e}");
        // The closure's tube is in the stated error: more than the exact body's.
        let exact = measure(&finish(loose(kind, 0, 2, 0.0).unwrap()), 1e-9, ORIGIN);
        assert!(m.error.volume > 10.0 * exact.error.volume, "{name}");
    }
}

/// A8 of research 72 §10: a pcurve recorded with no accuracy that is off its edge is not a
/// gap to close but a defect, and `finish` refuses it before a measure sees it.
#[test]
fn an_exact_pcurve_off_its_edge_is_refused_by_finish() {
    let d = broken(Invariant::PcurveOffEdge, 0, 1).unwrap().unwrap();
    assert!(d.finish(&Document::default()).is_err());
}
