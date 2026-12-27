// Written for solidcorex. Apache-2.0.
//! `delete_faces_within` (row `PT39`): a ring groove's supports given a reach, against the
//! closed form of the reach that closes the gap, and the retry with that reach against the
//! closed-form volume of the filled shaft.
//!
//! The grooves are the pin's (`issue_3218_defeature_limits.rs`): shafts turned about `z`,
//! the faces between `z = 8` and `z = 12` deleted, so the rims are `gap = 4` apart.
//!
//! - **Square** (one cylinder `r = 5` above and below): the axial runs must cover the gap;
//!   reaches `(0.25, 0.25)` fall `3.5` short and each takes half, `(2, 2)`; `(0.25, 1.25)`
//!   gives `(1.5, 2.5)`.
//! - **Taper** (one cone `r = 5 + z / 10`): reaches run along the slant, `hypot(0.1, 1)` per
//!   unit of axis; the sufficient pair's axial runs cover the gap after rounding.
//! - **Cylinder and cone** (`r = 5` below, `r = 5 + (z - 10) / 4` above): the meridians meet
//!   at `z = 10`, so `2` below and `2 hypot(0.25, 1)` above are enough.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;

use common::{and_mirrored, class, doc, mm, with_cx};
use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    DeleteRefusal, Deleted, LocalError, LocalRefusal, NoClosure, SupportReach, delete_faces_within,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const PI: f64 = core::f64::consts::PI;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A shaft turned about `z` from `(radius, z)` points, counter-clockwise.
fn turned(pts: &[(f64, f64)]) -> Brep {
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The groove's faces (inside `8 <= z <= 12`) and its two supports, lower first.
fn groove(b: &Brep) -> (Vec<FaceId>, [FaceId; 2]) {
    let band = |f: &scx_brep::Face<'_>| {
        let x = f.bounding_box().unwrap();
        (x.min().z, x.max().z)
    };
    let gone = b
        .faces()
        .filter(|f| {
            let (lo, hi) = band(f);
            lo > 8.0 - 1e-3 && hi < 12.0 + 1e-3
        })
        .map(scx_brep::Face::id)
        .collect();
    let wall = |want: fn(f64, f64) -> bool| {
        b.faces()
            .find(|f| {
                let (lo, hi) = band(f);
                !matches!(f.surface(), Surface::Plane(_)) && want(lo, hi)
            })
            .unwrap()
            .id()
    };
    let lower = wall(|lo, hi| hi < 8.0 + 1e-3 && lo < 1.0);
    let upper = wall(|lo, hi| lo > 12.0 - 1e-3 && hi > 19.0);
    (gone, [lower, upper])
}

const SQUARE: [(f64, f64); 8] = [
    (0.0, 0.0),
    (5.0, 0.0),
    (5.0, 8.0),
    (4.0, 8.0),
    (4.0, 12.0),
    (5.0, 12.0),
    (5.0, 20.0),
    (0.0, 20.0),
];

const TAPERED: [(f64, f64); 8] = [
    (0.0, 0.0),
    (5.0, 0.0),
    (5.8, 8.0),
    (4.8, 8.0),
    (5.2, 12.0),
    (6.2, 12.0),
    (7.0, 20.0),
    (0.0, 20.0),
];

const CYLINDER_CONE: [(f64, f64); 8] = [
    (0.0, 0.0),
    (5.0, 0.0),
    (5.0, 8.0),
    (4.0, 8.0),
    (4.0, 12.0),
    (5.5, 12.0),
    (7.5, 20.0),
    (0.0, 20.0),
];

fn within(
    b: &Brep,
    faces: &[FaceId],
    reach: &[(FaceId, f64)],
) -> Result<Done<Deleted>, LocalError> {
    let reach: BTreeMap<FaceId, Length> = reach.iter().map(|&(f, l)| (f, mm(l))).collect();
    with_cx(|cx| delete_faces_within(b, faces, &reach, cx))
}

/// The refusal's sufficient reach, lower support first, after checking it reports what was
/// given.
fn sufficient(b: &Brep, faces: &[FaceId], s: [FaceId; 2], given: [f64; 2]) -> [f64; 2] {
    let err = within(b, faces, &[(s[0], given[0]), (s[1], given[1])]).unwrap_err();
    let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
        faces: named,
        supports,
    })) = err
    else {
        panic!("{err:?}");
    };
    let mut sorted = faces.to_vec();
    sorted.sort_unstable();
    assert_eq!(named, sorted);
    let of = |f: FaceId| -> SupportReach { *supports.iter().find(|r| r.face == f).unwrap() };
    let [lo, hi] = [of(s[0]), of(s[1])];
    assert_eq!(lo.available, Some(mm(given[0])));
    assert_eq!(hi.available, Some(mm(given[1])));
    [lo.sufficient.mm(), hi.sufficient.mm()]
}

/// The retry with `reach` builds the filled shaft: `faces` faces, volume `want`, checked.
fn retried(b: &Brep, faces: &[FaceId], s: [FaceId; 2], reach: [f64; 2], count: usize, want: f64) {
    let done = within(b, faces, &[(s[0], reach[0]), (s[1], reach[1])]).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), count);
}

#[test]
fn a_square_groove_reports_the_even_split_of_the_missing_reach() {
    let b = turned(&SQUARE);
    close(vol(&b), PI * (16.0 * 25.0 + 4.0 * 16.0));
    let (gone, s) = groove(&b);
    assert_eq!(gone.len(), 3);
    for (given, want) in [([0.25, 0.25], [2.0, 2.0]), ([0.25, 1.25], [1.5, 2.5])] {
        let got = sufficient(&b, &gone, s, given);
        assert_eq!(got, want);
        retried(&b, &gone, s, got, 3, 500.0 * PI);
    }
    // More than enough, or one support unbounded, closes it as well.
    retried(&b, &gone, s, [3.0, 3.0], 3, 500.0 * PI);
    let one = within(&b, &gone, &[(s[0], 0.25)]).unwrap();
    close(vol(&one.body), 500.0 * PI);
}

#[test]
fn a_tapered_groove_measures_the_reach_along_the_slant() {
    let b = turned(&TAPERED);
    let (gone, s) = groove(&b);
    for b in and_mirrored(&b) {
        let got = sufficient(&b, &gone, s, [0.001, 0.003]);
        let slant = scx_num::fmath::hypot(1.0, 0.1);
        let axial = got.map(|x| x / slant);
        assert!(axial[0] + axial[1] >= 4.0, "{axial:?}");
        // Each keeps its reach and takes half the shortfall, to the rounding.
        let half = 0.5 * (4.0 - 0.004 / slant) * slant;
        assert!((got[0] - (0.001 + half)).abs() < 1e-12, "{got:?}");
        assert!((got[1] - (0.003 + half)).abs() < 1e-12, "{got:?}");
        retried(&b, &gone, s, got, 3, PI * 20.0 / 3.0 * (25.0 + 35.0 + 49.0));
    }
}

#[test]
fn a_cylinder_and_a_cone_need_the_reach_to_their_meet() {
    let b = turned(&CYLINDER_CONE);
    let (gone, s) = groove(&b);
    for b in and_mirrored(&b) {
        let got = sufficient(&b, &gone, s, [1.0, 1.0]);
        let want = [2.0, 2.0 * scx_num::fmath::hypot(0.25, 1.0)];
        for k in 0..2 {
            // The interval bound's far end: never below the closed form, within its rounding.
            assert!(got[k] >= want[k] && got[k] - want[k] < 1e-12, "{got:?}");
        }
        // Enough on one side only still refuses.
        let one = sufficient(&b, &gone, s, [3.0, 1.0]);
        assert!(one[1] >= want[1]);
        let v = PI * (250.0 + 10.0 / 3.0 * (25.0 + 37.5 + 56.25));
        retried(&b, &gone, s, got, 4, v);
    }
}

/// A barrel (`r = 5 + z / 4` below, `12.5 - z / 2` above, meeting at `z = 10`, no rim there) grooved
/// over its middle: `2 hypot(1/4, 1)` below and `2 hypot(1/2, 1)` above are enough, and in a mirror
/// the same. Read with the slopes turned the two would meet at `z = 11.33`.
#[test]
fn a_barrel_needs_the_same_reach_in_a_mirror() {
    let b = turned(&[
        (0.0, 0.0),
        (5.0, 0.0),
        (7.0, 8.0),
        (4.0, 8.0),
        (4.0, 12.0),
        (6.5, 12.0),
        (2.5, 20.0),
        (0.0, 20.0),
    ]);
    let (gone, s) = groove(&b);
    let v = PI * 10.0 / 3.0 * ((25.0 + 37.5 + 56.25) + (56.25 + 18.75 + 6.25));
    for b in and_mirrored(&b) {
        let got = sufficient(&b, &gone, s, [1.0, 1.0]);
        let want = [0.25, 0.5].map(|k| 2.0 * scx_num::fmath::hypot(k, 1.0));
        for k in 0..2 {
            assert!(got[k] >= want[k] && got[k] - want[k] < 1e-12, "{got:?}");
        }
        retried(&b, &gone, s, got, 4, v);
    }
}

#[test]
fn parallel_supports_never_meet_and_a_bad_reach_is_refused() {
    let b = turned(&[
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 8.0),
        (4.0, 8.0),
        (4.0, 12.0),
        (6.0, 12.0),
        (6.0, 20.0),
        (0.0, 20.0),
    ]);
    let (gone, s) = groove(&b);
    let err = within(&b, &gone, &[(s[0], 10.0)]).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                why: NoClosure::NotEnclosed,
                ..
            }))
        ),
        "{err:?}"
    );
    let square = turned(&SQUARE);
    let (gone, s) = groove(&square);
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            within(&square, &gone, &[(s[1], bad)]).unwrap_err(),
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::BadReach { face: s[1] }))
        );
    }
}

#[test]
fn a_collapse_s_neighbours_grow_within_their_reach() {
    // A block with a chamfered vertical edge: the two walls meet at the corner, a collapse.
    // Each wall runs on 2 from its old edge to the corner.
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 8.0),
        p(8.0, 10.0),
        p(0.0, 10.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &common::plain(),
        scx_make::Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let chamfer = m.faces.walls[0][2];
    let wall = m.faces.walls[0][1];
    let done = within(&m.body, &[chamfer], &[(wall, 5.0)]).unwrap();
    close(vol(&done.body), 1000.0);
    let done = within(&m.body, &[chamfer], &[(wall, 2.0)]).unwrap();
    close(vol(&done.body), 1000.0);
    let err = within(&m.body, &[chamfer], &[(wall, 1.5)]).unwrap_err();
    let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
        supports,
        ..
    })) = err
    else {
        panic!("{err:?}");
    };
    let [s] = supports.as_slice() else {
        panic!("{supports:?}")
    };
    assert_eq!(s.face, wall);
    assert_eq!(s.available, Some(mm(1.5)));
    let need = s.sufficient.mm();
    assert!((2.0..=2.0 + 1e-4).contains(&need), "{need}");
    // A reach on a face the closure does not touch changes nothing.
    let far = m.faces.walls[0][4];
    let done = within(&m.body, &[chamfer], &[(far, 0.0)]).unwrap();
    close(vol(&done.body), 1000.0);
}

#[test]
fn a_fused_pair_and_its_sides_grow_within_their_reach() {
    // A 40 x 20 x 10 block with a V notch 6 deep cut through its front, from x = 14 to 26:
    // the front's two pieces are one plane and fuse (LO12), the caps run straight on across.
    // The fused front grows 6 from its pieces' edges to the notch's middle; each cap grows
    // 6 / sqrt(2) from the V to the front's line.
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(14.0, 0.0),
        p(20.0, 6.0),
        p(26.0, 0.0),
        p(40.0, 0.0),
        p(40.0, 20.0),
        p(0.0, 20.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &common::plain(),
        scx_make::Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let notch = [m.faces.walls[0][1], m.faces.walls[0][2]];
    let (front, cap) = (m.faces.walls[0][0], m.faces.start);
    let side = 6.0 / 2.0_f64.sqrt();
    let done = within(&m.body, &notch, &[(front, 6.5), (cap, side + 0.5)]).unwrap();
    close(vol(&done.body), 8000.0);
    let short = |reach: &[(FaceId, f64)]| {
        let err = within(&m.body, &notch, reach).unwrap_err();
        let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        })) = err
        else {
            panic!("{err:?}");
        };
        supports
    };
    let supports = short(&[(front, 5.5)]);
    let [s] = supports.as_slice() else {
        panic!("{supports:?}")
    };
    assert_eq!((s.face, s.available), (front, Some(mm(5.5))));
    let need = s.sufficient.mm();
    assert!((6.0..=6.0 + 1e-4).contains(&need), "{need}");
    let supports = short(&[(cap, side - 0.5)]);
    let [s] = supports.as_slice() else {
        panic!("{supports:?}")
    };
    assert_eq!(s.face, cap);
    let need = s.sufficient.mm();
    assert!((side..=side + 1e-4).contains(&need), "{need}");
}
