// Written for solidcorex. Apache-2.0.
//! Row PF12382 (issue 2875): a barrel with a hole down its axis, the hole's rims rounded, shelled inward.
//!
//! The barrel is an arc of radius 20 about (-4, 0) turned about z, 30 high, so 16 round at its
//! widest and 9.2288 at its flat ends. A hole of radius 9 leaves 0.2288 of each flat. A rim rounded by
//! more than that runs out over the flat and ends on the bulged side at a crease.
//!
//! The volumes are integrals in the section, `2 pi x h(x)` over the hollow's radii. At radius `x` the
//! hollow under a wall `t` is as high as the least of these:
//! - the side, `sqrt((20 - t)^2 - (x + 4)^2)`;
//! - the flat, `15 - t`, where the rim isn't rounded or the round leaves some of it;
//! - a round of `r > t`, left of its centre: `15 - r + sqrt((r - t)^2 - (x - 9 - r)^2)`.
//!
//! It starts at radius `9 + t`. A round of `r <= t` bounds nothing.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_blend::Size;
use scx_bodyq::{closest_to_point, nurbs_twin_of};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, Origin};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::foot_over_a_seam::{stands, under};
use crate::sc_b11::{blended, cut, cylinder, frame, mm, vol, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The solid of `outline` (radius, height) turned about z.
fn turned(outline: Vec<Segment>) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::revolve(&region, &on, scx_make::Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// The circles of `b` at radius `rho` about z that `at` takes by their height.
fn rims(b: &Brep, rho: f64, at: impl Fn(f64) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..5).all(|k| {
                let p = curve.point(interval.min() + interval.length() * f64::from(k) / 5.0);
                (scx_num::fmath::hypot(p.x, p.y) - rho).abs() < 1e-6 && at(p.z)
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The bored barrel, its upper rim rounded by `r`, the lower one too where `both`.
fn barrel(r: f64, both: bool) -> Brep {
    let p = Point2::new;
    let end = 175.0_f64.sqrt() - 4.0;
    let whole = turned(vec![
        Segment::line(p(0.0, -15.0), p(end, -15.0)),
        Segment::arc(p(-4.0, 0.0), p(end, -15.0), p(end, 15.0), Sense::Forward),
        Segment::line(p(end, 15.0), p(0.0, 15.0)),
        Segment::line(p(0.0, 15.0), p(0.0, -15.0)),
    ]);
    let bored = cut(
        &whole,
        &cylinder([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], 9.0, 60.0),
    );
    let edges = rims(&bored, 9.0, |z| z > 14.0 || (both && z < -14.0));
    assert_eq!(edges.len(), if both { 2 } else { 1 });
    blended(&bored, edges, Size::Radius(mm(r)), Section::Circle)
}

/// `b` shelled inward to `wall` with `open` open, which holds `want` and keeps the wall from every
/// closed face of `b` at points of each edge of the hollow; in `Sample` it passes the full check too, but for
/// a wall under 0.5, where that takes many seconds. The hollow's faces.
fn hollowed(
    b: &Brep,
    open: &[FaceId],
    wall: f64,
    want: f64,
    proofs: Proofs,
    tag: &str,
) -> Vec<FaceId> {
    let made = under(proofs, |cx| shell(b, open, mm(-wall), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body;
    if proofs == Proofs::Sample && wall >= 0.5 {
        assert!(stands(&made, want, 1e-9, tag).is_clean(), "{tag}");
    } else {
        assert!(
            (vol(&made) - want).abs() < 1e-9 * want,
            "{tag}: {}",
            vol(&made)
        );
    }
    let (old, new): (Vec<FaceId>, Vec<FaceId>) = made
        .faces()
        .map(scx_brep::Face::id)
        .partition(|&f| b.face(f).is_some());
    let closed: Vec<FaceId> = old.into_iter().filter(|f| !open.contains(f)).collect();
    for &f in &new {
        // the lip lies in the opening
        let lip = |o: &FaceId| match (
            b.face(*o).unwrap().surface(),
            made.face(f).unwrap().surface(),
        ) {
            (Surface::Plane(p), Surface::Plane(q)) => p.frame().origin().z == q.frame().origin().z,
            _ => false,
        };
        if open.iter().any(lip) {
            continue;
        }
        for u in made.face(f).unwrap().uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            for k in 0..4 {
                let p = curve.point(interval.min() + interval.length() * f64::from(k) / 4.0);
                let near =
                    closest_to_point(b, &closed, &[], p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap();
                assert!(near.distance.mm() > wall - 1e-6, "{tag}: {p:?} {near:?}");
            }
        }
    }
    new
}

/// Walls on both sides of every size at which the hollow changes: a wall smaller than the round, with a
/// strip of the round left and with the side come past it; the round's own size; and a larger one. The
/// flat of a rim left sharp closes at 0.1655, the strip of a round by 1 at 0.5303.
#[test]
fn a_bored_barrel_with_its_rims_rounded_is_hollowed_at_every_wall() {
    // round, both rims, wall, volume, faces of the hollow
    for (r, both, wall, want, faces) in [
        (1.0, false, 0.1, 458.731_959_101, 4),
        (1.0, true, 0.5, 2_231.958_803_575, 4),
        (1.0, true, 0.55, 2_447.961_480_482, 2),
        (1.0, false, 1.5, 6_206.389_941_537, 2),
        (1.0, true, 1.5, 6_196.972_328_558, 2),
        (2.0, true, 1.5, 6_150.600_034_932, 2),
        // rounds that leave some of the flat
        (0.2, true, 0.5, 2_249.805_250_239, 2),
    ] {
        let body = barrel(r, both);
        for proofs in BOTH {
            let tag = format!("{r}, {both}, {wall}, {proofs:?}");
            let new = hollowed(&body, &[], wall, want, proofs, &tag);
            assert_eq!(new.len(), faces, "{tag}");
        }
    }
}

/// A wall of a few thousandths: the hollow's corner comes to lie right beside the end of the moved
/// round, closer to the round's tangent there than the resolution. It's the corner of the circle and not of the line.
#[test]
fn a_very_thin_wall_keeps_the_corner_on_the_round() {
    hollowed(
        &barrel(1.0, true),
        &[],
        0.003,
        13.737_787_618,
        Proofs::Sample,
        "0.003",
    );
}

/// On spline copies of its faces, turned in space or mirrored, the hollow is the same.
#[test]
fn spline_copies_and_placed_bodies_are_hollowed_alike() {
    let turn = Affine::rotation(
        Point3::new(3.0, -7.0, 11.0),
        Vec3::new(0.48, 0.6, 0.64),
        0.7,
    );
    let mirror = Affine::reflection(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, 0.5, 0.8));
    for (r, both, wall, want) in [
        (1.0, false, 0.5, 2_241.369_854_310),
        (1.0, true, 1.5, 6_196.972_328_558),
        (2.0, true, 1.5, 6_150.600_034_932),
    ] {
        let body = barrel(r, both);
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let copy = nurbs_twin_of(&body, &faces).unwrap().body;
        let placed = |by: &Affine| {
            let doc = Document::default();
            let mut draft = body.edit();
            draft.transform(by, &doc).unwrap();
            draft.finish(&doc).unwrap().0
        };
        for (b, how) in [
            (copy, "copy"),
            (placed(turn.as_ref().unwrap()), "turned"),
            (placed(mirror.as_ref().unwrap()), "mirrored"),
        ] {
            let tag = format!("{how}, {r}, {both}, {wall}");
            hollowed(&b, &[], wall, want, Proofs::Sample, &tag);
        }
    }
}

/// With its sharp end open. At 0.05 the hollow runs out there. From 0.0909 on the walls beside the opening
/// cover it, so it is the closed shell's hollow (row PF11994).
#[test]
fn with_its_flat_end_open_it_is_hollowed_too() {
    for (r, wall, want) in [
        (1.0, 0.05, 229.556_474_412),
        (1.0, 0.1, 458.731_959_101),
        (1.0, 1.5, 6_206.389_941_537),
    ] {
        let body = barrel(r, false);
        let end: Vec<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z < 0.0))
            .map(scx_brep::Face::id)
            .collect();
        for proofs in BOTH {
            hollowed(
                &body,
                &end,
                wall,
                want,
                proofs,
                &format!("{r}, {wall}, {proofs:?}"),
            );
        }
    }
}

/// Each face of the hollow is the offset of the face it stands for.
#[test]
fn the_hollow_s_faces_come_from_the_barrel_s() {
    let body = barrel(1.0, true);
    let done = with_cx(|cx| shell(&body, &[], mm(-0.5), Join::Extend, cx)).unwrap();
    let mut from: Vec<FaceId> = Vec::new();
    for f in done.body.faces().filter(|f| body.face(f.id()).is_none()) {
        let origins = done.changes.faces.origins(f.id()).unwrap();
        for o in origins {
            let Origin::Offset(Entity::Face(old)) = *o else {
                panic!("{origins:?}");
            };
            from.push(old);
        }
    }
    from.sort_unstable();
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    assert_eq!(from, all);
}

/// The work told is the work it takes: that grant builds, and what is short of it or stopped says so and nothing else.
#[test]
fn a_short_grant_or_a_stop_is_named_as_such() {
    let body = barrel(1.0, true);
    let run = |grant: Option<u64>, stopped: bool| {
        let (doc, mut settings) = (Document::default(), Settings::new());
        if let Some(n) = grant {
            settings = settings.with_budget(n);
        }
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        shell(&body, &[], mm(-1.5), Join::Extend, &mut cx).map(|d| (vol(&d.body), d.report.work))
    };
    let (volume, told) = run(None, false).unwrap();
    assert!((volume - 6_196.972_328_558).abs() < 1e-6);
    assert!(run(Some(told), false).is_ok());
    for part in [0, 1, told / 4, told / 2, told - 1] {
        let e = run(Some(part), false).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{part} of {told}: {e:?}");
    }
    assert_eq!(run(None, true).unwrap_err().kind(), ErrorKind::Cancelled);
}
