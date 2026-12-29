// Written for solidcorex. Apache-2.0.
//! Walls past the width of a thread's land, the thread running out through both ends of a rod or of a
//! hole (row `PF11388`). Moved face by face the land's two flanks pass each other and the body closes one
//! turn on: a sound body of another volume. solidcore refuses such a thread.
//!
//! The truth is by hand: a cut square to the axis has one area at every height, the moved crest's
//! disc less what the groove, grown, takes of each circle.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::Proofs;
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope, check};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, offset_faces, shell};
use scx_planar::Region;
use scx_surface::{Definition, Generator, Motion, Procedural, Surface, Sweep};

use crate::blunt_end::with;
use crate::sc_b11::{block, cut, cylinder, frame, mm, polygon, solid_shells, union, vol, with_cx};

/// The rod's crest or the hole's groove floor, and the radial depth of the thread for a pitch of 1.5.
const FAR: f64 = 5.0;
const NEAR: f64 = 4.2;
const PITCH: f64 = 1.5;
/// Half the width of the groove's floor.
const HALF: f64 = 0.19;

/// The tangent of a flank's slope.
fn slope() -> f64 {
    1.0 / 3.0_f64.sqrt()
}

/// The groove `turns` turns long from the height `from` up, cut from the outside or from the inside.
fn groove(inside: bool, pitch: f64, from: f64, turns: f64) -> Brep {
    let (floor, mouth) = if inside {
        (FAR, NEAR - 0.1)
    } else {
        (NEAR, FAR + 0.1)
    };
    let wide = HALF + (mouth - floor).abs() * slope();
    with_cx(|cx| {
        let section = polygon(&[
            [floor, from - HALF],
            [mouth, from - wide],
            [mouth, from + wide],
            [floor, from + HALF],
        ]);
        let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
        let place = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let motion = Screw {
            pitch,
            turns,
            law: vec![],
        };
        screw(&region, &place, ScrewAxis::of(&place), &motion, cx)
            .unwrap()
            .body
    })
}

/// A rod of height `high` with the groove from end to end, left-hand for a pitch below nought.
fn rod(pitch: f64, high: f64) -> Brep {
    let from = if pitch > 0.0 { -PITCH } else { high + PITCH };
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], FAR, high);
    cut(&bar, &groove(false, pitch, from, high / PITCH + 2.2))
}

/// `body` with its cylinders of radius `radius` cut along the helix that goes through the height `z` at
/// the angle nought: the same solid, a floor or a crest in two faces.
fn parted(body: &Brep, radius: f64, z: f64) -> Brep {
    let stations = (0..=80).map(|i| TAU * f64::from(i) / 10.0).collect();
    let up = Vec3::Z.normalized().unwrap();
    let motion = scx_surface::Screw::stationed(Point3::ORIGIN, up, PITCH, None, stations).unwrap();
    let line = Generator::Line {
        origin: Point3::new(3.0, 0.0, z),
        direction: Vec3::new(3.0, 0.0, 0.0),
    };
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::from_generator(&line, over, Motion::Screw(motion)).unwrap();
    let tool = Procedural::new(Definition::Sweep(sweep)).unwrap();
    let tool = Surface::Procedural(Arc::new(tool));
    let round = |b: &Brep| -> Vec<FaceId> {
        let of = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9);
        b.faces().filter(of).map(scx_brep::Face::id).collect()
    };
    let faces = round(body);
    let made = with_cx(|cx| split_faces(body, &faces, &[Tool::Surface(&tool)], cx)).unwrap();
    assert_eq!(round(&made.body).len(), faces.len() + 1);
    close(vol(&made.body), vol(body));
    made.body
}

/// The side of the block with the hole.
const SIDE: f64 = 20.0;

/// A block with the thread right through it.
fn nut(pitch: f64, high: f64) -> Brep {
    let b = block([-SIDE / 2.0, -SIDE / 2.0, 0.0], [SIDE, SIDE, high]);
    let b = cut(
        &b,
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], NEAR, high + 2.0),
    );
    cut(&b, &groove(true, pitch, -PITCH, high / PITCH + 2.2))
}

/// Half the width at the radius `r` of the rod's groove grown by `w`: the flank's line moved along the
/// normal of its sweep. The point at `q` goes to the radius `to(q).0`, which grows with `q`.
fn half(r: f64, w: f64) -> f64 {
    let k = PITCH / TAU;
    let to = |q: f64| {
        let n = (1.0 + slope() * slope() + (k / q) * (k / q)).sqrt();
        let (x, y) = (q - w * slope() / n, -w * k / (q * n));
        let up = HALF + (q - NEAR) * slope() + w / n - k * fmath::atan2(y, x);
        (fmath::hypot(x, y), up)
    };
    let (mut lo, mut hi) = (0.3, 12.0);
    for _ in 0..60 {
        let q = 0.5 * (lo + hi);
        if to(q).0 < r { lo = q } else { hi = q }
    }
    to(lo).1
}

/// The area of a cut square to the axis through the rod moved in by `w`.
fn rod_area(w: f64) -> f64 {
    let (a, b) = (NEAR - w, FAR - w);
    let n = 20_000;
    let d = (b - a) / f64::from(n);
    let land = |r: f64| TAU * r * d * (1.0 - 2.0 * half(r, w) / PITCH).max(0.0);
    PI * a * a
        + (0..n)
            .map(|i| land(a + d * (f64::from(i) + 0.5)))
            .sum::<f64>()
}

/// What the closed shell of `body` by the wall `w` takes out, sound and of two shells.
fn taken(body: &Brep, open: &[FaceId], w: f64, proofs: Proofs) -> Result<f64, OffsetError> {
    let made = with(proofs, |cx| {
        shell(body, open, mm(-w), Join::Extend, cx).map(|d| d.body)
    })?;
    let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{report:?}"
    );
    assert_eq!(solid_shells(&made), if open.is_empty() { 2 } else { 1 });
    Ok(vol(body) - vol(&made))
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-4, "took {got} for {want}");
}

/// Whether `e` says that two flanks of a thread meet.
fn flanks_meet(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::ThreadFlanksMeet { .. }),
            ..
        })
    )
}

/// The land is gone at its root too from a wall of 0.97 on.
#[test]
fn a_wall_that_takes_the_whole_land_leaves_a_plain_hollow() {
    let plain = |w: f64, high: f64| PI * fmath::powi(NEAR - w, 2) * high;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        close(
            taken(&rod(PITCH, 6.0), &[], 1.1, proofs).unwrap(),
            plain(1.1, 3.8),
        );
        close(
            taken(&rod(-PITCH, 4.0), &[], 1.0, proofs).unwrap(),
            plain(1.0, 2.0),
        );
    }
    let body = rod(PITCH, 6.0);
    let top = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 6.0).abs() < 1e-9);
    let open: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
    assert_eq!(open.len(), 1);
    close(
        taken(&body, &open, 1.1, Proofs::Sample).unwrap(),
        plain(1.1, 4.9),
    );
}

#[test]
fn a_threaded_hole_through_a_block_does_so_too() {
    let (high, w) = (6.0, 1.2);
    let want = (fmath::powi(SIDE - 2.0 * w, 2) - PI * fmath::powi(FAR + w, 2)) * (high - 2.0 * w);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        close(taken(&nut(PITCH, high), &[], w, proofs).unwrap(), want);
    }
}

/// Deep in, where the widths are not enclosed, a smaller wall tells that the land is gone.
#[test]
fn a_wall_deep_in_towards_the_axis_leaves_a_plain_hollow_too() {
    for w in [1.8, 2.5] {
        let got = taken(&rod(PITCH, 6.0), &[], w, Proofs::Sample).unwrap();
        close(got, PI * fmath::powi(NEAR - w, 2) * (6.0 - 2.0 * w));
    }
}

/// Cut in two along a helix, the groove's floor has no face beside both flanks, or the crest has none:
/// the land is read at the radius of both all the same. At the wall 0.3 it is gone at the crest and
/// 0.77 wide at the floor.
#[test]
fn a_floor_or_a_crest_in_two_faces_hides_no_ridge() {
    let body = rod(PITCH, 6.0);
    let floor = parted(&body, NEAR, -PITCH);
    let crest = parted(&body, FAR, -1.5 * PITCH);
    let both = parted(&floor, FAR, -1.5 * PITCH);
    for (name, b) in [("floor", &floor), ("crest", &crest), ("both", &both)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match taken(b, &[], 0.3, proofs) {
                Err(e) => assert!(flanks_meet(&e), "{name}: {e:?}"),
                Ok(v) => panic!("{name}, {proofs:?}: took {v}"),
            }
        }
        let got = taken(b, &[], 1.1, Proofs::Sample);
        // the Boolean that takes the ring off refuses a crest in two faces (row PF11388)
        match got {
            Ok(got) => close(got, PI * fmath::powi(NEAR - 1.1, 2) * 3.8),
            Err(e) => assert!(name != "floor", "{e:?}"),
        }
    }
}

/// An M12 x 1.75 rod 14 high, its shell drilled 0.5 deep from the top, within the wall of 1.2.
#[test]
fn a_shelled_rod_is_drilled_within_its_wall() {
    let (pitch, high, w) = (1.75, 14.0, 1.2);
    let low = 6.0 - 5.0 * 3.0_f64.sqrt() / 16.0 * pitch;
    let (top, half) = (6.0 + 0.05 * pitch, pitch / 8.0);
    let wide = half + (top - low) * slope();
    let tool = with_cx(|cx| {
        let section = polygon(&[
            [low, -pitch - half],
            [top, -pitch - wide],
            [top, -pitch + wide],
            [low, -pitch + half],
        ]);
        let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
        let place = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let motion = Screw {
            pitch,
            turns: high / pitch + 2.3,
            law: vec![],
        };
        (screw(&region, &place, ScrewAxis::of(&place), &motion, cx).unwrap()).body
    });
    let body = cut(&cylinder([0.0; 3], [0.0, 0.0, 1.0], 6.0, high), &tool);
    let made = with(Proofs::Sample, |cx| {
        shell(&body, &[], mm(-w), Join::Extend, cx).map(|d| d.body)
    });
    let made = made.unwrap();
    close(
        vol(&body) - vol(&made),
        PI * fmath::powi(low - w, 2) * (high - 2.0 * w),
    );
    let made = cut(
        &made,
        &cylinder([0.0, 0.0, high - 0.5], [0.0, 0.0, 1.0], 1.0, 1.0),
    );
    close(vol(&made), 777.718_465);
    assert!(with_cx(|cx| check(&made, cx, Scope::Full).unwrap()).is_clean());
}

/// Where a ridge of the land is left the shell is refused by name, and so are the faces moved alone.
#[test]
fn a_land_gone_in_part_and_faces_moved_alone_are_refused_by_name() {
    let body = rod(PITCH, 6.0);
    let moved = |w: f64, proofs| {
        let asks: Vec<_> = body.faces().map(|f| (f.id(), mm(-w))).collect();
        with(proofs, |cx| {
            offset_faces(&body, &asks, Join::Extend, cx).map(|d| d.body)
        })
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for w in [0.3, 0.9] {
            assert!(
                flanks_meet(&taken(&body, &[], w, proofs).unwrap_err()),
                "wall {w}"
            );
        }
        // two starts, the second half a turn on
        let two = cut(
            &rod(PITCH * 2.0, 4.0),
            &groove(false, PITCH * 2.0, -2.0 * PITCH, 4.0 / (2.0 * PITCH) + 2.2),
        );
        let hole = cut(
            &nut(PITCH * 2.0, 4.0),
            &groove(true, PITCH * 2.0, -2.0 * PITCH, 4.0 / (2.0 * PITCH) + 2.2),
        );
        for w in [0.3, 1.1] {
            assert!(
                flanks_meet(&taken(&two, &[], w, proofs).unwrap_err()),
                "two starts, wall {w}"
            );
            assert!(
                flanks_meet(&taken(&hole, &[], w, proofs).unwrap_err()),
                "two starts in a hole, wall {w}"
            );
        }
        // the first leaves the land 5e-12 thinner than the resolution
        for w in [0.169_634_517_679_626, 0.3, 1.1] {
            assert!(flanks_meet(&moved(w, proofs).unwrap_err()), "moved by {w}");
        }
    }
    // the land stands: moved as any other faces
    close(
        vol(&moved(0.1, Proofs::Sample).unwrap()),
        rod_area(0.1) * 5.8,
    );
}

/// On a flange the thread has solid past its end: it is not turned off, and the bands build it.
#[test]
fn a_thread_that_ends_on_a_flange_is_taken_off_in_bands() {
    let w = 1.1;
    let foot = cylinder([0.0, 0.0, -4.0], [0.0, 0.0, 1.0], FAR + 2.0, 4.0);
    let body = union(&rod(PITCH, 4.0), &foot);
    let want =
        PI * (fmath::powi(FAR + 2.0 - w, 2) * (4.0 - 2.0 * w) + fmath::powi(NEAR - w, 2) * 4.0);
    close(taken(&body, &[], w, Proofs::Sample).unwrap(), want);
}

/// A groove of less than a turn has no neighbour: its flanks may move past where the next turn's
/// would be.
#[test]
fn a_groove_of_less_than_a_turn_is_moved_as_before() {
    let bar = cylinder([0.0; 3], [0.0, 0.0, 1.0], FAR, 8.0);
    let body = cut(&bar, &groove(false, PITCH, 3.5, 0.6));
    let w = 0.3;
    // the plain bar's hollow less the grown groove, its two ends moved by the wall too
    let (from, n) = (NEAR - w, 20_000);
    let d = (FAR - NEAR) / f64::from(n);
    let grown = (0..n).map(|i| {
        let r = from + d * (f64::from(i) + 0.5);
        r * d * (0.6 * TAU + 2.0 * fmath::asin(w / r)) * 2.0 * half(r, w)
    });
    let want = PI * fmath::powi(FAR - w, 2) * (8.0 - 2.0 * w) - grown.sum::<f64>();
    close(taken(&body, &[], w, Proofs::Sample).unwrap(), want);
}

/// The land is thinner than the resolution at the crest from a wall of 0.1696345 on, and gone from
/// 0.1696432 on.
#[test]
fn the_refusal_starts_where_the_crest_is_thinner_than_the_resolution() {
    let body = rod(PITCH, 3.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let took = taken(&body, &[], 0.16963, proofs).unwrap();
        close(took, rod_area(0.16963) * (3.0 - 2.0 * 0.16963));
        for w in [0.16964, 0.16965] {
            let refused = taken(&body, &[], w, proofs).unwrap_err();
            assert!(flanks_meet(&refused), "wall {w}: {refused:?}");
        }
    }
}
