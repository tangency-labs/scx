// Written for solidcorex. Apache-2.0.
//! Shells of a coil: a square bar swept along a helix (row PF9008), here as the sweep's crate
//! is above the shell's.
//!
//! The section is carried square to the helix without turning about it, so every wall's normal
//! lies in the section's plane and a wall's offset is the sweep of the moved section. Truth is
//! that sweep's volume, cut at the wall from each end's plane by integral.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, shell};
use scx_paths::{PathPiece, PathSeg, PointPath, sweep_point_path};
use scx_planar::{Region, Segment};

/// A bar 6 x 6 along a helix of radius 20 that rises `pitch` a turn, from the origin up z.
fn coil(pitch: f64, turns: f64, cx: &mut Cx<'_>) -> Brep {
    let c = [[-3.0, -3.0], [3.0, -3.0], [3.0, 3.0], [-3.0, 3.0]];
    let sides = (0..4)
        .map(|i| Segment::line(Point2::from(c[i]), Point2::from(c[(i + 1) % 4])))
        .collect();
    coiled(sides, pitch, turns, cx)
}

/// The section `sides` along that helix.
fn coiled(sides: Vec<Segment>, pitch: f64, turns: f64, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let rise = pitch / (2.0 * PI);
    let s = hypot(20.0, rise);
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![PathSeg::Helix {
            a: Point3::ORIGIN,
            centre: Point3::new(-20.0, 0.0, 0.0),
            axis: Vec3::new(0.0, -20.0 / s, rise / s),
            angle: 2.0 * PI * turns,
            rise,
        }])],
    };
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let how = PathFrame::Shaped(Shape::PLAIN);
    sweep_point_path(&region, &at, &path, &how, cx, &mut Budget::unlimited())
        .unwrap()
        .body
}

/// That coil shelled by `wall` (outward where negative), its foot open or not: the volume, once
/// a Full check has found nothing.
fn shelled(
    pitch: f64,
    turns: f64,
    wall: f64,
    open: bool,
    proofs: Proofs,
) -> Result<f64, OffsetError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = coil(pitch, turns, &mut cx);
    let foot: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let p = u.edge().start().point();
                p.z.abs() < 1e-9 && p.x.abs() < 3.1
            })
        })
        .map(Face::id)
        .collect();
    assert_eq!(foot.len(), 1, "the foot");
    let foot = if open { foot } else { Vec::new() };
    let out = shell(&b, &foot, Length::from_mm(-wall), Join::Extend, &mut cx)?.body;
    assert_eq!(out.faces().len(), if open { 11 } else { 12 });
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "wall {wall}, open {open}: {found:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let made = mass(&out, &spec, &mut scratch, &mut Budget::unlimited(), &stop).unwrap();
    Ok(made.volume)
}

/// Walls 1 and 2 inward on a coil of a turn and a half, one end open or none: the walls' long
/// sides turn past half a turn, where the length they were continued by was bounded at about a
/// twentieth of what it is and the walls were then run far past their ends, onto no surface
/// (row PF9008).
#[test]
fn a_coil_shells_inward() {
    for (wall, open, proofs, truth) in [
        (1.0, true, Proofs::Sample, 3_812.680_140),
        (2.0, false, Proofs::Sample, 6_090.703_842),
        (1.0, true, Proofs::Prove, 3_812.680_140),
    ] {
        let got = shelled(15.0, 1.5, wall, open, proofs).unwrap();
        assert!(
            (got - truth).abs() < 1e-4,
            "wall {wall}, open {open}: {got}"
        );
    }
}

/// A wall as thick as half the bar leaves no cavity, and one put 2 outward on a coil whose turns
/// stand 2 apart runs into itself: each is refused by name.
#[test]
fn a_coil_wall_without_room_is_refused() {
    let thick = shelled(15.0, 0.25, 3.0, false, Proofs::Sample);
    assert!(
        matches!(thick, Err(OffsetError::NoRoom { .. })),
        "{thick:?}"
    );
    let close = shelled(8.0, 1.25, -2.0, false, Proofs::Sample);
    assert!(
        matches!(
            close,
            Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges { .. }
            ))
        ),
        "{close:?}"
    );
}

/// A coil of half a turn whose outer flank is curved, the cubic (3, -3), (5, -1), (5, 1), (3, 3)
/// in the section, both ends open and the wall put outside: at the flank's two long edges the
/// flat neighbours move too and their offsets part from it, so it goes on straight to them (row
/// PF9013). The offsets stay in the end planes, so the truth is the moved section's area and
/// first moment along the helix; the flank going on as its own curve would give 1829.453301
/// and 4107.618205.
#[test]
fn a_coil_s_curved_flank_goes_straight_where_its_neighbours_part() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sides = vec![
        Segment::line(p(-3.0, -3.0), p(3.0, -3.0)),
        Segment::Cubic {
            start: p(3.0, -3.0),
            c1: p(5.0, -1.0),
            c2: p(5.0, 1.0),
            end: p(3.0, 3.0),
        },
        Segment::line(p(3.0, 3.0), p(-3.0, 3.0)),
        Segment::line(p(-3.0, 3.0), p(-3.0, -3.0)),
    ];
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = coiled(sides.clone(), 15.0, 0.5, &mut cx);
        let ends: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .map(Face::id)
            .collect();
        assert_eq!(ends.len(), 2, "the ends");
        for (wall, truth) in [(1.0, 1_829.638_479), (2.0, 4_108.995_144)] {
            let out = shell(&b, &ends, Length::from_mm(wall), Join::Extend, &mut cx)
                .unwrap_or_else(|e| panic!("wall {wall} {proofs:?}: {e}"))
                .body;
            let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "wall {wall} {proofs:?}: {found:?}");
            let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
            let made = mass(
                &out,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            // the zone over the wall's two skins, 2 x 95 long and 28 round, is 5e-2; the
            // flank's own curve is 1.9e-1 and 1.4 away
            assert!(
                (made.volume - truth).abs() < 5e-3,
                "wall {wall} {proofs:?}: {} for {truth}",
                made.volume
            );
        }
    }
}
