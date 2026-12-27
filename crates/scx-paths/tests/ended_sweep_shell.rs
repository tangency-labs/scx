// Written for solidcorex. Apache-2.0.
//! Shells of a square bar swept along a path, the edges round its far end chamfered or rounded
//! (rows PF9058 and PF9009).
//!
//! The section is carried square to the path without turning about it, so a wall's offset is
//! the sweep of the moved section, and the far end's bands and rounds move along their own
//! normals. Truth integrates, over the section's places, the length of the path's parallel
//! line inside the moved cap and bands (no kernel in it).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Face, FaceId};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_paths::{PathPiece, PathSeg, PointPath, along_segs, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// What the bar runs along, from the origin.
#[derive(Clone, Copy, Debug)]
enum Path {
    /// A helix of radius 20 that rises 15 a turn, this many turns.
    Coil(f64),
    /// The spline through (0, 0, 0), (4, 0, 20) and (0, 0, 40).
    Bent,
}

/// How the edges round the far end are blended, by 1.5: a chamfer back 1.5 along each face, or
/// a round of that radius.
#[derive(Clone, Copy, Debug)]
enum End {
    Chamfer,
    Round,
}

/// A bar 6 x 6 along `path`, its far end blended.
fn bar(path: Path, end: End, cx: &mut Cx<'_>) -> Brep {
    let h = 3.0;
    let c = [[-h, -h], [h, -h], [h, h], [-h, h]];
    let sides = (0..4)
        .map(|i| Segment::line(Point2::from(c[i]), Point2::from(c[(i + 1) % 4])))
        .collect();
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let piece = match path {
        Path::Coil(turns) => {
            let rise = 15.0 / (2.0 * PI);
            let s = hypot(20.0, rise);
            PathPiece::Segs(vec![PathSeg::Helix {
                a: Point3::ORIGIN,
                centre: Point3::new(-20.0, 0.0, 0.0),
                axis: Vec3::new(0.0, -20.0 / s, rise / s),
                angle: 2.0 * PI * turns,
                rise,
            }])
        }
        Path::Bent => PathPiece::Spline {
            fit: vec![
                Point3::ORIGIN,
                Point3::new(4.0, 0.0, 20.0),
                Point3::new(0.0, 0.0, 40.0),
            ],
            reversed: false,
        },
    };
    let along = PointPath {
        pieces: vec![piece],
    };
    let z = match path {
        Path::Coil(_) => Vec3::Z,
        Path::Bent => along_segs(&along.segs().unwrap(), 0.0).unwrap().1,
    };
    let at = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
    let how = PathFrame::Shaped(Shape::PLAIN);
    let made = sweep_point_path(&region, &at, &along, &how, cx, &mut Budget::unlimited());
    let b = made.unwrap().body;
    let cap = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) && !at_foot(f))
        .max_by(|f, g| lowest(f).total_cmp(&lowest(g)))
        .unwrap();
    let edges: Vec<EdgeId> = cap.uses().map(|u| u.edge().id()).collect();
    assert_eq!(edges.len(), 4);
    let size = Length::from_mm(1.5);
    let (size, section) = match end {
        End::Chamfer => (Size::Chamfer(Chamfer::Equal(size)), Section::Chord),
        End::Round => (Size::Radius(size), Section::Circle),
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    scx_blend::blend(&b, &[ask], cx).unwrap().done.body
}

fn lowest(f: &Face<'_>) -> f64 {
    f.uses()
        .map(|u| u.edge().start().point().z)
        .fold(f64::INFINITY, f64::min)
}

/// Whether every corner of `f` is one of the section's at the origin.
fn at_foot(f: &Face<'_>) -> bool {
    f.uses()
        .all(|u| (u.edge().start().point().distance(Point3::ORIGIN) - hypot(3.0, 3.0)).abs() < 1.7)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let m = mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop);
    m.unwrap().volume
}

/// Shells `path`'s bar with its far end blended by each wall (inward above 0, the foot open where
/// told) under both proofs: the volume, the faces, and a Full check with nothing found or left
/// open. The volume is held to 5e-4 at any wall: the moved walls are nets fitted within 5e-6, over
/// some hundreds of square millimetres.
fn shells(path: Path, end: End, cases: &[(f64, bool, f64, usize)]) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = bar(path, end, &mut cx);
        let foot: Vec<FaceId> = b.faces().filter(at_foot).map(Face::id).collect();
        assert_eq!(foot.len(), 1);
        for &(wall, open, want, faces) in cases {
            let what = format!("{path:?} {end:?} wall {wall} open {open} {proofs:?}");
            let taken: &[FaceId] = if open { &foot } else { &[] };
            let made = shell(&b, taken, Length::from_mm(-wall), Join::Extend, &mut cx);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
            let got = volume(&made);
            assert!((got - want).abs() <= 5e-4, "{what}: {got} for {want}");
            assert_eq!(made.faces().len(), faces, "{what}");
            let found = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
            let (list, open) = (&found.list, &found.undecided);
            assert!(found.is_clean(), "{what}: {list:?} {open:?}");
        }
    }
}

/// PF9058: at each corner of the chamfered end an edge about 2e-3 mm long parts a wall from the
/// chamfer across the corner. Offset, its ends pass each other: the edge flips, between the other
/// two faces, on curved walls as on planes.
#[test]
fn a_coil_with_its_end_chamfered_shells() {
    let cases = [
        (1.0, false, 648.002_897, 20),
        (0.3, true, 218.520_217, 19),
        (-1.0, true, 914.959_583, 19),
    ];
    shells(Path::Coil(0.25), End::Chamfer, &cases);
}

/// The same on a bar bent in a plane: two of its walls are flat and two bent.
#[test]
fn a_bent_bar_with_its_end_chamfered_shells() {
    let cases = [
        (0.3, false, 290.556_434, 20),
        (2.0, true, 1_294.499_063, 19),
        (-1.0, true, 1_174.032_238, 19),
    ];
    shells(Path::Bent, End::Chamfer, &cases);
}

/// PF9058: the four rounds come off together, the sharp bar is offset, and they are made again at
/// their offset radius, their mitres with them. A wall thicker than the radius leaves the cavity
/// sharp (four faces fewer). Walls 0.05 and -1 were undecided at the mitres, and 0.3 left a stub of a
/// trim, under Sample.
#[test]
fn a_bent_bar_with_its_end_rounded_shells() {
    let cases = [
        (0.05, false, 51.330_034, 20),
        (0.3, false, 292.930_121, 20),
        (2.0, true, 1_306.317_460, 15),
        (-1.0, true, 1_182.402_404, 19),
    ];
    shells(Path::Bent, End::Round, &cases);
}

/// PF9009: the same on a coil, all four walls curved.
#[test]
fn a_coil_with_its_end_rounded_shells() {
    shells(
        Path::Coil(0.25),
        End::Round,
        &[(1.0, false, 655.324_819, 20)],
    );
}
