// Written for solidcorex. Apache-2.0.
//! [`loops_hold`] on a sheet of one plane face bounded by whole circles and ellipses: a face
//! proved to have lost its outer loop is refused, one whose loops' sign does not show is not.

use super::*;
use scx_brep::op::PlainCx;
use scx_brep::{Document, Draft, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord};
use scx_brep::{UseGeom, VertexRecord};
use scx_curve::{Ellipse, Ellipse2};
use scx_num::frame::Frame2;

/// The world plane bounded by an ellipse a loop about the origin, each of semi-axes `[a, b]`,
/// run counter-clockwise where its flag says so.
fn sheet(loops: &[([f64; 2], bool)]) -> Brep {
    sheets(&[loops])
}

/// One face for each of `faces`, as [`sheet`] makes it.
fn sheets(faces: &[&[([f64; 2], bool)]]) -> Brep {
    let mut d = Draft::new();
    for loops in faces {
        add(&mut d, loops);
    }
    d.finish_unoriented(&Document::default()).unwrap().0
}

fn add(d: &mut Draft, loops: &[([f64; 2], bool)]) {
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut records = Vec::new();
    for &([a, b], ccw) in loops {
        let radii = [a, b].map(Length::from_mm);
        let curve = Ellipse::new(Frame::WORLD, radii[0], radii[1], Sense::Forward).unwrap();
        let interval = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let v = d
            .add_vertex(VertexRecord::new(Point3::new(a, 0.0, 0.0)))
            .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Ellipse(curve),
            interval,
        };
        let e = d.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
        let flat = Ellipse2::new(Frame2::WORLD, radii[0], radii[1], Sense::Forward);
        let geom = UseGeom::Pcurve {
            curve: Curve2::Ellipse(flat.unwrap()),
            interval,
        };
        let sense = if ccw { Sense::Forward } else { Sense::Reversed };
        records.push(LoopRecord::new(vec![EdgeUse::new(e, sense, geom)]));
    }
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    d.add_face(FaceRecord::new(plane, [shell, shell], records))
        .unwrap();
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    f(&mut PlainCx::new().cx(&doc))
}

/// What [`loops_hold`] says of the one face of `made`, which was `was`.
fn asked(was: &Brep, made: &Brep) -> Result<(), LocalError> {
    let faces = made.faces().map(Face::id).collect();
    with_cx(|cx| loops_hold(was, made, &faces, cx))
}

fn region(b: &Brep) -> Option<bool> {
    b.faces().next().unwrap().record().is_bounded_region()
}

/// Two ellipses a micrometre apart: from a semi-axis of 1e6 mm the sign of the area between
/// them does not show, though neither has moved through its ends. Doubt refuses nothing.
#[test]
fn a_thin_ring_whose_sign_does_not_show_is_left() {
    for a in [1e5, 1e6, 1e7, 1e8] {
        let i = a - 0.001;
        let ring = sheet(&[([a, 0.8 * a], true), ([i, 0.8 * i], false)]);
        assert_eq!(region(&ring), (a < 1e6).then_some(true), "{a}");
        assert_eq!(asked(&ring, &ring), Ok(()), "{a}");
    }
}

/// A ring whose outer loop is wound the other way round, and a disc turned so, name the face,
/// never one of its curves. A plane with a hole in it was unbounded before: it stays as it was.
#[test]
fn a_face_that_lost_its_outer_loop_is_named() {
    let ring = sheet(&[([5.0, 4.0], true), ([2.0, 1.0], false)]);
    let over = sheet(&[([5.0, 4.0], false), ([2.0, 1.0], false)]);
    let (disc, hole) = (sheet(&[([5.0, 4.0], true)]), sheet(&[([5.0, 4.0], false)]));
    let face = ring.faces().next().unwrap().id();
    let named = Err(LocalError::from(ReplaceRefusal::TurnedOver { face }));
    for (was, made) in [(&ring, &over), (&disc, &hole)] {
        assert_eq!(region(made), Some(false));
        assert_eq!(asked(was, was), Ok(()));
        assert_eq!(asked(was, made), named);
    }
    assert_eq!(asked(&hole, &hole), Ok(()));
}

/// A thin ring with both its loops wound the other way round, at 1e7 mm: the sign does not show,
/// and with the inner ellipse 100 mm further in it does. Nothing turned over between the two: a
/// face not proved finite before is no evidence, and doubt stays the caller's to judge.
#[test]
fn a_face_not_proved_finite_before_is_not_turned_over() {
    let a = 1e7;
    let turned = |by: f64| {
        let i = a - by;
        sheet(&[([i, 0.8 * i], true), ([a, 0.8 * a], false)])
    };
    let (was, made) = (turned(0.001), turned(100.0));
    assert_eq!((region(&was), region(&made)), (None, Some(false)));
    assert_eq!(asked(&was, &made), Ok(()));
    let faces: BTreeSet<_> = made.faces().map(Face::id).collect();
    let face = *faces.first().unwrap();
    let how = (Judge::Proved, Crossings::Refused);
    let proved = with_cx(|cx| judge_loops((&was, &made), &faces, how, &BTreeMap::new(), cx));
    assert_eq!(proved, Err(ReplaceRefusal::LoopsUnchecked { face }.into()));
    // The same result from a face proved finite is one turned over.
    let disc = sheet(&[([a, 0.8 * a], true)]);
    let over = Err(ReplaceRefusal::TurnedOver { face }.into());
    assert_eq!((region(&disc), asked(&disc, &made)), (Some(true), over));
}

/// A new face with no outer loop is refused beside faces all proved finite, and left beside one
/// that was unbounded or whose sign does not show.
#[test]
fn a_new_face_is_judged_by_the_flat_faces_before() {
    let (disc, hole) = ([([5.0, 4.0], true)], [([5.0, 4.0], false)]);
    let (a, i) = (1e7, 1e7 - 0.001);
    let ring = [([a, 0.8 * a], true), ([i, 0.8 * i], false)];
    for (old, refused) in [(&disc[..], true), (&hole[..], false), (&ring[..], false)] {
        let (was, made) = (sheet(old), sheets(&[old, &hole]));
        let face = made.faces().last().unwrap().id();
        assert!(was.face(face).is_none());
        let want = if refused {
            Err(ReplaceRefusal::TurnedOver { face }.into())
        } else {
            Ok(())
        };
        assert_eq!(asked(&was, &made), want, "{old:?}");
    }
}

/// A draft that finds no box of a face says it turned over only for a flat one: a patch of a
/// cylinder wound the other way round has none either, its rulings having no end.
#[test]
fn only_a_flat_face_with_no_box_is_turned_over() {
    let patch = |[from, to]: [f64; 2]| {
        let sides = [
            (Some([0.0; 3]), [from, to]),
            (None, [to, to]),
            (Some([1.0, 0.0, 0.0]), [to, from]),
            (None, [from, from]),
        ];
        crate::loops::tests::round_loop(1.0, &sides).unwrap()
    };
    let (disc, hole) = (sheet(&[([5.0, 4.0], true)]), sheet(&[([5.0, 4.0], false)]));
    for (was, made, flat) in [
        (patch([0.0, 1.0]), patch([1.0, 0.0]), false),
        (disc, hole, true),
    ] {
        assert_eq!((region(&was), region(&made)), (Some(true), Some(false)));
        let f = made.faces().next().unwrap();
        assert_eq!(f.uv_box(), None);
        let none = LocalError::Unsupported(LocalCause::NoUvBox(f.id()));
        let named = if flat {
            ReplaceRefusal::TurnedOver { face: f.id() }.into()
        } else {
            none.clone()
        };
        assert_eq!(no_box(&was, &made, none, &Stop::new()), named);
    }
}
