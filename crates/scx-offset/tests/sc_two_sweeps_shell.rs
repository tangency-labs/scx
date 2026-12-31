// Written for solidcorex. Apache-2.0.
//! SolidCraft's shell of two sweeps of one circle (row `PF4729`, from
//! `shell_regressions::a_shell_of_two_sweeps_from_one_circle_meets_past_their_tangent_point`):
//! a disc of radius 30 and height 8 with two circles of radius 20 at z 40, centred 40 either
//! side of the axis, each swept parallel to itself down a line onto the circle of radius 20 on
//! the disc's top (the union is `scx-make`'s `sweep_two_of_one_circle`), hollowed 1.5 inward
//! open at the disc's bottom, as SolidCraft calls it (`Join::Extend`, `Proofs::Sample`). The
//! two walls' offsets meet on the rim circle's offset and on a curve through it that runs past
//! the walls' tangent point. The shell ran over 300 s in `offset::stations::creases`.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeShape, Face, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Orientation, Path, PathFrame, Piece, Shape, Turn, revolve, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn disc() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(30.0, 8.0)),
        Segment::line(p(30.0, 8.0), p(0.0, 8.0)),
        Segment::line(p(0.0, 8.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The circle of radius 20 at `(40 side, 0, 40)` swept parallel to itself down to the disc's
/// top circle.
fn oblique(side: f64) -> Brep {
    let doc = Document::default();
    let top = Point3::new(40.0 * side, 0.0, 40.0);
    let plane = Frame::new(top, Vec3::Z, Vec3::X).unwrap();
    let circle = Segment::circle_seamed_at(
        Point2::new(0.0, 0.0),
        20.0,
        Point2::new(20.0, 0.0),
        Sense::Forward,
    )
    .unwrap();
    let region = Region::new(vec![circle], Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: top,
            to: Point3::new(0.0, 0.0, 8.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    sweep(&region, &plane, &path, &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The plane face at z = 0.
fn bottom(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12 && s.frame().origin().z.abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The shell under `proofs`, with its Full check.
fn shelled(proofs: Proofs) -> Result<(Brep, scx_check::Findings), String> {
    let solid = union(&union(&disc(), &oblique(-1.0)), &oblique(1.0));
    let open = bottom(&solid);
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = shell(
        &solid,
        &[open],
        Length::from_mm(-1.5),
        Join::Extend,
        &mut cx,
    )
    .map_err(|e| format!("{e:?}"))?
    .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    Ok((body, found))
}

/// The shell builds one clean solid with the pin's counts and volume. The two walls' offsets meet
/// in the plane `x = 0` from the rim's tangent point on past the source edge's far end (its end
/// tangent run on): the meet's stations are fitted in pieces cut at both of the source edge's
/// ends, where the station path turns onto its run-ons. Before, one cubic ran across each turn and
/// its error only halved with each doubling of the stations (past 8192 stations a side, over 300 s
/// in SolidCraft). The pin (a10f65bfd5) builds 13 faces, 24 edges, 16 vertices and 20388.1094934,
/// its union the closed form 94510.9057044 as here.
///
/// The offset's own gate and the full check both prove the walls' offsets meet along their edges
/// alone, their tangent point inside each edge too (row PF12572; before, the check left the pair
/// undecided there and the shell owed it, `Owed::EditPairs`).
fn meets_past_their_tangent_point(proofs: Proofs) {
    let (body, found) = shelled(proofs).unwrap_or_else(|e| panic!("{e}"));
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    assert_eq!(found.class, Class::Solid);
    let owes = Basis::Sampled {
        owed: Owed::EditPairs,
    };
    assert!(!body.noted().contains(&owes), "{:?}", body.noted());
    assert_eq!(
        [
            body.faces().count(),
            body.edges().count(),
            body.vertices().count()
        ],
        [13, 24, 16]
    );
    let (got, pin) = (vol(&body), 20388.1094933936);
    assert!(
        (got - pin).abs() < 1e-6 * pin,
        "{got} against the pin's {pin}"
    );
}

/// Under `Proofs::Prove`, as SolidCraft's test runs it.
#[test]
fn a_shell_of_two_sweeps_from_one_circle_meets_past_their_tangent_point() {
    meets_past_their_tangent_point(Proofs::Prove);
}

#[test]
fn a_shell_of_two_sweeps_from_one_circle_is_decided_under_sample_too() {
    meets_past_their_tangent_point(Proofs::Sample);
}

/// A 16 x 12 bar with one side an arc 2 deep, carried parallel to itself 20 along a line and on
/// round an arc of 60, one edge beside the arc side rounded by 2, hollowed 1 inward open at the
/// far end (row PF9485). The two walls beside the round share the sharp edge as a border. With
/// the round taken off, their section was looked for along it in boxes of the resolution, each
/// one a root by itself: millions of them, unfinished after 12 minutes. The shell is refused where
/// the walls' section is not decided. Solidcore builds it: volume 3060.624.
#[test]
fn a_shell_whose_walls_meet_along_their_border_ends() {
    let doc = Document::default();
    let p = Point2::new;
    let radius = 17.0; // 16 wide, 2 deep
    let outline = vec![
        Segment::line(p(-8.0, -6.0), p(8.0, -6.0)),
        Segment::line(p(8.0, -6.0), p(8.0, 6.0)),
        Segment::arc(
            p(0.0, 8.0 - radius),
            p(8.0, 6.0),
            p(-8.0, 6.0),
            Sense::Forward,
        ),
        Segment::line(p(-8.0, 6.0), p(-8.0, -6.0)),
    ];
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let foot = Point3::new(0.0, 0.0, -20.0);
    let plane = Frame::new(foot, Vec3::Z, Vec3::X).unwrap();
    let pieces = [
        Piece::Line {
            from: foot,
            to: Point3::ORIGIN,
        },
        Piece::Arc {
            centre: Point3::new(0.0, -60.0, 0.0),
            axis: Vec3::X.normalized().unwrap(),
            start: Point3::ORIGIN,
            angle: 0.6,
        },
    ];
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.1,
        },
        ..Shape::PLAIN
    });
    let sharp = sweep(&region, &plane, &path, &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the edge's piece along the line and the one along the arc, which meet at the origin's height
    let beside = |q: Point3| (q.x - 8.0).abs() < 1e-6 && (q.y - 6.0).abs() < 1e-6;
    let edges: Vec<_> = sharp
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let ends = [interval.min(), interval.max()].map(|u| curve.point(u));
                (ends[0].z - ends[1].z).abs() > 1.0 && ends.into_iter().any(beside)
            }
            EdgeShape::Collapsed => false,
        })
        .map(Edge::id)
        .collect();
    assert_eq!(edges.len(), 2);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let part = blend(&sharp, &[ask], &mut cx).unwrap().done.body;
    let height = |f: FaceId| match part.face(f).unwrap().surface() {
        Surface::Plane(s) => s.frame().origin().z,
        _ => f64::NEG_INFINITY,
    };
    let end = part
        .faces()
        .map(Face::id)
        .max_by(|&a, &b| height(a).total_cmp(&height(b)))
        .unwrap();
    match shell(&part, &[end], Length::from_mm(-1.0), Join::Extend, &mut cx) {
        Ok(made) => {
            let got = vol(&made.body);
            assert!((got - 3060.624).abs() < 0.05, "{got}");
        }
        Err(e) => {
            let why = format!("{e:?}");
            assert!(why.contains("Unsupported"), "{why}");
        }
    }
}
