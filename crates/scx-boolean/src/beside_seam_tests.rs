// Written for solidcorex. Apache-2.0.
//! What a corner beside a section is proved not to do to it, and what a wall's own seam that crosses one is (#4242).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::{Brep, Document, VertexId};
use scx_curve::Line;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::block;

use super::*;

const REACH: f64 = 1e-5;

fn point(at: Point3, on: [Vec<On>; 2]) -> Point {
    Point {
        at,
        anchor: None,
        gap: 0.0,
        on,
        tangent: false,
        banded: false,
        crossed: 0.0,
        inside: Vec::new(),
    }
}

/// A block, one of its edges with the corner it starts at, and the directions along it and square to it.
struct Corner {
    block: Brep,
    edge: EdgeId,
    from: f64,
    vertex: VertexId,
    at: Point3,
    along: Vec3,
    across: Vec3,
}

fn corner() -> Corner {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let block = block(&f, [Length::from_mm(1.0); 3], &Document::default());
    let block = block.unwrap().body;
    let e = block.edges().next().unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        unreachable!()
    };
    let (edge, from, vertex) = (e.id(), interval.min(), e.ends()[0]);
    let (at, far) = (curve.point(from), curve.point(interval.max()));
    let along = Vec3::from((far - at).normalized().unwrap());
    let other = if along.x.abs() < 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let across = along.cross(other);
    Corner {
        block,
        edge,
        from,
        vertex,
        at,
        along,
        across,
    }
}

impl Corner {
    /// The points: the corner, a touch of the two faces, and where its edge crosses the curve `past` on.
    fn points(&self, past: f64, flip: bool) -> [Point; 2] {
        let crossing = On::Edge {
            edge: self.edge,
            t: self.from + past,
        };
        let [mut corner, crossing] = [
            (self.at, On::Vertex(self.vertex)),
            (self.at + self.along * past, crossing),
        ]
        .map(|(at, on)| {
            point(
                at,
                if flip {
                    [vec![], vec![on]]
                } else {
                    [vec![on], vec![]]
                },
            )
        });
        corner.tangent = true;
        [corner, crossing]
    }

    /// Whether a line square to the edge, `past` on from the corner, ends short of it, where the edge is read to
    /// cross it `aside` along the line.
    fn ask(
        &self,
        points: &[Point],
        past: f64,
        cuts: &[(f64, usize)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let line = Line::new(self.at + self.along * past, self.across).unwrap();
        let (curve, span) = (Curve::Line(line), Extent1d::new(-1.0, 1.0).unwrap());
        let ops = Operands {
            a: &self.block,
            b: &self.block,
        };
        let cut = (0.0, 0);
        ends_short_of(
            ops,
            [points, &[]],
            &curve,
            &span,
            cut,
            cuts,
            REACH,
            budget,
            stop,
        )
    }
}

/// A corner farther than the reach from a curve that its edge crosses beside it doesn't end the curve, whichever body it
/// is of. One within the reach does, one where the faces cross and don't touch, and one whose edge crosses too far on,
/// only touches, or doesn't cross.
#[test]
fn a_corner_ends_no_curve_its_edge_crosses_beside_it() {
    let c = corner();
    let ask = |points: &[Point], past: f64, cuts: &[(f64, usize)]| {
        c.ask(points, past, cuts, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    for flip in [false, true] {
        for past in [1.01e-5, 1.2e-5, 5e-5] {
            let points = c.points(past, flip);
            assert!(ask(&points, past, &[(0.0, 1)]), "{past}");
            assert!(ask(&points, past, &[(0.5, 0), (0.9 * REACH, 1)]));
            assert!(ask(&points, past, &[(0.9 * REACH, 1), (0.5, 0)]));
            assert!(!ask(&points, past, &[(1.1 * REACH, 1)]), "{past}: far on");
            let mut proper = points.clone();
            proper[0].tangent = false;
            assert!(!ask(&proper, past, &[(0.0, 1)]), "{past}: a crossing");
            assert!(!ask(&points, past, &[]), "{past}: none");
            let [at, mut touch] = points;
            touch.tangent = true;
            assert!(!ask(&[at, touch], past, &[(0.0, 1)]), "{past}: a touch");
        }
        for past in [0.0, 0.9e-5] {
            let points = c.points(past, flip);
            assert!(!ask(&points, past, &[(0.0, 1)]), "{past}: within the reach");
        }
    }
}

/// A unit for each cut beside it and each member of the point, before any is read, and the distance of each member.
#[test]
fn a_corner_beside_a_curve_is_paid_for_first() {
    let c = corner();
    let points = c.points(1.2e-5, false);
    for n in [1_usize, 100, 400] {
        let cuts = vec![(0.0, 1); n];
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = c.ask(&points, 1.2e-5, &cuts, &mut budget, stop);
            (got, budget.used())
        };
        let go = Stop::new();
        let (got, work) = ask(u64::MAX, &go);
        assert_eq!(got, Ok(true));
        assert!((n as u64 + 2..n as u64 + 8).contains(&work), "{work}");
        assert_eq!(ask(work, &go), (Ok(true), work));
        let short = ask(work - 1, &go).0;
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let halt = Stop::new();
        halt.set();
        assert_eq!(ask(work, &halt), (Err(BooleanError::Cancelled), 0));
    }
}

const WALL: FaceId = FaceId::from_raw(3);
const FACE: FaceId = FaceId::from_raw(5);
const SEAM: EdgeId = EdgeId::from_raw(7);

fn section(faces: [FaceId; 2], ends: [usize; 2]) -> Section {
    Section {
        faces,
        curve: Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
        t: Extent1d::new(0.0, 1.0).unwrap(),
        contact: Contact::Transversal,
        ends: Some(ends),
        pcurves: [None, None],
        stated: None,
        gaps: [None, None],
        near: Length::ZERO,
        near_faces: false,
        sampled: None,
    }
}

/// The seam's piece from the point 0, where it crosses the face, to the point 1, a corner.
fn piece(side: Side, ends: [usize; 2]) -> (Lying, [Point; 2]) {
    let l = Lying {
        side,
        edge: SEAM,
        face: FACE,
        t: Extent1d::new(0.0, 4e-5).unwrap(),
        along: None,
        ends,
    };
    let uv = Point2::new(0.0, 0.0);
    let (mine, theirs) = (
        vec![On::Edge { edge: SEAM, t: 0.0 }],
        vec![On::Face { face: FACE, uv }],
    );
    let on = if side == Side::A {
        [mine, theirs]
    } else {
        [theirs, mine]
    };
    let corner = point(Point3::new(4e-5, 0.0, 0.0), [vec![], vec![]]);
    (l, [point(Point3::ORIGIN, on), corner])
}

/// A wall's own seam that crosses the section stands for none of it where the section goes on both ways there and
/// none of it comes to the seam's other end: in any order, from either end and for either body. It does stand where the section
/// ends at the crossing, where a section comes to the corner, where the two only touch, and for sections of other faces.
#[test]
fn a_seam_that_crosses_the_section_cuts_nothing() {
    for side in [Side::A, Side::B] {
        let faces = if side == Side::A {
            [WALL, FACE]
        } else {
            [FACE, WALL]
        };
        let others = [faces[1], faces[0]];
        for ends in [[0, 1], [1, 0]] {
            let (l, points) = piece(side, ends);
            let ask = |points: &[Point], sections: &[Section]| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut visits = Visits::default();
                let points = [points, &[]];
                beside_its_section(sections, &l, WALL, points, &mut visits, &mut budget, &stop)
                    .unwrap()
                    .is_some()
            };
            let (before, after) = (section(faces, [2, 0]), section(faces, [0, 3]));
            let at_corner = section(faces, [1, 4]);
            let both = [before.clone(), after.clone()];
            assert!(ask(&points, &both));
            assert!(ask(&points, &[after.clone(), before.clone()]));
            assert!(!ask(&points, &both[..1]));
            assert!(!ask(&points, &[before, after, at_corner]));
            assert!(!ask(
                &points,
                &[section(others, [2, 0]), section(others, [0, 3])]
            ));
            let mut touch = points.clone();
            touch[0].tangent = true;
            assert!(!ask(&touch, &both));
        }
    }
}

/// A unit for each full 16 sections, before any is read.
#[test]
fn the_sections_about_a_seam_are_paid_for_first() {
    let (l, points) = piece(Side::A, [0, 1]);
    for n in [16_usize, 100, 400] {
        let mut sections = vec![section([FACE, WALL], [5, 6]); n - 2];
        sections.extend([section([WALL, FACE], [2, 0]), section([WALL, FACE], [0, 3])]);
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let mut visits = Visits::default();
            let points: [&[Point]; 2] = [&points, &[]];
            let got =
                beside_its_section(&sections, &l, WALL, points, &mut visits, &mut budget, stop);
            (got.map(|s| s.is_some()), budget.used())
        };
        let go = Stop::new();
        let work = (n / 16) as u64;
        assert_eq!(ask(work, &go), (Ok(true), work));
        let short = ask(work - 1, &go).0;
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let halt = Stop::new();
        halt.set();
        assert_eq!(ask(work, &halt), (Err(BooleanError::Cancelled), 0));
    }
}
