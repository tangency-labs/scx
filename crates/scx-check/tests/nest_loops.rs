// Written for solidcorex. Apache-2.0.
//! A face's inner loops nested inside its outer loop and outside each other (the pin's
//! face test 37), as sheets of one plane face with the truth by construction.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::f64::consts::TAU;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, FinishCause, GeometryCause,
    RegionId, ShellRecord, VertexId, VertexRecord,
};
use scx_check::{CheckError, Finding, Scope, check};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

type Use = (EdgeId, Sense);

/// A sheet of one plane face, built edge by edge.
struct Sheet {
    d: Draft,
    v: Vec<VertexId>,
}

impl Sheet {
    fn new(points: &[[f64; 2]]) -> Self {
        let mut d = Draft::new();
        let v = points
            .iter()
            .map(|&[x, y]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        Self { d, v }
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, a: usize, b: usize) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        let e = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [self.v[a], self.v[b]]);
        self.d.add_edge(e).unwrap()
    }

    fn line(&mut self, a: usize, b: usize) -> Use {
        let p = |i: usize| self.d.vertex(self.v[i]).unwrap().point();
        let (p, q) = (p(a), p(b));
        let c = Curve::Line(Line::new(p, q - p).unwrap());
        (self.edge(c, 0.0, 1.0, a, b), Sense::Forward)
    }

    /// The vertices given by index as a closed polygon.
    fn ring(&mut self, r: &[usize]) -> Vec<Use> {
        (0..r.len())
            .map(|i| self.line(r[i], r[(i + 1) % r.len()]))
            .collect()
    }

    /// A whole circle of radius `r` about `(x, y)` from vertex `a` (at angle 0), run
    /// clockwise: a hole.
    fn hole(&mut self, x: f64, y: f64, r: f64, a: usize) -> Vec<Use> {
        let f = Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        vec![(self.edge(c, 0.0, TAU, a, a), Sense::Reversed)]
    }

    fn on(self, loops: &[Vec<Use>]) -> Brep {
        self.try_on(loops).unwrap()
    }

    fn try_on(mut self, loops: &[Vec<Use>]) -> Result<Brep, FinishCause> {
        let doc = Document::default();
        let surface = Surface::Plane(Plane::new(Frame::WORLD));
        let shell = self
            .d
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let loops = self.d.exact_loops(&surface, loops, &doc).unwrap();
        self.d
            .add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
        self.d.finish(&doc).map(|(b, _)| b).map_err(|u| u.cause)
    }
}

/// The square `[0, 10]^2` as vertices 0..4, then `more`.
fn square_and(more: &[[f64; 2]]) -> Sheet {
    let mut p = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    p.extend_from_slice(more);
    Sheet::new(&p)
}

/// The loops of the body's one face that are not nested, as `(inner, within)`, at every
/// scope.
fn unnested(b: &Brep) -> Vec<(usize, Option<usize>)> {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut all = Vec::new();
    for scope in [Scope::Import, Scope::Stitched, Scope::Full] {
        let found: Vec<(usize, Option<usize>)> = check(b, &mut cx, scope)
            .unwrap()
            .list
            .into_iter()
            .filter_map(|f| match f {
                Finding::LoopNotNested { inner, within, .. } => Some((inner, within)),
                _ => None,
            })
            .collect();
        if scope != Scope::Import {
            assert_eq!(found, all, "{scope:?}");
        }
        all = found;
    }
    let face = b.faces().next().unwrap();
    let proved = scx_check::loops_unnested(face);
    assert_eq!(proved, !all.is_empty());
    let paid = |limit, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let told = scx_check::loops_unnested_paid(face, &mut budget, stop);
        (told, budget.used())
    };
    let (told, used) = paid(u64::MAX, &stop);
    assert_eq!(told.unwrap(), proved);
    if used > 0 {
        let short = paid(used - 1, &stop).0;
        assert!(
            matches!(short, Err(CheckError::Exhausted { .. })),
            "{short:?}"
        );
        let ended = Stop::new();
        ended.set();
        let stopped = paid(u64::MAX, &ended).0;
        assert!(matches!(stopped, Err(CheckError::Cancelled)), "{stopped:?}");
    }
    all
}

#[test]
fn holes_inside_the_outline_and_apart_are_nested() {
    let mut s = square_and(&[[4.0, 5.0], [7.0, 2.0], [9.0, 2.0], [8.0, 4.0], [4.0, 8.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let round = s.hole(3.0, 5.0, 1.0, 4);
    // a triangle run clockwise
    let triangle = s.ring(&[5, 7, 6]);
    let high = s.hole(3.0, 8.0, 1.0, 8);
    let b = s.on(&[outer, round, triangle, high]);
    assert_eq!(unnested(&b), vec![]);
}

#[test]
fn a_hole_beyond_the_outline_is_not_nested() {
    let mut s = square_and(&[[14.0, 5.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let away = s.hole(13.0, 5.0, 1.0, 4);
    let b = s.on(&[outer, away]);
    assert_eq!(unnested(&b), vec![(1, None)]);
}

#[test]
fn a_hole_inside_another_hole_is_not_nested() {
    let mut s = square_and(&[[8.0, 5.0], [6.0, 5.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let big = s.hole(5.0, 5.0, 3.0, 4);
    let small = s.hole(5.0, 5.0, 1.0, 5);
    let b = s.on(&[outer, big, small]);
    // the small hole lies inside the big one; the big one's sample, on its own circle, is
    // outside the small one
    assert_eq!(unnested(&b), vec![(2, Some(1))]);
}

#[test]
fn a_face_of_holes_alone_asks_only_that_they_lie_apart() {
    let mut s = Sheet::new(&[[2.0, 0.0], [8.0, 0.0]]);
    let a = s.hole(1.0, 0.0, 1.0, 0);
    let b = s.hole(7.0, 0.0, 1.0, 1);
    let apart = s.on(&[a, b]);
    assert_eq!(unnested(&apart), vec![]);

    let mut s = Sheet::new(&[[6.0, 0.0], [5.0, 0.0]]);
    let big = s.hole(3.0, 0.0, 3.0, 0);
    let small = s.hole(4.0, 0.0, 1.0, 1);
    let inside = s.on(&[big, small]);
    assert_eq!(unnested(&inside), vec![(1, Some(0))]);
}

/// The pin's `plates_with_holes_check_the_same_with_and_without_the_winding_hulls`, its
/// face: a plate face with a grid of round holes is nested.
#[test]
fn a_plate_with_a_grid_of_holes_is_nested() {
    let mut points = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    for i in 0..4 {
        for j in 0..4 {
            points.push([2.0 * f64::from(i) + 2.5, 2.0 * f64::from(j) + 2.0]);
        }
    }
    let mut s = Sheet::new(&points);
    let mut loops = vec![s.ring(&[0, 1, 2, 3])];
    for k in 0..16 {
        let [x, y] = points[4 + k];
        loops.push(s.hole(x - 0.5, y, 0.5, 4 + k));
    }
    let b = s.on(&loops);
    assert_eq!(unnested(&b), vec![]);
}

/// The pin's `face37_fails_when_the_outer_loop_is_not_first`: with the hole listed first,
/// the square lies around the hole. Here the draft's finish refuses it before any check
/// runs: the second loop turns counter-clockwise where an inner loop must turn clockwise.
#[test]
fn a_face_whose_outline_is_not_first_is_refused_at_finish() {
    let mut s = square_and(&[[6.0, 5.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let hole = s.hole(5.0, 5.0, 1.0, 4);
    let refused = s.try_on(&[hole, outer]).unwrap_err();
    assert!(
        matches!(
            refused,
            FinishCause::Geometry(GeometryCause::LoopOrientation { lp: 1, .. })
        ),
        "{refused:?}"
    );
}
