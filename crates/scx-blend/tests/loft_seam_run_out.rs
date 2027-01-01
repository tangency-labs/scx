// Written for solidcorex. Apache-2.0.
//! Rounds on the corner seams of a loft from a square of concave arcs to a circle, each round
//! running out to a point on the circle (row `PF6130`, Brett's design `concave_square_loft`):
//! the square 20 x 20 at z 0, each side an arc of sag 2 (radius 26) cut at its middle, lofted
//! to the circle of radius 5 at z 20, leaving the square at 15 degrees and the circle at 30,
//! strength 1; the four seams from the square's corners rounded 2.
//!
//! **Topology.** A seam's crease fades to nothing at the circle, so its round narrows to a
//! point there: the face's two rails meet at the seam's top vertex. scx closes the face's
//! loop in `uv` with a collapsed edge at that vertex, as it closes a sphere at a pole (research
//! 80, `BL52d` as built). Each round takes away the seam and adds two rails, its section on the
//! square and that pole edge, and splits the seam's corner vertex in two: 24 edges, 16
//! vertices and 10 faces become 36, 20 and 14. The pin closes the same face with no edge at the
//! point (32 edges, as its sphere has 1 edge where scx's has 3): the 4 edges more are the
//! poles, each collapsed onto a vertex the body already has. No edge with a curve is short.
//!
//! **Volume.** The seams lie far apart, so the four rounds take away four times what one
//! takes (to `1e-6`). The loft holds its angles all along both ends and is that of the whole arcs
//! (issue 1497), 5177.184734411, and the ball takes 30.285762960 at a seam, both integrated apart
//! from the kernel, so the design is 5056.041682571. One saved before 2026-12-30
//! (`LoftRules::as_saved`) is 5158.620948095 less 30.392442119 a seam, 5037.051179619 (PF8131).
//! The pin's loft does not hold them, and its design is 5033.215147. The rule before that gave
//! 4974.191033 (`LeaveRule::ControlPoints`).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{Leave, Loft, LoftEnd, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::Segment;

/// Half the square's side.
const H: f64 = 10.0;
/// How far each side bows in at its middle.
const SAG: f64 = 2.0;
/// The circle's radius.
const R: f64 = 5.0;
/// The circle's height.
const TOP: f64 = 20.0;

/// Under sampled proofs, as SolidCraft builds the design: proved, the rails' march stops on a
/// knot line of the wall (row `PF6126`).
fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The square of concave arcs, counter-clockwise from (-H, -H), each side cut at its middle.
fn square() -> Vec<Segment> {
    let r = (H * H + SAG * SAG) / (2.0 * SAG);
    let corners = [(-H, -H), (H, -H), (H, H), (-H, H)];
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let mut out = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let m = ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0);
        let len = fmath::hypot(m.0, m.1);
        let (ux, uy) = (m.0 / len, m.1 / len);
        let mid = (m.0 - ux * SAG, m.1 - uy * SAG);
        let c = Point2::new(mid.0 + ux * r, mid.1 + uy * r);
        out.push(Segment::arc(c, p(a), p(mid), Sense::Reversed));
        out.push(Segment::arc(c, p(mid), p(b), Sense::Reversed));
    }
    out
}

fn lofted() -> Brep {
    lofted_by(LoftRules::as_saved().with_whole_curves(true))
}

fn lofted_by(rule: LoftRules) -> Brep {
    let sections = [
        Profile::new(level(0.0), square()),
        Profile::new(
            level(TOP),
            vec![Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward)],
        ),
    ];
    let leave = |deg: f64| {
        LoftEnd::Leave(Leave {
            angle: deg.to_radians(),
            strength: 1.0,
        })
    };
    let how = Loft::new(rule).with_ends(leave(15.0), leave(30.0));
    cx_run(|cx| loft(&sections, &how, cx)).unwrap().body
}

/// The edge's two end points, `None` for a collapsed edge.
fn ends(e: &scx_brep::Edge<'_>) -> Option<(Point3, Point3)> {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some((curve.point(interval.min()), curve.point(interval.max())))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The seams from the square's corners up to the circle.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let corner = |p: Point3| {
        p.z.abs() < 1e-9 && (p.x.abs() - H).abs() < 1e-9 && (p.y.abs() - H).abs() < 1e-9
    };
    let top = |p: Point3| (p.z - TOP).abs() < 1e-9;
    b.edges()
        .filter(|e| ends(e).is_some_and(|(a, c)| (corner(a) && top(c)) || (corner(c) && top(a))))
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, edges: Vec<EdgeId>) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    cx_run(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The four rounds: 14 faces, 36 edges, 20 vertices, Full clean, no edge with a curve
/// shorter than a micrometre, and one collapsed edge at the top of each seam, on a vertex of
/// the circle where the round's two rails meet.
#[test]
fn each_seam_round_closes_at_one_pole_edge() {
    let loft = lofted();
    assert_eq!(counts(&loft), [10, 24, 16]);
    let s = seams(&loft);
    assert_eq!(s.len(), 4);
    let tops: Vec<Point3> = s
        .iter()
        .map(|&e| {
            let (a, c) = ends(&loft.edge(e).unwrap()).unwrap();
            if a.z > c.z { a } else { c }
        })
        .collect();
    let out = rounded(&loft, s);
    assert_eq!(counts(&out), [14, 36, 20]);
    let report = cx_run(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    // each seam's top carries exactly one pole edge
    let mut met = [0usize; 4];
    for e in out.edges() {
        if let Some((a, c)) = ends(&e) {
            assert!((c - a).length() > 1e-3, "{:?} {a:?} {c:?}", e.id());
            continue;
        }
        assert_eq!(e.start().id(), e.end().id());
        let v = e.start();
        let p = v.point();
        let at: Vec<usize> = (0..4).filter(|&i| (tops[i] - p).length() < 1e-9).collect();
        assert_eq!(at.len(), 1, "{p:?}");
        met[at[0]] += 1;
        // the round's two rails and the circle's two arcs, each an edge with a curve
        let curves = out
            .edges()
            .filter(|x| {
                matches!(x.shape(), EdgeShape::Curve { .. })
                    && (x.start().id() == v.id() || x.end().id() == v.id())
            })
            .count();
        assert_eq!(curves, 4, "{p:?}");
    }
    assert_eq!(met, [1; 4]);
}

/// The four rounds take away four times what one takes, and the design's volume is the
/// loft's less what the ball takes at each seam.
#[test]
fn seam_rounds_add_up() {
    // The loft holds its angles all along both ends, and the ball takes at a seam the area between
    // the wall and its path integrated over the height from the wall's net alone. The pin's loft
    // does not hold them: 5033.215147.
    for (rule, lofted, seam) in [
        (
            LoftRules::as_saved().with_whole_curves(true),
            5_177.184_734_411,
            30.285_762_960,
        ),
        (LoftRules::as_saved(), 5_158.620_948_095, 30.392_442_119),
    ] {
        let loft = lofted_by(rule);
        let whole = vol(&loft);
        let s = seams(&loft);
        let four = whole - vol(&rounded(&loft, s.clone()));
        let one = whole - vol(&rounded(&loft, vec![s[0]]));
        assert!((four - 4.0 * one).abs() < 1e-6 * four, "{four} {one}");
        let design = whole - four;
        let want = lofted - 4.0 * seam;
        assert!((design - want).abs() < 1e-4, "{rule:?}: {design} {want}");
    }
}
