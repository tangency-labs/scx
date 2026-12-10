// Written for solidcorex. Apache-2.0.
//! `extrude_joined` (PF1042): each run of segments drawn as one curve (the pieces of one
//! ellipse or spline) makes one wall over the one B-spline the pieces are, and
//! `ExtrudeFaces::walls` names that wall for every segment of the run. The pin's
//! `ops::sweep::join_profile_pieces`, with which SolidCraft's extrusion joins its runs.
//!
//! Truths: one face per run plus two caps; the run's segments share one wall id and no other
//! segment has it; `scx_check::contract` passes; the volume is the region's exact area times
//! the height (`scx_mass::mass`); every rim of a run passes through each piece's points at
//! both heights; with no joins the body is `extrude`'s; the same input gives the same body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Contacts;
use scx_curve::Curve;
use scx_make::{ExtrudeFaces, Made, Span, extrude, extrude_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame far from the origin, its axes along no coordinate direction.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn span(h: f64) -> Span {
    Span::new(Length::from_mm(0.0), Length::from_mm(h))
}

fn joined(r: &Region, joins: &[Vec<bool>], frame: &Frame, h: f64) -> Made<ExtrudeFaces> {
    extrude_joined(r, joins, frame, span(h), &mut PlainCx::new().cx(&doc())).unwrap()
}

fn contract(b: &Brep) {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The ellipse `a` by `b` about `c`, axes along x and y, as two half arcs.
fn ellipse(c: Point2, a: f64, b: f64, sense: Sense) -> Vec<Segment> {
    let m = Vec2::new(a, 0.0);
    let (e, w) = (p(c.x + a, c.y), p(c.x - a, c.y));
    vec![
        Segment::ellipse(c, m, b / a, [e, w], sense),
        Segment::ellipse(c, m, b / a, [w, e], sense),
    ]
}

/// A slot 10 wide closed on top by a spline of two cubic pieces meeting tangentially at
/// `(5, 7)`: line, line, cubic, cubic, line.
fn arched() -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
        Segment::cubic(p(10.0, 5.0), p(10.0, 6.5), p(7.0, 7.0), p(5.0, 7.0)),
        Segment::cubic(p(5.0, 7.0), p(3.0, 7.0), p(0.0, 6.5), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ]
}

/// Every truth: `runs[l]` the runs of loop `l` (segment indices as given), each one wall.
fn truths(r: &Region, joins: &[Vec<bool>], frame: &Frame, runs: &[Vec<Vec<usize>>]) {
    let h = 4.0;
    let m = joined(r, joins, frame, h);
    // One wall per segment, less one for each segment a run joins to the one before it.
    let walls: usize = m
        .faces
        .walls
        .iter()
        .enumerate()
        .map(|(l, ws)| {
            let joined: usize = runs
                .get(l)
                .map_or(0, |rs| rs.iter().map(|r| r.len() - 1).sum());
            ws.len() - joined
        })
        .sum();
    assert_eq!(m.body.faces().len(), walls + 2);
    contract(&m.body);
    let want = r.area() * h;
    let got = volume(&m.body, frame.origin());
    assert!((got - want).abs() <= 1e-9 * want, "got {got}, want {want}");
    for (l, loop_runs) in runs.iter().enumerate() {
        let ws = &m.faces.walls[l];
        for run in loop_runs {
            let w = ws[run[0]];
            for (i, &x) in ws.iter().enumerate() {
                assert_eq!(x == w, run.contains(&i), "loop {l} segment {i}");
            }
        }
    }
    // Same input, same body.
    let again = joined(r, joins, frame, h);
    assert!(m.body.same_content(&again.body));
}

/// Each rim of the joined wall `w` passes through the given segments' points at both
/// heights: `segs` placed in `frame`, sampled at sixteenths.
fn rims_hold(m: &Made<ExtrudeFaces>, w: scx_brep::FaceId, segs: &[Segment], frame: &Frame) {
    let face = m.body.face(w).unwrap();
    assert!(matches!(face.surface(), Surface::Nurbs(_)));
    let mut rims = 0;
    for u in face.uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("a collapsed edge")
        };
        if !matches!(curve, Curve::Nurbs(_)) {
            continue;
        }
        rims += 1;
        let at = |t: f64| {
            let d = curve.point(t) - frame.origin();
            (d.dot(*frame.x()), d.dot(*frame.y()), d.dot(*frame.z()))
        };
        let samples: Vec<(f64, f64, f64)> = (0..=4096)
            .map(|k| at(interval.min() + f64::from(k) / 4096.0 * interval.length()))
            .collect();
        for s in segs {
            for k in 0..=16 {
                let q = s.point_at(f64::from(k) / 16.0);
                let near = samples
                    .iter()
                    .map(|&(x, y, _)| scx_num::fmath::hypot(x - q.x, y - q.y))
                    .fold(f64::INFINITY, f64::min);
                assert!(near < 1e-2, "{q:?} {near}");
            }
        }
    }
    assert_eq!(rims, 2);
}

#[test]
fn a_spline_of_two_pieces_is_one_wall() {
    let segs = arched();
    let r = region(segs.clone(), vec![]);
    let joins = vec![vec![false, false, false, true, false]];
    truths(&r, &joins, &plain(), &[vec![vec![2, 3]]]);
    let m = joined(&r, &joins, &plain(), 4.0);
    rims_hold(&m, m.faces.walls[0][2], &segs[2..4], &plain());
}

#[test]
fn a_spline_of_two_pieces_is_one_wall_on_a_tilted_frame() {
    let r = region(arched(), vec![]);
    let joins = vec![vec![false, false, false, true, false]];
    truths(&r, &joins, &tilted(), &[vec![vec![2, 3]]]);
}

#[test]
fn a_whole_ellipse_of_two_halves_is_one_wall_with_one_seam() {
    let r = region(ellipse(p(0.0, 0.0), 6.0, 3.5, Sense::Forward), vec![]);
    for joins in [vec![vec![false, true]], vec![vec![true, true]]] {
        truths(&r, &joins, &plain(), &[vec![vec![0, 1]]]);
        let m = joined(&r, &joins, &plain(), 4.0);
        // One wall: a rim at each height and one upright, its seam.
        assert_eq!(m.body.edges().count(), 3);
        let v = volume(&m.body, Point3::ORIGIN);
        let want = PI * 6.0 * 3.5 * 4.0;
        assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
    }
}

#[test]
fn a_run_wrapping_past_the_loops_first_segment_is_one_wall() {
    // The spline's second piece is given first: segment 0 goes on segment 4.
    let mut segs = arched();
    segs.rotate_left(3);
    let r = region(segs, vec![]);
    let joins = vec![vec![true, false, false, false, false]];
    truths(&r, &joins, &plain(), &[vec![vec![4, 0]]]);
}

#[test]
fn a_hole_the_region_turns_keeps_its_runs_by_the_given_numbers() {
    let outer = vec![
        Segment::line(p(-20.0, -20.0), p(20.0, -20.0)),
        Segment::line(p(20.0, -20.0), p(20.0, 20.0)),
        Segment::line(p(20.0, 20.0), p(-20.0, 20.0)),
        Segment::line(p(-20.0, 20.0), p(-20.0, -20.0)),
    ];
    // The arched slot as a hole, given counter-clockwise: the region runs it the other way.
    let hole: Vec<Segment> = arched()
        .iter()
        .map(|s| s.translated(Vec2::new(-5.0, -3.0)))
        .collect();
    let r = region(outer, vec![hole.clone()]);
    assert!(r.holes_reversed()[0]);
    let joins = vec![vec![], vec![false, false, false, true, false]];
    truths(&r, &joins, &plain(), &[vec![], vec![vec![2, 3]]]);
    let m = joined(&r, &joins, &plain(), 4.0);
    rims_hold(&m, m.faces.walls[1][2], &hole[2..4], &plain());
}

/// The surface of segment `i`'s wall in loop 0.
fn wall_surface(m: &Made<ExtrudeFaces>, i: usize) -> Surface {
    m.body.face(m.faces.walls[0][i]).unwrap().surface().clone()
}

#[test]
fn an_arc_and_a_cubic_drawn_as_one_curve_keep_their_own_walls() {
    // A quarter arc from (10, 5) to (5, 10) about (5, 5) carried on by a cubic to (0, 5),
    // leaving with the arc's tangent and curvature 1/5 (G2). The pin's extrusion joins only
    // free-form pieces of one degree (`kernel-solidcore` `whole_side_pieces`,
    // `free_form_degree`), so the arc keeps its cylinder and the cubic its own wall (PF2619,
    // changed on purpose: before it, scx joined the two into one NURBS wall at the cubic's
    // degree, as `one_wall_across` alone allows at G2).
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
        Segment::arc(p(5.0, 5.0), p(10.0, 5.0), p(5.0, 10.0), Sense::Forward),
        Segment::cubic(p(5.0, 10.0), p(3.0, 10.0), p(0.0, 8.8), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    let r = region(segs, vec![]);
    let joins = vec![vec![false, false, false, true, false]];
    truths(&r, &joins, &tilted(), &[vec![]]);
    let m = joined(&r, &joins, &plain(), 4.0);
    assert_eq!(m.body.faces().len(), 7);
    assert!(matches!(wall_surface(&m, 2), Surface::Cylinder(_)));
    assert_ne!(m.faces.walls[0][2], m.faces.walls[0][3]);
}

#[test]
fn two_arcs_of_one_circle_drawn_as_one_curve_keep_two_cylinders() {
    // A slot whose right end is a half circle about (10, 5) drawn as two quarter arcs marked
    // as one curve (G2 at their joint): the pin joins no arcs in an extrusion
    // (`free_form_degree` none), so each arc keeps its own cylinder (PF2619).
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(10.0, 5.0), p(10.0, 0.0), p(15.0, 5.0), Sense::Forward),
        Segment::arc(p(10.0, 5.0), p(15.0, 5.0), p(10.0, 10.0), Sense::Forward),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let r = region(segs, vec![]);
    let joins = vec![vec![false, false, true, false, false]];
    truths(&r, &joins, &plain(), &[vec![]]);
    let m = joined(&r, &joins, &plain(), 4.0);
    assert_eq!(m.body.faces().len(), 7);
    for i in [1, 2] {
        assert!(
            matches!(wall_surface(&m, i), Surface::Cylinder(_)),
            "arc {i}"
        );
    }
}

#[test]
fn collinear_lines_drawn_as_one_curve_are_one_plane() {
    // A rectangle whose bottom side is drawn in two collinear pieces marked as one: the pin
    // merges lines that carry on straight into one line (`merged_lines(continues_straight)`,
    // #1788), so the side is one plane wall with one straight rim at each height, not a
    // NURBS wall (PF2619).
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
        Segment::line(p(10.0, 5.0), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    let r = region(segs, vec![]);
    let joins = vec![vec![false, true, false, false, false]];
    for frame in [plain(), tilted()] {
        truths(&r, &joins, &frame, &[vec![vec![0, 1]]]);
    }
    let m = joined(&r, &joins, &plain(), 4.0);
    // A box: four walls and two caps, twelve edges, eight vertices.
    assert_eq!(m.body.faces().len(), 6);
    assert_eq!(m.body.edges().count(), 12);
    assert!(matches!(wall_surface(&m, 0), Surface::Plane(_)));
    for e in m.body.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a collapsed edge")
        };
        assert!(matches!(curve, Curve::Line(_)), "{curve:?}");
    }
}

#[test]
fn lines_that_turn_drawn_as_one_curve_keep_their_own_planes() {
    // Two lines marked as one curve meeting at a turn of 0.2 degrees, within the 0.5 degree
    // a drawn curve's G1 joint allows but not straight on: the pin merges only lines that
    // carry on straight (`continues_straight`), so each keeps its plane (PF2619).
    let t = 0.2_f64.to_radians();
    let q = p(
        4.0 + 6.0 * scx_num::fmath::cos(t),
        6.0 * scx_num::fmath::sin(t),
    );
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), q),
        Segment::line(q, p(q.x, 5.0)),
        Segment::line(p(q.x, 5.0), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    let r = region(segs, vec![]);
    let joins = vec![vec![false, true, false, false, false]];
    truths(&r, &joins, &plain(), &[vec![]]);
    let m = joined(&r, &joins, &plain(), 4.0);
    assert_eq!(m.body.faces().len(), 7);
}

#[test]
fn no_joins_is_extrude() {
    let r = region(arched(), vec![]);
    let a = joined(&r, &[], &plain(), 4.0);
    let b = extrude(&r, &plain(), span(4.0), &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(a.body.same_content(&b.body));
    assert_eq!(a.faces, b.faces);
    let none = joined(&r, &[vec![false; 5]], &plain(), 4.0);
    assert!(none.body.same_content(&b.body));
}

/// A traced profile NURBS curve (swap-seg1 slice 1): cut into its segments by
/// `scx_planar::nurbs_segments` and extruded as one run, it is one wall, as the pin's
/// extrusion of the curve as it is.
fn nurbs_run(c: &scx_nurbs::NurbsCurve<2>) -> (Region, Vec<Vec<bool>>, usize) {
    let segs = scx_planar::nurbs_segments(c).unwrap();
    let n = segs.len();
    let joins = vec![(0..n).map(|i| i > 0).collect()];
    (region(segs, vec![]), joins, n)
}

#[test]
fn a_closed_c2_spline_curve_is_one_wall() {
    // A clamped closed cubic B-spline on simple inner knots, its first and last points equal:
    // cut by knot insertion into four cubics.
    let pts = vec![
        [0.0, 0.0],
        [6.0, -1.0],
        [9.0, 3.0],
        [7.0, 8.0],
        [1.0, 9.0],
        [-3.0, 4.0],
        [0.0, 0.0],
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
    let c = scx_nurbs::NurbsCurve::new(scx_nurbs::KnotVector::new(3, knots).unwrap(), pts, None)
        .unwrap();
    let (r, joins, n) = nurbs_run(&c);
    assert_eq!(n, 4);
    truths(&r, &joins, &plain(), &[vec![(0..n).collect()]]);
    truths(&r, &joins, &tilted(), &[vec![(0..n).collect()]]);
}

#[test]
fn an_ellipse_of_four_rational_quarters_is_one_wall() {
    // The traced form of a whole ellipse (6848): four rational quadratic quarters on knots of
    // multiplicity 2, read as four ellipse arcs and joined back into one wall.
    let (a, b) = (6.0, 3.5);
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let pts: Vec<[f64; 2]> = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ]
    .iter()
    .map(|q| [q[0] * a, q[1] * b])
    .collect();
    let w = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let c = scx_nurbs::NurbsCurve::new(scx_nurbs::KnotVector::new(2, knots).unwrap(), pts, Some(w))
        .unwrap();
    let (r, joins, n) = nurbs_run(&c);
    assert_eq!(n, 4);
    truths(&r, &joins, &plain(), &[vec![(0..n).collect()]]);
    let m = joined(&r, &joins, &plain(), 4.0);
    // One wall: a rim at each height and one upright, its seam.
    assert_eq!(m.body.edges().count(), 3);
    let v = volume(&m.body, Point3::ORIGIN);
    let want = PI * a * b * 4.0;
    assert!((v - want).abs() <= 1e-9 * want, "{v} {want}");
}

/// `before`, then the clamped cubic spline on `pts` and `knots` cut into its spans by
/// `scx_planar::nurbs_segments`, then `after`, as one loop with the spline's spans joined (as
/// `scx_planar::regions_in_frame` joins the pieces of one input curve); with the spline's run.
fn with_spline(
    before: Vec<Segment>,
    pts: &[[f64; 2]],
    knots: Vec<f64>,
    after: Vec<Segment>,
) -> (Region, Vec<Vec<bool>>, Vec<usize>) {
    let c = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(3, knots).unwrap(),
        pts.to_vec(),
        None,
    )
    .unwrap();
    let spans = scx_planar::nurbs_segments(&c).unwrap();
    let (a, n) = (before.len(), spans.len());
    let joins: Vec<bool> = (0..a + n + after.len())
        .map(|i| i > a && i < a + n)
        .collect();
    let segs: Vec<Segment> = before.into_iter().chain(spans).chain(after).collect();
    (region(segs, vec![]), vec![joins], (a..a + n).collect())
}

/// Whether segment `i` of `r`'s outer loop is a line: a straight span the region read as its
/// line (`Segment::exact_form`, PF1126).
fn read_straight(r: &Region, i: usize) -> bool {
    matches!(r.outer().segments()[i], Segment::Line { .. })
}

/// Rows PF2665 and PF2666 (SolidCraft regressions from PF2619): a spline whose end spans lie
/// along their chords. The region reads those spans as lines, and PF2619's rule (free-form
/// pieces of one degree) cut the spline's wall there, so SolidCraft's extruded spline edge
/// came back as its first straight span alone. A straight span of a drawn spline is that
/// spline's cubic in the pin, so the spline is one wall. The profile of SolidCraft's
/// `intersecting_an_edge_partly_in_the_plane_gives_the_parts_in_it` (its bump spline from
/// `(80, 0)` back to `(0, 0)`, closed 10 below).
#[test]
fn a_spline_with_straight_end_spans_is_one_wall() {
    let pts: Vec<[f64; 2]> = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0]
        .iter()
        .rev()
        .map(|&x| [x, if x == 40.0 { 20.0 } else { 0.0 }])
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0, 6.0, 6.0,
    ];
    let (r, joins, run) = with_spline(
        vec![
            Segment::line(p(0.0, -10.0), p(80.0, -10.0)),
            Segment::line(p(80.0, -10.0), p(80.0, 0.0)),
        ],
        &pts,
        knots,
        vec![Segment::line(p(0.0, 0.0), p(0.0, -10.0))],
    );
    assert_eq!(run.len(), 6);
    assert!(read_straight(&r, run[0]) && read_straight(&r, run[5]));
    truths(&r, &joins, &plain(), &[vec![run.clone()]]);
    truths(&r, &joins, &tilted(), &[vec![run]]);
}

/// Row PF2666: the curling sheet of SolidCraft's
/// `a_face_curling_over_within_the_footprint_is_not_single_valued` (in its x, z plane), whose
/// spline's first span lies along `z = 1`: one wall for the spline, six faces in all.
#[test]
fn a_curling_spline_with_a_straight_span_is_one_wall() {
    let pts: Vec<[f64; 2]> = [
        [-30.0, 1.0],
        [-10.0, 1.0],
        [1.0, 1.0],
        [3.0, 1.0],
        [3.0, 4.0],
        [0.0, 4.0],
        [1.0, 5.5],
        [30.0, 5.5],
    ]
    .into_iter()
    .rev()
    .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0];
    let (r, joins, run) = with_spline(
        vec![Segment::line(p(30.0, 0.0), p(30.0, 5.5))],
        &pts,
        knots,
        vec![
            Segment::line(p(-30.0, 1.0), p(-30.0, 0.0)),
            Segment::line(p(-30.0, 0.0), p(30.0, 0.0)),
        ],
    );
    let last = *run.last().unwrap();
    assert!(read_straight(&r, last));
    truths(&r, &joins, &plain(), &[vec![run]]);
    assert_eq!(joined(&r, &joins, &plain(), 40.0).body.faces().len(), 6);
}

/// A drawn line meeting a spline at a tangent where the spline still turns (the arch's right
/// side into its first cubic), the joint asked: the line keeps its own plane, as PF2619 left
/// it; only a straight span (the curvature going on, zero) joins its spline's wall.
#[test]
fn a_line_into_a_turning_spline_keeps_its_plane() {
    let r = region(arched(), vec![]);
    let joins = vec![vec![false, false, true, true, false]];
    truths(&r, &joins, &plain(), &[vec![vec![2, 3]]]);
}
