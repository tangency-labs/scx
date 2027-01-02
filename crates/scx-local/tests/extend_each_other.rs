// Written for solidcorex. Apache-2.0.
//! Two faces of a sheet extended at each other ([`extend_each_other`]): the pin's
//! `kernel-solidcore::surface_extend` tests of SolidCraft #31078 (two strips at a base's
//! corner), restated. The pin builds the strips by law extensions off the base's edges; here
//! they are made as the planes those make and sewn to the base. Every expected value is a
//! closed form (a triangle's area, a point where three planes meet).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use common::{class, doc, edge_through, one_area, plain, rel, total_area, with_cx};
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, EdgeId, FaceId, Origin};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    Measure, MeetRefusal, MeetUnsupported, extend_each_other, extend_sheet,
};
use scx_make::{Bound, face, sheet};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Surface};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The one-face sheet of the polygon `pts` in `frame`'s x, y plane.
fn poly_in(frame: &Frame, pts: &[[f64; 2]]) -> Brep {
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect();
    let r = Region::new(segs, vec![], doc().resolution()).unwrap();
    sheet(&[r], frame, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn rect_in(frame: &Frame, x0: f64, y0: f64, x1: f64, y1: f64) -> Brep {
    poly_in(frame, &[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

fn frame(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(n[0], n[1], n[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn rad(deg: f64) -> f64 {
    deg.to_radians()
}

/// The square 0..20 x 0..20 on z = 0 (the issue's base).
fn plate() -> Brep {
    rect_in(&plain(), 0.0, 0.0, 20.0, 20.0)
}

/// The plate with the quarter disc of radius 5 about (0, 0) cut away: a face with an arc in
/// its loop, 400 - 25 pi / 4, its corner (20, 20) and the edges there as the plate's.
fn bitten_plate() -> Brep {
    let segs = vec![
        Segment::line(p2(5.0, 0.0), p2(20.0, 0.0)),
        Segment::line(p2(20.0, 0.0), p2(20.0, 20.0)),
        Segment::line(p2(20.0, 20.0), p2(0.0, 20.0)),
        Segment::line(p2(0.0, 20.0), p2(0.0, 5.0)),
        Segment::arc(p2(0.0, 0.0), p2(0.0, 5.0), p2(5.0, 0.0), Sense::Reversed),
    ];
    let r = Region::new(segs, vec![], doc().resolution()).unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The strip off the base's edge x = 20 at `deg` up from the base, `len` long, along y from
/// `y0` to `y1`: the points (x0 + s cos, y, s sin), s in 0..len.
fn strip_x(x0: f64, y0: f64, y1: f64, deg: f64, len: f64) -> Brep {
    let (s, c) = (fmath::sin(rad(deg)), fmath::cos(rad(deg)));
    let f = frame([x0, 0.0, 0.0], [-s, 0.0, c], [0.0, 1.0, 0.0]);
    rect_in(&f, y0, -len, y1, 0.0)
}

/// The strip off the base's edge y = `y0` at `deg` up, `len` long, running to +y (`out` = 1)
/// or to -y (`out` = -1), along x 0..20.
fn strip_y(y0: f64, out: f64, deg: f64, len: f64) -> Brep {
    let (s, c) = (fmath::sin(rad(deg)), fmath::cos(rad(deg)));
    let f = frame([0.0, y0, 0.0], [0.0, -s * out, c], [1.0, 0.0, 0.0]);
    if out > 0.0 {
        rect_in(&f, 0.0, 0.0, 20.0, len)
    } else {
        rect_in(&f, 0.0, -len, 20.0, 0.0)
    }
}

fn sewn(parts: &[&Brep]) -> Brep {
    let b = with_cx(|cx| stitch(parts, Want::Sheets, cx).unwrap())
        .done
        .body;
    assert_eq!(class(&b), Class::Sheet);
    b
}

/// The plate with strips off x = 20 (`a` degrees, `la` long) and y = 20 (`b`, `lb`), leaving
/// a gap between them at the corner (20, 20, 0).
fn with_strips(a: f64, la: f64, b: f64, lb: f64) -> Brep {
    with_strips_on(&plate(), a, la, b, lb)
}

/// [`with_strips`] on another base whose edges x = 20 and y = 20 are the plate's.
fn with_strips_on(base: &Brep, a: f64, la: f64, b: f64, lb: f64) -> Brep {
    sewn(&[
        base,
        &strip_x(20.0, 0.0, 20.0, a, la),
        &strip_y(20.0, 1.0, b, lb),
    ])
}

/// The middle of the end edge at (20, 20, 0) of the strip off x = 20.
fn end_on_x(deg: f64, len: f64) -> [f64; 3] {
    let t = rad(deg);
    [
        20.0 + 0.5 * len * fmath::cos(t),
        20.0,
        0.5 * len * fmath::sin(t),
    ]
}

/// The middle of the end edge at (20, 20, 0) of the strip off y = 20.
fn end_on_y(deg: f64, len: f64) -> [f64; 3] {
    let t = rad(deg);
    [
        20.0,
        20.0 + 0.5 * len * fmath::cos(t),
        0.5 * len * fmath::sin(t),
    ]
}

/// The edge through `p` and the one face of it named `on` or, for a boundary edge, its face.
fn pick(b: &Brep, p: [f64; 3]) -> (EdgeId, FaceId) {
    let e = edge_through(b, p);
    let face = b.edge(e).unwrap().fins().next().unwrap().face;
    (e, face)
}

fn meet(b: &Brep, at: &[[f64; 3]], how: Continuation) -> Result<Done<Extended>, LocalError> {
    let picks: Vec<(EdgeId, FaceId)> = at.iter().map(|p| pick(b, *p)).collect();
    with_cx(|cx| extend_each_other(b, &picks, how, cx))
}

fn met(b: &Brep, at: &[[f64; 3]]) -> Done<Extended> {
    meet(b, at, Continuation::Natural).unwrap_or_else(|e| panic!("{at:?}: {e}"))
}

fn has_vertex(b: &Brep, p: [f64; 3], tol: f64) -> bool {
    let p = Point3::new(p[0], p[1], p[2]);
    b.vertices().any(|v| v.point().distance(p) < tol)
}

/// The two strips' growths for the 30 degree strip (5 long) and the 15 degree one (8 long):
/// each runs on in its plane to the planes' line by a triangle.
fn grows() -> (f64, f64) {
    let (a, b) = (rad(30.0), rad(15.0));
    (
        25.0 * fmath::sin(a) / (2.0 * fmath::tan(b)),
        64.0 * fmath::sin(b) / (2.0 * fmath::tan(a)),
    )
}

/// Up to each other: the 30 degree strip (5 long) and the 15 degree one (8 long) at
/// V = (20, 20, 0). Their planes z = tan 30 (x - 20) and z = tan 15 (y - 20) meet on the line
/// through V along (cot 30, cot 15, 1); each strip runs on in its plane to that line, the 30
/// degree one by 5^2 sin 30 / (2 tan 15), the other by 8^2 sin 15 / (2 tan 30). The 15 degree
/// strip is the shorter (its top 8 sin 15 = 2.07 < 2.5): the joint runs from V up to
/// P = (20 + 8 sin 15 / tan 30, 20 + 8 cos 15, 8 sin 15), the taller running on along the line
/// to its top Q = (20 + 5 cos 30, 20 + 2.5 / tan 15, 2.5). Three faces, as many edges and
/// vertices as before; every continuation alike (a plane continues as itself); the picks in
/// either order. The strips are each the face it was, grown by its own triangle; the base is
/// kept; the joint is the one edge they share, V to P; nothing reaches past Q. The same on the
/// plate with a bite out of its far corner, whose loop holds an arc.
#[test]
fn two_strips_extended_at_each_other_meet_on_their_planes_line() {
    strips_meet_on(&plate(), 400.0);
    strips_meet_on(&bitten_plate(), 400.0 - 6.25 * core::f64::consts::PI);
}

fn strips_meet_on(base: &Brep, base_area: f64) {
    let (a, b) = (rad(30.0), rad(15.0));
    let (ga, gb) = grows();
    assert!(rel(total_area(base), base_area) < 1e-9);
    let s = with_strips_on(base, 30.0, 5.0, 15.0, 8.0);
    let picks = [end_on_x(30.0, 5.0), end_on_y(15.0, 8.0)];
    let want = base_area + 260.0 + ga + gb;
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = meet(&s, &picks, how).unwrap_or_else(|e| panic!("{how:?}: {e}"));
        assert!(
            rel(total_area(&out.body), want) < 1e-6,
            "{how:?}: {} vs {want}",
            total_area(&out.body)
        );
    }
    let out = met(&s, &picks);
    let o = &out.body;
    assert_eq!(class(o), Class::Sheet);
    assert_eq!(
        (o.faces().len(), o.edges().len(), o.vertices().len()),
        (3, s.edges().len(), s.vertices().len())
    );
    let p = [
        20.0 + 8.0 * fmath::sin(b) / fmath::tan(a),
        20.0 + 8.0 * fmath::cos(b),
        8.0 * fmath::sin(b),
    ];
    let q = [20.0 + 5.0 * fmath::cos(a), 20.0 + 2.5 / fmath::tan(b), 2.5];
    assert!(has_vertex(o, p, 1e-9) && has_vertex(o, q, 1e-9));
    // The strips are the faces they were; the base, untouched, keeps its id.
    let (fa, fb) = (pick(&s, picks[0]).1, pick(&s, picks[1]).1);
    let base = s
        .faces()
        .map(scx_brep::Face::id)
        .find(|f| *f != fa && *f != fb)
        .unwrap();
    assert!(o.face(base).is_some() && out.changes.faces.origins(base).is_none());
    assert!(rel(one_area(o, base), base_area) < 1e-9);
    let strips = [(fa, 100.0 + ga), (fb, 160.0 + gb)].map(|(f, area)| {
        let made: Vec<FaceId> = o
            .faces()
            .map(scx_brep::Face::id)
            .filter(|g| {
                out.changes
                    .faces
                    .origins(*g)
                    .is_some_and(|os| os.as_slice() == [Origin::Face(f)])
            })
            .collect();
        assert_eq!(made.len(), 1, "{f:?}: {:?}", out.changes.faces);
        let got = one_area(o, made[0]);
        assert!(rel(got, area) < 1e-9, "{f:?}: {got} vs {area}");
        made[0]
    });
    let joint: Vec<_> = o
        .edges()
        .filter(|e| strips.iter().all(|f| e.fins().any(|u| u.face == *f)))
        .map(|e| [e.start().point(), e.end().point()])
        .collect();
    let [[x, y]] = joint.as_slice() else {
        panic!("the strips share {joint:?}")
    };
    let v = Point3::new(20.0, 20.0, 0.0);
    let p = Point3::new(p[0], p[1], p[2]);
    let runs = |x: &Point3, y: &Point3| x.distance(v) < 1e-9 && y.distance(p) < 1e-9;
    assert!(runs(x, y) || runs(y, x), "the joint runs {x:?} to {y:?}");
    let top = with_cx(|cx| scx_bodyq::tight_body_boxes(o, cx))
        .unwrap()
        .inner
        .max();
    for (got, want) in [(top.x, q[0]), (top.y, q[1]), (top.z, q[2])] {
        assert!((got - want).abs() < 1e-9, "{top:?} vs {q:?}");
    }
    let swapped = met(&s, &[picks[1], picks[0]]);
    assert!(rel(total_area(&swapped.body), want) < 1e-6);
}

/// Row `PF6811`, review 1222qS: a face sewn to the base along a curved edge does not cross it there.
/// The base is the quarter disc of radius 10. Off its side on y = 0 stands the trapezoid in y = -z over
/// x from 0 to 10, 8 at the top, off its rim the quarter cylinder, both 5 high, a gap between them from
/// (10, 0, 0) up. They meet where x² + z² = 100, up to (√75, -5, 5): the trapezoid becomes
/// √2 ∫ √(100 - z²) = √2 (5√75 + 100 π/6) / 2, the cylinder 10 ∫ (π/2 + asin(z / 10)) =
/// 25π + 10 (5 π/6 + √75 - 10).
#[test]
fn a_cylinder_on_a_round_rim_meets_a_flat_strip() {
    let p = p2;
    let pi = core::f64::consts::PI;
    let sector = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(sector, vec![], doc().resolution()).unwrap();
    let base = sheet(&[region], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // the frame's y is its normal's cross with x, (0, 1, -1) / √2: the strip lies at y < 0 in it
    let slanted = frame([0.0, 0.0, 0.0], [0.0, 1.0, 1.0], [1.0, 0.0, 0.0]);
    let tall = 50f64.sqrt();
    let strip = poly_in(
        &slanted,
        &[[0.0, -tall], [8.0, -tall], [10.0, 0.0], [0.0, 0.0]],
    );
    let cylinder = Cylinder::new(plain(), Length::from_mm(10.0), Sense::Forward).unwrap();
    let round = 5.0 * pi;
    let rect = [[0.0, 0.0], [round, 0.0], [round, 5.0], [0.0, 5.0]].map(|[u, v]| p(u, v));
    let rect = (0..4)
        .map(|i| Segment::line(rect[i], rect[(i + 1) % 4]))
        .collect();
    let rect = Region::new(rect, vec![], doc().resolution()).unwrap();
    let wall = face(
        &Surface::Cylinder(cylinder),
        &Bound::Region(rect),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let s = sewn(&[&base, &strip, &wall]);
    let picks = [[9.0, -2.5, 2.5], [10.0, 0.0, 2.5]];
    let top = 75f64.sqrt();
    let want = 25.0 * pi
        + 2f64.sqrt() * 0.5 * (5.0 * top + 100.0 * pi / 6.0)
        + 25.0 * pi
        + 10.0 * (5.0 * pi / 6.0 + top - 10.0);
    for picks in [picks, [picks[1], picks[0]]] {
        let out = met(&s, &picks).body;
        assert_eq!((out.faces().len(), class(&out)), (3, Class::Sheet));
        assert!(has_vertex(&out, [top, -5.0, 5.0], 1e-5));
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-6, "{got} vs {want}");
    }
}

/// Two strips of one height (30 degrees, 5 long each) meet on x = y through V, the joint from
/// V to both tops (20 + 5 cos 30, 20 + 5 cos 30, 2.5): each grows by 5^2 sin 30 / (2 tan 30),
/// one edge and one vertex fewer (the two end edges become the one joint).
#[test]
fn two_strips_of_one_height_meet_top_to_top() {
    let a = rad(30.0);
    let s = with_strips(30.0, 5.0, 30.0, 5.0);
    let out = met(&s, &[end_on_x(30.0, 5.0), end_on_y(30.0, 5.0)]).body;
    let grow = 25.0 * fmath::sin(a) / (2.0 * fmath::tan(a));
    assert!(
        rel(total_area(&out), 600.0 + 2.0 * grow) < 1e-6,
        "{}",
        total_area(&out)
    );
    assert_eq!(
        (out.faces().len(), out.edges().len(), out.vertices().len()),
        (3, s.edges().len() - 1, s.vertices().len() - 1)
    );
    let top = 20.0 + 5.0 * fmath::cos(a);
    assert!(has_vertex(&out, [top, top, 2.5], 1e-9));
}

fn refusal(r: Result<Done<Extended>, LocalError>) -> LocalError {
    match r {
        Ok(_) => panic!("built"),
        Err(e) => e,
    }
}

/// The L 0..20 with the notch 10..20 x 10..20 cut, a 30 degree strip up off its edge y = 10
/// (x 10..20) and a -30 degree one off x = 10 (y 10..20): their end edges at the re-entrant
/// corner (10, 10, 0).
fn l_with_strips() -> (Brep, [[f64; 3]; 2]) {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ];
    let l = poly_in(&plain(), &pts);
    let (s, c) = (fmath::sin(rad(30.0)), fmath::cos(rad(30.0)));
    // off y = 10 into +y, rising: (x, 10 + t c, t s)
    let one = rect_in(
        &frame([0.0, 10.0, 0.0], [0.0, -s, c], [1.0, 0.0, 0.0]),
        10.0,
        0.0,
        20.0,
        5.0,
    );
    // off x = 10 into +x, falling: (10 + t c, y, -t s)
    let two = rect_in(
        &frame([10.0, 0.0, 0.0], [s, 0.0, c], [0.0, 1.0, 0.0]),
        10.0,
        -5.0,
        20.0,
        0.0,
    );
    let b = sewn(&[&l, &one, &two]);
    (
        b,
        [[10.0, 10.0 + 2.5 * c, 1.25], [10.0 + 2.5 * c, 10.0, -1.25]],
    )
}

/// Refused up to each other: one edge; two edges of one strip; end edges at different
/// corners; two faces that already meet at the corner (the walls of an L, their top edges
/// meeting at the crease); strips at a re-entrant corner; strips whose planes meet only
/// behind their end edges (the 15 degree strip turned to -30, down: they don't meet); a 0
/// degree strip (tangent to the base); the second strip flat (the first strip's side would run
/// along its end edge); a strip whose far edge carries another face (that face would have to
/// grow with it).
#[test]
fn extending_at_each_other_refused() {
    let s = with_strips(30.0, 5.0, 15.0, 8.0);
    let (x_end, y_end) = (end_on_x(30.0, 5.0), end_on_y(15.0, 8.0));
    let why = |b: &Brep, at: &[[f64; 3]]| refusal(meet(b, at, Continuation::Natural));
    assert_eq!(
        why(&s, &[x_end]),
        LocalError::Refused(LocalRefusal::Meet(MeetRefusal::TwoEdges))
    );
    let x_start = [x_end[0], 0.0, x_end[2]];
    assert!(matches!(
        why(&s, &[x_end, x_start]),
        LocalError::Refused(LocalRefusal::Meet(MeetRefusal::OneFace(_)))
    ));
    let y_start = [0.0, y_end[1], y_end[2]];
    assert_eq!(
        why(&s, &[x_start, y_start]),
        LocalError::Refused(LocalRefusal::Meet(MeetRefusal::NoCorner))
    );
    // The L's walls, z 0..20 over (0,0)-(10,0)-(10,10).
    let wall_a = rect_in(
        &frame([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        0.0,
        0.0,
        10.0,
        20.0,
    );
    let wall_b = rect_in(
        &frame([10.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        0.0,
        0.0,
        10.0,
        20.0,
    );
    let walls = sewn(&[&wall_a, &wall_b]);
    assert!(matches!(
        why(&walls, &[[5.0, 0.0, 20.0], [10.0, 5.0, 20.0]]),
        LocalError::Refused(LocalRefusal::Meet(MeetRefusal::AlreadyMeet(_)))
    ));
    let (l, inner) = l_with_strips();
    assert!(
        matches!(
            why(&l, &inner),
            LocalError::Refused(LocalRefusal::Meet(MeetRefusal::ReEntrant { .. }))
        ),
        "{}",
        why(&l, &inner)
    );
    let apart = with_strips(30.0, 5.0, -30.0, 8.0);
    let e = why(&apart, &[x_end, end_on_y(-30.0, 8.0)]);
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Meet(
                MeetRefusal::Apart { .. } | MeetRefusal::Farther { .. }
            ))
        ),
        "{e}"
    );
    assert!(e.to_string().contains("don't meet"), "{e}");
    let flat_a = with_strips(0.0, 5.0, 15.0, 8.0);
    let e = why(&flat_a, &[[22.5, 20.0, 0.0], y_end]);
    assert!(
        matches!(
            e,
            LocalError::Unsupported(LocalCause::Meet(MeetUnsupported::Tangent { .. }))
        ),
        "{e}"
    );
    let flat_b = with_strips(30.0, 5.0, 0.0, 8.0);
    let e = why(&flat_b, &[x_end, end_on_y(0.0, 8.0)]);
    assert!(
        matches!(
            e,
            LocalError::Unsupported(LocalCause::Meet(MeetUnsupported::Along { .. }))
        ),
        "{e}"
    );
    // A flat strip 3 wide on the 30 degree strip's top edge x = 20 + 5 cos 30, z = 2.5.
    let top = 20.0 + 5.0 * fmath::cos(rad(30.0));
    let lid = rect_in(
        &frame([0.0, 0.0, 2.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        top,
        0.0,
        top + 3.0,
        20.0,
    );
    let topped = sewn(&[&s, &lid]);
    let e = why(&topped, &[x_end, y_end]);
    assert!(
        matches!(
            e,
            LocalError::Unsupported(LocalCause::Meet(MeetUnsupported::GrowsWith { .. }))
        ),
        "{e}"
    );
}

/// A strip that leaves the plate's edge x = 20 on a quarter round of radius 5, tangent to the plate, beside a flat one off
/// y = 20: refused as tangent along that edge. On a grant too short to prove it the work ran out, and the edge is not
/// taken for a crease: it was, and the refusal named the flat strip's end edge, which the round's side would run along.
#[test]
fn a_side_not_proved_for_want_of_work_is_no_crease() {
    let at = frame([20.0, 0.0, 5.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]);
    let round = Surface::Cylinder(Cylinder::new(at, Length::from_mm(5.0), Sense::Forward).unwrap());
    let quarter = 2.5 * core::f64::consts::PI;
    let rect = [[0.0, -20.0], [quarter, -20.0], [quarter, 0.0], [0.0, 0.0]].map(|[u, v]| p2(u, v));
    let rect = (0..4)
        .map(|i| Segment::line(rect[i], rect[(i + 1) % 4]))
        .collect();
    let rect = Region::new(rect, vec![], doc().resolution()).unwrap();
    let wall = with_cx(|cx| face(&round, &Bound::Region(rect), cx))
        .unwrap()
        .body;
    let s = sewn(&[&plate(), &wall, &strip_y(20.0, 1.0, 0.0, 8.0)]);
    let seam = edge_through(&s, [20.0, 10.0, 0.0]);
    let lean = 5.0 * 0.5_f64.sqrt();
    let picks = [
        pick(&s, [20.0 + lean, 20.0, 5.0 - lean]),
        pick(&s, end_on_y(0.0, 8.0)),
    ];
    let run = |limit: u64| {
        let d = doc();
        let mut own = PlainCx::with_budget(limit);
        let mut cx = own.cx(&d);
        let e = refusal(extend_each_other(
            &s,
            &picks,
            Continuation::Natural,
            &mut cx,
        ));
        (e, cx.scratch.unreported())
    };
    let tangent = MeetUnsupported::Tangent {
        edge: picks[0].0,
        side: seam,
    };
    assert_eq!(
        run(u64::MAX).0,
        LocalError::Unsupported(LocalCause::Meet(tangent))
    );
    assert_eq!(run(1).0, LocalError::Unsupported(LocalCause::Meet(tangent)));
    let (e, spent) = run(0);
    assert_eq!(e, LocalError::SeamProofExhausted(seam));
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted);
    assert_eq!(spent, 1);
}

/// A strip met at both its corners: the 30 degree strip between 15 degree strips off y = 20
/// and y = 0, extended at each other with the one, then (cut now along the first meeting line)
/// with the other at its second corner (20, 0, 0). By the symmetry y -> 20 - y each corner adds
/// the same two triangles: 820 + 2 (the two growths), four faces.
#[test]
fn a_strip_meets_two_others_at_both_its_corners() {
    let (a, b) = (rad(30.0), rad(15.0));
    let (ga, gb) = grows();
    let s = sewn(&[
        &plate(),
        &strip_x(20.0, 0.0, 20.0, 30.0, 5.0),
        &strip_y(20.0, 1.0, 15.0, 8.0),
        &strip_y(0.0, -1.0, 15.0, 8.0),
    ]);
    let one = met(&s, &[end_on_x(30.0, 5.0), end_on_y(15.0, 8.0)]).body;
    assert!(
        rel(total_area(&one), 820.0 + ga + gb) < 1e-6,
        "{}",
        total_area(&one)
    );
    let second = [
        [20.0 + 2.5 * fmath::cos(a), 0.0, 1.25],
        [20.0, -4.0 * fmath::cos(b), 4.0 * fmath::sin(b)],
    ];
    let two = met(&one, &second).body;
    assert!(
        rel(total_area(&two), 820.0 + 2.0 * (ga + gb)) < 1e-6,
        "{}",
        total_area(&two)
    );
    assert_eq!(two.faces().len(), 4);
    assert_eq!(class(&two), Class::Sheet);
}

/// The flat rectangle at height `z`, x `x0`..`x1`, y `y0`..`y1`.
fn flat(z: f64, x0: f64, x1: f64, y0: f64, y1: f64) -> Brep {
    rect_in(
        &frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        x0,
        y0,
        x1,
        y1,
    )
}

/// The issue's sheet and `other` in one body, not sewn.
fn with_apart(other: &Brep) -> Brep {
    let s = with_strips(30.0, 5.0, 15.0, 8.0);
    let both = with_cx(|cx| scx_stitch::gather(&[&s, other], cx).unwrap()).body;
    assert_eq!(both.faces().len(), 3 + other.faces().len());
    both
}

/// A part apart stays apart: a flat rectangle at z = 2.5, x = 20 + 5 cos 30 .. + 5,
/// y = 22..28, its edge on the line of the 30 degree strip's top, which runs on to
/// y = 20 + 2.5 / tan 15 = 29.33. The strips meet as without it (660 + 30 + the triangles) and
/// the rectangle stays apart: no edge of it is sewn to a strip.
#[test]
fn a_part_apart_stays_apart_when_two_strips_meet() {
    let a = rad(30.0);
    let (ga, gb) = grows();
    let x = 20.0 + 5.0 * fmath::cos(a);
    let s = with_apart(&flat(2.5, x, x + 5.0, 22.0, 28.0));
    let out = met(&s, &[end_on_x(30.0, 5.0), end_on_y(15.0, 8.0)]).body;
    assert!(
        rel(total_area(&out), 690.0 + ga + gb) < 1e-6,
        "{}",
        total_area(&out)
    );
    assert_eq!(out.faces().len(), 4);
    assert!(out.edges().all(|e| e.fins().len() <= 2));
    // The shelf's four edges stay its own: no edge it shares with another face.
    let joined = out.edges().filter(|e| e.fins().len() == 2).count();
    let before = s.edges().filter(|e| e.fins().len() == 2).count();
    assert_eq!(joined, before + 1);
    let shelf = face_on(&out, [x + 5.0, 25.0, 2.5]);
    assert!(rel(one_area(&out, shelf), 30.0) < 1e-9);
}

/// The one face of the boundary edge through `p`.
fn face_on(b: &Brep, p: [f64; 3]) -> FaceId {
    let mut fins = b.edge(edge_through(b, p)).unwrap().fins();
    let face = fins.next().unwrap().face;
    assert!(fins.next().is_none(), "an edge at {p:?} between two faces");
    face
}

/// How far two faces are continued goes by their own size, not the sheet's: a rectangle
/// apart 2e7 off (x = 2e7..+10, y = 0..10) leaves the meeting as without it, the rectangle as
/// it was.
#[test]
fn a_far_part_apart_does_not_stop_two_strips_meeting() {
    let (ga, gb) = grows();
    let far = 2e7;
    let s = with_apart(&flat(0.0, far, far + 10.0, 0.0, 10.0));
    let out = met(&s, &[end_on_x(30.0, 5.0), end_on_y(15.0, 8.0)]).body;
    assert!(
        rel(total_area(&out), 760.0 + ga + gb) < 1e-6,
        "{}",
        total_area(&out)
    );
    assert_eq!(out.faces().len(), 4);
    let apart = one_area(&out, face_on(&out, [far + 5.0, 0.0, 0.0]));
    assert!(rel(apart, 100.0) < 1e-9, "{apart}");
}

/// The vertex at `p`.
fn vertex_at(b: &Brep, p: [f64; 3]) -> scx_brep::VertexId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.vertices()
        .find(|v| v.point().distance(p) < 1e-9)
        .unwrap()
        .id()
}

/// The 30 degree strip's seam with the plate, its face and the corner (20, 20, 0), on the
/// plate with that strip and one of `b` degrees (8 long) off y = 20.
fn strip_side(b: f64) -> (Brep, EdgeId, FaceId, scx_brep::VertexId) {
    let s = with_strips(30.0, 5.0, b, 8.0);
    let seam = edge_through(&s, [20.0, 10.0, 0.0]);
    let face = pick(&s, end_on_x(30.0, 5.0)).1;
    let v = vertex_at(&s, [20.0, 20.0, 0.0]);
    (s, seam, face, v)
}

/// The pin's `past_corner` tests (`solidcore-ops::extend`): the 30 degree strip's seam
/// continued past the corner (along +y) leaves the plate (a 90 degree corner turning away)
/// and the 15 degree strip's tangent plane (15 degrees out of it): out of every face, at half
/// a degree or a whole one. With the second strip flat the continuation runs along its end
/// edge: along. Leaning 0.4 degrees, it is along within half a degree and out past 0.3.
#[test]
fn a_seam_continued_past_the_corner_leaves_or_runs_along() {
    use scx_bodyq::{PastCorner, past_corner};
    let half = rad(0.5);
    let (s, seam, face, v) = strip_side(15.0);
    assert_eq!(
        past_corner(&s, seam, face, v, half).unwrap(),
        PastCorner::Leaves
    );
    assert_eq!(
        past_corner(&s, seam, face, v, rad(1.0)).unwrap(),
        PastCorner::Leaves
    );
    let (s, seam, face, v) = strip_side(0.0);
    assert_eq!(
        past_corner(&s, seam, face, v, half).unwrap(),
        PastCorner::Along
    );
    let (s, seam, face, v) = strip_side(0.4);
    assert_eq!(
        past_corner(&s, seam, face, v, half).unwrap(),
        PastCorner::Along
    );
    assert_eq!(
        past_corner(&s, seam, face, v, rad(0.3)).unwrap(),
        PastCorner::Leaves
    );
    // The strip turned to -30 degrees off the plate's edge y = 10 of an L: the re-entrant
    // corner (10, 10, 0) the seam runs on into.
    let (l, _) = l_with_strips();
    let seam = edge_through(&l, [15.0, 10.0, 0.0]);
    let up = pick(&l, [10.0, 10.0 + 2.5 * fmath::cos(rad(30.0)), 1.25]).1;
    let corner = vertex_at(&l, [10.0, 10.0, 0.0]);
    assert_eq!(
        past_corner(&l, seam, up, corner, half).unwrap(),
        PastCorner::Enters
    );
}

/// Refused: a straight angle out of (0, pi / 2); a side that doesn't bound the face (the
/// plate's free edge y = 0 against the strip); a vertex that isn't an end of the side.
#[test]
fn a_corner_asked_wrongly_is_refused() {
    use scx_bodyq::{BodyqError, BodyqRefusal, past_corner};
    let (s, seam, face, v) = strip_side(15.0);
    for straight in [0.0, -1.0, core::f64::consts::FRAC_PI_2, f64::NAN] {
        assert_eq!(
            past_corner(&s, seam, face, v, straight),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance))
        );
    }
    let free = edge_through(&s, [10.0, 0.0, 0.0]);
    let origin = vertex_at(&s, [0.0, 0.0, 0.0]);
    assert!(matches!(
        past_corner(&s, free, face, origin, rad(0.5)),
        Err(BodyqError::Refused(BodyqRefusal::NotOnFace { .. }))
    ));
    assert!(matches!(
        past_corner(&s, seam, face, origin, rad(0.5)),
        Err(BodyqError::Refused(BodyqRefusal::NotAnEnd { .. }))
    ));
}

/// One strip's end edge extended by a distance alone (#31078's first step, SolidCraft's
/// `extend_one_strip_alone_at_a_corner`): the 30 degree strip's end edge at V = (20, 20, 0)
/// pushed 5 on along +y. The base's next edge there carries the 15 degree strip, so the base
/// can't grow with it: the strip grows alone, its side along the base running on free past V
/// (the pin's `grown`, `runs_free`), V staying where the three faces meet. 660 + 5 x 5 = 685;
/// one edge and one vertex more (the side's run past V, to (20, 25, 0)); still three faces.
#[test]
fn one_strip_alone_extends_past_the_corner() {
    let s = with_strips(30.0, 5.0, 15.0, 8.0);
    assert!(rel(total_area(&s), 660.0) < 1e-12, "{}", total_area(&s));
    let e = edge_through(&s, end_on_x(30.0, 5.0));
    let out = with_cx(|cx| {
        extend_sheet(
            &s,
            &[e],
            Length::from_mm(5.0),
            Continuation::Natural,
            Measure::AllAlong,
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    assert_eq!(class(&out), Class::Sheet);
    assert!(rel(total_area(&out), 685.0) < 1e-12, "{}", total_area(&out));
    assert_eq!(out.faces().count(), 3);
    assert_eq!(out.edges().count(), s.edges().count() + 1);
    assert_eq!(out.vertices().count(), s.vertices().count() + 1);
    let a = rad(30.0);
    for p in [
        [20.0, 20.0, 0.0],
        [20.0, 25.0, 0.0],
        [20.0 + 5.0 * fmath::cos(a), 25.0, 5.0 * fmath::sin(a)],
    ] {
        assert!(has_vertex(&out, p, 1e-9), "{p:?}");
    }
}

/// The face of the boundary edge of `b` through `p`.
fn face_of_edge(b: &Brep, p: [f64; 3]) -> FaceId {
    pick(b, p).1
}

/// The pin's `a_strips_end_edge_at_the_base_corner_extends_alone`, face by face: the strip is
/// 100 + 25 (its side past the corner on the base's edge line x = 20, z = 0 is its own), the
/// base and the other strip are as they were, the sheet's height still 0..2.5. Every
/// continuation alike (a plane continues as itself).
#[test]
fn the_strip_grown_alone_owns_its_side_past_the_corner() {
    let s = with_strips(30.0, 5.0, 15.0, 8.0);
    let e = edge_through(&s, end_on_x(30.0, 5.0));
    let (a, b) = (rad(30.0), rad(15.0));
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out =
            with_cx(|cx| extend_sheet(&s, &[e], Length::from_mm(5.0), how, Measure::AllAlong, cx))
                .unwrap_or_else(|e| panic!("{how:?}: {e}"))
                .body;
        // The side past the corner is the strip's: its far edge and that side on one face.
        let strip = face_of_edge(&out, [20.0 + 5.0 * fmath::cos(a), 22.5, 2.5]);
        assert_eq!(face_of_edge(&out, [20.0, 22.5, 0.0]), strip);
        let area = |f: FaceId| one_area(&out, f);
        assert!(rel(area(strip), 125.0) < 1e-12, "{}", area(strip));
        let floor = face_of_edge(&out, [10.0, 0.0, 0.0]);
        assert!(rel(area(floor), 400.0) < 1e-12);
        let other = face_of_edge(&out, [0.0, 20.0 + 4.0 * fmath::cos(b), 4.0 * fmath::sin(b)]);
        assert!(rel(area(other), 160.0) < 1e-12);
        // The box is padded by the resolution's zone on each side.
        let (bb, zone) = (out.bounding_box().unwrap(), out.resolution().zone().mm());
        assert!(
            (bb.z_min() + zone).abs() < 1e-9 && (bb.z_max() - 2.5 - zone).abs() < 1e-9,
            "{bb:?}"
        );
    }
}

/// The 30 degree strip between two 15 degree ones (off y = 20 and y = 0), both its end edges
/// pushed 5 at once (the pin's `a_strip_between_two_others_extends_past_both_corners`): its
/// side runs on free past both corners, 5 x 5 more at each end, 820 + 50; two edges more.
#[test]
fn a_strip_between_two_others_extends_past_both_corners() {
    let s = sewn(&[
        &plate(),
        &strip_x(20.0, 0.0, 20.0, 30.0, 5.0),
        &strip_y(20.0, 1.0, 15.0, 8.0),
        &strip_y(0.0, -1.0, 15.0, 8.0),
    ]);
    assert!(rel(total_area(&s), 820.0) < 1e-12, "{}", total_area(&s));
    let c = 2.5 * fmath::cos(rad(30.0));
    let ends = [end_on_x(30.0, 5.0), [20.0 + c, 0.0, 1.25]];
    let edges: Vec<EdgeId> = ends.iter().map(|p| edge_through(&s, *p)).collect();
    let out = with_cx(|cx| {
        extend_sheet(
            &s,
            &edges,
            Length::from_mm(5.0),
            Continuation::Natural,
            Measure::AllAlong,
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    assert_eq!(class(&out), Class::Sheet);
    assert!(rel(total_area(&out), 870.0) < 1e-12, "{}", total_area(&out));
    assert_eq!(out.faces().count(), 4);
    assert_eq!(out.edges().count(), s.edges().count() + 2);
}

/// The pin's `a_strips_end_edge_past_a_corner_refused`: past a re-entrant corner of the base
/// (the L's inner corner) the side would run on across the base; a 0 degree strip meets the
/// base tangent, so the base would grow with it; the second strip flat (0 degrees) takes the
/// side's run along its end edge; a face in the base's plane beyond the corner (0..30 x 20..40,
/// sewn to the base's edge y = 20 in place of the second strip) has the corner on its edge, so
/// the side would run on across it; both strips' end edges at once cross at the corner (extend
/// them at each other); and the 15 degree strip grown first (alone, 5 x 8 more, its side
/// running on along y = 20), the 30 degree one after it crosses the grown strip.
#[test]
fn a_side_run_free_past_the_corner_refused() {
    let grow = |b: &Brep, at: &[[f64; 3]]| {
        let edges: Vec<EdgeId> = at.iter().map(|p| edge_through(b, *p)).collect();
        with_cx(|cx| {
            extend_sheet(
                b,
                &edges,
                Length::from_mm(5.0),
                Continuation::Natural,
                Measure::AllAlong,
                cx,
            )
        })
    };
    let why = |b: &Brep, at: &[[f64; 3]]| grow(b, at).map(|_| ()).unwrap_err();
    let (l, inner) = l_with_strips();
    assert!(matches!(
        why(&l, &[inner[0]]),
        LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::ReEntrant(_)))
    ));
    let flat_a = with_strips(0.0, 5.0, 15.0, 8.0);
    assert!(matches!(
        why(&flat_a, &[[22.5, 20.0, 0.0]]),
        LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::TangentPastCorner(_)))
    ));
    let flat_b = with_strips(30.0, 5.0, 0.0, 8.0);
    assert!(matches!(
        why(&flat_b, &[end_on_x(30.0, 5.0)]),
        LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Along(_)))
    ));
    let beyond = poly_in(
        &plain(),
        &[
            [0.0, 20.0],
            [20.0, 20.0],
            [30.0, 20.0],
            [30.0, 40.0],
            [0.0, 40.0],
        ],
    );
    let far = sewn(&[&plate(), &strip_x(20.0, 0.0, 20.0, 30.0, 5.0), &beyond]);
    assert!(matches!(
        why(&far, &[end_on_x(30.0, 5.0)]),
        LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::ReEntrant(_)))
    ));
    let s = with_strips(30.0, 5.0, 15.0, 8.0);
    assert!(matches!(
        why(&s, &[end_on_x(30.0, 5.0), end_on_y(15.0, 8.0)]),
        LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::CrossesAtCorner(_)))
    ));
    let first = grow(&s, &[end_on_y(15.0, 8.0)])
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    assert!(
        rel(total_area(&first), 700.0) < 1e-12,
        "{}",
        total_area(&first)
    );
    assert!(matches!(
        why(&first, &[end_on_x(30.0, 5.0)]),
        LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::CrossesFace(_)))
    ));
}
