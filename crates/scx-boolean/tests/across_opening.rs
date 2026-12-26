// Written for solidcorex. Apache-2.0.
//! [`scx_bodyq::edges_across_openings`] on a 60 x 30 x 20 box whose top front edge is cut by
//! holes, slots and notches, and on a disc whose rim is (row PF7443). The edge runs along x at
//! y = 0, z = 20, the material at y > 0 and z < 20. Each opening's length is derived beside its
//! case. Every body is asked about all its edges, and [`answers`] checks on each that the two
//! sides of an opening answer alike.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::BTreeMap;

use scx_bodyq::{
    BodyqError, BodyqRefusal, EdgeOpenings, NoOpenEnds, NotAcross, OpeningWall, PastEnd,
    edges_across_openings, nurbs_twin,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cone, cylinder, extrude, sphere};
use scx_testkit::relations::mirrored;

/// What the application takes as smooth: half a degree.
const SMOOTH: f64 = 0.5 * PI / 180.0;
/// The hole's radius of the case that led here.
const R: f64 = 0.602;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// The box between two corners.
fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let f = frame(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(&f, size, &doc).unwrap().body
}

fn base(doc: Document) -> Brep {
    cuboid([0.0; 3], [60.0, 30.0, 20.0], doc)
}

fn op(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep, doc: Document) -> Brep {
    op(a, b, BooleanOp::Subtract, doc)
}

fn join(a: &Brep, b: &Brep, doc: Document) -> Brep {
    op(a, b, BooleanOp::Union, doc)
}

/// The direction into the box at `lean` below the top face, turned by `along` to the edge.
fn into(lean: f64, along: f64) -> Vec3 {
    let c = cos(along);
    Vec3::new(sin(along), c * cos(lean), -c * sin(lean))
}

/// A frame on the axis `d` through the edge at `x`, `back` before it, its x axis (where a round
/// tool has its seam) turned by `seam` from the edge.
fn axis(x: f64, d: Vec3, back: f64, seam: f64) -> Frame {
    let across = d.cross(Vec3::new(1.0, 0.0, 0.0));
    let square = across.cross(d);
    let (s, a) = (
        square * (1.0 / square.length()),
        across * (1.0 / across.length()),
    );
    let at = Point3::new(x, 0.0, 20.0) - d * back;
    frame(at, d, s * cos(seam) + a * sin(seam))
}

/// A round tool through the edge at `x`, both ends clear of the box.
fn bore(x: f64, r: f64, d: Vec3, seam: f64, doc: Document) -> Brep {
    cylinder(&axis(x, d, 40.0, seam), mm(r), mm(100.0), &doc)
        .unwrap()
        .body
}

/// The profile `segments` in the top plane, cut from 5 above it to 5 below the box.
fn from_top(segments: Vec<Segment>, doc: Document) -> Brep {
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(-5.0), mm(25.0)), &doc)
        .unwrap()
        .body
}

fn ask(body: &Brep, edges: &[EdgeId]) -> Vec<EdgeOpenings> {
    let budget = &mut Budget::unlimited();
    edges_across_openings(body, edges, SMOOTH, budget, &Stop::new()).unwrap()
}

/// Every edge's answer, each opening checked from its other side: the piece a `Next` names
/// answers with this edge at the end entered, over the same length and wall, owing the same; and the
/// answers of the list turned about are the same.
fn answers(body: &Brep) -> BTreeMap<EdgeId, EdgeOpenings> {
    let mut all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let got = ask(body, &all);
    all.reverse();
    let mut back = ask(body, &all);
    back.reverse();
    assert_eq!(got, back);
    let by: BTreeMap<EdgeId, EdgeOpenings> = got.into_iter().map(|a| (a.edge, a)).collect();
    for a in by.values() {
        for end in a.ends.iter().flatten() {
            let PastEnd::Next {
                edge,
                enters,
                leaves,
                length,
                wall,
                owed,
            } = end.past
            else {
                continue;
            };
            assert_ne!(enters, leaves);
            assert_ne!(enters, end.at);
            let there = by[&edge].ends.unwrap();
            assert!(there.iter().any(|x| x.at == leaves), "{there:?}");
            let other = there.iter().find(|x| x.at == enters).unwrap();
            let PastEnd::Next {
                edge: e,
                enters: v,
                length: l,
                wall: w,
                owed: o,
                ..
            } = other.past
            else {
                panic!("{end:?} but {other:?}")
            };
            assert_eq!((e, v, w, o), (a.edge, end.at, wall, owed));
            assert!((l.mm() - length.mm()).abs() < 1e-9, "{l:?} {length:?}");
        }
    }
    by
}

/// What lies between two pieces: the wall crossed, or why not, and the length.
type Gap = (Result<OpeningWall, NotAcross>, f64);

/// Crossed, the wall hollow: as every opening in a straight edge is.
const HOLLOW: Result<OpeningWall, NotAcross> = Ok(OpeningWall::Hollow);

fn gap(p: PastEnd) -> Option<Gap> {
    match p {
        PastEnd::NoOpening => None,
        PastEnd::NotCrossed { length, why } => Some((Err(why), length.mm())),
        PastEnd::Next { length, wall, .. } => Some((Ok(wall), length.mm())),
    }
}

fn close(a: Option<Gap>, b: Option<Gap>) -> bool {
    match (a, b) {
        (Some((x, l)), Some((y, m))) => x == y && (l - m).abs() < 1e-6,
        (None, None) => true,
        _ => false,
    }
}

/// How many pieces the edge at y = 0, z = 20 has on `body`, which `place` moved there, and what
/// lies between each two along x: read from both sides, which must agree, with nothing past the
/// outermost ends.
fn along_edge(body: &Brep, place: &Affine) -> (usize, Vec<Option<Gap>>) {
    let all = answers(body);
    let o = place.apply(Point3::new(0.0, 0.0, 20.0));
    let x = place.apply(Point3::new(1.0, 0.0, 20.0)) - o;
    let mut on: Vec<[(f64, Option<Gap>); 2]> = Vec::new();
    for e in body.edges() {
        let at = [e.start().point(), e.end().point()].map(|p| p - o);
        let mid = e.middle().unwrap() - o;
        // a hole's rim has both its ends on the line too, but not its middle
        if at.iter().chain([&mid]).any(|v| v.cross(x).length() > 1e-6) {
            continue;
        }
        let [a, b] = all[&e.id()].ends.unwrap().map(|x| gap(x.past));
        let mut ends = [(at[0].dot(x), a), (at[1].dot(x), b)];
        ends.sort_by(|p, q| p.0.total_cmp(&q.0));
        on.push(ends);
    }
    on.sort_by(|p, q| p[0].0.total_cmp(&q[0].0));
    assert_eq!(on[0][0].1, None);
    assert_eq!(on[on.len() - 1][1].1, None);
    let gaps = on
        .windows(2)
        .map(|w| {
            let (a, b) = (w[0][1].1, w[1][0].1);
            assert!(close(a, b), "{a:?} from one side, {b:?} from the other");
            a
        })
        .collect();
    (on.len(), gaps)
}

/// `body` moved by `map`, then every second edge turned to run the other way.
fn moved(body: &Brep, map: &Affine, doc: Document) -> Brep {
    let mut d = body.edit();
    d.transform(map, &doc).unwrap();
    let ids: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).step_by(2).collect();
    for e in ids {
        d.turn_edge(e);
    }
    d.finish(&doc).unwrap().0
}

/// The openings along the edge of `body` are `want`; and so they are on the body turned and
/// moved off its axes and on its mirror image, both with every second edge run the other way,
/// and on its spline copy.
fn holds(name: &str, body: &Brep, want: &[Gap], doc: Document) {
    holds_but_copy(name, body, want, want, doc);
}

/// Not settled where a hole's end lies on the cut of a wall that is a closed net stored as bounded,
/// as a spline copy's is: that the net's two sides there are one place is not read from it.
const COPY_CUT_AT_END: Result<OpeningWall, NotAcross> = Err(NotAcross::Unsure);

/// [`holds`], but `copy` on the spline copy.
fn holds_but_copy(name: &str, body: &Brep, want: &[Gap], copy: &[Gap], doc: Document) {
    let about = Vec3::new(1.0, 2.0, -0.7);
    let turned = Affine::rotation(Point3::new(3.0, -7.0, 11.0), about, 1.1).unwrap();
    let mirror = mirrored().affine;
    for (how, body, place, want) in [
        ("as made", body.clone(), Affine::IDENTITY, want),
        ("turned", moved(body, &turned, doc), turned, want),
        ("mirrored", moved(body, &mirror, doc), mirror, want),
        (
            "spline copy",
            nurbs_twin(body, &[]).unwrap().body,
            Affine::IDENTITY,
            copy,
        ),
    ] {
        let (_, got) = along_edge(&body, &place);
        assert!(
            got.len() == want.len() && got.iter().zip(want).all(|(g, w)| close(*g, Some(*w))),
            "{name}, {how}: {got:?}, not {want:?}"
        );
    }
}

/// A round hole of radius `r` leaves a gap of `2 r / sin(angle between edge and axis)`, whatever
/// its lean to the top face and wherever its seam runs, the edge itself among the places.
#[test]
fn a_round_hole_is_crossed_at_every_lean_and_seam() {
    let doc = Document::default();
    // (at 0 and 90 the axis lies in a face and half the wall is left, on one side of its cut)
    for (lean, half) in [(0.0_f64, true), (20.0, false), (45.0, false), (90.0, true)] {
        for (seam, at_end) in [(0.0, true), (1.0, false), (-0.7, false), (FRAC_PI_2, false)] {
            let tool = bore(30.0, R, into(lean.to_radians(), 0.0), seam, doc);
            let body = cut(&base(doc), &tool, doc);
            let copy = if at_end && !half {
                COPY_CUT_AT_END
            } else {
                HOLLOW
            };
            let [want, copy] = [HOLLOW, copy].map(|x| [(x, 2.0 * R)]);
            holds_but_copy(
                &format!("lean {lean}, seam {seam}"),
                &body,
                &want,
                &copy,
                doc,
            );
        }
    }
    let along = PI / 4.0;
    let tool = bore(30.0, R, into(PI / 9.0, along), 1.0, doc);
    let body = cut(&base(doc), &tool, doc);
    holds("along", &body, &[(HOLLOW, 2.0 * R / cos(along))], doc);
}

/// Two holes are two openings, the short piece between them the next one from either side; and a
/// bore that leaves two stubs is crossed too.
#[test]
fn holes_in_a_row_are_crossed_one_after_another() {
    let doc = Document::default();
    let d = into(PI / 9.0, 0.0);
    let one = cut(&base(doc), &bore(29.0, R, d, 1.0, doc), doc);
    let two = cut(&one, &bore(31.0, R, d, 0.0, doc), doc);
    let copy = [(HOLLOW, 2.0 * R), (COPY_CUT_AT_END, 2.0 * R)];
    holds_but_copy("two holes", &two, &[(HOLLOW, 2.0 * R); 2], &copy, doc);
    let wide = bore(30.0, 29.5, into(FRAC_PI_2, 0.0), 0.3, doc);
    let wide = cut(&base(doc), &wide, doc);
    holds("wide bore", &wide, &[(HOLLOW, 59.0)], doc);
}

/// A ball of radius 2 centred on the edge takes a bite 4 long, its wall hollow as a bore's.
#[test]
fn a_ball_shaped_bite_is_crossed() {
    let doc = Document::default();
    let ball = sphere(&axis(30.0, into(PI / 4.0, 0.3), 0.0, 1.0), mm(2.0), &doc)
        .unwrap()
        .body;
    let body = cut(&base(doc), &ball, doc);
    holds("ball", &body, &[(HOLLOW, 4.0)], doc);
}

/// The two holes run together: the piece between them is gone and the gap, 29.5 - 1 to
/// 30.5 + 1, ends on two walls.
#[test]
fn holes_run_together_are_two_walls() {
    let doc = Document::default();
    let d = into(PI / 4.0, 0.0);
    let one = cut(&base(doc), &bore(29.5, 1.0, d, 1.0, doc), doc);
    let two = cut(&one, &bore(30.5, 1.0, d, 1.0, doc), doc);
    let want = [(Err(NotAcross::TwoWalls), 3.0)];
    holds("run together", &two, &want, doc);
}

/// Cones of slope 1, their axis through the edge at 45 degrees to both faces. Square to the edge
/// and of radius 2 there, both ends of the gap are on the cone, 4 apart. The cone's two flanks
/// meet from 1 deep on; it is crossed as deep as that, and just the same 0.5 deep, where only the
/// barrel under it, a ledge round a narrower one, or its flat floor joins the flanks. Leaning 30
/// degrees along the edge, its barrel of radius 1 from the edge on: the barrel's side is met at
/// `1 / cos 30`, the cone's where `t cos 30 = 1 + t sin 30`.
#[test]
fn a_countersink_is_crossed_where_both_ends_are_on_its_cone() {
    let doc = Document::default();
    let sink = |d: Vec3, small: f64, back: f64, barrel: Option<f64>| {
        let deep = 5.0 - small;
        let radii = [mm(5.0), mm(small)];
        let head = cone(&axis(30.0, d, back, 1.0), radii, mm(deep), &doc)
            .unwrap()
            .body;
        let tool = barrel.map_or_else(
            || head.clone(),
            |r| {
                let at = axis(30.0, d, back - deep, 1.0);
                let barrel = cylinder(&at, mm(r), mm(60.0), &doc).unwrap().body;
                join(&head, &barrel, doc)
            },
        );
        cut(&base(doc), &tool, doc)
    };
    let square = into(PI / 4.0, 0.0);
    for (name, small, barrel) in [
        ("deep", 0.4, Some(0.4)),
        ("shallow over its barrel", 1.5, Some(1.5)),
        ("shallow over a ledge", 1.5, Some(0.7)),
        ("shallow and blind", 1.5, None),
    ] {
        let body = sink(square, small, 3.0, barrel);
        holds(name, &body, &[(HOLLOW, 4.0)], doc);
    }
    let leaning = sink(into(PI / 4.0, PI / 6.0), 1.0, 4.0, Some(1.0));
    let (s, c) = (0.5, cos(PI / 6.0));
    let want = [(Err(NotAcross::TwoWalls), 1.0 / c + 1.0 / (c - s))];
    holds("cone and barrel", &leaning, &want, doc);
}

/// Flat walls, and round ones that are two: a slot, a leaning rectangular hole, a round-ended
/// notch, and a long hole along the edge.
#[test]
fn an_opening_between_two_walls_is_not_crossed() {
    let doc = Document::default();
    let p = Point2::new;
    let slot = cuboid([29.0, -1.0, 19.0], [31.0, 31.0, 21.0], doc);
    // a square tool 2 across, its middle on the edge at 45 degrees
    let d = into(PI / 4.0, 0.0);
    let side = Vec3::new(1.0, 0.0, 0.0);
    let corner = Point3::new(29.0, 0.0, 20.0) - d * 40.0 - d.cross(side);
    let square = block(&frame(corner, d, side), [mm(2.0), mm(2.0), mm(100.0)], &doc)
        .unwrap()
        .body;
    let notch = from_top(
        vec![
            Segment::line(p(31.0, -5.0), p(31.0, 5.0)),
            Segment::arc(p(30.0, 5.0), p(31.0, 5.0), p(29.0, 5.0), Sense::Forward),
            Segment::line(p(29.0, 5.0), p(29.0, -5.0)),
            Segment::line(p(29.0, -5.0), p(31.0, -5.0)),
        ],
        doc,
    );
    let long = from_top(
        vec![
            Segment::line(p(27.0, -1.0), p(33.0, -1.0)),
            Segment::arc(p(33.0, 0.0), p(33.0, -1.0), p(33.0, 1.0), Sense::Forward),
            Segment::line(p(33.0, 1.0), p(27.0, 1.0)),
            Segment::arc(p(27.0, 0.0), p(27.0, 1.0), p(27.0, -1.0), Sense::Forward),
        ],
        doc,
    );
    for (name, tool, length) in [
        ("slot", slot, 2.0),
        ("rectangular hole", square, 2.0),
        ("round-ended notch", notch, 2.0),
        ("long hole", long, 8.0),
    ] {
        let body = cut(&base(doc), &tool, doc);
        holds(name, &body, &[(Err(NotAcross::TwoWalls), length)], doc);
    }
}

/// An upright bore of radius 3 with something standing in it: on the edge's line it blocks the
/// opening, joined to the body or a solid of its own; under the line it does not.
#[test]
fn a_solid_in_the_opening_blocks_it() {
    let doc = Document::default();
    let tool = bore(30.0, 3.0, into(FRAC_PI_2, 0.0), 1.0, doc);
    let bored = cut(&base(doc), &tool, doc);
    let blocked = Err(NotAcross::Blocked);
    for (name, lo, hi, want) in [
        ("rib", [29.5, -1.0, 5.0], [30.5, 4.0, 25.0], blocked),
        ("low rib", [29.5, -1.0, 5.0], [30.5, 4.0, 15.0], HOLLOW),
        ("own solid", [28.5, -1.0, 15.0], [29.0, 1.0, 25.0], blocked),
    ] {
        let body = join(&bored, &cuboid(lo, hi, doc), doc);
        holds(name, &body, &[(want, 6.0)], doc);
    }
}

/// An upright D-shaped hole of radius 1. Its flat 0.5 outside the front face, only round wall is
/// left in the part and joins the ends, 2 apart. 0.5 inside, the flat parts the round wall in two
/// strips that nothing about its axis joins. Across the edge, 0.5 from the axis, it is the wall at
/// one end, 1.5 from the other.
#[test]
fn a_d_shaped_hole_is_crossed_where_its_round_wall_joins_the_ends() {
    let doc = Document::default();
    let round = bore(30.0, 1.0, into(FRAC_PI_2, 0.0), 1.0, doc);
    for (name, lo, hi, want) in [
        (
            "flat outside",
            [28.0, -2.0, -30.0],
            [32.0, -0.5, 70.0],
            (HOLLOW, 2.0),
        ),
        (
            "flat inside",
            [28.0, 0.5, -30.0],
            [32.0, 2.0, 70.0],
            (Err(NotAcross::WallNotJoined), 2.0),
        ),
        (
            "flat across",
            [30.5, -2.0, -30.0],
            [32.0, 2.0, 70.0],
            (Err(NotAcross::TwoWalls), 1.5),
        ),
    ] {
        let tool = cut(&round, &cuboid(lo, hi, doc), doc);
        holds(name, &cut(&base(doc), &tool, doc), &[want], doc);
    }
}

/// Two flanges on one foot: an aligned edge between other surfaces is no piece of this one, and
/// one between the same two planes with the material in the other corner is not crossed to.
#[test]
fn an_aligned_edge_of_another_flange_is_not_the_next_piece() {
    let doc = Document::default();
    let foot = cuboid([0.0; 3], [60.0, 30.0, 5.0], doc);
    let left = cuboid([0.0; 3], [20.0, 30.0, 20.0], doc);
    let one = join(&foot, &left, doc);
    // a wedge whose slope falls away from the same line
    let p = Point2::new;
    let slope = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let region = Region::new(slope, vec![], doc.resolution()).unwrap();
    let yz = frame(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let wedge = extrude(&region, &yz, Span::new(mm(40.0), mm(60.0)), &doc)
        .unwrap()
        .body;
    let got = along_edge(&join(&one, &wedge, doc), &Affine::IDENTITY);
    assert_eq!(got, (2, vec![None]));
    let tall = cuboid([40.0, 0.0, 0.0], [60.0, 30.0, 40.0], doc);
    let shelf = cuboid([40.0, -30.0, 0.0], [60.0, 0.0, 20.0], doc);
    let body = join(&one, &join(&tall, &shelf, doc), doc);
    let want = [(Err(NotAcross::OtherConvexity), 20.0)];
    holds("other corner", &body, &want, doc);
}

/// A groove from behind into an upright bore cuts its wall in two halves that nothing about its
/// axis joins: the flat it runs out through faces away. 5 deep, the wall is whole under it.
#[test]
fn a_wall_cut_through_does_not_join_the_ends() {
    let doc = Document::default();
    let tool = bore(30.0, R, into(FRAC_PI_2, 0.0), 1.0, doc);
    let bored = cut(&base(doc), &tool, doc);
    let groove = |low: f64| cuboid([29.9, 0.3, low], [30.1, 29.0, 21.0], doc);
    let through = cut(&bored, &groove(-1.0), doc);
    let want = [(Err(NotAcross::WallNotJoined), 2.0 * R)];
    holds("through", &through, &want, doc);
    let top = cut(&bored, &groove(15.0), doc);
    holds("top", &top, &[(HOLLOW, 2.0 * R)], doc);
}

/// A disc of radius 20, its rim cut by upright holes of radius 1 centred on it, each taking the
/// arc of `4 asin(1 / 40)` radians, or by flats 15 from its axis, each taking `2 acos(15 / 20)`.
/// One cut, on the disc's own seam or off it, leaves one edge, its own next piece at both ends;
/// two leave two pieces that are each other's next at both ends, each entered at the near end.
/// A flat is one wall that joins both ends, so a rim with flats goes on past them, and so does
/// one cut short by another disc's side: neither wall is hollow, which tells them from holes.
#[test]
fn a_rim_goes_on_past_its_cuts_and_round_to_itself() {
    let doc = Document::default();
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let disc = cylinder(&frame(Point3::ORIGIN, z, x), mm(20.0), mm(10.0), &doc)
        .unwrap()
        .body;
    let hole = |at: f64| {
        let o = Point3::new(20.0 * cos(at), 20.0 * sin(at), -5.0);
        cylinder(&frame(o, z, x), mm(1.0), mm(20.0), &doc)
            .unwrap()
            .body
    };
    let flat = |at: f64| {
        let (r, t) = (
            Vec3::new(cos(at), sin(at), 0.0),
            Vec3::new(-sin(at), cos(at), 0.0),
        );
        let corner = Point3::new(0.0, 0.0, -5.0) + r * 15.0 - t * 30.0;
        block(&frame(corner, z, r), [mm(10.0), mm(60.0), mm(20.0)], &doc)
            .unwrap()
            .body
    };
    let holes = 2.0 * asin(1.0 / 40.0);
    let flats = acos(15.0 / 20.0);
    let on_rim = |p: Point3| {
        let v = p - Point3::new(0.0, 0.0, 10.0);
        v.z.abs() < 1e-9 && (v.length() - 20.0).abs() < 1e-9
    };
    // a second disc 30 off keeps of the first the arc where `cos >= 15 / 20`
    let other = Frame::new(Point3::new(30.0, 0.0, 0.0), z, x).unwrap();
    let other = cylinder(&other, mm(20.0), mm(10.0), &doc).unwrap().body;
    let lens = op(&disc, &other, BooleanOp::Intersect, doc);
    let less = |tools: &[Brep]| tools.iter().fold(disc.clone(), |b, t| cut(&b, t, doc));
    let (hollow, plane) = (OpeningWall::Hollow, OpeningWall::Flat);
    for (name, body, pieces, half, shape) in [
        ("hole on the seam", less(&[hole(0.0)]), 1, holes, hollow),
        ("hole", less(&[hole(2.0)]), 1, holes, hollow),
        ("two holes", less(&[hole(0.0), hole(PI)]), 2, holes, hollow),
        (
            "three holes",
            less(&[hole(0.0), hole(2.0), hole(4.0)]),
            3,
            holes,
            hollow,
        ),
        ("flat", less(&[flat(1.0)]), 1, flats, plane),
        (
            "two flats",
            less(&[flat(1.0), flat(1.0 + PI)]),
            2,
            flats,
            plane,
        ),
        ("lens", lens, 1, PI - flats, OpeningWall::Bulged),
    ] {
        let twin = nurbs_twin(&body, &[]).unwrap().body;
        for (how, body) in [("as made", body), ("spline copy", twin)] {
            let all = answers(&body);
            let rim: Vec<EdgeId> = body
                .edges()
                .filter(|e| on_rim(e.start().point()) && e.middle().is_some_and(on_rim))
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(rim.len(), pieces, "{name}, {how}");
            for &id in &rim {
                for end in all[&id].ends.unwrap() {
                    let PastEnd::Next {
                        edge,
                        enters,
                        length,
                        wall,
                        ..
                    } = end.past
                    else {
                        panic!("{name}, {how}: {end:?}")
                    };
                    assert!((length.mm() - 40.0 * half).abs() < 1e-6, "{length:?}");
                    assert!(rim.contains(&edge));
                    assert_eq!((edge == id, wall), (pieces == 1, shape), "{name}, {how}");
                    // entered straight across the cut, not at the piece's far end
                    let [a, b] = [end.at, enters].map(|v| body.vertex(v).unwrap().point());
                    assert!(
                        ((b - a).length() - 40.0 * sin(half)).abs() < 1e-6,
                        "{a:?} {b:?}"
                    );
                }
            }
        }
    }
}

/// What cannot be asked about is said by name, the rest of the list still answered; a budget
/// too small and an angle out of range fail the list.
#[test]
fn an_edge_that_cannot_be_asked_about_is_named() {
    let doc = Document::default();
    let p = Point2::new;
    // a stadium: its walls meet smoothly along four upright lines
    let stadium = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(10.0, 5.0), p(10.0, 0.0), p(10.0, 10.0), Sense::Forward),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::arc(p(0.0, 5.0), p(0.0, 10.0), p(0.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(stadium, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(5.0));
    let body = extrude(&region, &Frame::WORLD, span, &doc).unwrap().body;
    let upright = body
        .edges()
        .find(|e| (e.start().point().z - e.end().point().z).abs() > 1.0)
        .unwrap()
        .id();
    // an edge of a body with more of them
    let many = cut(&base(doc), &bore(30.0, R, into(1.0, 0.0), 1.0, doc), doc);
    let none = many
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| body.edge(e).is_none())
        .unwrap();
    let got = ask(&body, &[upright, none, upright]);
    assert_eq!(got[0].ends, Err(NoOpenEnds::Smooth));
    assert_eq!(got[1].ends, Err(NoOpenEnds::NoSuchEdge));
    assert_eq!(got[2], got[0]);
    let disc = cylinder(&Frame::WORLD, mm(5.0), mm(5.0), &doc)
        .unwrap()
        .body;
    let rim = disc
        .edges()
        .find(|e| e.ends()[0] == e.ends()[1])
        .unwrap()
        .id();
    assert_eq!(ask(&disc, &[rim])[0].ends, Err(NoOpenEnds::Closed));
    let one = &mut Budget::new(1);
    let e = edges_across_openings(&body, &[upright], SMOOTH, one, &Stop::new());
    assert!(matches!(e, Err(BodyqError::Exhausted { .. })), "{e:?}");
    let e = edges_across_openings(&body, &[], 0.0, &mut Budget::unlimited(), &Stop::new());
    assert_eq!(e, Err(BodyqError::Refused(BodyqRefusal::Tolerance)));
}
