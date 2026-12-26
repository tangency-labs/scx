// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_check::Class;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::*;
use crate::chain::across_seam_vertex;

/// A rod of radius 1 and length 6 along x and a rod of radius 0.49 from its middle, leaning 15
/// degrees off it, that one's seam `turn` degrees round it: the seam ends on the edge between
/// the leaning rod's wall and the first rod's end, and parts it.
pub(crate) fn rods(turn: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let lean = 15.0_f64.to_radians();
    let (c, s) = (fmath::cos(lean), fmath::sin(lean));
    let (x, y) = (Vec3::new(s, 0.0, -c), Vec3::new(0.0, 1.0, 0.0));
    let t = turn.to_radians();
    let along = Frame::new(Point3::new(-3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), y).unwrap();
    let leaning = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(c, 0.0, s),
        x * fmath::cos(t) + y * fmath::sin(t),
    )
    .unwrap();
    let rod = |f: &Frame, r: f64, l: f64| {
        scx_testkit::bodies::made::cylinder(f, mm(r), mm(l), &doc)
            .unwrap()
            .body
    };
    let (a, b) = (rod(&along, 1.0, 6.0), rod(&leaning, 0.49, 1.0 / s + 2.0));
    boolean(&a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The pairs of open edges a seam parts, each once.
pub(crate) fn parted(body: &Brep) -> Vec<[EdgeId; 2]> {
    let mut out: Vec<[EdgeId; 2]> = Vec::new();
    for e in body.edges() {
        for v in e.ends() {
            if let Some(n) = across_seam_vertex(body, e.id(), v).unwrap() {
                let pair = [e.id().min(n), e.id().max(n)];
                if !out.contains(&pair) {
                    out.push(pair);
                }
            }
        }
    }
    out
}

/// The first joined pair of `body`.
pub(crate) fn a_pair(body: &Brep) -> LinkEdge<'_> {
    parted(body)
        .into_iter()
        .find_map(|[a, b]| LinkEdge::of(body, &EdgePieces::pair([a, b])).ok())
        .unwrap()
}

/// The two parts of an edge read as one, from whichever is named first: its ends are the outer
/// vertices, its curve runs through the seam's vertex, and each station is on the part there.
/// A reader of one edge is refused, not given the first part.
#[test]
fn two_parts_of_an_edge_are_one_link() {
    // the seam beside either corner of the edge on the rod's end, and between them
    for turn in [86.0, 90.0, 180.0, 270.0, 274.0] {
        let body = rods(turn);
        let joined: Vec<_> = parted(&body)
            .into_iter()
            .filter_map(|[a, b]| Some((a, b, JoinedEdge::of(&body, a, b).unwrap().ok()?)))
            .collect();
        assert!(!joined.is_empty(), "{turn}: {:?}", parted(&body));
        for (a, b, pair) in joined {
            let back = JoinedEdge::of(&body, b, a).unwrap().unwrap();
            assert_eq!(pair.parts, back.parts, "{turn}");
            let link = LinkEdge::of(&body, &EdgePieces::pair([b, a])).unwrap();
            let [first, last] = link.edges();
            assert!(link.covers(a) && link.covers(b) && first != last);
            let (curve, [t0, t1]) = link.curve(&body).unwrap();
            let [start, end] = link.ends(&body).unwrap();
            assert!(start != end && !link.is_closed(&body).unwrap());
            assert_eq!(link.at_vertex(&body, start), Some(first));
            assert_eq!(link.at_vertex(&body, end), Some(last));
            for (t, v) in [(t0, start), (t1, end)] {
                let gap = (curve.point(t) - body.vertex(v).unwrap().point()).length();
                assert!(gap < 1e-6, "{turn}: {gap}");
            }
            // the ends' stations are the two edges' own, to the bit
            let own = |e| curve_of(&body, e).unwrap().1;
            assert_eq!(link.at(t0), (first, own(first)[0]));
            assert_eq!(link.at(t1), (last, own(last)[1]));
            let joint = pair.parts[0].own[1];
            let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
            for k in 0..=8 {
                let t = t0 + (t1 - t0) * f64::from(k) / 8.0;
                let (e, s) = link.at(t);
                assert_eq!(e, if t <= joint { first } else { last });
                let p = curve_of(&body, e)
                    .unwrap()
                    .0
                    .jet::<0>(s, Approach::Above)
                    .point;
                assert!((p - curve.point(t)).length() < 1e-9);
                let read = link.read(&body, t, &mut budget, &stop).unwrap();
                assert!((read.p - p).length() < 1e-9);
            }
            let first_only = TraceError::SeveralEdges { edge: first };
            assert_eq!(link.single(), Err(first_only));
        }
    }
}

/// Two edges with a corner between them, and one edge twice, are no pair.
#[test]
fn edges_that_no_seam_parts_stay_apart() {
    let body = rods(90.0);
    let pairs = parted(&body);
    for e in body.edges() {
        for n in body.edges().filter(|n| n.id() >= e.id()) {
            let pair = [e.id(), n.id()];
            if !pairs.contains(&pair) {
                let got = JoinedEdge::of(&body, pair[0], pair[1]).unwrap();
                assert_eq!(got.err(), Some(Parted::NoSeam), "{pair:?}");
            }
        }
    }
}

/// Two intervals run on as one stretch only where the second starts where the first ends,
/// however far out the parameter starts, both advance, and the curve does not break there.
#[test]
fn a_stretch_has_no_gap_however_far_out_it_starts() {
    let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    for from in [0.0, 1.0, 1_099_511_627_776.0] {
        let [a, b, c] = [from, from + 1.0, from + 3.0];
        assert_eq!(lift_onto(&line, [a, b], [b, c]), Ok(0.0), "{from}");
        let gap = 1.0 / 1024.0;
        for start in [b + gap, b - gap] {
            let got = lift_onto(&line, [a, b], [start, c]);
            assert_eq!(got, Err(Parted::Apart), "{from}: {start}");
        }
        for (one, two) in [([b, b], [b, c]), ([a, b], [b, b]), ([b, a], [a, c])] {
            assert_eq!(lift_onto(&line, one, two), Err(Parted::Still), "{from}");
        }
        assert!(lift_onto(&line, [a, f64::NAN], [b, c]).is_err());
    }
    // over a circle's start the second is a turn on; the whole turn is no open stretch
    let circle = Curve::Circle(
        scx_curve::Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
    );
    assert_eq!(lift_onto(&circle, [6.0, TAU], [0.0, 1.0]), Ok(TAU));
    let round = lift_onto(&circle, [1.0, TAU], [0.0, 1.0]);
    assert_eq!(round, Err(Parted::WholeTurn));
    // and only a circle's angle has room: two parameters a rounding apart are a gap in a spline,
    // here where it runs 1 over a parameter of 1e-9
    let p = |x: f64| [x, 0.0, 0.0];
    let fast = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0 + 1e-9, 2.0, 2.0]).unwrap(),
        vec![p(0.0), p(1.0), p(2.0), p(3.0)],
        None,
    )
    .unwrap();
    let fast = Curve::Nurbs(std::sync::Arc::new(fast));
    let late = 1.0 + 8.0 * f64::EPSILON;
    assert_eq!(lift_onto(&fast, [0.0, 1.0], [1.0, 2.0]), Ok(0.0));
    let got = lift_onto(&fast, [0.0, 1.0], [late, 2.0]);
    assert_eq!(got, Err(Parted::Apart));
}

/// A spline that leaves the joint and comes back to it over the gap: the same point at both
/// ends, 5 away between them. A gap or an overlap beside a long edge, far shorter than its
/// rounding, is no joint for it, nor for one that runs straight on.
#[test]
fn a_spline_that_leaves_and_comes_back_over_a_gap_is_no_stretch() {
    let far = 1_099_511_627_776.0;
    let gap = 1.0 / 1024.0;
    let over = |mid: [f64; 3], next: [f64; 3]| {
        let knots = vec![0.0, 0.0, 1.0, 1.0 + 0.5 * gap, 1.0 + gap, far, far];
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0], mid, next, [3.0, 0.0, 0.0]];
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let net = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        Curve::Nurbs(std::sync::Arc::new(net))
    };
    let back = over([1.0, 5.0, 0.0], [1.0, 0.0, 0.0]);
    let on = over([1.5, 0.0, 0.0], [2.0, 0.0, 0.0]);
    assert_eq!(back.point(1.0), back.point(1.0 + gap));
    assert!((back.point(1.0 + 0.5 * gap) - back.point(1.0)).length() > 4.9);
    for curve in [&back, &on] {
        let apart = Err(Parted::Apart);
        assert_eq!(lift_onto(curve, [0.0, 1.0], [1.0 + gap, far]), apart);
        assert_eq!(lift_onto(curve, [0.0, 1.0 + gap], [1.0, far]), apart);
        assert_eq!(lift_onto(curve, [0.0, 1.0], [1.0, far]), Ok(0.0));
    }
}

/// What [`crate::Chain::over_the_edge`] makes of the edge `pair` parts, every edge asked: the
/// number of its links.
fn links(body: &Brep, pair: [EdgeId; 2], size: f64, section: Section) -> usize {
    let chain = (crate::Chain::new(body, &pair)).or_else(|_| {
        let [a, b] = pair;
        crate::Chain::new(body, &[b, a])
    });
    let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
    chain
        .unwrap()
        .over_the_edge(body, (size, section), |_| true, &mut budget, &stop)
        .unwrap()
        .links()
        .len()
}

/// `body` with `edges` rounded, or chamfered, by `size`: the class of what is built, its volume
/// and its number of faces.
fn filled(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: f64,
    section: Section,
    proofs: Proofs,
) -> Result<(Class, f64, usize), String> {
    let d = Length::from_mm(size);
    let size = match section {
        Section::Chord => crate::Size::Chamfer(crate::Chamfer::Equal(d)),
        _ => crate::Size::Radius(d),
    };
    let ask = crate::BlendAsk {
        edges,
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = crate::blend(body, &[ask], &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let class = scx_check::check(&got, &mut cx, scx_check::Scope::Full)
        .unwrap()
        .class;
    Ok((class, volume_of(&got), got.faces().count()))
}

fn volume_of(body: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut budget = Budget::unlimited();
    scx_mass::volume(body, accuracy, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value
}

/// The sector from `from` to `to` (radians) of the disc of radius `r` about `foot`, square to z, swept along the line from there to `tip`.
fn sector([from, to]: [f64; 2], r: f64, [foot, tip]: [Point3; 2]) -> Brep {
    let doc = Document::default();
    let at = |t: f64| Point2::new(r * fmath::cos(t), r * fmath::sin(t));
    let o = Point2::ORIGIN;
    let outline = vec![
        Segment::line(o, at(from)),
        Segment::arc(o, at(from), at(to), Sense::Forward),
        Segment::line(at(to), o),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let line = [scx_make::Piece::Line {
        from: foot,
        to: tip,
    }];
    scx_make::sweep(
        &region,
        &Frame::new(foot, Vec3::Z, Vec3::X).unwrap(),
        &scx_make::Path::new(&line, doc.resolution()).unwrap(),
        &scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A cylinder of radius 1 below `z = 0`, its seam at `u = 0`, and standing on it the sector of its
/// disc for `u` from -0.08 to 0.8, sheared along `y` as it rises (`(cos u, sin u + z, z)`, one
/// patch). The walls' normals on the shared arc are along `(cos u, sin u, 0)` and `(cos u, sin u,
/// -sin u)`: the edge there turns inward past `u = 0`, outward before it, and the walls are tangent
/// at the seam.
fn sheared_above() -> Brep {
    let mm = Length::from_mm;
    let doc = Document::default();
    let down = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap();
    let below = scx_testkit::bodies::made::cylinder(&down, mm(1.0), mm(1.0), &doc)
        .unwrap()
        .body;
    let leaning = [Point3::ORIGIN, Point3::new(0.0, 1.0, 1.0)];
    joined(
        &below,
        &sector([-0.08, 0.8], 1.0, leaning),
        BooleanOp::Union,
    )
}

/// t2's control on the two proofs of side (row `PF7118`): each edge the seam parts keeps its own
/// side, one the other's opposite, and the walls are tangent where they meet, at the seam. Neither
/// outer end is tangent and the seam is in one corner's reach, but the two stay two links.
#[test]
fn two_edges_that_turn_opposite_ways_at_the_seam_stay_two_links() {
    let body = sheared_above();
    let &[pair] = parted(&body).as_slice() else {
        panic!("one parted rim")
    };
    let edge = LinkEdge::of(&body, &EdgePieces::pair(pair)).unwrap();
    assert!(crate::chain::in_a_corners_reach(&body, &edge, 0.05).unwrap());
    let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
    // each edge's proof by itself: held, and closed at one end, the seam's
    for e in edge.edges() {
        let kept = crate::wedge::keeps_side(&body, e, &mut budget, &stop);
        assert_eq!(kept, Ok(true));
    }
    for section in [Section::Circle, Section::Chord] {
        assert_eq!(links(&body, pair, 0.05, section), 2, "{section:?}");
    }
    // rounded alone: a fill past the seam and a cut before it, each closed to a point there. The
    // section where the walls turn by `d` (`tan d = sin u`) is `r^2 (tan(d / 2) - d / 2)`, over the
    // arc 6.556e-6. The sector's side leans with it and cuts some 2 parts in 100 off the wide end
    let (class, v, _) =
        filled(&body, pair.to_vec(), 0.05, Section::Circle, Proofs::Sample).unwrap();
    let added = v - volume_of(&body);
    assert_eq!(class, Class::Solid);
    assert!((added - 6.556e-6).abs() < 3e-7, "{added}");
}

/// Two spindles (the arc of radius 109/6 through `(0, -10)`, `(3, 0)` and `(0, 10)` turned about
/// its chord), on `z` and leaning 45 degrees from it towards `x`, the first's seam `seam` degrees
/// from the `x` side: the lab's `spindles`. They cross in two valleys between `(0, 3, 0)` and `(0,
/// -3, 0)`, where they are tangent; the first's seam ends on the one at `x > 0`.
fn spindles(seam: f64) -> Brep {
    let doc = Document::default();
    let spindle = |axis: Vec3, across: Vec3| {
        let [low, high] = [Point2::new(0.0, -10.0), Point2::new(0.0, 10.0)];
        let centre = Point2::new(-91.0 / 6.0, 0.0);
        let outline = vec![
            Segment::line(high, low),
            Segment::arc(centre, low, high, Sense::Forward),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, across.cross(axis), across).unwrap();
        let turn = scx_make::Turn::Full;
        scx_make::revolve(&region, &frame, turn, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let r = core::f64::consts::FRAC_1_SQRT_2;
    let upright = spindle(Vec3::Z, Vec3::new(c, s, 0.0));
    let leaning = spindle(Vec3::new(r, 0.0, r), Vec3::new(r, 0.0, -r));
    joined(&upright, &leaning, BooleanOp::Union)
}

/// The length of `e` along 16 chords.
fn chords(body: &Brep, e: EdgeId) -> f64 {
    let (curve, [a, b]) = curve_of(body, e).unwrap();
    let at = |i: u8| curve.point(a + (b - a) * f64::from(i) / 16.0);
    (0..16).map(|i| (at(i + 1) - at(i)).length()).sum()
}

/// The pair of `body` whose seam's vertex is nearest `p`, and its shorter edge along 16 chords.
fn parted_beside(body: &Brep, p: Point3) -> ([EdgeId; 2], f64) {
    let read = |pair: [EdgeId; 2]| {
        let edge = LinkEdge::of(body, &EdgePieces::pair(pair)).unwrap();
        let [long, short] = edge.edges().map(|e| chords(body, e));
        let joint = body.edge(edge.edges()[0]).unwrap().ends()[1];
        let off = (body.vertex(joint).unwrap().point() - p).length();
        (off, pair, long.min(short))
    };
    let mut all: Vec<_> = parted(body).into_iter().map(read).collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    (all[0].1, all[0].2)
}

/// The veto on tangent ends by itself (row `PF7118`): the valley's seam within one radius of the
/// point its two walls are tangent at, where the corner's reach alone would join the two edges.
/// They stay two links. The same valley cut off square 2 from the middle ends where its walls
/// cross: there the two are one link up to twice the size, and two past it.
#[test]
fn a_valley_that_ends_tangent_stays_two_links_and_one_cut_short_does_not() {
    let r = 0.5;
    let body = spindles(87.0);
    let (pair, short) = parted_beside(&body, Point3::new(0.0, 3.0, 0.0));
    let edge = LinkEdge::of(&body, &EdgePieces::pair(pair)).unwrap();
    assert!(short < r, "{short}");
    assert!(crate::chain::in_a_corners_reach(&body, &edge, r).unwrap());
    assert_eq!(links(&body, pair, r, Section::Circle), 2);

    let slab = scx_testkit::bodies::made::block(
        &Frame::new(Point3::new(-20.0, -2.0, -20.0), Vec3::Z, Vec3::X).unwrap(),
        [40.0, 4.0, 40.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    for (seam, count) in [(36.0, 2), (38.0, 1)] {
        let cut = joined(&spindles(seam), &slab, BooleanOp::Intersect);
        // the end of the valley at x > 0, z > 0 on the cut
        let (pair, short) = parted_beside(&cut, Point3::new(1.6202, 2.0, 3.9115));
        assert_eq!(short <= 2.0 * r, count == 1, "{seam}: {short}");
        assert_eq!(links(&cut, pair, r, Section::Circle), count, "{seam}");
    }
}

/// The valleys with a seam close to their tangent end, rounded: the solid is right wherever the
/// seam is. The fill, by an integral over the ball's centres with no kernel in it (its section in
/// the plane square to their curve): 0.4464541014 in the two valleys the spindles make 22.5
/// degrees off their axes and 0.0222103299 in the two they make 67.5 degrees off.
#[test]
fn valleys_with_a_seam_beside_their_tangent_end_are_filled_right() {
    for seam in [0.0, 84.0, 87.0] {
        let body = spindles(seam);
        let of_two = |e: &scx_brep::Edge<'_>| match e.fins().collect::<Vec<_>>()[..] {
            [f, g] => f.face != g.face,
            _ => false,
        };
        let valleys: Vec<EdgeId> = (body.edges().filter(of_two))
            .map(scx_brep::Edge::id)
            .collect();
        let truth = volume_of(&body) + 0.446_454_101_4 + 0.022_210_329_9;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (class, v, _) =
                filled(&body, valleys.clone(), 0.5, Section::Circle, proofs).unwrap();
            assert_eq!(class, Class::Solid, "{seam} {proofs:?}");
            assert!((v - truth).abs() < 5e-6, "{seam} {proofs:?}: {v} {truth}");
        }
    }
}

/// The rim of the leaning rod whose seam parts it 0.21 or 0.25 from the corner, blended by 0.11:
/// one link and two, the two sides of the length a pair is joined up to.
#[test]
fn a_parted_rim_is_one_link_up_to_twice_the_size() {
    for (turn, count) in [(90.0, 1), (74.0, 1), (70.0, 2), (0.0, 2)] {
        let body = rods(turn);
        let counts: Vec<usize> = parted(&body)
            .into_iter()
            // on the rod's end
            .filter(|p| {
                p.iter().all(|e| {
                    let (curve, [a, b]) = curve_of(&body, *e).unwrap();
                    (curve.point(0.5 * (a + b)).x - 3.0).abs() < 1e-6
                })
            })
            .flat_map(|p| [Section::Circle, Section::Chord].map(|s| links(&body, p, 0.11, s)))
            .collect();
        // the thick rod's own seam parts its rim there far from both corners: always two
        assert_eq!(counts, [2, 2, count, count], "{turn}");
    }
}
