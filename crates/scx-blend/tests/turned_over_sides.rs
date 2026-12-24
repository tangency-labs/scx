// Written for solidcorex. Apache-2.0.
//! Chamfers by sides (two distances, a distance and an angle) where a rim runs into a post's
//! foot (row `PF889`, the pin's #24756): built in two turns, the convex edges first, whatever
//! the sizes, as chamfers of one distance are (row `PF36`).
//!
//! The slot of #24691: a bar 10 high with half round ends of radius `R = 10` about `(±25, 0)`,
//! and a post of the same radius on its right end, to `z = 20`. The top's rims `y = ±10` run
//! tangentially into the post's foot, the half circle of radius 10 about `(25, 0)` at `z = 10`,
//! so at `(25, ±10, 10)` the top closes to a cusp between a convex edge and the concave foot.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, SetBack, SetbackWhy, Size, blend_with,
};
use scx_boolean::{BooleanOp, Imprint, boolean_with, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

const R: f64 = 10.0;

/// The volume at `1` along the top and `1` on the other faces, hand derived (#24691's case).
const EQUAL: f64 = 16_230.653_924_441;

/// The two rims, the left arc, then the foot: their middles.
const MIDDLES: [Point3; 4] = [
    Point3::new(0.0, R, R),
    Point3::new(-35.0, 0.0, R),
    Point3::new(0.0, -R, R),
    Point3::new(15.0, 0.0, R),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// `f` in a context of its own.
fn within<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn union(a: &Brep, b: &Brep) -> Brep {
    within(|cx| {
        boolean_with(
            a,
            b,
            BooleanOp::Union,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
    })
    .unwrap()
    .body
}

/// The slot and its post, the post's outline `post`: a bar with a half round left end, joined
/// with the post standing on the ground, whose outer half is the slot's right end.
fn slot_with(post: Vec<Segment>) -> Brep {
    let q = Point2::new;
    let bar = extrude(
        vec![
            Segment::line(q(-25.0, -R), q(25.0, -R)),
            Segment::line(q(25.0, -R), q(25.0, R)),
            Segment::line(q(25.0, R), q(-25.0, R)),
            Segment::arc(q(-25.0, 0.0), q(-25.0, R), q(-25.0, -R), Sense::Forward),
        ],
        0.0,
        R,
    );
    union(&bar, &extrude(post, 0.0, 2.0 * R))
}

/// The slot and its post, the post's seam down its far side from top to bottom.
fn slot_and_post() -> Brep {
    slot_with(vec![Segment::circle(
        Point2::new(25.0, 0.0),
        R,
        Sense::Forward,
    )])
}

/// The edge with its middle at `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let off = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body.edges().find(|e| off(*e) < 1e-6);
    e.unwrap_or_else(|| panic!("no edge at {at:?}")).id()
}

/// The slot's top: the face a rim and the foot both bound.
fn top(body: &Brep, map: &Map) -> FaceId {
    let faces = |p: Point3| -> Vec<FaceId> {
        let e = edge_at(body, map.point(p));
        body.edge(e).unwrap().fins().map(|f| f.face).collect()
    };
    let foot = faces(MIDDLES[3]);
    let rim = faces(MIDDLES[0]);
    *rim.iter().find(|f| foot.contains(f)).unwrap()
}

/// One ask of the edges at `middles`, `size` given the top.
fn ask(body: &Brep, map: &Map, middles: &[Point3], size: impl Fn(FaceId) -> Chamfer) -> BlendAsk {
    BlendAsk {
        edges: middles
            .iter()
            .map(|&p| edge_at(body, map.point(p)))
            .collect(),
        size: Size::Chamfer(size(top(body, map))),
        section: Section::Chord,
    }
}

/// `d` along the top, `h` on the other face.
fn sides(d: f64, h: f64) -> impl Fn(FaceId) -> Chamfer {
    move |along| Chamfer::Distances {
        first: mm(d),
        second: mm(h),
        along,
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    within(|cx| blend_with(body, asks, opts, cx))
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// [`judge_as`] with the four edges chamfered.
fn judge(name: &str, body: &Brep, v: f64) {
    judge_as(name, body, (11, 25, 16), v);
}

/// A solid under the contract with nothing Sampled, of the expected counts and volume.
fn judge_as(name: &str, body: &Brep, expected: (usize, usize, usize), v: f64) {
    within(|cx| {
        let report = scx_check::check(body, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        scx_check::contract(body, cx, Contacts::Refused).unwrap();
    });
    // Nothing Sampled but the boolean's splice chain, which owes ScxRetry where a merged
    // face is written after its first walk (PF1251, RD49).
    let owed: Vec<_> = sampled_warnings(body)
        .into_iter()
        .filter(|w| {
            !matches!(
                w.kind,
                scx_brep::op::WarningKind::Sampled {
                    owed: Owed::ScxRetry
                }
            )
        })
        .collect();
    assert!(owed.is_empty(), "{name}: {owed:?}");
    let counts = (
        body.faces().count(),
        body.edges().count(),
        body.vertices().count(),
    );
    assert_eq!(counts, expected, "{name}");
    let got = mass(body);
    assert!((got - v).abs() < 1e-9 * v, "{name}: {got}, {v}");
}

/// `f` integrated over `[a, b]` by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + h * f64::from(i)))
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// What the rims' bevels would take beyond the post's axis, where the post covers them, for one
/// rim: half a disc's width at each `y` is `sqrt(R² - y²)`, with `y = R sin t`.
fn covered(d: f64, h: f64) -> f64 {
    simpson(
        |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            h * (R * s - (R - d)) / d * R * R * c * c
        },
        fmath::asin((R - d) / R),
        0.5 * PI,
    )
}

/// The bar between the axes, 50 long, without a post's disc at `posts` of its ends and with the
/// rims' bevels off it: the rims' prisms go.
fn bar(d: f64, h: f64, posts: f64) -> f64 {
    50.0 * 2.0 * R * R - 50.0 * d * h - posts * (0.5 * PI * R * R * R - 2.0 * covered(d, h))
}

/// The foot's cone filled in over the half disc towards the slot: at height `u` over the top,
/// the half ring from `R` to `s`, less its two parts past `|y| = Y`, the bevels' planes
/// (`bevelled`) or the slot's sides.
fn foot(d: f64, h: f64, bevelled: bool) -> f64 {
    simpson(
        |u| {
            let s = R + d * (1.0 - u / h);
            let y = if bevelled { R - d * (u + h) / h } else { R };
            let cap =
                |r: f64| 0.5 * (r * r * fmath::acos(y / r) - y * (r * r - y * y).max(0.0).sqrt());
            0.5 * PI * (s * s - R * R) - 2.0 * (cap(s) - cap(R))
        },
        0.0,
        h,
    )
}

/// A post's volume.
const POST: f64 = 2.0 * PI * R * R * R;

/// The volume with the rims and the left arc chamfered, `d` along the top and `h` on the other
/// faces, from the shape alone: their bevels off the slot, each a plane or a cone (the half turn
/// of the same triangle about the left axis, by Pappus), run on to the post.
fn rims(d: f64, h: f64) -> f64 {
    POST + bar(d, h, 1.0) + 0.5 * PI * R * R * R - PI * (R - d / 3.0) * 0.5 * d * h
}

/// [`rims`], then the foot's cone filled in above what they leave.
fn truth(d: f64, h: f64) -> f64 {
    rims(d, h) + foot(d, h, true)
}

/// The pin's `chamfers_by_sides_turn_over_where_a_rim_runs_into_a_post_foot` (#24756): the
/// right-angle wedges make 1/1 and 1 at 45 degrees the chamfer of 1.
#[test]
fn sides_that_match_an_equal_chamfer_are_that_chamfer() {
    assert!((truth(1.0, 1.0) - EQUAL).abs() < 1e-9 * EQUAL);
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let angle = |along| Chamfer::DistanceAngle {
        distance: mm(1.0),
        angle: FRAC_PI_4,
        along,
    };
    let asks = [
        (
            "equal",
            ask(&body, &at, &MIDDLES, |_| Chamfer::Equal(mm(1.0))),
        ),
        ("distances", ask(&body, &at, &MIDDLES, sides(1.0, 1.0))),
        ("angle", ask(&body, &at, &MIDDLES, angle)),
    ];
    for (name, ask) in asks {
        let out = run(&body, &[ask], &BlendOptions::default()).unwrap();
        judge(name, &out.done.body, EQUAL);
        assert_eq!(out.made.len(), 4, "{name}");
        assert!(out.made.iter().all(|m| m.ask() == 0), "{name}");
    }
}

/// Unequal distances on both sides of equal, and just off it: the closed form, each a distance
/// and an angle too, and one step is the convex edges chamfered first and the foot after.
#[test]
fn unequal_sides_keep_their_first_face_through_the_turns() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let opts = BlendOptions::default();
    for (d, h) in [
        (1.0, 0.5),
        (0.5, 1.0),
        (2.0, 1.0),
        (1.0, 2.0),
        (1.0, 0.999),
        (0.999, 1.0),
    ] {
        let name = format!("{d} / {h}");
        let v = truth(d, h);
        let one = run(&body, &[ask(&body, &at, &MIDDLES, sides(d, h))], &opts).unwrap();
        judge(&name, &one.done.body, v);
        let first = ask(&body, &at, &MIDDLES[..3], sides(d, h));
        let first = run(&body, &[first], &opts).unwrap().done.body;
        // the top is what the foot and the first turn's top keep in common, by its id
        let foot = BlendAsk {
            edges: vec![edge_at(&first, MIDDLES[3])],
            size: Size::Chamfer(sides(d, h)(top(&body, &at))),
            section: Section::Chord,
        };
        let hand = run(&first, &[foot], &opts).unwrap().done.body;
        assert_eq!(
            scx_record::encode(&one.done.body).unwrap(),
            scx_record::encode(&hand).unwrap(),
            "{name}"
        );
        let angle = |along| Chamfer::DistanceAngle {
            distance: mm(d),
            angle: fmath::atan2(h, d),
            along,
        };
        let angled = run(&body, &[ask(&body, &at, &MIDDLES, angle)], &opts).unwrap();
        judge(&format!("{name} by angle"), &angled.done.body, v);
    }
    // the sides are told apart
    assert!((truth(1.0, 0.5) - truth(0.5, 1.0)).abs() > 1e-5 * EQUAL);
}

/// Every order of the edges, one ask or one each, on the part as it is, mirrored and turned.
#[test]
fn the_order_asked_and_the_place_change_nothing() {
    let part = slot_and_post();
    let (d, h) = (1.0, 0.5);
    let v = truth(d, h);
    for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
        let body = rel::moved(&part, &m).unwrap();
        let mut back = MIDDLES;
        back.reverse();
        for (k, middles) in [MIDDLES, back].iter().enumerate() {
            let name = format!("{} {k}", m.name);
            let whole = [ask(&body, &m, middles, sides(d, h))];
            let each = middles.map(|p| ask(&body, &m, &[p], sides(d, h)));
            for asks in [&whole[..], &each[..]] {
                let out = run(&body, asks, &BlendOptions::default()).unwrap();
                judge(&name, &out.done.body, v);
                assert_eq!(out.made.len(), 4, "{name}");
                // the rims' chain names its first ask, and the foot, built second, its own
                for f in &out.made {
                    let foot = f.edge() == edge_at(&body, m.point(MIDDLES[3]));
                    let at = |p| middles.iter().position(|&q| q == p).unwrap();
                    let first = MIDDLES[..3].iter().map(|&p| at(p)).min().unwrap();
                    let own = if foot { at(MIDDLES[3]) } else { first };
                    assert_eq!(f.ask(), if asks.len() == 1 { 0 } else { own }, "{name}");
                }
            }
        }
    }
}

/// Sizes of each edge's own, with the first distance named on the other face for the foot: the
/// post's wall, so the same solid.
#[test]
fn the_first_face_may_be_the_wall() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let (d, h) = (1.0, 0.5);
    let rims = ask(&body, &at, &MIDDLES[..3], sides(d, h));
    let foot = edge_at(&body, MIDDLES[3]);
    let on = top(&body, &at);
    let wall = body.edge(foot).unwrap().fins().map(|f| f.face);
    let wall = wall.into_iter().find(|f| *f != on).unwrap();
    let foot = BlendAsk {
        edges: vec![foot],
        size: Size::Chamfer(sides(h, d)(wall)),
        section: Section::Chord,
    };
    let out = run(&body, &[rims, foot], &BlendOptions::default()).unwrap();
    judge("wall", &out.done.body, truth(d, h));
}

/// A first distance on a face that is not the edge's is refused by name, in the second turn too.
#[test]
fn a_first_face_the_foot_does_not_bound_is_refused() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    let rims = ask(&body, &at, &MIDDLES[..3], sides(1.0, 1.0));
    let left = edge_at(&body, MIDDLES[1]);
    let on = top(&body, &at);
    let other = body.edge(left).unwrap().fins().map(|f| f.face);
    let other = other.into_iter().find(|f| *f != on).unwrap();
    let foot = BlendAsk {
        edges: vec![edge_at(&body, MIDDLES[3])],
        size: Size::Chamfer(sides(1.0, 1.0)(other)),
        section: Section::Chord,
    };
    let err = run(&body, &[rims, foot], &BlendOptions::default()).unwrap_err();
    assert!(format!("{err:?}").contains("NotAlong"), "{err:?}");
}

/// What the turns do not take (a round or a setback asked with the chamfers) is refused at the
/// cusp, never built as a Mixed corner: that corner's concave bevel is not cut by the convex
/// one, so its volume was wrong.
#[test]
fn chamfers_asked_with_a_round_or_a_setback_are_refused_at_the_cusp() {
    let (body, at) = (slot_and_post(), Map::IDENTITY);
    for size in [sides(1.0, 1.0)(top(&body, &at)), Chamfer::Equal(mm(1.0))] {
        let chamfers = ask(&body, &at, &MIDDLES, |_| size);
        let round = BlendAsk {
            edges: vec![edge_at(&body, Point3::new(15.0, 0.0, 2.0 * R))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let rim = chamfers.edges[0];
        let setback = BlendOptions {
            setbacks: vec![SetBack {
                edge: rim,
                vertex: None,
                distance: mm(2.0),
            }],
            ..BlendOptions::default()
        };
        for (asks, opts) in [
            (vec![chamfers.clone(), round], BlendOptions::default()),
            (vec![chamfers], setback),
        ] {
            let err = run(&body, &asks, &opts).unwrap_err();
            assert!(matches!(err, InsertError::RailsCross { .. }), "{err:?}");
        }
    }
}

/// The post's wall in one face with its seam down the cusp at `y`.
fn seam_at_cusp(y: f64) -> Brep {
    let (q, c) = (Point2::new, Point2::new(25.0, 0.0));
    slot_with(vec![
        Segment::arc(c, q(25.0, y), q(25.0, -y), Sense::Forward),
        Segment::arc(c, q(25.0, -y), q(25.0, y), Sense::Forward),
    ])
}

/// `body` less a notch in its post, from `x` outwards between `z = 3` and `z = 9`.
fn notched(body: &Brep, x: f64) -> Brep {
    let q = Point2::new;
    let corners = [q(x, -20.0), q(50.0, -20.0), q(50.0, 20.0), q(x, 20.0)];
    let outline = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
    let block = extrude(outline.collect(), 3.0, 9.0);
    within(|cx| {
        boolean_with(
            body,
            &block,
            BooleanOp::Subtract,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
    })
    .unwrap()
    .body
}

/// A face's own seam: the edge with that face on both its sides.
fn own_seams(body: &Brep) -> Vec<(EdgeId, FaceId)> {
    let seam = |e: scx_brep::Edge<'_>| {
        let f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        (f.len() == 2 && f[0] == f[1]).then(|| (e.id(), f[0]))
    };
    body.edges().filter_map(seam).collect()
}

/// The middle of an edge.
fn middle(body: &Brep, e: EdgeId) -> Point3 {
    match body.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
        EdgeShape::Collapsed => panic!("{e:?} is collapsed"),
    }
}

/// The post's seam comes down to a cusp, a fourth edge there, at either cusp: it is turned away
/// and the chamfers are the ones of the post whose seam is far from them (row `PF915`), all
/// four and the convex ones, on the part as it is, mirrored and turned. The foot alone runs out
/// at the cusp with the seam running on from the wall's tangent edge: the seam is that end's
/// edge of the wall and the chamfer's rail ends on it, as the pin's seam side (row `PF1014`), so
/// it stays where it is, one edge and one vertex fewer than with it turned.
#[test]
fn a_seam_down_a_cusp_is_turned_out_of_the_way() {
    let whole = POST + 50.0 * 2.0 * R * R;
    for y in [R, -R] {
        let part = seam_at_cusp(y);
        for m in [Map::IDENTITY, rel::mirrored(), rel::turned()] {
            let body = rel::moved(&part, &m).unwrap();
            for (d, h) in [(1.0, 1.0), (1.0, 0.5), (0.5, 1.0)] {
                for (middles, counts, v) in [
                    (&MIDDLES[..], (11, 25, 16), truth(d, h)),
                    (&MIDDLES[..3], (10, 22, 14), rims(d, h)),
                    (&MIDDLES[3..], (8, 17, 11), whole + foot(d, h, false)),
                ] {
                    let name = format!("{y} {} {d} / {h}, {}", m.name, middles.len());
                    let asks = [ask(&body, &m, middles, sides(d, h))];
                    let out = run(&body, &asks, &BlendOptions::default()).unwrap();
                    judge_as(&name, &out.done.body, counts, v);
                    assert_eq!(out.made.len(), middles.len(), "{name}");
                }
            }
        }
    }
}

/// The post cut down both cusps, its wall two faces with an edge between them at each: there is
/// no seam to turn, and the chamfers are the same (the input of
/// `bug:turned-over-chamfers-at-a-seam-built-together`). The cut halves the post's top and the
/// ground too, so there are three faces and three edges more than with the seam far away.
#[test]
fn a_wall_in_two_faces_is_chamfered_as_one() {
    let q = Point2::new;
    let c = [q(25.0, -15.0), q(60.0, -15.0), q(60.0, 15.0), q(25.0, 15.0)];
    let outline = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let half = extrude(outline.collect(), -5.0, 25.0);
    let part = seam_at_cusp(R);
    let body = within(|cx| imprint(&part, &half, Imprint::Edges, cx))
        .unwrap()
        .body;
    assert!(own_seams(&body).is_empty());
    for y in [R, -R] {
        let at = Point3::new(25.0, y, R);
        let cusp = body.vertices().find(|v| (v.point() - at).length() < 1e-9);
        assert_eq!(cusp.unwrap().edges().count(), 4);
    }
    let whole = POST + 50.0 * 2.0 * R * R;
    for (d, h) in [(1.0, 1.0), (1.0, 0.5), (0.5, 1.0)] {
        for (middles, counts, v) in [
            (&MIDDLES[..], (14, 28, 16), truth(d, h)),
            (&MIDDLES[..3], (13, 25, 14), rims(d, h)),
            (&MIDDLES[3..], (11, 21, 12), whole + foot(d, h, false)),
        ] {
            let asks = [ask(&body, &Map::IDENTITY, middles, sides(d, h))];
            let out = run(&body, &asks, &BlendOptions::default()).unwrap();
            let name = format!("{d} / {h}, {}", middles.len());
            judge_as(&name, &out.done.body, counts, v);
        }
    }
}

/// The seam stays turned and keeps its ids, and is clear of the blend: with the foot asked it
/// goes to the post's outer side whichever cusp it was at, not to the middle of the foot, which
/// is as far from both cusps. With the foot alone it is not turned: the chamfer ends on it where
/// it is (row `PF1014`), and it keeps its ids.
#[test]
fn the_turned_seam_keeps_its_ids_and_clears_the_band() {
    for y in [R, -R] {
        let body = seam_at_cusp(y);
        let [(seam, wall)] = own_seams(&body)[..] else {
            panic!("one seam")
        };
        assert!((middle(&body, seam).y - y).abs() < 1e-9);
        for (middles, turned) in [(&MIDDLES[..], true), (&MIDDLES[3..], false)] {
            let asks = [ask(&body, &Map::IDENTITY, middles, sides(1.0, 1.0))];
            let out = run(&body, &asks, &BlendOptions::default()).unwrap();
            let after = own_seams(&out.done.body);
            assert_eq!(after, [(seam, wall)], "{y}");
            let at = middle(&out.done.body, seam);
            let to = if turned { (35.0, 0.0) } else { (25.0, y) };
            assert!(
                (at.x - to.0).abs() < 1e-9 && (at.y - to.1).abs() < 1e-9,
                "{at:?}"
            );
            on_their_edges(&out.done.body, wall);
        }
    }
}

/// Every pcurve of `face` is as far from its edge as its use records, and exact to rounding
/// where it records nothing (`PF800`).
fn on_their_edges(body: &Brep, face: FaceId) {
    let face = body.face(face).unwrap();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("{:?}", u.edge().shape())
        };
        let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
            panic!("{:?}", u.geom())
        };
        let recorded = u.bound().map_or(0.0, |b| b.acc.length().mm());
        for i in 0..=64 {
            let t = interval.min() + interval.length() * f64::from(i) / 64.0;
            let gap = (face.surface().point(pc.point(t)) - curve.point(t)).length();
            assert!(gap <= recorded + 1e-12, "{gap} {recorded}");
        }
    }
}

/// A post at both ends, each with its seam down a cusp of its own: both are turned at once.
#[test]
fn every_seam_down_a_cusp_is_turned_at_once() {
    let q = Point2::new;
    let post = |x: f64, y: f64| {
        let c = q(x, 0.0);
        extrude(
            vec![
                Segment::arc(c, q(x, y), q(x, -y), Sense::Forward),
                Segment::arc(c, q(x, -y), q(x, y), Sense::Forward),
            ],
            0.0,
            2.0 * R,
        )
    };
    let corners = [q(-25.0, -R), q(25.0, -R), q(25.0, R), q(-25.0, R)];
    let outline = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
    let slab = extrude(outline.collect(), 0.0, R);
    let middles = [
        MIDDLES[0],
        MIDDLES[2],
        MIDDLES[3],
        Point3::new(-15.0, 0.0, R),
    ];
    let v = 2.0 * POST + bar(1.0, 1.0, 2.0) + 2.0 * foot(1.0, 1.0, true);
    for (left, right) in [(R, R), (R, -R), (-R, R), (-R, -R)] {
        let body = union(&union(&slab, &post(25.0, right)), &post(-25.0, left));
        assert_eq!(own_seams(&body).len(), 2);
        let asks = [ask(&body, &Map::IDENTITY, &middles, sides(1.0, 1.0))];
        let out = run(&body, &asks, &BlendOptions::default())
            .unwrap()
            .done
            .body;
        let name = format!("{left} {right}");
        let counts = (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        );
        judge_as(&name, &out, counts, v);
        for (seam, _) in own_seams(&out) {
            assert!((middle(&out, seam).x.abs() - 35.0).abs() < 1e-9, "{name}");
        }
    }
}

/// A notch in the post leaves the seam a gap beside the cusp, 30 degrees wide with the foot's
/// band in it: the seam goes there, and the chamfers are as without the notch.
#[test]
fn a_seam_goes_to_a_narrow_gap_beside_the_band() {
    // six of the segment of the disc beyond x = 30, half a radius from the axis
    let notch = 6.0 * R * R * (PI / 3.0 - 0.25 * 3f64.sqrt());
    for y in [R, -R] {
        let body = notched(&seam_at_cusp(y), 30.0);
        let asks = [ask(&body, &Map::IDENTITY, &MIDDLES, sides(1.0, 1.0))];
        let out = run(&body, &asks, &BlendOptions::default()).unwrap();
        judge_as(
            &format!("{y}"),
            &out.done.body,
            (14, 31, 20),
            truth(1.0, 1.0) - notch,
        );
    }
}

/// The blend with the seam turned is on what the refused one left of the budget: a budget
/// enough for either alone is not enough for both, and that is said, not the refusal.
#[test]
fn both_blends_are_on_one_budget() {
    let body = seam_at_cusp(-R);
    let asks = [ask(&body, &Map::IDENTITY, &MIDDLES[..3], sides(1.0, 1.0))];
    let on = |limit: u64, stop: &Stop| {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        // the blend alone: the read after it for cut edges refuses nothing (row PF6853)
        scx_blend::blend_step(&body, &asks, &BlendOptions::default(), &mut cx)
    };
    let work = on(u64::MAX, &Stop::new()).unwrap().done.report.work;
    let far = run(
        &slot_and_post(),
        &[ask(
            &slot_and_post(),
            &Map::IDENTITY,
            &MIDDLES[..3],
            sides(1.0, 1.0),
        )],
        &BlendOptions::default(),
    );
    let alone = far.unwrap().done.report.work;
    assert!(alone < work, "{alone} {work}");
    assert_eq!(on(work, &Stop::new()).unwrap().done.report.work, work);
    for limit in [alone, alone + (work - alone) / 2] {
        let err = on(limit, &Stop::new()).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Exhausted, "{limit}: {err:?}");
    }
    let stop = Stop::new();
    stop.set();
    let err = on(u64::MAX, &stop).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Cancelled, "{err:?}");
}

/// No seam is turned at a vertex where none ends: the end's arc alone, with the post's seam far
/// from every cusp or down one, is capped where it runs on into the rims (row `PF939`), and the
/// post's seams stay where they were. What comes off is its triangle swept half a turn, by
/// Pappus, `d` along the top and `h` down the side.
#[test]
fn an_end_with_no_seam_is_capped_and_no_seam_turned() {
    for (body, expected) in [
        (slot_and_post(), (10, 22, 14)),
        (seam_at_cusp(-R), (10, 21, 13)),
    ] {
        for (d, h) in [(1.0, 1.0), (1.0, 0.5), (0.5, 1.0)] {
            let asks = [ask(&body, &Map::IDENTITY, &MIDDLES[1..2], sides(d, h))];
            let out = run(&body, &asks, &BlendOptions::default()).unwrap();
            let v = mass(&body) - PI * (R - d / 3.0) * 0.5 * d * h;
            judge_as(&format!("{d} / {h}"), &out.done.body, expected, v);
            assert_eq!(own_seams(&body), own_seams(&out.done.body));
        }
    }
}

/// Where a turn is refused its refusal is the answer: the chamfers are not built together
/// instead, which is the wrong solid (`bug:turned-over-chamfers-at-a-seam-built-together`).
/// Here the post's seam comes down to a cusp and has nowhere to go: a notch in the post leaves
/// under 6 degrees beside each cusp, less than the foot's band. The first refusal stands for all
/// four, the convex edges'. The foot alone needs no turn: its chamfer ends on the seam where it
/// is (row `PF1014`), and what it adds is the foot's bevel, the notch being below it.
#[test]
fn a_refused_turn_is_refused() {
    let at = Map::IDENTITY;
    for y in [R, -R] {
        let body = notched(&seam_at_cusp(y), 26.0);
        for size in [sides(1.0, 1.0)(top(&body, &at)), Chamfer::Equal(mm(1.0))] {
            let refused = |middles: &[Point3]| {
                let asks = [ask(&body, &at, middles, |_| size)];
                run(&body, &asks, &BlendOptions::default()).unwrap_err()
            };
            let err = refused(&MIDDLES);
            assert!(
                matches!(
                    err,
                    InsertError::ViaSetback {
                        why: SetbackWhy::Crowded,
                        ..
                    }
                ),
                "{err:?}"
            );
            let asks = [ask(&body, &at, &MIDDLES[3..], |_| size)];
            let out = run(&body, &asks, &BlendOptions::default()).unwrap();
            within(|cx| scx_check::contract(&out.done.body, cx, Contacts::Refused).unwrap());
            assert_eq!(own_seams(&body), own_seams(&out.done.body), "{y}");
            let (got, v) = (mass(&out.done.body), mass(&body) + foot(1.0, 1.0, false));
            assert!((got - v).abs() < 1e-9 * v, "{y}: {got}, {v}");
        }
    }
}
