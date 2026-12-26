// Written for solidcorex. Apache-2.0.
//! Every place where two bodies are nearest, and how their gap changes for a small motion (issue
//! 523).
//!
//! The first tests are the issue's table, each row in four frames, with the closed form of every
//! number beside it. Then rates are compared with the differences of two proved gaps on seeded
//! random poses, lists with dense samples of the two boundaries, and small budgets with the promise
//! that they never give a list.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{
    BodyqError, BodyqRefusal, ContactError, GapRate, NearestPlaces, Place, RateBracket, Run,
    SmallMotion, SomePlaces, Spread, closest_to_point, faces_contact, nearest_places, nurbs_twin,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, Face, FaceId, compound};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short, Surface};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, bowl, cone, countersink, cylinder, extrude, sphere, torus,
    torus_seat,
};

/// The bore's radius, the pin's, and half the plate's thickness.
const BORE: f64 = 5.0;
const PIN: f64 = 4.9;
const HALF: f64 = 5.0;

/// The rounding allowed on a gap and on a rate: the numbers are of the size of the frames' origins.
const CLOSE: f64 = 1e-9;

/// The world frame and three turned and moved ones.
fn frames() -> [Frame; 4] {
    let f = |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::from(o), z, x).unwrap();
    [
        Frame::WORLD,
        f([13.0, -7.0, 21.0], Vec3::X, Vec3::Y),
        f(
            [-40.0, 25.0, 8.0],
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        ),
        f(
            [250.0, 130.0, -90.0],
            Vec3::new(-0.3, 0.8, 0.45),
            Vec3::new(0.9, 0.2, 0.1),
        ),
    ]
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The point `x`, `y`, `z` of the frame.
fn at(f: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    f.to_world(Point3::new(x, y, z))
}

/// The direction `x`, `y`, `z` of the frame.
fn way(f: &Frame, x: f64, y: f64, z: f64) -> Vec3 {
    f.dir_to_world(Vec3::new(x, y, z))
}

/// The outline through `corners` drawn up from `f`'s plane by `high`, with a round hole of `hole`
/// at the origin.
fn drawn(f: &Frame, corners: &[[f64; 2]], hole: Option<f64>, high: f64) -> Brep {
    let doc = Document::default();
    let p = |i: usize| {
        let [x, y] = corners[i % corners.len()];
        Point2::new(x, y)
    };
    let outline = (0..corners.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    let holes = hole
        .map(|r| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)])
        .into_iter()
        .collect();
    let region = Region::new(outline, holes, doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(high));
    extrude(&region, f, span, &doc).unwrap().body
}

/// The plate, 40 x 40 x 10, its bore about the frame's `z`.
fn plate(f: &Frame) -> Brep {
    let c = 20.0;
    drawn(
        f,
        &[[-c, -c], [c, -c], [c, c], [-c, c]],
        Some(BORE),
        2.0 * HALF,
    )
}

/// The pin, 20 long, its middle in the plate's: moved by `across` along the frame's `x`, then
/// turned by `turn` radians about its middle in the plane of `x` and the bore's axis.
fn pin(f: &Frame, across: f64, turn: f64) -> Brep {
    let (s, c) = fmath::sin_cos(turn);
    let axis = way(f, s, 0.0, c);
    let base = at(f, across, 0.0, HALF) - axis * 10.0;
    let base = Frame::new(base, axis, way(f, c, 0.0, -s)).unwrap();
    cylinder(&base, mm(PIN), mm(20.0), &Document::default())
        .unwrap()
        .body
}

/// A channel of inner width 4 along the frame's `y`, its walls at `x` 2 and -2, 10 high.
fn channel(f: &Frame) -> Brep {
    let turned = Frame::new(
        at(f, 0.0, 10.0, 0.0),
        way(f, 0.0, -1.0, 0.0),
        way(f, 1.0, 0.0, 0.0),
    );
    let shape = [
        [-4.0, -2.0],
        [4.0, -2.0],
        [4.0, 10.0],
        [2.0, 10.0],
        [2.0, 0.0],
        [-2.0, 0.0],
        [-2.0, 10.0],
        [-4.0, 10.0],
    ];
    drawn(&turned.unwrap(), &shape, None, 20.0)
}

/// The ball of radius 1 in the channel, 5 over its floor, `off` from the middle.
fn ball(f: &Frame, off: f64) -> Brep {
    let o = Frame::new(
        at(f, off, 0.0, 5.0),
        way(f, 0.0, 0.0, 1.0),
        way(f, 1.0, 0.0, 0.0),
    )
    .unwrap();
    sphere(&o, mm(1.0), &Document::default()).unwrap().body
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(Face::id).collect()
}

fn walls(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect()
}

type Answer = Result<NearestPlaces, ContactError<SomePlaces>>;

fn ask(a: &Brep, b: &Brep, within: f64) -> (Answer, u64) {
    let mut budget = Budget::new(200_000);
    let got = nearest_places(
        a,
        &faces(a),
        b,
        &faces(b),
        within,
        &mut budget,
        &Stop::new(),
    );
    (got, budget.used())
}

fn places(a: &Brep, b: &Brep, within: f64) -> NearestPlaces {
    let (got, units) = ask(a, b, within);
    got.unwrap_or_else(|e| panic!("{e} after {units}: {e:?}"))
}

fn holds(b: RateBracket, want: f64) -> bool {
    b.lower() <= want + CLOSE && want - CLOSE <= b.upper() && b.width() <= 1e-6
}

#[track_caller]
fn check_rate(got: GapRate, along: f64, against: f64) {
    assert!(
        holds(got.along, along) && holds(got.against, against),
        "{along} and {against} not in {got:?}"
    );
}

#[track_caller]
fn check_gap(p: &Place, want: f64) {
    assert!(
        p.gap.lower() <= want + CLOSE && want - CLOSE <= p.gap.upper() && p.gap.width() < 1e-8,
        "{want} not in {:?}",
        p.gap
    );
    // the witness is as far apart as the place
    let d = p.witness.a.point.distance(p.witness.b.point);
    assert!((d - want).abs() < CLOSE, "{d} for {want}");
}

/// The same places with the bodies' names swapped, and the same rate where the other body moves the
/// other way.
#[track_caller]
fn check_swapped(a: &Brep, b: &Brep, within: f64, motions: &[SmallMotion]) {
    let (one, two) = (places(a, b, within), places(b, a, within));
    assert_eq!(one.places().len(), two.places().len());
    for p in one.places() {
        let mut on: Vec<[Entity; 2]> = p.on.iter().map(|&[x, y]| [y, x]).collect();
        on.sort_unstable();
        let same = two.places().iter().any(|q| {
            let mut other = q.on.clone();
            other.sort_unstable();
            other == on && (q.gap.upper() - p.gap.upper()).abs() < CLOSE
        });
        assert!(same, "{p:?} has no twin in {:?}", two.places());
    }
    for m in motions {
        let (x, y) = (one.rate(m).unwrap(), two.rate(&m.opposite()).unwrap());
        for (x, y) in [(x.along, y.along), (x.against, y.against)] {
            assert!((x.lower() - y.lower()).abs() < CLOSE && (x.upper() - y.upper()).abs() < CLOSE);
        }
    }
}

/// Row 1: a pin of 9.8 leaning 0.5 degrees about the middle of its hole of 10 is nearest at one
/// point of each rim. The gap is `5 cos t - 5 sin t - 4.9`, and its rate `-5 sin t - 5 cos t` for
/// each radian more.
#[test]
fn a_leaning_pin_is_nearest_at_both_rims() {
    let t = 0.5_f64.to_radians();
    let (s, c) = fmath::sin_cos(t);
    let (gap, rate) = (5.0 * c - 5.0 * s - 4.9, -5.0 * s - 5.0 * c);
    assert!((gap - 0.056_177).abs() < 1e-6 && (rate + 5.043_442).abs() < 1e-6);
    for f in frames() {
        let (a, b) = (plate(&f), pin(&f, 0.0, t));
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 2, "{:?}", got.places());
        for p in got.places() {
            check_gap(p, gap);
            assert_eq!(p.spread, Spread::Pair);
            assert!(
                matches!(p.on[0], [Entity::Edge(_), Entity::Face(_)]),
                "{p:?}"
            );
        }
        let more = SmallMotion::turned(way(&f, 0.0, 1.0, 0.0), at(&f, 0.0, 0.0, HALF));
        check_rate(got.rate(&more).unwrap(), rate, -rate);
        check_swapped(&a, &b, 0.001, &[more]);
    }
}

/// Row 2: the same pin straight and centred is as near all round, so any shift across the axis
/// closes the gap.
#[test]
fn a_centred_pin_is_nearest_all_over_the_wall() {
    for (k_frame, f) in frames().into_iter().enumerate() {
        let (a, b) = (plate(&f), pin(&f, 0.0, 0.0));
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        let p = &got.places()[0];
        check_gap(p, 0.1);
        let wall = [Entity::Face(walls(&a)[0]), Entity::Face(walls(&b)[0])];
        assert_eq!(p.spread, Spread::Area(vec![wall]));
        assert_eq!(p.on[0], wall);
        for k in 0..12 {
            let (s, c) = fmath::sin_cos(f64::from(k) * 0.523);
            let shift = SmallMotion::shifted(way(&f, c, s, 0.0));
            check_tie(got.rate(&shift).unwrap(), k_frame, -1.0, -1.0);
        }
        let along = SmallMotion::shifted(way(&f, 0.0, 0.0, 1.0));
        check_rate(got.rate(&along).unwrap(), 0.0, 0.0);
        check_swapped(&a, &b, 0.001, &[along]);
    }
}

/// Whether the stored numbers of bodies drawn in the frame number `k` of [`frames`] keep a tie:
/// those of the last two lean, and round each point and direction for itself.
const fn is_square(k: usize) -> bool {
    k < LEANS
}

/// The first of [`frames`] that leans.
const LEANS: usize = 2;

/// The rate of a tie: `along` and `against` where the numbers prove it. Where they do not, the
/// bracket starts there and reaches up to the rate of any of the pairs.
#[track_caller]
fn check_tie(got: GapRate, k: usize, along: f64, against: f64) {
    if is_square(k) {
        return check_rate(got, along, against);
    }
    for (r, want) in [(got.along, along), (got.against, against)] {
        assert!(
            (r.lower() - want).abs() < 1e-6 && want - CLOSE <= r.upper(),
            "{want} not the start of {r:?}"
        );
    }
}

/// The rate of pairs as near as each other whose tie no stored numbers prove, whatever the frame:
/// the bracket starts at the rates `wants` of the tie, along and against. Neither end is above
/// `speed`, the most any of the points moves by.
#[track_caller]
fn check_loose(got: GapRate, wants: [f64; 2], speed: f64) {
    for (r, want) in [got.along, got.against].into_iter().zip(wants) {
        assert!(
            (r.lower() - want).abs() < 1e-6 && want - CLOSE <= r.upper(),
            "{want} not the start of {r:?}"
        );
        assert!(
            r.lower() >= -speed - 1e-6 && r.upper() <= speed + 1e-6,
            "{r:?} past {speed}"
        );
    }
}

/// 1307G: a pin or a ball nearer to one side by less than the rounding of the coordinates. The
/// nearest is then that side alone, and moving from it opens the gap: the rate is 1, not the -1 of
/// a tie.
#[test]
fn a_side_nearer_by_less_than_the_rounding_may_be_nearest_alone() {
    let far = Frame::new(Point3::new(0.0, 0.0, 1_048_576.0), Vec3::Z, Vec3::X).unwrap();
    let x = SmallMotion::shifted(Vec3::X);
    for (f, off, listed, by) in [(Frame::WORLD, 1e-13, 2, 1e-6), (far, 1e-8, 2, 1e-5)] {
        for off in [off, -off] {
            for (a, b, listed) in [
                (channel(&f), ball(&f, off), listed),
                (plate(&f), pin(&f, off, 0.0), 1),
            ] {
                for (got, sign) in [(places(&a, &b, 0.01), 1.0), (places(&b, &a, 0.01), -1.0)] {
                    assert_eq!(got.places().len(), listed, "{:?}", got.places());
                    let r = got.rate(&x).unwrap();
                    // the second body moves away from the side it is nearer to, or towards it
                    let want = -off.signum() * sign;
                    for (r, want) in [(r.along, want), (r.against, -want)] {
                        assert!(r.lower() <= want && want <= r.upper(), "{want}: {r:?}");
                        // (far out a direction over the 0.1 between them is read to 1e-6)
                        assert!((r.lower() + 1.0).abs() < by && r.upper() < 1.0 + by);
                    }
                }
            }
        }
        // in the middle, the same bodies tie
        for (a, b) in [(channel(&f), ball(&f, 0.0)), (plate(&f), pin(&f, 0.0, 0.0))] {
            let got = places(&a, &b, 0.01);
            check_rate(got.rate(&x).unwrap(), -1.0, -1.0);
        }
    }
}

/// `b` with the one vertex at `at` moved down by `by`; its edges and faces stay.
fn lowered(b: &Brep, at: Point3, by: f64) -> Brep {
    let v = b.vertices().find(|v| v.point().distance(at) < 1e-9);
    let v = v.unwrap().id();
    let mut draft = b.edit();
    draft.vertex_mut(v).unwrap().point += Vec3::new(0.0, 0.0, -by);
    draft.finish(&Document::default()).unwrap().0
}

/// 1308N: two faces exactly level, and one corner of the upper lower than its face by less than a
/// coincidence. The corner alone is nearest, though it belongs to the face, so where a turn lifts
/// it the gap opens. With no such corner the faces close at one edge or the other.
#[test]
fn a_corner_nearer_than_its_level_face_is_nearest_alone() {
    let doc = Document::default();
    let made = |o: [f64; 3], size: [f64; 3]| {
        let f = Frame::new(Point3::from(o), Vec3::Z, Vec3::X).unwrap();
        block(&f, size.map(mm), &doc).unwrap().body
    };
    let b = made([0.0, 0.0, 7.0], [10.0, 10.0, 4.0]);
    let pin = Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap();
    let pin = cylinder(&pin, mm(2.0), mm(4.0), &doc).unwrap().body;
    let about = Point3::new(5.0, 5.0, 7.0);
    let turn = SmallMotion::turned(Vec3::X, about);
    let tilt = SmallMotion::turned(-Vec3::Y, about);
    // wide, the same plan, and an overhang: there edges of the two cross
    for (o, size) in [
        ([-2.0, -2.0, 0.0], [14.0, 14.0, 4.0]),
        ([0.0, 0.0, 0.0], [10.0, 10.0, 4.0]),
        ([-2.0, 0.0, 0.0], [14.0, 10.0, 4.0]),
        ([2.0, -2.0, 0.0], [6.0, 14.0, 4.0]),
    ] {
        let a = made(o, size);
        // the corner (0, 10) is over the first three; the circle of the pin closes at (7, 5)
        for (b, m, at, up, over) in [
            (&b, turn, Point3::new(0.0, 10.0, 7.0), 5.0, o[0] < 1.0),
            (&pin, tilt, Point3::new(7.0, 5.0, 7.0), 2.0, true),
        ] {
            let got = places(&a, b, 0.001);
            check_rate(got.rate(&m).unwrap(), -up, -up);
            for by in [1e-7, 1e-10, 1e-13] {
                if !over {
                    continue;
                }
                let b = lowered(b, at, by);
                let swapped = places(&b, &a, 0.001);
                // the first body's turn is the opposite of the second's
                let r = swapped.rate(&m).unwrap();
                let got = places(&a, &b, 0.001).rate(&m).unwrap();
                for (r, want) in [
                    (got.along, up),
                    (got.against, -up),
                    (r.along, -up),
                    (r.against, up),
                ] {
                    assert!(
                        r.lower() <= want + CLOSE && want - CLOSE <= r.upper(),
                        "{by} {o:?}: {want} not in {r:?}"
                    );
                    assert!(r.lower() > -up - 1e-6 && r.upper() < up + 1e-6, "{r:?}");
                }
            }
        }
    }
}

/// The moves of the table: none, and three lengths along each axis.
fn moves() -> Vec<Vec3> {
    let mut all = vec![Vec3::ZERO];
    for k in [10, 20, 30] {
        let far = f64::from(1 << k);
        all.extend([Vec3::X, Vec3::Y, Vec3::Z].map(|a| a * far));
    }
    all
}

/// What a mark is stored nearer by, 0 for not at all.
const TABLE_BY: [f64; 9] = [0.0, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13];

/// Checks the answer for `a` and `b`, nearest `gap` apart, and `m`, both ways and swapped. By `m`
/// a mark nearer by `by` moves away at the rate `up`; at a `by` of 0 the gap closes both ways.
/// `slack` is the rounding at the size of the coordinates.
#[track_caller]
fn check_mark(a: &Brep, b: &Brep, m: &SmallMotion, [gap, up, by, slack]: [f64; 4], case: &str) {
    let holds = |lower: f64, upper: f64, want: f64| lower <= want && want <= upper;
    for (x, y, sign) in [(a, b, 1.0), (b, a, -1.0)] {
        let got = places(x, y, 0.001);
        let g = got.gap();
        assert!(
            holds(g.lower(), g.upper(), gap),
            "{case}: {gap} not in {g:?}"
        );
        assert!(g.width() <= 2.0 * by + slack, "{case}: {g:?}");
        let of = |p: &Place| holds(p.gap.lower(), p.gap.upper(), gap);
        assert!(got.nearest().any(of), "{case}: {:?}", got.places());
        let r = got.rate(m).unwrap();
        let wants = if by == 0.0 {
            [-up, -up]
        } else {
            [up * sign, -up * sign]
        };
        for (r, want) in [(r.along, wants[0]), (r.against, wants[1])] {
            // (the hand's own rates are exact: only the reach of the numbers read is let in)
            assert!(
                holds(r.lower() - 1e-12, r.upper() + 1e-12, want),
                "{case}: {want}, {r:?}"
            );
            assert!(r.lower() >= -up - 1e-6 - slack, "{case}: {r:?}");
            assert!(by > 0.0 || r.upper() <= -up + 1e-6 + slack, "{case}: {r:?}");
        }
    }
}

/// 1309V: the vertex where the rim of a pin closes, stored lower than the rim over a block. It is
/// nearest alone wherever the two stand, however small the step is beside their coordinates; one
/// stored on the rim leaves the tie as narrow as it is.
#[test]
fn a_closing_vertex_stored_nearer_is_nearest_alone_wherever_it_is() {
    let doc = Document::default();
    let mut told = 0;
    for to in moves() {
        let frame = |x: f64, y: f64, z: f64| {
            Frame::new(Point3::new(x, y, z) + to, Vec3::Z, Vec3::X).unwrap()
        };
        let foot = Point3::new(5.0, 5.0, 7.0) + to;
        let pin = cylinder(&frame(5.0, 5.0, 7.0), mm(2.0), mm(4.0), &doc)
            .unwrap()
            .body;
        let tilt = SmallMotion::turned(-Vec3::Y, foot);
        for (o, wide) in [(-2.0, 14.0), (0.0, 10.0)] {
            let size = [mm(wide), mm(wide), mm(4.0)];
            let a = block(&frame(o, o, 0.0), size, &doc).unwrap().body;
            for want in TABLE_BY {
                let rim = Point3::new(7.0, 5.0, 7.0) + to;
                let b = lowered(&pin, rim, want);
                let near = |p: &Point3| p.distance(rim) < 1e-5;
                let low = b
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .find(near)
                    .unwrap();
                // as the numbers have it: a step below their last digit is none
                let by = foot.z - low.z;
                told += usize::from(by > 0.0);
                let slack = 1e-11 * (1.0 + to.length());
                let case = format!("{to:?} {o} {want}");
                check_mark(&a, &b, &tilt, [3.0 - by, 2.0, by, slack], &case);
            }
        }
    }
    // (moved along z the smallest steps are lost)
    assert!(told > 130, "{told}");
}

/// `b` with the seam of its wall through `at` moved by `by` along x; its face and vertices stay.
fn with_seam_moved(b: &Brep, at: Point3, by: f64) -> Option<Brep> {
    let mut draft = b.edit();
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape()
            && curve.as_line().is_some()
            && curve.point(interval.min()).to_vec().x == at.x
        {
            let map = Affine::translation(Vec3::new(by, 0.0, 0.0));
            draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: curve.transformed(&map).unwrap().0,
                interval: *interval,
            };
        }
    }
    draft.finish(&Document::default()).ok().map(|(b, _)| b)
}

/// Checks that the places of `a` and `b` within `within` are `many` both ways, and that one of them
/// is `gap` apart, to what a point 1e-7 off its rim is read to, and lies on the feature of `b` that
/// `is_it` names.
#[track_caller]
fn check_listed(
    [a, b]: [&Brep; 2],
    within: f64,
    many: usize,
    gap: f64,
    is_it: fn(Entity) -> bool,
    case: &str,
) {
    for swap in [false, true] {
        let got = if swap {
            places(b, a, within)
        } else {
            places(a, b, within)
        };
        assert_eq!(
            got.places().len(),
            many,
            "{case} {swap}: {:?}",
            got.places()
        );
        let on = |p: &Place| p.on.iter().any(|&[x, y]| is_it(if swap { x } else { y }));
        let of = |p: &Place| {
            p.gap.lower() <= gap + 1e-12 && gap - 1e-12 <= p.gap.upper() && p.gap.width() < 2.1e-7
        };
        assert!(
            got.places().iter().any(|p| on(p) && of(p)),
            "{case} {swap}: {:?}",
            got.places()
        );
    }
}

/// 1312Q: a closing vertex stored nearer than its rim, on a pin beside another that is nearer
/// still. No way along the boundaries leads from the one pin to the other, so the vertex is a place
/// of its own through the whole reach, though its flat is out of it. The same where the flat leans
/// by less than the vertex stands off it, away from the vertex.
#[test]
fn a_vertex_stored_nearer_on_a_second_pin_is_listed() {
    let doc = Document::default();
    let a = block(&Frame::WORLD, [20.0, 10.0, 4.0].map(mm), &doc)
        .unwrap()
        .body;
    let made = |foot: Point3, lean: f64| {
        let f = Frame::new(foot, Vec3::new(-lean, 0.0, 1.0), Vec3::new(1.0, 0.0, lean));
        cylinder(&f.unwrap(), mm(2.0), mm(4.0), &doc).unwrap().body
    };
    let other = made(Point3::new(15.0, 5.0, 6.99), 0.0);
    let is_vertex = |e| matches!(e, Entity::Vertex(_));
    let is_any = |_| true;
    for lean in [0.0, 1e-8] {
        let pin = made(Point3::new(5.0, 5.0, 7.0), lean);
        let nearer = lowered(&pin, Point3::new(7.0, 5.0, 7.0 + 2.0 * lean), 1e-7);
        let both = |p: &Brep| compound(&[p, &other], &doc).unwrap().0;
        let (plain, stored) = (both(&pin), both(&nearer));
        let vertex = 3.0 + 2.0 * lean - 1e-7;
        // (the rim's lowest point is a place too where the pin leans)
        let more = usize::from(lean > 0.0);
        // the reach ends between the vertex and the rim, and past both
        check_listed([&a, &stored], 0.009_999_95, 2, vertex, is_vertex, "near");
        check_listed([&a, &stored], 0.011, 2 + more, vertex, is_vertex, "far");
        check_listed([&a, &plain], 0.009_999_95, 1, 2.99, is_any, "plain, near");
        check_listed(
            [&a, &plain],
            0.011,
            2,
            3.0 - 2.0 * lean,
            is_any,
            "plain, far",
        );
        // the rate is that of the other pin alone
        let turn = SmallMotion::turned(-Vec3::Y, Point3::new(15.0, 5.0, 6.99));
        for within in [0.009_999_95, 0.011] {
            let got = places(&a, &stored, within);
            assert_eq!(got.nearest().count(), 1);
            check_rate(got.rate(&turn).unwrap(), -2.0, -2.0);
        }
    }
}

/// 1315R: a closing vertex stored nearer than its rim over a ball a hair inside of it, beside a pin
/// over a nearer ball. The flat leads down from the vertex at the start, with a slope of 0.0013, but
/// is level 4e-6 further on, where it has gained 2.7e-9. Lowered by 1e-8 the vertex is nearer than
/// any point of its flat, so it is a place through the whole reach. Lowered by 1e-9 it is not: the
/// way over the flat ends nearer.
#[test]
fn a_vertex_stored_nearer_than_its_flat_leads_to_is_listed() {
    let doc = Document::default();
    let pin = |x: f64| {
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        cylinder(&f, mm(0.1), mm(0.2), &doc).unwrap().body
    };
    let small = |x: f64, z: f64| {
        let f = Frame::new(Point3::new(x, 0.0, z), Vec3::new(1.0, 1.0, 1.0), Vec3::Y).unwrap();
        sphere(&f, mm(0.002), &doc).unwrap().body
    };
    let inside = 4e-6;
    let balls = [small(0.1 - inside, -0.003), small(1.0, -0.0025)];
    let [near, far] = [&balls[0], &balls[1]];
    let below = compound(&[near, far], &doc).unwrap().0;
    let (first, other) = (pin(0.0), pin(1.0));
    let both = |p: &Brep| compound(&[p, &other], &doc).unwrap().0;
    let at = Point3::new(0.1, 0.0, 0.0);
    let stored = both(&lowered(&first, at, 1e-8));
    let gap = fmath::hypot(inside, 0.003 - 1e-8) - 0.002;
    let is_vertex = |e| matches!(e, Entity::Vertex(_));
    let is_any = |_| true;
    // the reach ends between the vertex and the flat, and past both
    let reaches = [0.000_499_996_333_337_185_3, 0.000_51];
    for within in reaches {
        // (the pins are the second body, whose feature is asked for)
        check_listed([&below, &stored], within, 2, gap, is_vertex, "1e-8");
    }
    check_listed([&below, &both(&first)], reaches[0], 1, 0.0005, is_any, "0");
    check_listed([&below, &both(&first)], reaches[1], 2, 0.001, is_any, "0");
    let less = both(&lowered(&first, at, 1e-9));
    for swap in [false, true] {
        let [a, b] = if swap {
            [&less, &below]
        } else {
            [&below, &less]
        };
        let got = places(a, b, reaches[1]);
        assert_eq!(got.places().len(), 2);
        let on = got.places().iter().flat_map(|p| p.on.iter().flatten());
        assert!(!on.copied().any(is_vertex), "{swap}: {:?}", got.places());
    }
}

/// The same with the pins upright and the block leaning by 1e-8 along x, about the line under the
/// middle of the first: its top is 2e-8 lower under the vertex than under the middle, less than the
/// vertex stands off its rim.
#[test]
fn a_vertex_stored_nearer_over_a_leaning_block_is_listed() {
    let doc = Document::default();
    let lean = 1e-8;
    let (up, x) = (Vec3::new(lean, 0.0, 1.0), Vec3::new(1.0, 0.0, -lean));
    let corner = Point3::new(5.0, 0.0, 4.0) - up * 4.0 - x * 5.0;
    let f = Frame::new(corner, up, x).unwrap();
    let a = block(&f, [20.0, 10.0, 4.0].map(mm), &doc).unwrap().body;
    let made = |x: f64, z: f64| {
        let f = Frame::new(Point3::new(x, 5.0, z), Vec3::Z, Vec3::X).unwrap();
        cylinder(&f, mm(2.0), mm(4.0), &doc).unwrap().body
    };
    let (pin, other) = (made(5.0, 7.0), made(15.0, 6.99));
    let nearer = lowered(&pin, Point3::new(7.0, 5.0, 7.0), 1e-7);
    let both = |p: &Brep| compound(&[p, &other], &doc).unwrap().0;
    // the other pin is 2.99 + 8e-8 off, the vertex 3 - 8e-8 and the rim of its pin 3 - 2e-8: the
    // reach ends 1e-8 past the vertex
    let within = 0.009_999_85;
    let vertex = 3.0 + 2.0 * lean - 1e-7;
    let is_vertex = |e| matches!(e, Entity::Vertex(_));
    check_listed([&a, &both(&nearer)], within, 2, vertex, is_vertex, "stored");
    let other_gap = 2.99 + 8.0 * lean;
    check_listed([&a, &both(&pin)], within, 1, other_gap, |_| true, "plain");
}

/// The same of a seam: a pin in the middle of its bore whose seam is stored nearer to the wall,
/// beside a wider pin in a bore of its own.
#[test]
fn a_seam_stored_nearer_on_a_second_pin_is_listed() {
    let doc = Document::default();
    let far = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let a = compound(&[&plate(&Frame::WORLD), &plate(&far)], &doc)
        .unwrap()
        .0;
    let made = |x: f64, r: f64| {
        let f = Frame::new(Point3::new(x, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
        cylinder(&f, mm(r), mm(20.0), &doc).unwrap().body
    };
    let (pin, other) = (made(0.0, PIN), made(100.0, 4.91));
    let nearer = with_seam_moved(&pin, Point3::new(PIN, 0.0, 0.0), 1e-7).unwrap();
    let both = |p: &Brep| compound(&[p, &other], &doc).unwrap().0;
    let is_edge = |e| matches!(e, Entity::Edge(_));
    let gap = BORE - PIN;
    for (within, plain) in [(0.009_999_95, 1), (0.011, 2)] {
        let b = both(&nearer);
        check_listed([&a, &b], within, 2, gap - 1e-7, is_edge, "seam");
        let b = both(&pin);
        let want = if plain == 1 { BORE - 4.91 } else { gap };
        check_listed([&a, &b], within, plain, want, |_| true, "plain");
    }
}

/// The same of the seam of a pin in the middle of its bore: a seam stored nearer to the wall is
/// nearest alone.
#[test]
fn a_seam_stored_nearer_is_nearest_alone_wherever_it_is() {
    let doc = Document::default();
    let mut told = 0;
    for to in moves() {
        let frame = Frame::new(Point3::ORIGIN + to, Vec3::Z, Vec3::X).unwrap();
        let over = Frame::new(Point3::new(0.0, 0.0, -2.0) + to, Vec3::Z, Vec3::X).unwrap();
        let pin = cylinder(&over, mm(2.0), mm(14.0), &doc).unwrap().body;
        let x = SmallMotion::shifted(-Vec3::X);
        for outline in [
            [[-20.0, -20.0], [20.0, -20.0], [20.0, 20.0], [-20.0, 20.0]],
            [[-6.0, -20.0], [9.0, -20.0], [9.0, 7.0], [-6.0, 7.0]],
        ] {
            let a = drawn(&frame, &outline, Some(5.0), 10.0);
            for want in TABLE_BY {
                let line = Point3::new(2.0, 0.0, 0.0) + to;
                let Some(b) = with_seam_moved(&pin, line, want) else {
                    continue;
                };
                let xs = b.edges().filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, .. } => {
                        curve.as_line().map(|l| l.origin().x - line.x)
                    }
                    EdgeShape::Collapsed => None,
                });
                let by = xs.fold(0.0, f64::max);
                told += usize::from(by > 0.0);
                let slack = 1e-11 * (1.0 + to.length());
                let case = format!("{to:?} {outline:?} {want}");
                check_mark(&a, &b, &x, [3.0 - by, 1.0, by, slack], &case);
            }
        }
    }
    assert!(told > 60, "{told}");
}

/// 1309V: a corner of the upper block over an edge of the lower that ends short of it by less than
/// the rounding. Their lines cross there, and the edges do not: it is no proved tie, and the
/// answer holds the rate of the pairs that are there.
#[test]
fn a_crossing_beside_a_trim_is_no_proved_tie() {
    let doc = Document::default();
    let made = |o: [f64; 3], size: [f64; 3]| {
        let f = Frame::new(Point3::from(o), Vec3::Z, Vec3::X).unwrap();
        block(&f, size.map(mm), &doc).unwrap().body
    };
    // the upper overhangs the lower's end at y = 0 by a hair, or meets it: its pairs lie over
    // y from 0 to 10, or a hair less
    let b = made([0.0, 0.0, 7.0], [10.0, 10.0, 4.0]);
    let turn = SmallMotion::turned(Vec3::X, Point3::new(5.0, 5.0, 7.0));
    for short in [0.0, 1e-13, 1e-12, 1e-10, 1e-7] {
        let a = made([2.0, short, 0.0], [6.0, 14.0, 4.0]);
        for (x, y, swapped) in [(&a, &b, false), (&b, &a, true)] {
            let got = places(x, y, 0.001);
            let r = got.rate(&turn).unwrap();
            // the turn closes the gap at the lower's end, and its opposite at the other
            let (near, far) = if swapped {
                (r.against, r.along)
            } else {
                (r.along, r.against)
            };
            for (r, want) in [(near, -5.0 + short), (far, -5.0)] {
                assert!(r.lower() <= want && want <= r.upper(), "{short}: {r:?}");
                assert!(r.lower() > -5.0 - 1e-6, "{short}: {r:?}");
                assert!(short > 0.0 || r.upper() < -5.0 + 1e-6, "{r:?}");
            }
        }
    }
}

/// A block whose edge touches the pin square to its axis, a hair round from the pin's seam. The
/// edge is less than a touch from the seam as well, and has no normal in common with it there: that
/// is no crossing. The rate is that of the wall, or refused where the seam may be the only touch.
/// The same block pressed in is a crossing.
#[test]
fn an_edge_that_touches_beside_a_seam_does_not_cross() {
    let doc = Document::default();
    for f in frames() {
        let pin = cylinder(&f, mm(2.0), mm(20.0), &doc).unwrap().body;
        for turn in [0.0, 1e-6, 1e-5, 1e-4, 5e-4, -5e-4] {
            let (s, c) = fmath::sin_cos(turn);
            let (out, up) = (way(&f, c, s, 0.0), way(&f, 0.0, 0.0, 1.0));
            let run = way(&f, -s, c, 0.0);
            let block_in = |by: f64| {
                let o = at(&f, 0.0, 0.0, 9.0) + out * (2.0 - by) - run * 10.0;
                let f = Frame::new(o, out - up, run).unwrap();
                block(&f, [20.0, 3.0, 3.0].map(mm), &doc).unwrap().body
            };
            let (on, inside) = (block_in(0.0), block_in(1e-3));
            for flip in [false, true] {
                let pair = |b| if flip { (b, &pin) } else { (&pin, b) };
                let (x, y) = pair(&on);
                let got = places(x, y, 0.0);
                assert!(got.gap().lower() <= CLOSE, "{turn}: {:?}", got.gap());
                let away = SmallMotion::shifted(if flip { -out } else { out });
                match got.rate(&away) {
                    Ok(r) => check_rate(r, 1.0, -1.0),
                    Err(e) => assert!(
                        matches!(e, BodyqError::Refused(BodyqRefusal::NoCommonNormal { .. })),
                        "{turn}: {e:?}"
                    ),
                }
                let (x, y) = pair(&inside);
                assert!(matches!(
                    ask(x, y, 0.0).0,
                    Err(ContactError::Query(BodyqError::Refused(
                        BodyqRefusal::Crossing { .. }
                    )))
                ));
            }
        }
    }
}

/// Rows 3 and 4: the pin 0.05 off is nearest along one line of the wall, 10 long.
#[test]
fn a_shifted_pin_is_nearest_along_one_line() {
    for f in frames() {
        let (a, b) = (plate(&f), pin(&f, 0.05, 0.0));
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        let p = &got.places()[0];
        check_gap(p, 0.05);
        let Spread::Run(runs) = &p.spread else {
            panic!("{:?}", p.spread)
        };
        assert_eq!(runs.len(), 1);
        let r = &runs[0];
        let ends = [r.a.point(r.from), r.a.point(r.to)];
        assert!((ends[0].distance(ends[1]) - 10.0).abs() < 1e-8);
        let x = SmallMotion::shifted(way(&f, 1.0, 0.0, 0.0));
        let y = SmallMotion::shifted(way(&f, 0.0, 1.0, 0.0));
        check_rate(got.rate(&x).unwrap(), -1.0, 1.0);
        check_rate(got.rate(&y).unwrap(), 0.0, 0.0);
        check_swapped(&a, &b, 0.001, &[x, y]);
    }
}

/// Row 5: two facing squares of 10, 3 apart, one turned about the line through its middle along an
/// edge.
#[test]
fn facing_squares_close_at_an_edge() {
    let doc = Document::default();
    for (k, f) in frames().into_iter().enumerate() {
        let size = [mm(10.0), mm(10.0), mm(4.0)];
        let a = block(&f, size, &doc).unwrap().body;
        let over = Frame::new(
            at(&f, 0.0, 0.0, 7.0),
            way(&f, 0.0, 0.0, 1.0),
            way(&f, 1.0, 0.0, 0.0),
        );
        let b = block(&over.unwrap(), size, &doc).unwrap().body;
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        check_gap(&got.places()[0], 3.0);
        assert!(matches!(&got.places()[0].spread, Spread::Area(on) if on.len() == 1));
        let turn = SmallMotion::turned(way(&f, 1.0, 0.0, 0.0), at(&f, 5.0, 5.0, 7.0));
        check_tie(got.rate(&turn).unwrap(), k, -5.0, -5.0);
        check_swapped(&a, &b, 0.001, &[turn]);
    }
}

/// Rows 6 to 8: a ball between two walls of one body, in the middle and 0.01 off it.
#[test]
fn a_ball_between_two_walls() {
    for (k, f) in frames().into_iter().enumerate() {
        let a = channel(&f);
        let x = SmallMotion::shifted(way(&f, 1.0, 0.0, 0.0));
        let middle = ball(&f, 0.0);
        let got = places(&a, &middle, 0.001);
        assert_eq!(got.places().len(), 2, "{:?}", got.places());
        for p in got.places() {
            check_gap(p, 1.0);
        }
        check_tie(got.rate(&x).unwrap(), k, -1.0, -1.0);
        check_swapped(&a, &middle, 0.001, &[x]);

        let off = ball(&f, 0.01);
        let near = places(&a, &off, 0.001);
        assert_eq!(near.places().len(), 1, "{:?}", near.places());
        check_gap(&near.places()[0], 0.99);
        check_rate(near.rate(&x).unwrap(), -1.0, 1.0);

        let wide = places(&a, &off, 0.05);
        assert_eq!(wide.places().len(), 2, "{:?}", wide.places());
        check_gap(&wide.places()[0], 0.99);
        check_gap(&wide.places()[1], 1.01);
        assert_eq!(wide.nearest().count(), 1);
        check_rate(wide.rate(&x).unwrap(), -1.0, 1.0);
        check_swapped(&a, &off, 0.05, &[x]);
    }
}

/// Requests with no answer are refused by name.
#[test]
fn bad_requests_are_refused() {
    let f = Frame::WORLD;
    let (a, b) = (plate(&f), pin(&f, 0.0, 0.0));
    let (fa, fb) = (faces(&a), faces(&b));
    let stop = Stop::new();
    let refused = |fa: &[FaceId], fb: &[FaceId], within: f64| {
        let mut budget = Budget::unlimited();
        match nearest_places(&a, fa, &b, fb, within, &mut budget, &stop) {
            Err(ContactError::Query(BodyqError::Refused(r))) => r,
            other => panic!("{other:?}"),
        }
    };
    for within in [f64::NAN, f64::INFINITY, -1.0] {
        assert_eq!(refused(&fa, &fb, within), BodyqRefusal::Tolerance);
    }
    assert_eq!(refused(&[], &fb, 0.0), BodyqRefusal::EmptyBody);
    assert_eq!(refused(&fa, &[], 0.0), BodyqRefusal::EmptyBody);
    let foreign = FaceId::from_raw(4_000);
    let entity = Entity::Face(foreign);
    assert_eq!(
        refused(&[foreign], &fb, 0.0),
        BodyqRefusal::NoEntity { entity }
    );
    assert_eq!(
        refused(&fa, &[foreign], 0.0),
        BodyqRefusal::NoEntity { entity }
    );

    let got = places(&a, &b, 0.0);
    let bad = [f64::NAN, f64::INFINITY];
    for x in bad {
        let v = Vec3::new(x, 0.0, 0.0);
        for m in [
            SmallMotion::shifted(v),
            SmallMotion::turned(v, Point3::ORIGIN),
            SmallMotion::turned(Vec3::X, v.to_point()),
        ] {
            assert_eq!(
                got.rate(&m),
                Err(BodyqError::Refused(BodyqRefusal::NotFinite))
            );
        }
    }
    // numbers too great for the rate are no rate
    let huge = SmallMotion::shifted(Vec3::new(f64::MAX, f64::MAX, f64::MAX));
    assert_eq!(
        got.rate(&huge),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    // no motion, no change
    check_rate(
        got.rate(&SmallMotion::shifted(Vec3::ZERO)).unwrap(),
        0.0,
        0.0,
    );
}

/// Numbers in `0..1` from a seed, the same in every run.
struct Dice(u64);

impl Dice {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    fn way(&mut self) -> Vec3 {
        loop {
            let v = Vec3::new(
                self.within(-1.0, 1.0),
                self.within(-1.0, 1.0),
                self.within(-1.0, 1.0),
            );
            if (0.1..1.0).contains(&v.length()) {
                return v / v.length();
            }
        }
    }

    fn frame(&mut self, o: Point3) -> Frame {
        loop {
            if let Some(f) = Frame::new(o, self.way(), self.way()) {
                return f;
            }
        }
    }
}

/// How many kinds [`some_body`] has.
const KINDS: usize = 11;

/// One of the kinds of body the random tests take, `f` its frame. All sizes are multiples of a
/// half, so that bodies on a grid of halves meet in runs and areas.
fn some_body(kind: usize, f: &Frame) -> Brep {
    let doc = Document::default();
    match kind % KINDS {
        0 => block(f, [mm(3.0), mm(4.0), mm(5.0)], &doc).unwrap().body,
        1 => cylinder(f, mm(1.5), mm(6.0), &doc).unwrap().body,
        2 => sphere(f, mm(2.0), &doc).unwrap().body,
        3 => cone(f, [mm(2.5), mm(1.0)], mm(3.0), &doc).unwrap().body,
        4 => cone(f, [mm(2.0), mm(0.0)], mm(4.0), &doc).unwrap().body,
        5 => torus(f, mm(3.0), mm(1.0), &doc).unwrap().body,
        6 => {
            countersink(f, [mm(1.0), mm(2.5)], mm(3.0), mm(3.5), &doc)
                .unwrap()
                .body
        }
        7 => bowl(f, mm(3.0), mm(3.5), &doc).unwrap().body,
        // a plate with a hole
        8 => drawn(
            f,
            &[[-3.0, -3.0], [3.0, -3.0], [3.0, 3.0], [-3.0, 3.0]],
            Some(2.0),
            2.0,
        ),
        // an angle, concave along one edge
        9 => drawn(
            f,
            &[
                [0.0, 0.0],
                [4.0, 0.0],
                [4.0, 1.0],
                [1.0, 1.0],
                [1.0, 4.0],
                [0.0, 4.0],
            ],
            None,
            3.0,
        ),
        // a block with two edges rounded by 1.5
        _ => {
            let p = Point2::new;
            let outline = vec![
                Segment::line(p(0.0, 0.0), p(2.5, 0.0)),
                Segment::arc(p(2.5, 1.5), p(2.5, 0.0), p(4.0, 1.5), Sense::Forward),
                Segment::line(p(4.0, 1.5), p(4.0, 2.5)),
                Segment::arc(p(2.5, 2.5), p(4.0, 2.5), p(2.5, 4.0), Sense::Forward),
                Segment::line(p(2.5, 4.0), p(0.0, 4.0)),
                Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
            ];
            let region = Region::new(outline, vec![], doc.resolution()).unwrap();
            let span = Span::new(mm(0.0), mm(3.0));
            extrude(&region, f, span, &doc).unwrap().body
        }
    }
}

/// `f` moved by the small motion `m` made `by` times: shifted, and turned by that many radians.
fn moved(f: &Frame, m: &SmallMotion, by: f64) -> Frame {
    let turn = m.turn * by;
    let angle = turn.length();
    let spin = |v: Vec3| {
        if angle == 0.0 {
            return v;
        }
        let k = turn / angle;
        let (s, c) = fmath::sin_cos(angle);
        v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    };
    let o = m.about + spin(f.origin() - m.about) + m.shift * by;
    Frame::from_axes(o, spin(f.x().as_vec()), spin(f.z().as_vec())).unwrap()
}

/// The bracket of the gap `contact` proves, as narrow as it comes.
fn proved_gap(a: &Brep, b: &Brep) -> (f64, f64) {
    let mut budget = Budget::new(50_000);
    let aim = Aim::Width(1e-9);
    let g = faces_contact(a, &faces(a), b, &faces(b), aim, &mut budget, &Stop::new())
        .map(|g| g.gap)
        .or_else(|e| match e {
            ContactError::Short { reached, .. } => Ok(reached.gap),
            e @ ContactError::Query(_) => Err(e),
        })
        .unwrap();
    (g.lower(), g.upper())
}

/// What a comparison of rates with differences came to.
struct Rated {
    /// How much less than its rate the gap may open for the sliding of its place.
    slide: f64,
    read: usize,
    single: usize,
    wrong: Vec<String>,
}

impl Rated {
    /// The rates of the gap of the body `ka` and `kb`, in the frame `f`, against the differences of
    /// two gaps `contact` proves, the second body moved by `H` along `m` and against it.
    ///
    /// A listed pair of points opens by the rate and a term in `H`, and the gap by no more than
    /// that. It may open by less, as the nearest pair slides: by a term in `H` where the distance
    /// grows with the square about the place, and in the cube root of `H` where it grows with the
    /// fourth power.
    fn compare(&mut self, case: &str, [ka, kb]: [usize; 2], f: &Frame, m: &SmallMotion) {
        const H: f64 = 1e-4;
        let (a, b) = (some_body(ka, &Frame::WORLD), some_body(kb, f));
        let Ok(got) = ask(&a, &b, 0.01).0 else {
            return;
        };
        if got.gap().lower() < 0.05 {
            return;
        }
        let rate = got.rate(m).unwrap();
        let here = proved_gap(&a, &b);
        let mut read = true;
        for (by, r) in [(H, rate.along), (-H, rate.against)] {
            let there = proved_gap(&a, &some_body(kb, &moved(f, m, by)));
            let (lo, hi) = ((there.0 - here.1) / H, (there.1 - here.0) / H);
            read &= hi - lo < 1e-3;
            // wide only where the pairs that may be nearest disagree: then the least of them is
            // what a step of `H` reads
            let vague = r.width() > 1e-3 && r.lower() < lo - self.slide;
            if vague || r.lower() > hi + self.slide || r.upper() < lo - 2e-4 {
                self.wrong.push(format!(
                    "{case}: {r:?} against {lo} .. {hi} by {by}, {:?}",
                    got.places()
                ));
            }
        }
        if read {
            self.read += 1;
            self.single += usize::from(got.places().len() == 1);
        }
    }

    fn check(&self, read: usize, single: usize) {
        assert!(
            self.wrong.is_empty(),
            "{}: {}",
            self.wrong.len(),
            self.wrong.join("\n")
        );
        assert!(
            self.read >= read && self.single >= single,
            "{} read, {} of one place",
            self.read,
            self.single
        );
    }
}

/// Of the random cases every fifth is asked, to keep the tests short: with 1 all are, which takes
/// about a minute more. (Prime to the numbers of kinds, so every kind is asked.)
const EVERY: usize = 5;

/// A shift and a turn at once, about a point near both bodies.
fn some_motion(dice: &mut Dice) -> SmallMotion {
    SmallMotion {
        shift: dice.way() * dice.within(0.0, 1.0),
        turn: dice.way() * dice.within(0.0, 0.4),
        about: Point3::ORIGIN + dice.way() * dice.within(0.0, 5.0),
    }
}

/// The same about one axis, where a cone's apex, a rim or a whole face is as near all round.
#[test]
fn rates_about_one_axis_are_differences() {
    rated(9900, 2, &[1, 2, 3, 4, 5, 6, 7], on_the_axis, 2e-2).check(3, 1);
}

/// Every pair of the bodies `kinds`, `turns` times.
fn rated(
    seed: u64,
    turns: usize,
    kinds: &[usize],
    pose: fn(&mut Dice) -> Frame,
    slide: f64,
) -> Rated {
    let mut rated = Rated {
        slide,
        read: 0,
        single: 0,
        wrong: Vec::new(),
    };
    let n = kinds.len();
    for case in (0..turns * n * n).step_by(EVERY) {
        let mut dice = Dice(seed + case as u64);
        let pair = [kinds[case % n], kinds[case / n % n]];
        let f = pose(&mut dice);
        let m = some_motion(&mut dice);
        rated.compare(
            &format!("case {} {pair:?}", seed + case as u64),
            pair,
            &f,
            &m,
        );
    }
    rated
}

/// Rates are the differences of proved gaps: of a block, a pin and a ball in general positions,
/// where one place is listed almost always.
#[test]
fn rates_are_differences_of_proved_gaps() {
    rated(7000, 20, &[0, 1, 2], beside, 2e-3).check(16, 12);
}

/// The same at quarter turns on a grid, where the nearest places are runs, areas and several at
/// once and the rate for a motion is not that against it.
#[test]
fn rates_of_runs_and_areas_are_differences() {
    rated(8000, 20, &[0, 1, 2], on_a_grid, 2e-2).check(8, 2);
}

/// The same for the other kinds of body.
#[test]
fn rates_of_other_shapes_are_differences() {
    rated(9000, 1, &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10], beside, 2e-3).check(8, 2);
}

/// The same for the other kinds of body on the grid.
#[test]
fn rates_of_other_shapes_on_a_grid_are_differences() {
    rated(
        9500,
        1,
        &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
        on_a_grid,
        2e-2,
    )
    .check(8, 2);
}

/// How far the pair `p`, `q` is from the nearest pair of the run.
fn off_run(r: &Run, p: Point3, q: Point3) -> f64 {
    (0..=2000)
        .map(|k| {
            let t = r.from + (r.to - r.from) * f64::from(k) / 2000.0;
            p.distance(r.a.point(t)).max(q.distance(r.b.point(t)))
        })
        .fold(f64::INFINITY, f64::min)
}

/// Whether `p` is on the entity `on` of the body, to `by`.
fn is_on(body: &Brep, on: Entity, p: Point3, by: f64) -> bool {
    let (faces, edges) = match on {
        Entity::Face(f) => (vec![f], vec![]),
        Entity::Edge(e) => (vec![], vec![e]),
        _ => panic!("an area on {on:?}"),
    };
    let mut budget = Budget::unlimited();
    closest_to_point(body, &faces, &edges, p, &mut budget, &Stop::new())
        .unwrap()
        .is_some_and(|n| n.distance.mm() <= by)
}

/// Whether the pair `p`, `q` of the two bodies belongs to the place, to `by`.
fn covers([a, b]: [&Brep; 2], place: &Place, p: Point3, q: Point3, by: f64) -> bool {
    let w = [place.witness.a.point, place.witness.b.point];
    match &place.spread {
        Spread::Pair => w[0].distance(p).max(w[1].distance(q)) <= by,
        Spread::Run(runs) => runs.iter().any(|r| off_run(r, p, q) <= by),
        Spread::Area(on) => {
            (p.distance(q) - place.gap.upper()).abs() <= by
                && on
                    .iter()
                    .any(|&[x, y]| is_on(a, x, p, by) && is_on(b, y, q, by))
        }
    }
}

/// A random pose of the body `kind` near the body `other`, whose frame is the world's.
fn beside(dice: &mut Dice) -> Frame {
    let far = dice.within(4.0, 9.0);
    let o = Point3::ORIGIN + dice.way() * far;
    dice.frame(o)
}

/// What a list of cases came to.
#[derive(Default)]
struct Tally {
    asked: usize,
    crossing: usize,
    short: usize,
    found: usize,
    wrong: Vec<String>,
}

impl Tally {
    /// Walking from random points of the one body to the nearest point of the other and back ends
    /// at a least place. Every one no farther than the gap and `within` is on the list, and none is
    /// nearer than the gap.
    fn walks(&mut self, case: &str, a: &Brep, b: &Brep, within: f64, dice: &mut Dice) {
        let (got, units) = ask(a, b, within);
        let got = match got {
            Ok(g) => g,
            Err(ContactError::Query(BodyqError::Refused(BodyqRefusal::Crossing { .. }))) => {
                self.crossing += 1;
                let (_, upper) = proved_gap(a, b);
                if upper > 1e-5 {
                    self.wrong
                        .push(format!("{case}: {upper} apart and said to cross"));
                }
                return;
            }
            Err(e) => {
                self.short += 1;
                self.wrong.push(format!("{case}: {e} after {units}"));
                return;
            }
        };
        self.asked += 1;
        let list = || -> Vec<_> {
            let of = |p: &Place| (p.gap.upper(), p.spread.clone(), p.on.first().copied());
            got.places().iter().map(of).collect()
        };
        for _ in 0..12 {
            let start = Point3::ORIGIN + dice.way() * 4.0;
            let Some([p, q]) = walk(a, b, start) else {
                continue;
            };
            let d = p.distance(q);
            if d < got.gap().lower() - 1e-9 {
                let gap = got.gap();
                self.wrong.push(format!(
                    "{case}: {d} below {gap:?}: {p:?} {q:?} {:?}",
                    list()
                ));
                break;
            }
            // (at the very end of what is asked for rounding decides)
            let least = got.gap().upper();
            if d <= (least + within - 1e-6).max(least + 1e-9) {
                self.found += 1;
                if !got.places().iter().any(|s| covers([a, b], s, p, q, 1e-2)) {
                    self.wrong
                        .push(format!("{case}: {p:?} {q:?} at {d} is not in {:?}", list()));
                    break;
                }
            }
        }
    }

    fn check(&self, asked: usize, found: usize) {
        let Self { wrong, .. } = self;
        assert!(wrong.is_empty(), "{}: {}", wrong.len(), wrong.join("\n"));
        assert!(
            self.asked >= asked && self.found >= found,
            "{} asked, {} crossing, {} found",
            self.asked,
            self.crossing,
            self.found
        );
    }
}

/// Every pair of kinds `turns` times, the second body in the frame `pose` draws.
fn random_pairs(seed: u64, turns: usize, within: f64, pose: fn(&mut Dice) -> Frame) -> Tally {
    let mut tally = Tally::default();
    for case in (0..turns * KINDS * KINDS).step_by(EVERY) {
        let mut dice = Dice(seed + case as u64);
        let (ka, kb) = (case % KINDS, case / KINDS % KINDS);
        let f = pose(&mut dice);
        let (a, b) = (some_body(ka, &Frame::WORLD), some_body(kb, &f));
        let name = format!("case {} ({ka}, {kb}) {within}", seed + case as u64);
        tally.walks(&name, &a, &b, within, &mut dice);
    }
    tally
}

/// A frame at a quarter turn with its origin on a grid of halves, where faces and edges lie along
/// each other.
fn on_a_grid(dice: &mut Dice) -> Frame {
    let mut half = |n: f64| (dice.within(-n, n) * 2.0).round() / 2.0;
    let o = Point3::new(half(6.0), half(6.0), half(6.0));
    let ways = [Vec3::X, Vec3::Y, Vec3::Z];
    let z = (dice.unit() * 6.0) as usize;
    let x = (z / 2 + 1 + (dice.unit() * 2.0) as usize) % 3;
    let z = if z.is_multiple_of(2) {
        ways[z / 2]
    } else {
        -ways[z / 2]
    };
    Frame::new(o, z, ways[x]).unwrap()
}

/// A frame about the same axis, the same way up or the other, where round faces lie about each
/// other.
fn on_the_axis(dice: &mut Dice) -> Frame {
    let h = (dice.within(-6.0, 6.0) * 2.0).round() / 2.0;
    let z = if dice.unit() < 0.5 { Vec3::Z } else { -Vec3::Z };
    Frame::new(Point3::new(0.0, 0.0, h), z, dice.way()).unwrap()
}

#[test]
fn no_place_a_walk_finds_is_missing() {
    random_pairs(523, 1, 0.0, beside).check(11, 25);
    random_pairs(1523, 1, 0.3, beside).check(11, 25);
}

#[test]
fn no_place_a_walk_finds_far_out_is_missing() {
    random_pairs(2523, 2, 2.0, beside).check(23, 100);
}

#[test]
fn no_nearest_place_is_missing_on_a_grid() {
    random_pairs(3523, 2, 0.0, on_a_grid).check(11, 25);
}

#[test]
fn no_near_place_is_missing_on_a_grid() {
    random_pairs(4523, 2, 0.3, on_a_grid).check(11, 25);
}

#[test]
fn no_far_place_is_missing_on_a_grid() {
    random_pairs(5523, 2, 2.0, on_a_grid).check(11, 50);
}

/// A budget too small ends the search by name with a proved bracket and places that are on the
/// whole list too, never with a list.
#[test]
fn a_small_budget_never_gives_a_list() {
    let f = Frame::WORLD;
    let cases = [
        (plate(&f), pin(&f, 0.0, 0.5_f64.to_radians())),
        (plate(&f), pin(&f, 0.05, 0.0)),
        (channel(&f), ball(&f, 0.01)),
        (
            some_body(5, &f),
            some_body(3, &Dice(5).frame(at(&f, 5.0, 4.0, 3.0))),
        ),
    ];
    for (a, b) in &cases {
        let (whole, units) = ask(a, b, 0.05);
        let whole = whole.unwrap();
        let run = |limit: u64| {
            let mut budget = Budget::new(limit);
            nearest_places(a, &faces(a), b, &faces(b), 0.05, &mut budget, &Stop::new())
        };
        // (the first look at the gap takes an eighth of the budget, and no more than about 2000)
        let enough = run(units + 20_000).unwrap();
        assert_eq!(enough.places().len(), whole.places().len());
        for k in 0..40 {
            let limit = units * k / 40;
            let (reached, why) = match run(limit) {
                Err(ContactError::Short { reached, why }) => (reached, why),
                // (where less for the first look does as well)
                Ok(got) if limit > units / 2 => {
                    assert_eq!(got.places().len(), whole.places().len());
                    continue;
                }
                other => panic!("{limit} units of {units}: {other:?}"),
            };
            assert!(matches!(why, Short::Exhausted { .. }), "{why:?}");
            let gap = reached.gap;
            assert!(
                gap.lower() <= whole.gap().upper() && gap.upper() >= whole.gap().lower(),
                "{gap:?} for {:?}",
                whole.gap()
            );
            for p in &reached.places {
                let [q, r] = [p.witness.a.point, p.witness.b.point];
                assert!(
                    whole.places().iter().any(|w| covers([a, b], w, q, r, 1e-4)),
                    "{p:?}"
                );
            }
        }
        // a stop that is set
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        let got = nearest_places(a, &faces(a), b, &faces(b), 0.05, &mut budget, &stop);
        assert!(
            matches!(
                got,
                Err(ContactError::Short {
                    why: Short::Stopped,
                    ..
                })
            ),
            "{got:?}"
        );
    }
}

/// Where the boundaries touch the common normal stands in for the direction between the two points.
#[test]
fn a_touch_has_the_rate_along_the_common_normal() {
    for (k, f) in frames().into_iter().enumerate() {
        // a ball on a flat
        let floor = block(&f, [mm(10.0), mm(10.0), mm(2.0)], &Document::default());
        let floor = floor.unwrap().body;
        let on = Frame::new(
            at(&f, 5.0, 5.0, 3.0),
            way(&f, 0.0, 0.0, 1.0),
            way(&f, 1.0, 0.0, 0.0),
        );
        let b = sphere(&on.unwrap(), mm(1.0), &Document::default())
            .unwrap()
            .body;
        let got = places(&floor, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        assert!(got.gap().lower() == 0.0 && got.gap().upper() < 1e-9);
        let up = SmallMotion::shifted(way(&f, 0.0, 0.0, 1.0));
        check_rate(got.rate(&up).unwrap(), 1.0, -1.0);
        let aside = SmallMotion::shifted(way(&f, 0.6, 0.8, 0.0));
        check_rate(got.rate(&aside).unwrap(), 0.0, 0.0);

        // a pin against the wall of its hole, along a line
        let (a, b) = (plate(&f), pin(&f, 0.1, 0.0));
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        assert!(matches!(&got.places()[0].spread, Spread::Run(r) if r.len() == 1));
        let x = SmallMotion::shifted(way(&f, 1.0, 0.0, 0.0));
        check_rate(got.rate(&x).unwrap(), -1.0, 1.0);

        // a block on a block
        let over = Frame::new(
            at(&f, 0.0, 0.0, 2.0),
            way(&f, 0.0, 0.0, 1.0),
            way(&f, 1.0, 0.0, 0.0),
        );
        let b = block(
            &over.unwrap(),
            [mm(10.0), mm(10.0), mm(2.0)],
            &Document::default(),
        );
        let got = places(&floor, &b.unwrap().body, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        assert!(matches!(&got.places()[0].spread, Spread::Area(_)));
        let turn = SmallMotion::turned(way(&f, 1.0, 0.0, 0.0), at(&f, 5.0, 5.0, 2.0));
        // the two have one outline, so their edges touch each other all round: where the numbers do
        // not prove that the faces touch as well, an edge on an edge may be the only touch
        if is_square(k) {
            check_rate(got.rate(&up).unwrap(), 1.0, -1.0);
            check_rate(got.rate(&turn).unwrap(), -5.0, -5.0);
        } else {
            for m in [up, turn] {
                assert!(matches!(
                    got.rate(&m),
                    Err(BodyqError::Refused(BodyqRefusal::NoCommonNormal { .. }))
                ));
            }
        }
    }
}

/// The pin that leans until it touches both rims: `5 cos t - 5 sin t = 4.9`, at 1.134753 degrees.
#[test]
fn a_pin_that_leans_until_it_touches() {
    let t = fmath::acos(4.9 / (5.0 * 2.0_f64.sqrt())) - core::f64::consts::FRAC_PI_4;
    assert!(
        (t.to_degrees() - 1.134_753).abs() < 1e-6,
        "{}",
        t.to_degrees()
    );
    let (s, c) = fmath::sin_cos(t);
    for f in frames() {
        let got = places(&plate(&f), &pin(&f, 0.0, t), 0.001);
        assert_eq!(got.places().len(), 2, "{:?}", got.places());
        assert!(got.gap().upper() < 1e-8, "{:?}", got.gap());
        let more = SmallMotion::turned(way(&f, 0.0, 1.0, 0.0), at(&f, 0.0, 0.0, HALF));
        let rate = -5.0 * s - 5.0 * c;
        check_rate(got.rate(&more).unwrap(), rate, -rate);
    }
}

/// Two edges that touch crosswise have no common normal, so no rate, and that is said by name.
/// Boundaries that cross have no nearest place.
#[test]
fn an_edge_on_an_edge_has_no_rate() {
    let doc = Document::default();
    let size = [mm(4.0), mm(4.0), mm(4.0)];
    for f in frames() {
        let a = block(&f, size, &doc).unwrap().body;
        // the second stands on its edge, which rises by 0.3 radians over the first and crosses the
        // first's upper edge
        let (sn, cs) = fmath::sin_cos(0.3);
        let on_edge = |x: f64, y: f64, z: f64| {
            let o = at(&f, x, y - 2.0 * cs, z - 2.0 * sn);
            Frame::new(o, way(&f, -1.0, -sn, cs), way(&f, 1.0, -sn, cs)).unwrap()
        };
        let b = block(&on_edge(2.0, 0.0, 4.0), size, &doc).unwrap().body;
        let got = places(&a, &b, 0.0);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        assert!(got.gap().upper() < 1e-9);
        let [first, second] = got.places()[0].on[0];
        assert!(matches!(
            [first, second],
            [Entity::Edge(_), Entity::Edge(_)]
        ));
        assert_eq!(
            got.rate(&SmallMotion::shifted(way(&f, 0.0, 0.0, 1.0))),
            Err(BodyqError::Refused(BodyqRefusal::NoCommonNormal {
                a: first,
                b: second
            }))
        );
        let deep = block(&on_edge(2.0, 1.0, 3.0), size, &doc).unwrap().body;
        let (got, _) = ask(&a, &deep, 0.0);
        assert!(
            matches!(
                got,
                Err(ContactError::Query(BodyqError::Refused(
                    BodyqRefusal::Crossing { .. }
                )))
            ),
            "{got:?}"
        );
    }
}

/// Only the faces asked about count, their edges and vertices with them.
#[test]
fn a_part_of_the_faces_is_searched_alone() {
    let f = Frame::WORLD;
    let (a, b) = (channel(&f), ball(&f, 0.0));
    let walls: Vec<FaceId> = a
        .faces()
        .filter(|w| {
            let Surface::Plane(p) = w.surface() else {
                return false;
            };
            let bx = w.bounding_box().unwrap();
            p.normal(Point2::new(0.0, 0.0)).as_vec().x.abs() > 0.5 && bx.min().x.abs() < 3.0
        })
        .map(Face::id)
        .collect();
    assert_eq!(walls.len(), 2);
    let run = |list: &[FaceId], within: f64| {
        let mut budget = Budget::new(10_000);
        nearest_places(&a, list, &b, &faces(&b), within, &mut budget, &Stop::new()).unwrap()
    };
    let x = SmallMotion::shifted(Vec3::X);
    // with 3 to reach the floor is one place more, 4 from the ball, and so are the walls' far
    // sides, 3 from it
    assert_eq!(run(&faces(&a), 3.1).places().len(), 5);
    let both = run(&walls, 3.1);
    assert_eq!(both.places().len(), 2);
    check_rate(both.rate(&x).unwrap(), -1.0, -1.0);
    for w in walls {
        let one = run(&[w], 3.1);
        assert_eq!(one.places().len(), 1);
        assert_eq!(
            one.places()[0].on,
            vec![[Entity::Face(w), Entity::Face(faces(&b)[0])]]
        );
        let r = one.rate(&x).unwrap();
        assert!((r.along.lower() + r.against.lower()).abs() < CLOSE);
    }
}

/// Round faces about one middle are nearest all over: a ball in a bowl, a wedge with its edge along
/// the middle of a round channel, a cone in a countersink.
#[test]
fn faces_about_one_middle_are_nearest_all_over() {
    let doc = Document::default();
    for (k, f) in frames().into_iter().enumerate() {
        let shift = |x: f64, y: f64, z: f64| SmallMotion::shifted(way(&f, x, y, z));
        let a = bowl(&f, mm(3.0), mm(4.0), &doc).unwrap().body;
        let b = sphere(&f, mm(2.0), &doc).unwrap().body;
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        check_gap(&got.places()[0], 1.0);
        assert!(matches!(&got.places()[0].spread, Spread::Area(_)));
        // the bowl is the lower half, its rim level with the middle
        check_tie(got.rate(&shift(0.0, 0.0, -1.0)).unwrap(), k, -1.0, 0.0);
        check_tie(got.rate(&shift(0.6, 0.8, 0.0)).unwrap(), k, -1.0, -1.0);
        check_swapped(&a, &b, 0.001, &[shift(0.0, 0.0, -1.0)]);

        // a channel of radius 5 along the frame's -y, its rims 0.5 radians below the middle, and a
        // wedge with its edge along the middle
        let turned = Frame::new(
            at(&f, 0.0, 0.0, 0.0),
            way(&f, 0.0, -1.0, 0.0),
            way(&f, 1.0, 0.0, 0.0),
        )
        .unwrap();
        let p = Point2::new;
        let (low, out) = fmath::sin_cos(0.5);
        let (x, y) = (5.0 * out, -5.0 * low);
        let outline = vec![
            Segment::line(p(-8.0, -8.0), p(8.0, -8.0)),
            Segment::line(p(8.0, -8.0), p(8.0, y)),
            Segment::line(p(8.0, y), p(x, y)),
            Segment::arc(p(0.0, 0.0), p(x, y), p(-x, y), Sense::Reversed),
            Segment::line(p(-x, y), p(-8.0, y)),
            Segment::line(p(-8.0, y), p(-8.0, -8.0)),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let a = extrude(&region, &turned, Span::new(mm(0.0), mm(10.0)), &doc)
            .unwrap()
            .body;
        let b = drawn(&turned, &[[0.0, 0.0], [0.4, 2.0], [-0.4, 2.0]], None, 10.0);
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        check_gap(&got.places()[0], 5.0);
        // the wedge's faces lean in every frame, so its edge is on them but for a rounding
        check_loose(got.rate(&shift(0.0, 0.0, -1.0)).unwrap(), [-1.0, low], 1.0);
        check_loose(got.rate(&shift(1.0, 0.0, 0.0)).unwrap(), [-out, -out], 1.0);
        check_loose(got.rate(&shift(0.0, 1.0, 0.0)).unwrap(), [0.0, 0.0], 1.0);

        // a cone of half slope with its apex 1.5 inside a countersink of the same slope
        let a = countersink(&f, [mm(1.0), mm(2.5)], mm(3.0), mm(3.5), &doc);
        let a = a.unwrap().body;
        let base = Frame::new(
            at(&f, 0.0, 0.0, 5.0),
            way(&f, 0.0, 0.0, -1.0),
            way(&f, 1.0, 0.0, 0.0),
        );
        let b = cone(&base.unwrap(), [mm(2.0), mm(0.0)], mm(4.0), &doc)
            .unwrap()
            .body;
        let got = places(&a, &b, 0.001);
        assert_eq!(got.places().len(), 1, "{:?}", got.places());
        let cos = 2.0 / 5.0_f64.sqrt();
        let sin = 1.0 / 5.0_f64.sqrt();
        check_gap(&got.places()[0], 1.5 * cos);
        // (the seam of a cone is stored to a rounding in every frame, so it may be nearest alone; that
        // of a pin along the axes is not, and its tie is as narrow as ever)
        if is_square(k) {
            let got = places(&plate(&f), &pin(&f, 0.0, 0.0), 0.001);
            check_rate(got.rate(&shift(1.0, 0.0, 0.0)).unwrap(), -1.0, -1.0);
        }
        check_loose(got.rate(&shift(0.0, 0.0, 1.0)).unwrap(), [sin, -sin], 1.0);
        check_loose(got.rate(&shift(1.0, 0.0, 0.0)).unwrap(), [-cos, -cos], 1.0);
        // about the middle of the countersink's upper rim the apex, 2 below, moves farthest along
        // the normal
        let turn = SmallMotion::turned(way(&f, 0.0, 1.0, 0.0), at(&f, 0.0, 0.0, 3.0));
        // (what the rims and the apex are off by is not known without a rounding, so they are no
        // proved tie with the area)
        // (no point of the two walls is farther from the turn's axis than this)
        let speed = fmath::hypot(2.5, 3.0);
        check_loose(got.rate(&turn).unwrap(), [-2.0 * cos, -2.0 * cos], speed);
        check_swapped(&a, &b, 0.001, &[turn]);
    }
}

/// The NURBS image of a body has the places the body has, or the search says that it could not
/// tell.
#[test]
fn a_nurbs_image_has_the_same_places_or_none() {
    let f = Frame::WORLD;
    let mut told = 0;
    for (a, b, within) in [
        (channel(&f), ball(&f, 0.0), 0.001),
        (plate(&f), pin(&f, 0.0, 0.5_f64.to_radians()), 0.001),
        (
            some_body(5, &f),
            some_body(2, &Dice(3).frame(at(&f, 5.0, 4.0, 3.0))),
            0.001,
        ),
        (
            some_body(1, &f),
            some_body(0, &Dice(4).frame(at(&f, 3.0, 4.0, 2.0))),
            0.001,
        ),
    ] {
        let exact = places(&a, &b, within);
        for keep in [faces(&b), Vec::new()] {
            let twin = nurbs_twin(&b, &keep).unwrap().body;
            let image = nurbs_twin(&a, &[]).unwrap().body;
            let (got, units) = ask(&image, &twin, within);
            println!(
                "{units} units: {:?}",
                got.as_ref().map(|g| g.places().len())
            );
            match got {
                Ok(got) => {
                    told += 1;
                    assert!((got.gap().upper() - exact.gap().upper()).abs() < 1e-6);
                    assert_eq!(got.places().len(), exact.places().len());
                }
                Err(ContactError::Short { reached, .. }) => {
                    assert!(reached.gap.lower() <= exact.gap().upper() + 1e-6);
                }
                Err(e) => panic!("{e:?}"),
            }
        }
    }
    assert!(told >= 4, "{told}");
}

/// How many kinds [`some_hollow`] has.
const HOLLOWS: usize = 8;

/// One of the kinds of body with a room for one of [`some_body`].
fn some_hollow(kind: usize) -> Brep {
    let f = Frame::WORLD;
    let doc = Document::default();
    let hole = || {
        let c = 12.0;
        drawn(&f, &[[-c, -c], [c, -c], [c, c], [-c, c]], Some(7.0), 9.0)
    };
    match kind % HOLLOWS {
        0 => hole(),
        1 => {
            countersink(&f, [mm(4.0), mm(8.5)], mm(9.0), mm(10.0), &doc)
                .unwrap()
                .body
        }
        2 => bowl(&f, mm(8.0), mm(10.0), &doc).unwrap().body,
        3 => channel(&Frame::new(at(&f, 0.0, 0.0, -4.0), Vec3::Z, Vec3::X).unwrap()),
        4 => torus(&f, mm(9.0), mm(2.0), &doc).unwrap().body,
        5 => {
            torus_seat(&f, mm(9.0), [mm(6.0), mm(7.0)], &doc)
                .unwrap()
                .body
        }
        // spline images of a round wall, one of them in a hole
        6 => nurbs_twin(&hole(), &[]).unwrap().body,
        _ => nurbs_twin(&some_body(3, &f), &[]).unwrap().body,
    }
}

/// Every kind of body in a room of every kind, at any lean.
fn in_a_room(seed: u64, hollows: core::ops::Range<usize>, within: f64) -> Tally {
    let mut tally = Tally::default();
    for case in (hollows.start * KINDS..hollows.end * KINDS).step_by(EVERY) {
        let (ka, kb) = (case / KINDS, case % KINDS);
        let mut dice = Dice(seed + case as u64);
        let o = Point3::ORIGIN + dice.way() * dice.within(0.0, 4.0);
        let (a, b) = (some_hollow(ka), some_body(kb, &dice.frame(o)));
        let name = format!("case {} ({ka}, {kb}) {within}", dice.0);
        tally.walks(&name, &a, &b, within, &mut dice);
    }
    tally
}

#[test]
fn no_place_in_a_room_is_missing() {
    in_a_room(8523, 0..6, 0.0).check(1, 1);
    in_a_room(8723, 0..6, 1.0).check(1, 1);
    in_a_room(8923, 0..6, 1.0).check(1, 1);
}

/// A cone that lies along the inner wall of a ring's groove, which bends away from it at both ends:
/// nearest inside the groove's tube, where no point of the tube's middle is.
#[test]
fn a_cone_in_a_groove_is_nearest_to_its_inner_wall() {
    let f = Frame::WORLD;
    let doc = Document::default();
    let groove = torus_seat(&f, mm(9.0), [mm(3.0), mm(4.0)], &doc)
        .unwrap()
        .body;
    let base = Frame::new(at(&f, 7.8, -1.0, -1.2), Vec3::Y, Vec3::X).unwrap();
    let roller = cone(&base, [mm(1.05), mm(0.95)], mm(2.0), &doc)
        .unwrap()
        .body;
    for (a, b) in [(&groove, &roller), (&roller, &groove)] {
        let got = places(a, b, 0.01);
        let on = got.places()[0].on[0];
        assert!(matches!(on, [Entity::Face(_), Entity::Face(_)]), "{on:?}");
        let mut tally = Tally::default();
        tally.walks("groove", a, b, 0.01, &mut Dice(1));
        tally.walks("groove", a, b, 3.0, &mut Dice(2));
        tally.check(2, 4);
    }
}

#[test]
fn no_place_beside_a_spline_wall_is_missing() {
    in_a_room(9523, 6..8, 0.0).check(1, 1);
    in_a_room(9723, 6..8, 1.0).check(1, 1);
}

#[test]
fn no_place_about_one_axis_is_missing() {
    random_pairs(6523, 2, 0.0, on_the_axis).check(11, 12);
    random_pairs(7523, 2, 1.0, on_the_axis).check(11, 25);
}

/// The least place a walk from `start` ends at, `None` where it has not settled, or where it rests
/// on a point that is none: walks from beside it lead away.
fn walk(a: &Brep, b: &Brep, start: Point3) -> Option<[Point3; 2]> {
    let [p, q] = settle(a, b, start)?;
    let mut dice = Dice(7);
    let stays = (0..4).all(|_| {
        settle(a, b, p + dice.way() * 0.02).is_some_and(|[r, s]| {
            r.distance(s) > p.distance(q) - 1e-9 && r.distance(p).max(s.distance(q)) < 0.1
        })
    });
    stays.then_some([p, q])
}

/// The pair of points at which steps to the nearest point of the one body and of the other come to
/// rest.
fn settle(a: &Brep, b: &Brep, start: Point3) -> Option<[Point3; 2]> {
    let ends = [a, b].map(|x| {
        let edges: Vec<EdgeId> = x.edges().map(scx_brep::Edge::id).collect();
        (faces(x), edges)
    });
    let nearest = |body: &Brep, (f, e): &(Vec<FaceId>, Vec<EdgeId>), p: Point3| {
        let mut own = Budget::unlimited();
        closest_to_point(body, f, e, p, &mut own, &Stop::new())
            .unwrap()
            .unwrap()
            .point
    };
    let mut p = nearest(a, &ends[0], start);
    let mut last = f64::INFINITY;
    for _ in 0..3000 {
        let q = nearest(b, &ends[1], p);
        let next = nearest(a, &ends[0], q);
        let step = next.distance(p);
        p = next;
        let d = p.distance(q);
        if step < 1e-9 && last - d < 1e-13 {
            return Some([p, q]);
        }
        last = d;
    }
    None
}

/// The edges of a body far from the origin are short against its coordinates. The gap of two blocks
/// 2 apart is as narrow there, and its rate is that of the two faces and of no place farther off.
#[test]
fn a_gap_far_from_the_origin_is_as_narrow() {
    let doc = Document::default();
    for f in frames() {
        for far in [0.0, 5e3, 1e5] {
            let on = |z: f64| {
                let o = at(&f, far, -0.7 * far, 0.3 * far + z);
                Frame::new(o, way(&f, 0.0, 0.0, 1.0), way(&f, 1.0, 0.0, 0.0)).unwrap()
            };
            let a = block(&on(0.0), [mm(3.0), mm(4.0), mm(5.0)], &doc).unwrap();
            // one corner over the first block's inside, so the area has an edge there
            let b = block(&on(7.0), [mm(2.0), mm(1.0), mm(1.0)], &doc).unwrap();
            let got = places(&a.body, &b.body, 4.0);
            let gap = got.gap();
            assert!(gap.width() < 1e-6, "{far}: {gap:?}");
            assert!((gap.upper() - 2.0).abs() < 1e-6, "{far}: {gap:?}");
            let up = SmallMotion::shifted(way(&f, 0.0, 0.0, 1.0));
            let rate = got.rate(&up).unwrap();
            for (r, want) in [(rate.along, 1.0), (rate.against, -1.0)] {
                assert!(
                    (r.lower() - want).abs() < 1e-6 && r.width() < 1e-6,
                    "{far}: {rate:?}"
                );
            }
        }
    }
}

/// A cone in a countersink of its own angle keeps one distance from the wall, 1 across the axis.
/// The rims of the two stand over each other 2 apart, and from there the cone's wall leads nearer:
/// they are no place, though the flat faces the rims bound have none nearer.
#[test]
fn rims_that_slide_nearer_along_the_next_face_are_no_place() {
    let doc = Document::default();
    let f = Frame::WORLD;
    let seat = countersink(&f, [mm(1.0), mm(2.5)], mm(3.0), mm(3.5), &doc)
        .unwrap()
        .body;
    let top = Frame::new(at(&f, 0.0, 0.0, 5.0), -Vec3::Z, Vec3::X).unwrap();
    let plug = cone(&top, [mm(2.5), mm(1.0)], mm(3.0), &doc).unwrap().body;
    for (a, b) in [(&seat, &plug), (&plug, &seat)] {
        let got = places(a, b, 1.5);
        let [one] = got.places() else {
            panic!("{:?}", got.places());
        };
        assert!(matches!(one.spread, Spread::Area(_)), "{one:?}");
        check_gap(one, 2.0 / 5.0_f64.sqrt());
    }
}
