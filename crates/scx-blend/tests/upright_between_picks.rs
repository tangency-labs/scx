// Written for solidcorex. Apache-2.0.
//! Two picked edges of a plate's foot and the chamfer of the upright between them (row `PF13019`, Brett D166 and
//! D209): each pick ends where the chamfer cuts it, and that end is one like any other on the part with the
//! upright cut. It stops square where the short edge between the two goes on within 10 degrees, and on the
//! chamfer where it turns away more; asked to run on it goes straight on; and one request gives what two do.
//!
//! The volumes are summed here on their own: the plate is a convex outline of one height, so what a pick takes at
//! the height `t` over the foot is the strip of the outline as wide as the section is there, cut square at the end
//! or not, and two strips count once where they overlap.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EndAt, EndStyle, InsertError, Size, SurfaceExtension,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const HIGH: f64 = 30.0;

type P2 = [f64; 2];

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A plate: its outline, its foot's first corner at the origin, the upright picked at the second.
#[derive(Clone)]
struct Plate {
    ring: Vec<P2>,
    /// The last side is the arc of 6.5 about (-2.5, 6), the long way round, and not a line.
    nose: bool,
}

/// A foot 20 long, a turn of `bend` degrees and a second side of 10, the rest square.
fn bent(bend: f64) -> Plate {
    let (s, c) = (fmath::sin(bend.to_radians()), fmath::cos(bend.to_radians()));
    let far = [20.0 + 10.0 * c, 10.0 * s];
    Plate {
        ring: vec![[0.0, 0.0], [20.0, 0.0], far, [far[0], 40.0], [0.0, 40.0]],
        nose: false,
    }
}

/// The plate at a round nose, its second side rising by `rise` over 2.
fn nosed(rise: f64) -> Plate {
    Plate {
        ring: vec![
            [0.0, 0.0],
            [3.0, 0.0],
            [5.0, rise],
            [5.0, 12.0],
            [0.0, 12.0],
        ],
        nose: true,
    }
}

impl Plate {
    /// The mirror image, the same corners in the other order.
    fn mirrored(&self) -> Self {
        assert!(!self.nose);
        let across = |p: &P2| [-p[0], p[1]];
        let mut ring: Vec<P2> = self.ring.iter().rev().map(across).collect();
        // the far end of the second side first, as the origin's corner was
        ring.rotate_left(self.ring.len() - 3);
        Self { ring, nose: false }
    }

    fn body(&self) -> Brep {
        let at = |p: P2| Point2::new(p[0], p[1]);
        let n = self.ring.len();
        let mut sides: Vec<Segment> = (1..n)
            .map(|k| Segment::line(at(self.ring[k - 1]), at(self.ring[k])))
            .collect();
        let (last, first) = (at(self.ring[n - 1]), at(self.ring[0]));
        sides.push(if self.nose {
            Segment::arc(Point2::new(-2.5, 6.0), last, first, Sense::Forward)
        } else {
            Segment::line(last, first)
        });
        let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(HIGH));
        let made = under(Proofs::Prove, |cx| {
            extrude(&region, &Frame::WORLD, span, cx)
        });
        made.unwrap().body
    }

    /// The edge of `body` on side `k` of the foot.
    fn foot(&self, body: &Brep, k: usize) -> EdgeId {
        let (a, b) = (self.ring[k], self.ring[k + 1]);
        edge(body, |m| {
            let (d, q) = ([b[0] - a[0], b[1] - a[1]], [m[0] - a[0], m[1] - a[1]]);
            let along = (d[0] * q[0] + d[1] * q[1]) / (d[0] * d[0] + d[1] * d[1]);
            m[2].abs() < 1e-9
                && (d[0] * q[1] - d[1] * q[0]).abs() < 1e-7
                && along > 0.0
                && along < 1.0
        })
    }

    /// The upright at the second corner.
    fn upright(&self, body: &Brep) -> EdgeId {
        let v = self.ring[1];
        edge(body, |m| {
            fmath::hypot(m[0] - v[0], m[1] - v[1]) < 1e-9 && (m[2] - 0.5 * HIGH).abs() < 1e-9
        })
    }
}

/// The line of `body` whose middle `is` takes.
fn edge(body: &Brep, is: impl Fn([f64; 3]) -> bool) -> EdgeId {
    let mid = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } => {
            let m = curve.point(interval.mid());
            is([m.x, m.y, m.z])
        }
        _ => false,
    };
    body.edges().find(mid).unwrap().id()
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn chamfer(d: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

fn ask(edges: Vec<EdgeId>, (size, section): (Size, Section)) -> BlendAsk {
    BlendAsk {
        edges,
        size,
        section,
    }
}

fn styled(ends: EndStyle) -> BlendOptions {
    BlendOptions {
        ends,
        surface_extension: SurfaceExtension::Follow,
        ..BlendOptions::default()
    }
}

/// The two setbacks of the upright's chamfer, on the first side of the foot and on the second.
type Backs = P2;

/// The upright's chamfer on `body`: equal, or by its setback along the first side's wall.
fn cut(plate: &Plate, body: &Brep, backs: Backs) -> (Size, Section) {
    if (backs[0] - backs[1]).abs() < 1e-12 {
        return chamfer(backs[0]);
    }
    let faces =
        |e: EdgeId| -> Vec<FaceId> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let foot = faces(plate.foot(body, 0));
    let along = (faces(plate.upright(body)).into_iter())
        .find(|f| foot.contains(f))
        .unwrap();
    let size = Chamfer::Distances {
        first: mm(backs[0]),
        second: mm(backs[1]),
        along,
    };
    (Size::Chamfer(size), Section::Chord)
}

/// The upright cut and both sides of the foot in one request; `turned` lists all of it the other way round.
fn at_once(
    plate: &Plate,
    (backs, low): (Backs, &(Size, Section)),
    turned: bool,
    opts: &BlendOptions,
    proofs: Proofs,
) -> (Brep, Result<Blended, InsertError>) {
    let body = plate.body();
    let mut asks = vec![
        ask(
            vec![plate.foot(&body, 0), plate.foot(&body, 1)],
            low.clone(),
        ),
        ask(vec![plate.upright(&body)], cut(plate, &body, backs)),
    ];
    if turned {
        asks.reverse();
        asks[1].edges.reverse();
    }
    let made = under(proofs, |cx| blend_with(&body, &asks, opts, cx));
    (body, made)
}

/// The same in two requests, the upright first.
fn in_two(
    plate: &Plate,
    (backs, low): (Backs, &(Size, Section)),
    turned: bool,
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let body = plate.body();
    let first = ask(vec![plate.upright(&body)], cut(plate, &body, backs));
    let cut = under(proofs, |cx| blend_with(&body, &[first], opts, cx)).unwrap();
    let cut = cut.done.body;
    let mut edges = vec![plate.foot(&cut, 0), plate.foot(&cut, 1)];
    if turned {
        edges.reverse();
    }
    under(proofs, |cx| {
        blend_with(&cut, &[ask(edges, low.clone())], opts, cx)
    })
}

fn size_of(body: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(body, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What `made` took from `body`, `made` checked in full.
fn taken(body: &Brep, made: &Blended) -> f64 {
    let list = under(Proofs::Prove, |cx| {
        scx_check::check(&made.done.body, cx, Scope::Full).unwrap()
    });
    assert!(list.list.is_empty(), "{:?}", list.list);
    size_of(body) - size_of(&made.done.body)
}

/// The part of the outline `ring` where `n . p <= c`.
fn clipped(ring: &[P2], n: P2, c: f64) -> Vec<P2> {
    let over = |p: P2| n[0] * p[0] + n[1] * p[1] - c;
    let mut out = Vec::new();
    for (k, &p) in ring.iter().enumerate() {
        let q = ring[(k + 1) % ring.len()];
        let (a, b) = (over(p), over(q));
        if a <= 0.0 {
            out.push(p);
        }
        if a * b < 0.0 {
            let t = a / (a - b);
            out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
        }
    }
    out
}

fn area(ring: &[P2]) -> f64 {
    let n = ring.len();
    let twice = |k: usize| {
        let (p, q) = (ring[k], ring[(k + 1) % n]);
        p[0] * q[1] - q[0] * p[1]
    };
    0.5 * (0..n).map(twice).sum::<f64>()
}

fn way(a: P2, b: P2) -> P2 {
    let long = fmath::hypot(b[0] - a[0], b[1] - a[1]);
    [(b[0] - a[0]) / long, (b[1] - a[1]) / long]
}

/// What the upright's chamfer and the two sides' blends of size `r` take, the sides' new ends `square` or not;
/// a nose is the disc the first side ends on, so none of the plate's own.
fn sum(plate: &Plate, backs: Backs, low: &(Size, Section), square: [bool; 2]) -> f64 {
    let (r, chord) = match &low.0 {
        Size::Radius(r) => (r.mm(), false),
        size => (size.scale().mm(), true),
    };
    let mut ring = plate.ring.clone();
    if plate.nose {
        let (from, to) = (fmath::atan2(6.0, 2.5), fmath::atan2(-6.0, 2.5));
        let n = 20_000;
        ring.extend((1..n).map(|k| {
            let a = from + (to - from) * f64::from(k) / f64::from(n);
            [-2.5 + 6.5 * fmath::cos(a), 6.0 + 6.5 * fmath::sin(a)]
        }));
    }
    let v = plate.ring[1];
    let d = [way(plate.ring[0], v), way(v, plate.ring[2])];
    let ends = [
        [v[0] - backs[0] * d[0][0], v[1] - backs[0] * d[0][1]],
        [v[0] + backs[1] * d[1][0], v[1] + backs[1] * d[1][1]],
    ];
    let short = way(ends[0], ends[1]);
    let dot = |a: P2, b: P2| a[0] * b[0] + a[1] * b[1];
    let left = |a: P2| [-a[1], a[0]];
    let out = [short[1], -short[0]];
    let whole = area(&ring);
    let ring = clipped(&ring, out, dot(out, ends[0]));
    let strip = |of: &[P2], k: usize, wide: f64| {
        let n = left(d[k]);
        let of = clipped(of, n, dot(n, ends[k]) + wide);
        let on = if k == 0 { d[0] } else { [-d[1][0], -d[1][1]] };
        if square[k] {
            clipped(&of, on, dot(on, ends[k]))
        } else {
            of
        }
    };
    // a round's height is taken by its angle, which leaves no root at its foot
    let n = 4000;
    let slice = |k: i32| {
        let a = (f64::from(k) + 0.5) / f64::from(n);
        let (t, wide, dt) = if chord {
            (r * a, r - r * a, r)
        } else {
            let a = a * std::f64::consts::FRAC_PI_2;
            let dt = r * fmath::sin(a) * std::f64::consts::FRAC_PI_2;
            (r - r * fmath::cos(a), r - r * fmath::sin(a), dt)
        };
        assert!(t < HIGH);
        let one = strip(&ring, 0, wide);
        let both = area(&strip(&one, 1, wide));
        (area(&one) + area(&strip(&ring, 1, wide)) - both) * dt / f64::from(n)
    };
    (whole - area(&ring)) * HIGH + (0..n).map(slice).sum::<f64>()
}

/// The lands `made` says: the upright, the picks, which of them is square, and the length.
fn lands(made: &Blended) -> Vec<(Entity, [EdgeId; 2], [bool; 2], f64)> {
    let one = |w: &scx_brep::op::Warning| match w.kind {
        WarningKind::BlendLeftLand {
            between,
            square,
            length,
        } => Some((w.entity, between, square, length.mm())),
        _ => None,
    };
    made.done.report.warnings.iter().filter_map(one).collect()
}

fn near(got: f64, want: f64, by: f64, what: &str) {
    assert!((got - want).abs() < by, "{what}: {got} against {want}");
}

/// Both ways to ask it, both orders and both proofs take `want`; asked at once a land `long` is said, or none.
fn square_as_summed(
    plate: &Plate,
    backs: Backs,
    low: &(Size, Section),
    square: [bool; 2],
    long: f64,
) {
    let want = sum(plate, backs, low, square);
    let opts = styled(EndStyle::Square);
    let given = plate.body();
    let picks = [0, 1].map(|k| plate.foot(&given, k));
    for proofs in PROOFS {
        for turned in [false, true] {
            let what = format!("{:?} {backs:?} {low:?} {proofs:?} {turned}", plate.ring);
            let (body, made) = at_once(plate, (backs, low), turned, &opts, proofs);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            near(taken(&body, &made), want, 2e-5, &what);
            let said = lands(&made);
            if long > 0.0 {
                let [(entity, between, how, length)] = said[..] else {
                    panic!("{what}: {said:?}")
                };
                assert_eq!(entity, Entity::Edge(plate.upright(&given)), "{what}");
                let mut sorted = between;
                sorted.sort_unstable();
                let mut asked = picks;
                asked.sort_unstable();
                assert_eq!(sorted, asked, "{what}");
                let of = |e: EdgeId| how[usize::from(between[1] == e)];
                assert_eq!(picks.map(of), square, "{what}");
                near(length, long, 1e-6, &what);
            } else {
                assert!(said.is_empty(), "{what}: {said:?}");
            }
            // every face of a blend names its pick and its ask as given
            for m in &made.made {
                let upright = m.edge() == plate.upright(&given);
                assert!(upright || picks.contains(&m.edge()), "{what}");
                assert_eq!(upright, (m.ask() == 1) != turned, "{what}");
            }
            // the ends are those of the part as given: the two outer ones and the upright's top
            for x in &made.ends {
                assert!(given.vertex(x.vertex).is_some(), "{what}");
                assert!(!x.made.is_empty(), "{what}");
            }
            assert_eq!(made.ends.len(), 3, "{what}: {:?}", made.ends);
            let two = in_two(plate, (backs, low), turned, &opts, proofs).unwrap();
            near(taken(&body, &two), want, 2e-5, &format!("two, {what}"));
            assert!(lands(&two).is_empty(), "{what}");
        }
    }
}

/// The length of the short edge an equal chamfer `back` leaves at a turn of `bend` degrees.
fn short(back: f64, bend: f64) -> f64 {
    2.0 * back * fmath::cos((0.5 * bend).to_radians())
}

/// At a turn of 10 degrees, 5 a side, both picks stop square, rounds and chamfers alike.
#[test]
fn both_stop_square_at_a_small_turn() {
    for low in [round(1.0), chamfer(1.0)] {
        for back in [0.5, 2.0] {
            square_as_summed(&bent(10.0), [back; 2], &low, [true; 2], short(back, 10.0));
        }
    }
    // the volume of the ruling, chamfers of 1 over 2
    near(
        sum(&bent(10.0), [2.0; 2], &chamfer(1.0), [true; 2]),
        23.448_278,
        1e-5,
        "10",
    );
}

/// The rule turns at 10 degrees a side, that angle square: just above, the two end on the chamfer and meet.
#[test]
fn ten_degrees_a_side_is_still_square() {
    let low = round(0.8);
    square_as_summed(&bent(20.0), [0.5; 2], &low, [true; 2], short(0.5, 20.0));
    square_as_summed(&bent(20.01), [0.5; 2], &low, [false; 2], 0.0);
}

/// Setbacks of 0.4 and 0.6 at 20 degrees turn the short edge 11.99 degrees from one side and 8.01 from the
/// other: each end by itself, the one square and the other on the chamfer. The mirror image too.
#[test]
fn each_end_is_judged_by_itself() {
    for low in [round(0.8), chamfer(0.8)] {
        for (backs, square) in [([0.4, 0.6], [false, true]), ([0.6, 0.4], [true, false])] {
            let (s, c) = (
                fmath::sin(20.0_f64.to_radians()),
                fmath::cos(20.0_f64.to_radians()),
            );
            let first = fmath::atan2(backs[1] * s, backs[0] + backs[1] * c).to_degrees();
            assert_eq!([first < 10.0, 20.0 - first < 10.0], square, "{first}");
            let plate = bent(20.0);
            let one = sum(&plate, backs, &low, square);
            let other = sum(
                &plate.mirrored(),
                [backs[1], backs[0]],
                &low,
                [square[1], square[0]],
            );
            near(one, other, 1e-9, "mirrored");
            let opts = styled(EndStyle::Square);
            for (plate, backs) in [
                (plate.clone(), backs),
                (plate.mirrored(), [backs[1], backs[0]]),
            ] {
                for turned in [false, true] {
                    let what = format!("{backs:?} {low:?} {turned}");
                    let (body, made) = at_once(&plate, (backs, &low), turned, &opts, Proofs::Prove);
                    near(taken(&body, &made.unwrap()), one, 2e-5, &what);
                    let two = in_two(&plate, (backs, &low), turned, &opts, Proofs::Prove).unwrap();
                    near(taken(&body, &two), one, 2e-5, &what);
                }
            }
        }
    }
}

/// At a box's corner both end on the chamfer and are the corner of a box again; a chamfer wide enough leaves
/// a middle part of the bottom edge between them, which is said.
#[test]
fn a_box_corner_ends_on_the_chamfer() {
    let plate = Plate {
        ring: vec![[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]],
        nose: false,
    };
    let want = sum(&plate, [0.5; 2], &chamfer(1.0), [false; 2]);
    let opts = styled(EndStyle::Square);
    let (body, made) = at_once(
        &plate,
        ([0.5; 2], &chamfer(1.0)),
        false,
        &opts,
        Proofs::Prove,
    );
    let made = made.unwrap();
    near(taken(&body, &made), want, 1e-5, "box");
    assert!(lands(&made).is_empty());
    let (body, made) = at_once(
        &plate,
        ([2.0; 2], &chamfer(0.5)),
        false,
        &opts,
        Proofs::Prove,
    );
    let made = made.unwrap();
    let want = sum(&plate, [2.0; 2], &chamfer(0.5), [false; 2]);
    near(taken(&body, &made), want, 1e-5, "wide");
    let said = lands(&made);
    assert_eq!(said.len(), 1, "{said:?}");
    assert_eq!(said[0].2, [false; 2]);
    near(said[0].3, 2.0_f64.sqrt(), 1e-6, "what stays");
    // just as wide as the two reach, they touch in a point and nothing stays
    let (body, made) = at_once(
        &plate,
        ([2.0; 2], &chamfer(1.0)),
        true,
        &opts,
        Proofs::Prove,
    );
    let made = made.unwrap();
    let want = sum(&plate, [2.0; 2], &chamfer(1.0), [false; 2]);
    near(taken(&body, &made), want, 1e-5, "touching");
    assert!(lands(&made).is_empty());
}

/// Asked to run on, one request gives what two do, and the two picks meet.
#[test]
fn run_on_at_once_is_run_on_in_two() {
    let opts = styled(EndStyle::RunOn);
    for low in [round(1.0), chamfer(1.0)] {
        for back in [0.5, 2.0] {
            let plate = bent(10.0);
            let want = sum(&plate, [back; 2], &low, [false; 2]);
            for turned in [false, true] {
                let what = format!("{back} {low:?} {turned}");
                let (body, made) = at_once(&plate, ([back; 2], &low), turned, &opts, Proofs::Prove);
                let made = made.unwrap();
                near(taken(&body, &made), want, 2e-5, &what);
                assert!(made.done.report.warnings.is_empty(), "{what}");
                let two = in_two(&plate, ([back; 2], &low), turned, &opts, Proofs::Prove).unwrap();
                near(taken(&body, &two), want, 2e-5, &what);
            }
        }
    }
}

/// A single pick at the top of the upright ends there as it does without the two picks at the foot: what all of
/// them take is what the foot's three and the top's two take, the upright counted once.
#[test]
fn a_pick_at_the_top_keeps_its_corner() {
    let plate = bent(10.0);
    let body = plate.body();
    let (from, to) = (plate.ring[0], plate.ring[1]);
    let middle = [0.5 * (from[0] + to[0]), 0.5 * (from[1] + to[1]), HIGH];
    let top = edge(&body, |m| (0..3).all(|i| (m[i] - middle[i]).abs() < 1e-9));
    let upright = plate.upright(&body);
    let foot = vec![plate.foot(&body, 0), plate.foot(&body, 1)];
    let opts = styled(EndStyle::Square);
    let low = chamfer(1.0);
    let took = |mut asks: Vec<BlendAsk>, turned: bool| {
        if turned {
            asks.reverse();
        }
        let made = under(Proofs::Prove, |cx| blend_with(&body, &asks, &opts, cx)).unwrap();
        taken(&body, &made)
    };
    let up = || ask(vec![upright], chamfer(2.0));
    let alone = took(vec![up()], false);
    let above = took(vec![up(), ask(vec![top], low.clone())], false);
    let below = took(vec![up(), ask(foot.clone(), low.clone())], false);
    for turned in [false, true] {
        let mut edges = foot.clone();
        edges.push(top);
        let all = took(vec![up(), ask(edges, low.clone())], turned);
        near(
            all,
            above + below - alone,
            1e-6,
            &format!("{low:?} {turned}"),
        );
    }
}

/// Two chamfers beside a chamfered upright near a round nose (row `PF13377`): 1.873302 where both stop square,
/// 2.157192 where they meet, and not the 2.2841 of the rule before.
#[test]
fn chamfers_beside_a_chamfered_upright_at_a_nose() {
    let plate = nosed(0.4);
    near(
        sum(&plate, [0.5; 2], &chamfer(0.8), [false; 2]),
        2.157_192,
        1e-5,
        "meeting",
    );
    near(
        sum(&plate, [0.5; 2], &chamfer(0.8), [true; 2]),
        1.873_302,
        1e-5,
        "square",
    );
    let turn = fmath::atan(0.2).to_degrees();
    for low in [round(0.8), chamfer(0.8)] {
        square_as_summed(&plate, [0.5; 2], &low, [true; 2], short(0.5, turn));
    }
}

/// What a run-on takes past an end on the nose's curved face starts at that face and not at the plane through the
/// end (row `PF13367`): nothing is left between the two. Also with the upright chamfered.
#[test]
fn a_run_on_past_a_nose_leaves_no_wedge() {
    let plate = nosed(0.4);
    let body = plate.body();
    for extension in [SurfaceExtension::Follow, SurfaceExtension::Tangent] {
        let opts = BlendOptions {
            surface_extension: extension,
            ..styled(EndStyle::RunOn)
        };
        for (low, want) in [(round(0.8), 2.774_173), (chamfer(0.8), 5.065_773)] {
            for proofs in PROOFS {
                let what = format!("{low:?} {proofs:?} {extension:?}");
                let picks = vec![plate.foot(&body, 0), plate.foot(&body, 1)];
                for edges in [picks.clone(), picks.into_iter().rev().collect()] {
                    let asks = [ask(edges, low.clone())];
                    let made = under(proofs, |cx| blend_with(&body, &asks, &opts, cx)).unwrap();
                    near(taken(&body, &made), want, 2e-5, &what);
                }
                // the upright's chamfer goes too, less what the picks took of it
                let two = in_two(&plate, ([0.5; 2], &low), false, &opts, proofs).unwrap();
                let (_, made) = at_once(&plate, ([0.5; 2], &low), false, &opts, proofs);
                let one = taken(&body, &made.unwrap());
                near(one, taken(&body, &two), 1e-6, &what);
                let past = want - sum(&plate, [1e-9; 2], &low, [false; 2]);
                let own = sum(&plate, [0.5; 2], &low, [false; 2]);
                near(one, own + past, 4e-5, &what);
            }
        }
    }
}

/// The rule before D166 is as it was, also at the ends that keep it in a request that asks another style at one
/// end: the two meet.
#[test]
fn the_rule_before_stays() {
    let plate = bent(10.0);
    let before = styled(EndStyle::AsBefore);
    let backs = [2.0; 2];
    let body = plate.body();
    let first = ask(vec![plate.upright(&body)], cut(&plate, &body, backs));
    let upright = under(Proofs::Prove, |cx| blend_with(&body, &[first], &before, cx)).unwrap();
    let upright = upright.done.body;
    let low = vec![plate.foot(&upright, 0), plate.foot(&upright, 1)];
    let vertex = (upright.edge(low[0]).unwrap().ends().into_iter())
        .find(|v| upright.vertex(*v).unwrap().point().x < 1.0)
        .unwrap();
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge: low[0],
            vertex,
            style: EndStyle::Square,
        }],
        ..before.clone()
    };
    let meeting = sum(&plate, backs, &chamfer(1.0), [false; 2]);
    for opts in [&before, &one] {
        let asks = [ask(low.clone(), chamfer(1.0))];
        let made = under(Proofs::Prove, |cx| blend_with(&upright, &asks, opts, cx)).unwrap();
        near(taken(&body, &made), meeting, 2e-5, "before");
    }
    let (body, made) = at_once(
        &plate,
        (backs, &chamfer(1.0)),
        false,
        &before,
        Proofs::Prove,
    );
    let made = made.unwrap();
    near(taken(&body, &made), meeting, 2e-5, "before, at once");
    assert!(lands(&made).is_empty());
}

/// All of it is on the caller's budget: less than it takes is said to be spent, and a stop ends it.
#[test]
fn both_steps_are_on_one_budget() {
    let plate = bent(10.0);
    let body = plate.body();
    let asks = [
        ask(vec![plate.foot(&body, 0), plate.foot(&body, 1)], round(1.0)),
        ask(vec![plate.upright(&body)], chamfer(2.0)),
    ];
    let opts = styled(EndStyle::Square);
    let on = |grant: u64, stopped: bool| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(&body, &asks, &opts, &mut cx);
        (made.map(|m| m.done.report.work), scratch.charged())
    };
    let (work, all) = on(u64::MAX, false);
    let work = work.unwrap();
    assert_eq!(work, all);
    // (a pair of rounds wants more in hand than it comes to spend, also asked alone; never less than this)
    assert_eq!(on(2 * all, false), (Ok(work), all));
    for k in 0..=64 {
        let grant = if k == 64 { work - 1 } else { work * k / 64 };
        let e = on(grant, false).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
    }
    assert_eq!(
        on(u64::MAX, true).0.unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}

/// What one request is charged and takes from `body` on `grant` units: its answer, and what the scratch notes.
fn charged(body: &Brep, asks: &[BlendAsk], grant: u64) -> (Result<Blended, InsertError>, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_budget(grant);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(body, asks, &styled(EndStyle::Square), &mut cx);
    let spent = scratch.charged();
    (made, spent)
}

/// A grant that both blends fit in, but not the joining of them, is spent to its end, and the work is kept.
#[test]
fn a_grant_that_ends_in_the_joining_is_spent() {
    let plate = bent(20.0);
    let body = plate.body();
    let low = |b: &Brep| ask(vec![plate.foot(b, 0), plate.foot(b, 1)], chamfer(1.0));
    let first = [ask(vec![plate.upright(&body)], chamfer(0.5))];
    let (cut, one) = charged(&body, &first, u64::MAX);
    let cut = cut.unwrap().done.body;
    let (then, two) = charged(&cut, &[low(&cut)], u64::MAX);
    then.unwrap();
    let asks = [low(&body), first[0].clone()];
    let (made, all) = charged(&body, &asks, u64::MAX);
    assert_eq!(made.unwrap().done.report.work, all);
    // the joining, and the reading of the corner before both
    assert!(all > one + two + 197, "{all}, {one} and {two}");
    for grant in [all - 1, all - 40, all - 197] {
        let (made, spent) = charged(&body, &asks, grant);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        assert!(spent > grant && spent <= all, "{spent} of {grant}");
    }
}

/// Eight corners apart from each other on one plate: four times as many asked take four times as much, and
/// cost less than four times the work.
#[test]
fn corners_apart_from_each_other_are_built_each_by_itself() {
    const CORNERS: usize = 8;
    // three sides a corner: two picks that turn by 6 degrees, and one between it and the next;
    // one more before the first, so that every pick goes on at its other end
    let mut ring = vec![[0.0, 0.0]];
    for k in 0..=3 * CORNERS {
        let turn = (6.0 * k as f64).to_radians();
        let [x, y] = ring[k];
        ring.push([x + 20.0 * fmath::cos(turn), y + 20.0 * fmath::sin(turn)]);
    }
    let plate = Plate { ring, nose: false };
    let body = plate.body();
    let upright = |k: usize| {
        let v = plate.ring[3 * k + 2];
        edge(&body, |m| {
            fmath::hypot(m[0] - v[0], m[1] - v[1]) < 1e-7 && (m[2] - 0.5 * HIGH).abs() < 1e-9
        })
    };
    let of = |n: usize| {
        let foot = |k: usize| [plate.foot(&body, 3 * k + 1), plate.foot(&body, 3 * k + 2)];
        let asks = [
            ask((0..n).flat_map(foot).collect(), chamfer(1.0)),
            ask((0..n).map(upright).collect(), chamfer(2.0)),
        ];
        let (made, spent) = charged(&body, &asks, u64::MAX);
        let made = made.unwrap();
        assert_eq!(made.done.report.work, spent);
        assert_eq!(lands(&made).len(), n);
        (taken(&body, &made), spent)
    };
    let ((few, cost), (many, costs)) = (of(CORNERS / 4), of(CORNERS));
    near(many, 4.0 * few, 1e-6, "four times the corners");
    assert!(
        costs < 4 * cost,
        "{costs} for {CORNERS}, {cost} for a fourth"
    );
}
