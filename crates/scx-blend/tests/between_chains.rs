// Written for solidcorex. Apache-2.0.
//! The round between sides of several faces that run smoothly into each other: slots, rounded
//! corners, a rib that leaves a boss in a fillet (issue 610).
//!
//! What a filling adds is worked out here from distances alone. Halfway between the two outlines
//! the ball's centre is where both are `r` away, found by halving; its contacts are the nearest
//! points of the two; and the area between the outlines and the two arcs is that of a polygon
//! with many thousand corners on them ([`Two::area`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BetweenAsk, BetweenError, BlendedBetween, Size, blend_between};
use scx_bodyq::{Tangency, nurbs_twin_of, tangent_all_along};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::between_lids::{moved, run};
use crate::between_tapered::frustum;
use crate::sc::b3::{
    block, close, cut, cylinder, extrude_on, full_clean, mm, p3, plane_xy, shells, union, vol,
};

type P = [f64; 2];

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}

fn len(a: P) -> f64 {
    fmath::hypot(a[0], a[1])
}

/// A stretch of an outline.
#[derive(Clone, Copy, Debug)]
enum Part {
    Line([P; 2]),
    /// About `c` of radius `r` from the angle `a`, over `by`.
    Arc {
        c: P,
        r: f64,
        a: f64,
        by: f64,
    },
}

impl Part {
    fn long(&self) -> f64 {
        match *self {
            Self::Line([p, q]) => len(sub(q, p)),
            Self::Arc { r, by, .. } => r * by.abs(),
        }
    }

    /// The point the share `t` on.
    fn at(&self, t: f64) -> P {
        match *self {
            Self::Line([p, q]) => [p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t],
            Self::Arc { c, r, a, by } => {
                let a = a + by * t;
                [c[0] + r * fmath::cos(a), c[1] + r * fmath::sin(a)]
            }
        }
    }

    /// The share its point nearest to `p` lies on.
    fn near(&self, p: P) -> f64 {
        match *self {
            Self::Line([a, b]) => {
                let (d, v) = (sub(b, a), sub(p, a));
                ((d[0] * v[0] + d[1] * v[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0.0, 1.0)
            }
            Self::Arc { c, a, by, .. } => {
                let v = sub(p, c);
                let turn = (fmath::atan2(v[1], v[0]) - a) * by.signum();
                let t = turn.rem_euclid(TAU) / by.abs();
                if t <= 1.0 {
                    t
                } else if len(sub(p, self.at(0.0))) < len(sub(p, self.at(1.0))) {
                    0.0
                } else {
                    1.0
                }
            }
        }
    }
}

/// A closed outline, counter-clockwise, smooth but where a corner has no radius.
#[derive(Clone, Debug)]
struct Outline(Vec<Part>);

impl Outline {
    /// The polygon of `corners`, each rounded by the radius given with it.
    fn new(corners: &[(P, f64)]) -> Self {
        let n = corners.len();
        let unit = |a: P, b: P| {
            let d = sub(b, a);
            [d[0] / len(d), d[1] / len(d)]
        };
        let mut parts = Vec::new();
        let mut from = None;
        let mut first = [0.0; 2];
        for i in 0..=n {
            let ([o, (p, r), q], last) = (
                [
                    corners[(i + n - 1) % n],
                    corners[i % n],
                    corners[(i + 1) % n],
                ],
                i == n,
            );
            let (into, on) = (unit(o.0, p), unit(p, q.0));
            let turn = fmath::atan2(
                into[0] * on[1] - into[1] * on[0],
                into[0] * on[0] + into[1] * on[1],
            );
            let back = r * fmath::tan(turn.abs() / 2.0);
            let start = [p[0] - into[0] * back, p[1] - into[1] * back];
            let end = [p[0] + on[0] * back, p[1] + on[1] * back];
            if let Some(from) = from
                && len(sub(start, from)) > 1e-9
            {
                parts.push(Part::Line([from, start]));
            }
            if last {
                break;
            }
            if i == 0 {
                first = start;
            }
            if r > 0.0 {
                let s = turn.signum();
                parts.push(Part::Arc {
                    c: [start[0] - into[1] * r * s, start[1] + into[0] * r * s],
                    r,
                    a: fmath::atan2(-into[0] * s, into[1] * s),
                    by: turn,
                });
            }
            from = Some(end);
        }
        let _ = first;
        Self(parts)
    }

    /// The hull of the circles of radius `r` about `a` and `b`.
    fn slot(a: P, b: P, r: f64) -> Self {
        let d = sub(b, a);
        let n = [d[1] / len(d) * r, -d[0] / len(d) * r];
        let turn = fmath::atan2(n[1], n[0]);
        let at = |c: P, s: f64| [c[0] + n[0] * s, c[1] + n[1] * s];
        Self(vec![
            Part::Line([at(a, 1.0), at(b, 1.0)]),
            Part::Arc {
                c: b,
                r,
                a: turn,
                by: PI,
            },
            Part::Line([at(b, -1.0), at(a, -1.0)]),
            Part::Arc {
                c: a,
                r,
                a: turn + PI,
                by: PI,
            },
        ])
    }

    fn circle(c: P, r: f64) -> Self {
        Self(vec![Part::Arc {
            c,
            r,
            a: 0.3,
            by: TAU,
        }])
    }

    /// It turned about the origin by `a` and moved by `by`.
    fn moved(&self, a: f64, by: P) -> Self {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let at = |p: P| [p[0] * c - p[1] * s + by[0], p[0] * s + p[1] * c + by[1]];
        Self(
            self.0
                .iter()
                .map(|p| match *p {
                    Part::Line(ends) => Part::Line(ends.map(at)),
                    Part::Arc { c, r, a: from, by } => Part::Arc {
                        c: at(c),
                        r,
                        a: from + a,
                        by,
                    },
                })
                .collect(),
        )
    }

    /// How far `p` is from it, and how far along it the nearest point lies.
    fn near(&self, p: P) -> (f64, f64) {
        let mut best = (f64::INFINITY, 0.0);
        let mut before = 0.0;
        for part in &self.0 {
            let t = part.near(p);
            let far = len(sub(p, part.at(t)));
            if far < best.0 {
                best = (far, before + t * part.long());
            }
            before += part.long();
        }
        best
    }

    fn long(&self) -> f64 {
        self.0.iter().map(Part::long).sum()
    }

    /// The point `s` along it.
    fn at(&self, s: f64) -> P {
        let mut s = s.rem_euclid(self.long());
        for part in &self.0 {
            if s <= part.long() {
                return part.at(s / part.long());
            }
            s -= part.long();
        }
        self.0[0].at(0.0)
    }

    /// Points of it from `a` along it on to `b`, the corners between its parts among them.
    fn walked(&self, a: f64, b: f64) -> Vec<P> {
        let whole = self.long();
        let over = (b - a).rem_euclid(whole);
        let mut at: Vec<f64> = (0..=MANY)
            .map(|i| over * f64::from(i) / f64::from(MANY))
            .collect();
        let mut before = 0.0;
        for part in &self.0 {
            let s = (before - a).rem_euclid(whole);
            if s < over {
                at.push(s);
            }
            before += part.long();
        }
        at.sort_by(f64::total_cmp);
        at.iter().map(|s| self.at(a + s)).collect()
    }

    /// It from `z = lo` up to `hi`.
    fn body(&self, lo: f64, hi: f64) -> Brep {
        let point = |p: P| Point2::new(p[0], p[1]);
        let n = self.0.len();
        let segments = self
            .0
            .iter()
            .enumerate()
            .flat_map(|(i, part)| {
                // each starts on the point the one before ends on
                let (p, q) = (
                    point(part.at(0.0)),
                    point(if n > 1 {
                        self.0[(i + 1) % n].at(0.0)
                    } else {
                        part.at(1.0)
                    }),
                );
                match *part {
                    Part::Line(_) => vec![Segment::line(p, q)],
                    Part::Arc { c, r, a, by } if n == 1 => {
                        let half = point([
                            c[0] + r * fmath::cos(a + by / 2.0),
                            c[1] + r * fmath::sin(a + by / 2.0),
                        ]);
                        vec![
                            Segment::arc(point(c), p, half, Sense::Forward),
                            Segment::arc(point(c), half, p, Sense::Forward),
                        ]
                    }
                    Part::Arc { c, by, .. } => {
                        let sense = if by > 0.0 {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        };
                        vec![Segment::arc(point(c), p, q, sense)]
                    }
                }
            })
            .collect();
        extrude_on(&plane_xy(), segments, Vec::new(), lo, hi)
    }

    /// The upright faces of `b` on it whose middle `takes`. (Where two bodies touch, a union draws
    /// their walls 1e-5 apart there.)
    fn faces(&self, b: &Brep, takes: impl Fn(P) -> bool) -> Vec<FaceId> {
        let on = |f: &scx_brep::Face<'_>| {
            let points: Vec<Point3> = f
                .uses()
                .filter_map(|u| match u.edge().shape() {
                    EdgeShape::Curve { curve, interval } => Some(
                        [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t)),
                    ),
                    EdgeShape::Collapsed => None,
                })
                .flatten()
                .collect();
            let stands = match f.surface() {
                Surface::Cylinder(_) => true,
                Surface::Plane(p) => Vec3::from(p.frame().z()).z.abs() < 1e-9,
                _ => false,
            };
            let upright = stands && points.iter().all(|p| self.near([p.x, p.y]).0 < 2e-5);
            let tall = points.iter().map(|p| p.z).fold(f64::NEG_INFINITY, f64::max)
                - points.iter().map(|p| p.z).fold(f64::INFINITY, f64::min);
            // the middle of a level edge is over the middle of the face
            let middle = f.uses().find_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => {
                    let [a, m, b] =
                        [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
                    ((a.z - b.z).abs() < 1e-9).then_some([m.x, m.y])
                }
                EdgeShape::Collapsed => None,
            });
            upright && tall > 1e-3 && middle.is_some_and(&takes)
        };
        b.faces().filter(on).map(scx_brep::Face::id).collect()
    }
}

/// How many points an outline is read at.
const MANY: u32 = 20_000;

/// Two outlines, the first left of the second, and the gap between them about the x axis.
#[derive(Clone, Debug)]
struct Two {
    sides: [Outline; 2],
    /// How far from the origin a ball is looked for.
    far: f64,
}

/// A ball between them: its centre, and how far along each outline it touches.
struct Rolled {
    centre: P,
    on: [f64; 2],
}

impl Two {
    fn new(a: Outline, b: Outline) -> Self {
        Self {
            sides: [a, b],
            far: 150.0,
        }
    }

    /// The point at height `y` as far from the one as from the other, and how far that is.
    fn halfway(&self, y: f64) -> (P, f64) {
        let [a, b] = &self.sides;
        let (mut lo, mut hi) = (-self.far, self.far);
        for _ in 0..80 {
            let x = 0.5 * (lo + hi);
            if a.near([x, y]).0 < b.near([x, y]).0 {
                lo = x;
            } else {
                hi = x;
            }
        }
        let p = [0.5 * (lo + hi), y];
        (p, a.near(p).0)
    }

    /// The height at which the two are nearest to each other.
    fn narrow(&self) -> f64 {
        let (mut lo, mut hi) = (-30.0, 30.0);
        for _ in 0..9 {
            let step = (hi - lo) / 200.0;
            let at = (0..=200)
                .map(|i| lo + step * f64::from(i))
                .min_by(|a, b| self.halfway(*a).1.total_cmp(&self.halfway(*b).1))
                .unwrap();
            (lo, hi) = (at - 4.0 * step, at + 4.0 * step);
        }
        0.5 * (lo + hi)
    }

    /// The ball of radius `r` nearest to the narrowest place above it (`side` 1) or below (-1).
    fn ball(&self, r: f64, side: f64) -> Rolled {
        let from = self.narrow();
        let steps = 500;
        let step = self.far / f64::from(steps);
        let first = (0..steps)
            .map(|i| f64::from(i) * step)
            .find(|y| self.halfway(from + side * (y + step)).1 >= r)
            .expect("a ball");
        let (mut lo, mut hi) = (first, first + step);
        for _ in 0..80 {
            let y = 0.5 * (lo + hi);
            if self.halfway(from + side * y).1 < r {
                lo = y;
            } else {
                hi = y;
            }
        }
        let (centre, _) = self.halfway(from + side * 0.5 * (lo + hi));
        Rolled {
            centre,
            on: self.sides.each_ref().map(|s| s.near(centre).1),
        }
    }

    /// The area between the two outlines and the balls of radius `front` and `behind`.
    fn area(&self, front: f64, behind: f64) -> f64 {
        let [a, b] = &self.sides;
        let (f, h) = (self.ball(front, 1.0), self.ball(behind, -1.0));
        let arc = |ball: &Rolled, from: P, to: P| {
            let r = len(sub(from, ball.centre));
            let angle = |p: P| {
                let v = sub(p, ball.centre);
                fmath::atan2(v[1], v[0])
            };
            let start = angle(from);
            let mut by = angle(to) - start;
            by -= TAU * (by / TAU).round();
            (0..=MANY)
                .map(|i| {
                    let t = start + by * f64::from(i) / f64::from(MANY);
                    [
                        ball.centre[0] + r * fmath::cos(t),
                        ball.centre[1] + r * fmath::sin(t),
                    ]
                })
                .collect::<Vec<_>>()
        };
        // against the clock: up the second from behind, back over the front, down the first
        let mut round: Vec<P> = arc(&h, a.at(h.on[0]), b.at(h.on[1]));
        round.extend(b.walked(f.on[1], h.on[1]).into_iter().rev());
        round.extend(arc(&f, b.at(f.on[1]), a.at(f.on[0])));
        round.extend(a.walked(h.on[0], f.on[0]).into_iter().rev());
        let next = round.iter().cycle().skip(1);
        let twice: f64 = round
            .iter()
            .zip(next)
            .map(|(p, q)| p[0] * q[1] - p[1] * q[0])
            .sum();
        assert!(twice > 0.0, "{twice}");
        0.5 * twice
    }

    /// Both standing on a plate, up to `tops`.
    fn body(&self, tops: [f64; 2]) -> Brep {
        let [a, b] = &self.sides;
        let plate = block([-90.0, -90.0, -8.0], [90.0, 90.0, 0.0]);
        union(
            &union(&plate, &a.body(-2.0, tops[0])),
            &b.body(-2.0, tops[1]),
        )
    }

    fn faces(&self, b: &Brep) -> [Vec<FaceId>; 2] {
        self.sides.each_ref().map(|s| s.faces(b, |_| true))
    }
}

fn ask(sides: &[Vec<FaceId>; 2], r: f64) -> BetweenAsk {
    BetweenAsk {
        sides: sides.clone(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
        near: None,
    }
}

fn refused(b: &Brep, asks: &[BetweenAsk]) -> BetweenError {
    crate::between_lids::refused(b, asks, "it is refused")
}

/// Builds the rounds and checks the body, that each round runs smoothly into both sides, and the
/// volume added.
fn built(b: &Brep, asks: &[BetweenAsk], added: f64, rel: f64, what: &str) -> BlendedBetween {
    let out = run(b, asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    assert_eq!(shells(out.body()), shells(b), "{what}");
    assert_eq!(out.made.len(), 2, "{what}");
    for m in &out.made {
        let round = out.body().face(m.face()).unwrap();
        let mut smooth = 0;
        for e in round.uses().map(scx_brep::Use::edge) {
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = e.shape()
            else {
                continue;
            };
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let t = tangent_all_along(out.body(), e.id(), 1e-6, budget, &stop).unwrap();
            assert!(matches!(t, Tangency::Tangent { .. }), "{what}: {t:?}");
            smooth += 1;
        }
        assert!(smooth >= 2, "{what}: an edge on each side");
        for (on, side) in m.between().iter().zip(&asks[m.ask()].sides) {
            assert!(side.contains(on), "{what}: {on:?} of {side:?}");
        }
    }
    close(vol(out.body()) - vol(b), added, rel, what);
    out
}

/// Two bosses with a slot's outline side by side, 3 apart, and their walls.
pub(crate) fn slots() -> (Brep, [Vec<FaceId>; 2]) {
    let two = Two::new(
        Outline::slot([-4.0, 6.0], [-4.0, -6.0], 4.0),
        Outline::slot([7.0, -6.0], [7.0, 6.0], 4.0),
    );
    let b = two.body([10.0; 2]);
    let sides = two.faces(&b);
    (b, sides)
}

/// Two slots side by side: their flat sides face each other, and the ball touches the round ends.
/// Between flats `2 h` long and `g` apart, with ends of radius `R`, the ball's centre is
/// `y = sqrt((R + r)^2 - (R + g / 2)^2)` past them.
#[test]
fn two_slots_side_by_side() {
    let (h, g, end) = (6.0, 3.0, 4.0);
    let two = Two::new(
        Outline::slot([-end, h], [-end, -h], end),
        Outline::slot([g + end, -h], [g + end, h], end),
    );
    for r in [1.6, 2.0, 3.5, 8.0, 20.0] {
        // the middle, and past each end a kite less the sectors of both ends and of the ball
        let a = fmath::acos((end + g / 2.0) / (end + r));
        let y = (end + r) * fmath::sin(a);
        let past = (end + g / 2.0) * y - end * end * a - r * r * (PI / 2.0 - a);
        let want = 2.0 * h * g + 2.0 * past;
        let by_distance = two.area(r, r);
        assert!(
            (by_distance - want).abs() < 1e-6 * want,
            "r {r}: {by_distance} for {want}"
        );
        for tops in [[12.0, 12.0], [9.0, 15.0]] {
            let b = two.body(tops);
            let sides = two.faces(&b);
            assert_eq!(sides.each_ref().map(Vec::len), [4, 4]);
            let low = tops[0].min(tops[1]);
            built(&b, &[ask(&sides, r)], want * low, 1e-9, &format!("r {r}"));
        }
    }
}

/// Where the ball touches one face of a side in front and behind, naming the others with it
/// changes nothing.
#[test]
fn more_faces_than_the_ball_touches() {
    let two = Two::new(
        Outline::slot([-5.0, 14.0], [-5.0, -14.0], 5.0),
        Outline::circle([6.0, 1.0], 4.0),
    );
    let b = two.body([12.0, 12.0]);
    let [slot, boss] = two.faces(&b);
    let flat = two.sides[0].faces(&b, |p| p[0].abs() < 1e-9);
    assert_eq!((slot.len(), flat.len()), (4, 1));
    let alone = run(&b, &[ask(&[flat, boss.clone()], 3.0)]).unwrap();
    let want = two.area(3.0, 3.0) * 12.0;
    let out = built(&b, &[ask(&[slot, boss], 3.0)], want, 1e-6, "the slot");
    close(
        vol(out.body()),
        vol(alone.body()),
        1e-12,
        "one face or four",
    );
}

/// Rounded boxes that face each other corner to flat, corner to corner and askew, over sizes at
/// which the ball touches the corners' rounds, the flats beside them, or one of each.
#[test]
fn rounded_corners() {
    let square = |r: f64| {
        Outline::new(&[
            ([-8.0, -8.0], r),
            ([8.0, -8.0], r),
            ([8.0, 8.0], r),
            ([-8.0, 8.0], r),
        ])
    };
    for (turns, apart, sizes) in [
        ([PI / 4.0, 0.0], 21.5, [2.0, 6.0, 30.0]),
        ([PI / 4.0, PI / 4.0], 23.0, [2.5, 9.0, 25.0]),
        ([0.35, -0.2], 21.5, [2.0, 5.0, 18.0]),
        ([0.0, 0.1], 19.0, [1.5, 3.0, 12.0]),
    ] {
        let two = Two::new(
            square(2.0).moved(turns[0], [0.0, 0.0]),
            square(3.0).moved(turns[1], [apart, 0.7]),
        );
        let b = two.body([14.0, 11.0]);
        let sides = two.faces(&b);
        assert_eq!(sides.each_ref().map(Vec::len), [8, 8]);
        for r in sizes {
            let want = two.area(r, r) * 11.0;
            built(&b, &[ask(&sides, r)], want, 1e-6, &format!("{turns:?} {r}"));
        }
    }
}

/// A rib that leaves a boss in fillets, beside another boss: the ball touches the fillet or the
/// rib past it, and where it is wider than the fillet it passes it by.
#[test]
fn a_fillet_in_a_side() {
    // a T lying on its side: its stem reaches toward the boss
    let drawn = |fillet: f64| {
        Outline::new(&[
            ([-12.0, -20.0], 0.0),
            ([0.0, -20.0], 2.0),
            ([0.0, -4.0], fillet),
            ([10.0, -4.0], 1.5),
            ([10.0, 4.0], 1.5),
            ([0.0, 4.0], fillet),
            ([0.0, 20.0], 2.0),
            ([-12.0, 20.0], 0.0),
        ])
    };
    for (fillet, r) in [(3.0, 2.0), (3.0, 2.9), (3.0, 4.0), (6.0, 5.0), (6.0, 14.0)] {
        let two = Two::new(drawn(fillet), Outline::circle([17.0, 0.0], 5.5));
        let b = two.body([10.0, 10.0]);
        let sides = [
            two.sides[0].faces(&b, |p| p[0] > -11.0 && p[1].abs() < 19.99),
            two.sides[1].faces(&b, |_| true),
        ];
        let want = two.area(r, r) * 10.0;
        built(
            &b,
            &[ask(&sides, r)],
            want,
            1e-6,
            &format!("fillet {fillet}, r {r}"),
        );
    }
    // a filling that runs along the fillets: the boss is wider than the stem
    let two = Two::new(drawn(5.0), Outline::circle([42.0, 0.0], 31.0));
    let b = two.body([10.0, 10.0]);
    let sides = [
        two.sides[0].faces(&b, |p| p[0] > -11.0 && p[1].abs() < 19.99),
        two.sides[1].faces(&b, |_| true),
    ];
    for r in [6.5, 9.0] {
        let want = two.area(r, r) * 10.0;
        built(
            &b,
            &[ask(&sides, r)],
            want,
            1e-6,
            &format!("along the fillets, r {r}"),
        );
    }
}

/// The area in front between a boss of `radius` and a flat wall `apart` from its axis and the ball
/// of `r`: the trapezoid under the ball's centre less the two sectors in it.
fn beside_wall(radius: f64, apart: f64, r: f64) -> f64 {
    let (a, x) = (radius + r, apart - r);
    let y = ((a - x) * (a + x)).sqrt();
    let turn = fmath::atan2(y, x);
    x * y / 2.0 + r * y - (radius * radius * turn + r * r * (PI - turn)) / 2.0
}

/// A wall at `x = 21` and a rib at `y = 21` that leaves it in a fillet.
fn wall_and_rib(fillet: f64) -> Outline {
    Outline::new(&[
        ([21.0, -30.0], 0.0),
        ([40.0, -30.0], 0.0),
        ([40.0, 40.0], 0.0),
        ([-30.0, 40.0], 0.0),
        ([-30.0, 21.0], 0.0),
        ([21.0, 21.0], fillet),
    ])
}

/// The three faces of [`wall_and_rib`] that look at the boss.
fn towards_the_boss(l: &Outline, b: &Brep) -> Vec<FaceId> {
    let faces = l.faces(b, |p| p[0] < 21.0 + 1e-6 && p[1] < 21.0 + 1e-6);
    assert_eq!(faces.len(), 3);
    faces
}

/// A boss of 20 is as near to a wall as to a rib that leaves it in a fillet: which of the two gaps
/// to fill is not told, and both are named, whichever side comes first and however the walls are
/// stored. Where one gap is narrower by more than the resolution that one is filled.
#[test]
fn two_gaps_as_narrow_as_each_other() {
    let l = wall_and_rib(3.0);
    let (r, top) = (0.6, 10.0);
    for (dx, dy) in [
        (0.0, 0.0),
        (5e-6, 0.0),
        (0.0, 5e-6),
        (3e-5, 0.0),
        (0.0, 3e-5),
        (1e-3, 0.0),
        (0.0, 1e-3),
    ] {
        let two = Two::new(Outline::circle([dx, dy], 20.0), l.clone());
        let b = two.body([top; 2]);
        let boss = two.sides[0].faces(&b, |_| true);
        let rib = towards_the_boss(&l, &b);
        let all = [boss.clone(), rib.clone()].concat();
        let nets = nurbs_twin_of(&b, &all).unwrap().body;
        for (sides, body, how) in [
            ([boss.clone(), rib.clone()], &b, "the boss first"),
            ([rib.clone(), boss.clone()], &b, "the rib first"),
            ([boss, rib], &nets, "nets"),
        ] {
            let what = format!("off by {dx}, {dy}, {how}");
            if dx.max(dy) > 1e-5 {
                let narrow = 1.0 - dx.max(dy);
                let want = 2.0 * beside_wall(20.0, 20.0 + narrow, r) * top;
                let out = built(body, &[ask(&sides, r)], want, 1e-6, &what);
                for m in &out.made {
                    let round = out.body().face(m.face()).unwrap();
                    let at = round.uses().next().unwrap().edge().start().point();
                    assert_eq!(at.x > at.y, dx > dy, "{what}: {at:?}");
                }
                continue;
            }
            let e = refused(body, &[ask(&sides, r)]);
            let BetweenError::TwoGaps { at: [p, q], gap } = e else {
                panic!("{what}: {e:?}");
            };
            assert!((gap.mm() - 1.0).abs() < 2e-5, "{what}: {gap:?}");
            for (p, [x, y]) in [(p, [0.0, 20.5]), (q, [20.5, 0.0])] {
                let off = fmath::hypot(p.x - x, p.y - y);
                assert!(off < 2e-5 && p.z > 0.0 && p.z < top, "{what}: {p:?}");
            }
            let text = refused(body, &[ask(&sides, r)]).to_string();
            assert!(text.contains("two places"), "{text}");
        }
    }
}

/// Three gaps as narrow as each other, and two that are each as narrow all along a flat: the middle
/// of each is named, of three the first two by where they are, whichever side comes first.
#[test]
fn the_middles_of_equal_gaps_are_named() {
    let channel = Outline::new(&[
        ([-30.0, -40.0], 0.0),
        ([40.0, -40.0], 0.0),
        ([40.0, 40.0], 0.0),
        ([-30.0, 40.0], 0.0),
        ([-30.0, 21.0], 0.0),
        ([21.0, 21.0], 3.0),
        ([21.0, -21.0], 3.0),
        ([-30.0, -21.0], 0.0),
    ]);
    // a corner of 2 in a fillet of 1: 1 apart along both flats, from -2 to 18, and more between
    let corners = [[-4.0, -4.0], [20.0, -4.0], [20.0, 20.0], [-4.0, 20.0]];
    let block = Outline::new(&corners.map(|p| (p, 2.0)));
    for (two, count, want, what) in [
        (
            Two::new(Outline::circle([0.0, 0.0], 20.0), channel),
            5,
            [[0.0, -20.5], [0.0, 20.5]],
            "a boss in a channel",
        ),
        (
            Two::new(block, wall_and_rib(1.0)),
            3,
            [[8.0, 20.5], [20.5, 8.0]],
            "a block in a corner",
        ),
    ] {
        let b = two.body([10.0; 2]);
        let inner = two.sides[0].faces(&b, |_| true);
        let outer = two.sides[1].faces(&b, |p| p[0] < 21.0 + 1e-6 && p[1].abs() < 21.0 + 1e-6);
        assert_eq!(outer.len(), count, "{what}");
        for sides in [[inner.clone(), outer.clone()], [outer, inner]] {
            let e = refused(&b, &[ask(&sides, 0.6)]);
            let BetweenError::TwoGaps { at, gap } = e else {
                panic!("{what}: {e:?}");
            };
            assert!((gap.mm() - 1.0).abs() < 1e-9, "{what}: {gap:?}");
            for (p, [x, y]) in at.iter().zip(want) {
                assert!(fmath::hypot(p.x - x, p.y - y) < 1e-9, "{what}: {at:?}");
            }
        }
    }
}

/// A box with a corner of 2 in a corner of 3, 1 apart all round it: as near all along a flat, the
/// corner and the next flat is one gap, not several, and the filling runs round the corner.
#[test]
fn one_gap_round_a_corner() {
    let l = wall_and_rib(3.0);
    let corners = [[-4.0, -4.0], [20.0, -4.0], [20.0, 20.0], [-4.0, 20.0]];
    let two = Two::new(Outline::new(&corners.map(|p| (p, 2.0))), l.clone());
    let top = 10.0;
    let b = two.body([top; 2]);
    let boss = two.sides[0].faces(&b, |_| true);
    let rib = towards_the_boss(&l, &b);
    for r in [0.6, 0.8, 2.0] {
        // the two flats are 20 long; past each the ball leaves the box on the next corner
        let want = 40.0 + PI / 4.0 * (9.0 - 4.0) + 2.0 * beside_wall(2.0, 3.0, r);
        for sides in [[boss.clone(), rib.clone()], [rib.clone(), boss.clone()]] {
            built(&b, &[ask(&sides, r)], want * top, 1e-9, &format!("r {r}"));
        }
    }
}

/// Two rounds of different sizes, by a point near each, the sides named either way round, the
/// faces in any order, and the body standing anywhere.
#[test]
fn points_orders_and_places() {
    let two = Two::new(
        Outline::slot([-6.0, 5.0], [-4.0, -7.0], 4.0),
        Outline::slot([8.0, -4.0], [7.0, 6.0], 3.5),
    );
    let b = two.body([12.0, 12.0]);
    let sides = two.faces(&b);
    let want = two.area(5.0, 3.0) * 12.0;
    let tilt = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for tilted in [false, true] {
        let body = if tilted { moved(&b, &tilt) } else { b.clone() };
        for turned in [false, true] {
            let mut named = sides.clone();
            if turned {
                named.reverse();
                for side in &mut named {
                    side.reverse();
                }
            }
            let near = |y: f64, r: f64| {
                let p = p3(2.0, y, 6.0);
                BetweenAsk {
                    near: Some(if tilted { tilt.apply(p) } else { p }),
                    ..ask(&named, r)
                }
            };
            let asks = [near(9.0, 5.0), near(-9.0, 3.0)];
            let what = format!("tilted {tilted}, turned {turned}");
            let out = built(&body, &asks, want, 1e-6, &what);
            let radii: Vec<_> = out
                .made
                .iter()
                .map(|m| (m.ask(), radius(out.body(), m.face())))
                .collect();
            for (ask, r) in radii {
                assert!((r - [5.0, 3.0][ask]).abs() < 1e-9, "{what}");
            }
        }
    }
}

fn radius(b: &Brep, f: FaceId) -> f64 {
    match b.face(f).unwrap().surface() {
        Surface::Cylinder(c) => c.radius().mm(),
        s => panic!("{s:?}"),
    }
}

/// A side that goes on smoothly onto a face it does not name says which; one whose faces do not run
/// into each other names the first that is off; one that ends at a sharp edge names the edge.
#[test]
fn sides_that_stop_short_are_named() {
    let two = Two::new(
        Outline::slot([-4.0, 6.0], [-4.0, -6.0], 4.0),
        Outline::slot([7.0, -6.0], [7.0, 6.0], 4.0),
    );
    let b = two.body([12.0, 12.0]);
    let [slot, other] = two.faces(&b);
    // without the round end in front
    let end = two.sides[0].faces(&b, |p| p[1] > 6.5);
    let rest: Vec<FaceId> = slot.iter().copied().filter(|f| *f != end[0]).collect();
    let e = refused(&b, &[ask(&[rest, other.clone()], 3.0)]);
    let BetweenError::RunsOn { edge, face } = e else {
        panic!("{e:?}");
    };
    assert_eq!(face, end[0]);
    let beside: Vec<FaceId> = b.edge(edge).unwrap().fins().map(|x| x.face).collect();
    assert!(beside.contains(&end[0]));
    // the two flats alone, whose ends the side does not name
    let flats = two.sides[0].faces(&b, |p| p[1].abs() < 6.0);
    assert_eq!(flats.len(), 2);
    let e = refused(&b, &[ask(&[flats.clone(), other.clone()], 3.0)]);
    assert!(matches!(e, BetweenError::RunsOn { .. }), "{e:?}");
    // a face of the plate's edge with the slot
    let far = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().x + 90.0).abs() < 1e-9
                && Vec3::from(p.frame().z()).x.abs() > 0.5)
        })
        .unwrap()
        .id();
    let mut with = slot.clone();
    with.push(far);
    let e = refused(&b, &[ask(&[with, other.clone()], 3.0)]);
    assert_eq!(e, BetweenError::SeveralWalls { face: far });
    // sharp corners: the ball would touch past the flat side
    let sharp = Two::new(
        Outline::new(&[
            ([-8.0, -5.0], 0.0),
            ([0.0, -5.0], 0.0),
            ([0.0, 5.0], 0.0),
            ([-8.0, 5.0], 2.0),
        ]),
        two.sides[1].clone(),
    );
    let b = sharp.body([12.0, 12.0]);
    let sides = [
        sharp.sides[0].faces(&b, |p| p[0].abs() < 1e-9),
        sharp.sides[1].faces(&b, |_| true),
    ];
    let e = refused(&b, &[ask(&sides, 4.0)]);
    let BetweenError::WallCut { edge } = e else {
        panic!("{e:?}");
    };
    let on: Vec<FaceId> = b.edge(edge).unwrap().fins().map(|x| x.face).collect();
    assert!(on.contains(&sides[0][0]));
    // and two faces that meet in one
    let both = sharp.sides[0].faces(&b, |p| p[0].abs() < 1e-9 || p[1] < -4.9);
    assert_eq!(both.len(), 2);
    let e = refused(&b, &[ask(&[both.clone(), sides[1].clone()], 4.0)]);
    assert!(
        matches!(e, BetweenError::SeveralWalls { face } if both.contains(&face)),
        "{e:?}"
    );
}

/// What stands in the way, ends that do not fit, and walls this is not for.
#[test]
fn what_is_in_the_way_is_named() {
    let two = Two::new(
        Outline::slot([-4.0, 6.0], [-4.0, -6.0], 4.0),
        Outline::slot([7.0, -6.0], [7.0, 6.0], 4.0),
    );
    let b = two.body([12.0, 12.0]);
    let r = 3.0;
    let tried = |b: &Brep| refused(b, &[ask(&two.faces(b), r)]);
    // a pin in the gap, a hole under it, a slit in a wall, a groove round one
    let pin = union(&b, &cylinder([1.5, 2.0, -1.0], [0.0, 0.0, 1.0], 0.5, 6.0));
    assert!(matches!(tried(&pin), BetweenError::InTheWay { .. }));
    let hole = cut(&b, &cylinder([1.5, 2.0, -20.0], [0.0, 0.0, 1.0], 0.5, 30.0));
    let e = tried(&hole);
    assert!(
        matches!(
            e,
            BetweenError::InTheWay { .. } | BetweenError::NoFloor { .. }
        ),
        "{e:?}"
    );
    let slit = cut(&b, &block([-1.0, -0.5, 4.0], [1.0, 0.5, 20.0]));
    let e = tried(&slit);
    assert!(
        matches!(
            e,
            BetweenError::WallCut { .. } | BetweenError::EndNotSquare { .. }
        ),
        "{e:?}"
    );
    // a slanting top
    let slant = cut(
        &b,
        &moved(
            &block([-60.0, -60.0, 11.0], [60.0, 60.0, 60.0]),
            &Affine::rotation(p3(-4.0, 0.0, 11.0), Vec3::Y, 0.1).unwrap(),
        ),
    );
    let e = tried(&slant);
    assert!(matches!(e, BetweenError::EndNotSquare { .. }), "{e:?}");
    // a hole clear of the filling is none of its business
    let clear = cut(
        &b,
        &cylinder([1.5, 30.0, -20.0], [0.0, 0.0, 1.0], 2.0, 30.0),
    );
    let want = two.area(r, r) * 12.0;
    built(
        &clear,
        &[ask(&two.faces(&clear), r)],
        want,
        1e-6,
        "a hole clear of it",
    );
    // a tapered boss beside the slot
    let tapered = union(
        &Two::new(two.sides[0].clone(), Outline::circle([60.0, 0.0], 2.0)).body([12.0; 2]),
        &frustum([8.0, 0.0, -1.0], [5.5, 4.0], 13.0, 0.0),
    );
    let round: Vec<FaceId> = tapered
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(scx_brep::Face::id)
        .collect();
    let slot = two.sides[0].faces(&tapered, |_| true);
    let e = refused(&tapered, &[ask(&[slot.clone(), round], r)]);
    assert!(
        matches!(
            e,
            BetweenError::Wall { face } | BetweenError::SeveralWalls { face } if slot.contains(&face)
        ),
        "{e:?}"
    );
}

/// A ball too small names the size that fits, and that one builds; one far too large is refused.
#[test]
fn sizes_that_do_not_fit() {
    let two = Two::new(
        Outline::slot([-4.0, 6.0], [-4.0, -6.0], 4.0),
        Outline::circle([9.0, 0.0], 5.0),
    );
    let b = two.body([12.0, 12.0]);
    let sides = two.faces(&b);
    for (r, small) in [(1.0, true), (2.05, false)] {
        let e = refused(&b, &[ask(&sides, r)]);
        let fits = match e {
            BetweenError::TooSmall { gap, fits, .. } if small => {
                assert!((gap.mm() - 4.0).abs() < 1e-9);
                fits
            }
            BetweenError::RollsThrough { fits, .. } if !small => fits,
            e => panic!("{r}: {e:?}"),
        };
        let fits = fits.unwrap().mm();
        let want = two.area(fits, fits) * 12.0;
        built(&b, &[ask(&sides, fits)], want, 1e-5, "the size named");
        let below = refused(&b, &[ask(&sides, fits * 0.99)]);
        assert!(
            matches!(below, BetweenError::RollsThrough { .. }),
            "{below:?}"
        );
    }
    // a ball that rests on the round ends of both may be as large as the zone lets it be
    let far = Two {
        far: 3e3,
        ..two.clone()
    };
    let want = far.area(1e3, 1e3) * 12.0;
    built(&b, &[ask(&sides, 1e3)], want, 1e-5, "a large ball");
    for r in [1e7, 1e300] {
        let e = refused(&b, &[ask(&sides, r)]);
        assert!(matches!(e, BetweenError::TooLarge { .. }), "{r}: {e:?}");
    }
    for r in [f64::NAN, f64::INFINITY, 0.0, -1.0] {
        let e = refused(&b, &[ask(&sides, r)]);
        assert!(matches!(e, BetweenError::Size { .. }), "{r}: {e:?}");
    }
    // sides that touch, and one that crosses the other
    for apart in [5.0, 4.5] {
        let near = Two::new(two.sides[0].clone(), Outline::circle([apart, 0.0], 5.0));
        let b = near.body([12.0, 12.0]);
        let e = refused(&b, &[ask(&near.faces(&b), 3.0)]);
        assert!(
            matches!(
                e,
                BetweenError::WallsCross | BetweenError::SharedEdge { .. }
            ),
            "{apart}: {e:?}"
        );
    }
}

/// A spent budget and a stop end it as what they are: the least grant that builds is found, one unit
/// less is short, and no smaller grant gives another refusal.
#[test]
fn a_stop_and_a_budget_end_a_round_beside_several_faces() {
    let within = |b: &Brep, asks: &[BetweenAsk], limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_between(b, asks, &mut cx).map(|out| out.done.report.work)
    };
    let two = Two::new(
        Outline::slot([-6.0, 5.0], [-4.0, -7.0], 4.0),
        Outline::slot([8.0, -4.0], [7.0, 6.0], 3.5),
    );
    let b = two.body([12.0, 12.0]);
    let one = vec![ask(&two.faces(&b), 5.0)];
    // refused with the radius that fits, which is searched for
    let small = vec![ask(&two.faces(&b), 0.5)];
    let e = refused(&b, &small);
    assert!(
        matches!(e, BetweenError::TooSmall { fits: Some(_), .. }),
        "{e:?}"
    );
    for (b, asks) in [(b, one)] {
        let clear = Stop::new();
        let short = |limit: u64| match within(&b, &asks, limit, &clear) {
            Ok(_) => false,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                true
            }
        };
        let (mut lo, mut hi) = (0, 1_u64 << 26);
        assert!(short(lo) && !short(hi));
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if short(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        for i in 0..40 {
            assert!(short(lo * i / 40), "{i} of 40 parts of {lo}");
        }
        let stop = Stop::new();
        stop.set();
        let e = within(&b, &asks, u64::MAX, &stop).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
        // and one set on the way, from another thread: a stop, or too late
        for i in 0..40 {
            let stop = Stop::new();
            let got = std::thread::scope(|on| {
                on.spawn(|| {
                    std::thread::sleep(std::time::Duration::from_micros(200 * i));
                    stop.set();
                });
                within(&b, &asks, u64::MAX, &stop)
            });
            if let Err(e) = got {
                assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
            }
        }
    }
}

/// The work grows with the faces of a side, no faster: a boss of `n` flats with rounded corners.
#[test]
fn the_work_grows_with_the_side() {
    let work = |n: u32| {
        let corners: Vec<(P, f64)> = (0..n)
            .map(|i| {
                let a = TAU * (f64::from(i) + 0.5) / f64::from(n);
                ([30.0 * fmath::cos(a), 30.0 * fmath::sin(a)], 2.0)
            })
            .collect();
        let reach = 30.0 * fmath::cos(PI / f64::from(n));
        let two = Two::new(
            Outline::new(&corners),
            Outline::circle([reach + 13.0, 0.0], 10.0),
        );
        let b = two.body([8.0, 8.0]);
        let sides = two.faces(&b);
        assert_eq!(sides[0].len(), 2 * n as usize);
        let want = two.area(2.0, 2.0) * 8.0;
        let out = built(&b, &[ask(&sides, 2.0)], want, 1e-5, &format!("{n} flats"));
        out.done.report.work as f64
    };
    let [few, many] = [8, 32].map(work);
    // its corners are read against each other
    assert!(many < 8.0 * few, "{few} {many}");
}

/// The fronts of a comb's teeth and the side of one lie in two planes and run into no other: the
/// side is refused for what it is, and the grant that takes grows with the teeth, not with their
/// square.
#[test]
fn a_comb_of_many_teeth_is_refused_cheaply() {
    let least = |n: u32| {
        let pitch = 120.0 / f64::from(n);
        let mut corners: Vec<(P, f64)> = vec![([-20.0, -60.0], 0.0)];
        for i in 0..n {
            let [low, high] = [0.0, 0.5].map(|t| -60.0 + pitch * (f64::from(i) + t));
            corners.extend([([-2.0, low], 0.0), ([-2.0, high], 0.0)]);
            if i + 1 < n {
                corners.extend([([-10.0, high], 0.0), ([-10.0, low + pitch], 0.0)]);
            } else {
                corners.push(([-20.0, high], 0.0));
            }
        }
        let two = Two::new(Outline::new(&corners), Outline::circle([10.0, 0.0], 8.0));
        let b = two.body([8.0, 8.0]);
        let [comb, boss] = &two.sides;
        let fronts = comb.faces(&b, |p| p[0] > -2.001 || p[1] < -59.999);
        assert_eq!(fronts.len(), n as usize + 1, "{n}");
        let sides = [fronts, boss.faces(&b, |_| true)];
        let [first, second] = &sides;
        let mut grants = Vec::new();
        for sides in [&sides, &[second.clone(), first.clone()]] {
            let asks = [ask(sides, 3.0)];
            let (doc, stop) = (Document::default(), Stop::new());
            let short = |limit: u64| {
                let settings = Settings::new().with_budget(limit);
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                match blend_between(&b, &asks, &mut cx) {
                    Err(BetweenError::SeveralWalls { .. }) => false,
                    Err(e) if e.kind() == ErrorKind::Exhausted => true,
                    other => panic!("{n} teeth on {limit}: {:?}", other.map(|_| ())),
                }
            };
            let (mut lo, mut hi) = (0, 1_u64 << 26);
            assert!(short(lo) && !short(hi), "{n}");
            while hi - lo > 1 {
                let mid = lo + (hi - lo) / 2;
                if short(mid) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            grants.push(hi as f64);
        }
        grants
    };
    let [few, many] = [32, 128].map(least);
    for (few, many) in few.iter().zip(&many) {
        assert!(*many < 5.0 * few, "{few} {many}");
    }
}

/// Slots, rounded boxes and bosses at random, each against its own area, or refused by name.
#[test]
fn sides_at_random() {
    let mut seed = 0x9e37_79b9_u64;
    let mut next = |lo: f64, hi: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * ((seed >> 11) as f64 / (1_u64 << 53) as f64)
    };
    let mut count = [0; 2];
    for i in 0..60 {
        let mut one = |i: u32| match i % 3 {
            0 => {
                let (h, r) = (next(1.0, 9.0), next(1.0, 6.0));
                Outline::slot([0.0, -h], [0.0, h], r).moved(next(0.0, TAU), [0.0; 2])
            }
            1 => {
                let (w, h, r) = (next(3.0, 9.0), next(3.0, 9.0), next(0.3, 2.9));
                Outline::new(&[([-w, -h], r), ([w, -h], r), ([w, h], r), ([-w, h], r)])
                    .moved(next(0.0, TAU), [0.0; 2])
            }
            _ => Outline::circle([0.0; 2], next(1.0, 9.0)),
        };
        let (a, b) = (one(i), one(i / 3 + 1));
        let gap = next(0.3, 8.0);
        let two = pushed(a, &b, gap);
        let body = two.body([next(6.0, 14.0), 10.0]);
        let r = gap * next(0.4, 6.0);
        let what = format!("{i}: gap {gap} r {r} {two:?}");
        let made = filled_or_named(&two, &body, &two.faces(&body), r, &what);
        count[usize::from(!made)] += 1;
    }
    assert!(count[0] >= 40 && count[1] >= 1, "{count:?}");
}

/// Ribs that leave a wall in fillets, beside a boss at random: the ball touches the rib's tip, its
/// sides, the fillets or the wall.
#[test]
fn ribs_at_random() {
    let mut seed = 0x51_7cc1_b727_u64;
    let mut next = |lo: f64, hi: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * ((seed >> 11) as f64 / (1_u64 << 53) as f64)
    };
    let mut count = [0; 2];
    for i in 0..40 {
        let (w, long, fillet) = (next(1.5, 6.0), next(6.0, 14.0), next(0.5, 5.0));
        let tip = next(0.2, 0.9) * w.min(long - fillet);
        let rib = Outline::new(&[
            ([-12.0, -20.0], 0.0),
            ([0.0, -20.0], 2.0),
            ([0.0, -w], fillet),
            ([long, -w], tip),
            ([long, w], tip),
            ([0.0, w], fillet),
            ([0.0, 20.0], 2.0),
            ([-12.0, 20.0], 0.0),
        ]);
        let boss = Outline::circle([0.0, next(-3.0, 3.0)], next(2.0, 25.0));
        let gap = next(0.5, 5.0);
        let two = pushed(rib, &boss, gap);
        let body = two.body([10.0, next(6.0, 14.0)]);
        let sides = [
            two.sides[0].faces(&body, |p| p[0] > -11.0 && p[1].abs() < 19.99),
            two.sides[1].faces(&body, |_| true),
        ];
        let r = gap * next(0.5, 5.0);
        let what = format!("rib {i}: gap {gap} r {r} {two:?}");
        let made = filled_or_named(&two, &body, &sides, r, &what);
        count[usize::from(!made)] += 1;
    }
    assert_eq!(count, [40, 0]);
}

/// `a`, and `b` pushed along x until the two are `gap` apart.
fn pushed(a: Outline, b: &Outline, gap: f64) -> Two {
    let far = |x: f64| {
        let b = b.moved(0.0, [x, 0.0]);
        (0..400)
            .map(|k| a.near(b.at(b.long() * f64::from(k) / 400.0)).0)
            .fold(f64::INFINITY, f64::min)
    };
    let (mut lo, mut hi) = (45.0, 80.0);
    while far(lo) > gap && lo > 0.5 {
        lo -= 0.25;
    }
    for _ in 0..50 {
        let x = 0.5 * (lo + hi);
        if far(x) < gap {
            lo = x;
        } else {
            hi = x;
        }
    }
    let b = b.moved(0.0, [hi, 0.0]);
    Two::new(a, b)
}

/// Whether the round of `r` between `sides` is made: then it adds what [`Two::area`] says; or it
/// is refused for its size, or for where a side ends.
fn filled_or_named(two: &Two, body: &Brep, sides: &[Vec<FaceId>; 2], r: f64, what: &str) -> bool {
    match run(body, &[ask(sides, r)]) {
        Ok(out) => {
            full_clean(out.body(), what);
            let round = out.body().face(out.made[0].face()).unwrap();
            let tall = round.bounding_box().map(|b| b.max().z - b.min().z);
            let want = turned_area(two, r) * tall.unwrap();
            close(vol(out.body()) - vol(body), want, 1e-4, what);
            true
        }
        Err(e) => {
            let named = matches!(
                e,
                BetweenError::RollsThrough { .. }
                    | BetweenError::TooSmall { .. }
                    | BetweenError::TooLarge { .. }
                    | BetweenError::RunsOn { .. }
                    | BetweenError::WallCut { .. }
            );
            assert!(named, "{what}: {e:?}");
            false
        }
    }
}

/// [`Two::area`] with the sides turned so that the way across the gap runs along x.
fn turned_area(two: &Two, r: f64) -> f64 {
    let [a, b] = &two.sides;
    let many = 1000;
    let mut best = (f64::INFINITY, [0.0; 2], [0.0; 2]);
    let (mut lo, mut hi) = (0.0, b.long());
    for _ in 0..6 {
        let step = (hi - lo) / f64::from(many);
        for k in 0..=many {
            let s = lo + step * f64::from(k);
            let q = b.at(s);
            let (far, on) = a.near(q);
            if far < best.0 {
                best = (far, a.at(on), q);
            }
        }
        let on = b.near(best.2).1;
        (lo, hi) = (on - 2.0 * step, on + 2.0 * step);
    }
    let (_, p, q) = best;
    let d = sub(q, p);
    let turn = -fmath::atan2(d[1], d[0]);
    let mut out = two.clone();
    out.sides = two
        .sides
        .each_ref()
        .map(|s| s.moved(0.0, [-p[0], -p[1]]).moved(turn, [0.0; 2]));
    out.area(r, r)
}
