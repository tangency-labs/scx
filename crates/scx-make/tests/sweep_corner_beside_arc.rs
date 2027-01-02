// Written for solidcorex. Apache-2.0.
//! A sweep through a sharp corner between a line and an arc, or two arcs, keeps what lies
//! inside the corner (PF10913, the pin's #40620): its two runs meet where they are equally far
//! from the path's two sides, not on the plane that halves the corner.
//!
//! Truth, from no kernel code: a profile point `d` inside the path runs on the path moved `d`
//! square to itself, from the last place that is no nearer the other side of a corner than its
//! own, found by bisection on the distances; on the outside it goes on `d tan(turn / 2)`
//! straight past the corner. The volume is that length integrated over the profile.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Document, Entity};
use scx_check::Scope;
use scx_make::{MakeError, Path, PathFrame, Piece, sweep};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// `warnings`, a sweep's along `path`, name as cut on its plane (`CornerCutFlat`) every corner
/// beside an arc that bends out of the corner's plane, but one kept whole (`CornerNotMitred`),
/// and no other corner.
#[track_caller]
pub(crate) fn assert_cut_flat(path: &Path, warnings: &[Warning]) {
    let joints: Vec<_> = path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
    let mut corners: Vec<_> = (1..joints.len())
        .filter_map(|i| {
            let c = joints[i].1?;
            Some((c.from, c.to, joints[i - 1].0, joints[i].0))
        })
        .collect();
    let (first, last) = (joints[0].0, joints[joints.len() - 1].0);
    if path.is_closed(Resolution::DEFAULT) {
        let (from, to) = (last.tangents().unwrap().1, first.tangents().unwrap().0);
        if (from.as_vec() - to.as_vec()).length() > 1e-6 {
            corners.push((from, to, last, first));
        }
    }
    let tilted = corners.iter().map(|(from, to, before, after)| {
        let normal = from.as_vec().cross(to.as_vec()).normalized().unwrap();
        [before, after].iter().any(|p| match **p {
            Piece::Arc {
                centre,
                axis,
                start,
                ..
            } => axis.as_vec().cross(normal.as_vec()).length() * (start - centre).length() > 1e-5,
            _ => false,
        })
    });
    let mut tilted: Vec<usize> = tilted
        .enumerate()
        .filter_map(|(k, t)| t.then_some(k))
        .collect();
    let (mut flat, mut kept) = (Vec::new(), Vec::new());
    for w in warnings {
        match w.kind {
            WarningKind::CornerCutFlat { corner } => flat.push(corner),
            WarningKind::CornerNotMitred { corner } => kept.push(corner),
            _ => {}
        }
    }
    tilted.retain(|c| !kept.contains(c));
    assert_eq!(
        flat, tilted,
        "corners cut on their plane, {kept:?} kept whole"
    );
}

/// A path drawn in the plane from the origin along `+x`; angles are positive to the left.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Go {
    Line(f64),
    /// Radius and turn.
    Arc(f64, f64),
    Corner(f64),
}

/// A drawn piece: its start, its direction there, its length and its signed curvature.
#[derive(Clone, Copy)]
pub(crate) struct Bit {
    at: [f64; 2],
    way: f64,
    pub(crate) length: f64,
    pub(crate) bend: f64,
}

impl Bit {
    /// The place `s` along it moved `d` to the left, and the direction there.
    pub(crate) fn place(&self, s: f64, d: f64) -> ([f64; 2], f64) {
        let way = self.way + s * self.bend;
        let (sin, cos) = fmath::sin_cos(way);
        let (sin0, cos0) = fmath::sin_cos(self.way);
        let on = if self.bend == 0.0 {
            [self.at[0] + s * cos0, self.at[1] + s * sin0]
        } else {
            let r = 1.0 / self.bend;
            [self.at[0] + r * (sin - sin0), self.at[1] - r * (cos - cos0)]
        };
        ([on[0] - d * sin, on[1] + d * cos], way)
    }

    /// How far `q` is from it.
    pub(crate) fn distance(&self, q: [f64; 2]) -> f64 {
        self.near(q).0
    }

    /// [`Bit::distance`], and how far along it the nearest place lies, not held to its ends.
    fn near(&self, q: [f64; 2]) -> (f64, f64) {
        let (sin, cos) = fmath::sin_cos(self.way);
        let v = [q[0] - self.at[0], q[1] - self.at[1]];
        let s = if self.bend == 0.0 {
            v[0] * cos + v[1] * sin
        } else {
            // the angle from the start's spoke to the point's, along the way it turns
            let r = 1.0 / self.bend;
            let spoke = [r * sin, -r * cos];
            let to = [v[0] + r * sin, v[1] - r * cos];
            let turn = fmath::atan2(
                spoke[0] * to[1] - spoke[1] * to[0],
                spoke[0] * to[0] + spoke[1] * to[1],
            ) * self.bend.signum();
            let whole = self.length * self.bend.abs();
            // off the arc the nearer end, halfway round what is left
            let turn = if turn < 0.0 && turn + 2.0 * PI < PI + 0.5 * whole {
                turn + 2.0 * PI
            } else {
                turn
            };
            turn / self.bend.abs()
        };
        let (p, _) = self.place(s.clamp(0.0, self.length), 0.0);
        (fmath::hypot(q[0] - p[0], q[1] - p[1]), s)
    }
}

/// The smooth sides of `path`, each with the corner before it and after it (its turn), the way
/// round a closed one.
pub(crate) fn sides(path: &[Go], closed: bool) -> Vec<(f64, Vec<Bit>, f64)> {
    let (mut at, mut way) = ([0.0, 0.0], 0.0);
    let mut out: Vec<(f64, Vec<Bit>, f64)> = vec![(0.0, Vec::new(), 0.0)];
    for go in path {
        let (length, bend) = match *go {
            Go::Corner(t) => {
                out.last_mut().unwrap().2 = t;
                out.push((t, Vec::new(), 0.0));
                way += t;
                continue;
            }
            Go::Line(l) => (l, 0.0),
            Go::Arc(r, t) => (r * t.abs(), t.signum() / r),
        };
        let bit = Bit {
            at,
            way,
            length,
            bend,
        };
        out.last_mut().unwrap().1.push(bit);
        (at, way) = bit.place(length, 0.0);
    }
    if closed {
        assert!(fmath::hypot(at[0], at[1]) < 1e-9, "the path closes");
        // it ends with the corner at its start
        let last = out.pop().unwrap();
        assert!(last.1.is_empty());
        out[0].0 = last.0;
    }
    out
}

/// How long the curve `d` to the left of the path is.
fn moved(sides: &[(f64, Vec<Bit>, f64)], closed: bool, d: f64) -> f64 {
    let n = sides.len();
    let mut all = 0.0;
    for (k, (before, bits, after)) in sides.iter().enumerate() {
        let lengths: Vec<f64> = bits.iter().map(|b| b.length * (1.0 - d * b.bend)).collect();
        let total: f64 = lengths.iter().sum();
        let place = |mut s: f64| {
            for (i, (b, l)) in bits.iter().zip(&lengths).enumerate() {
                if s < 0.0 && i == 0 {
                    // straight on before its start
                    let (p, way) = b.place(0.0, d);
                    let (sin, cos) = fmath::sin_cos(way);
                    return [p[0] + s * cos, p[1] + s * sin];
                }
                if s <= *l {
                    return b.place(s / (1.0 - d * b.bend), d).0;
                }
                s -= l;
            }
            let (p, way) = bits.last().unwrap().place(bits.last().unwrap().length, d);
            let (sin, cos) = fmath::sin_cos(way);
            [p[0] + s * cos, p[1] + s * sin]
        };
        // outside a corner it goes straight on to the plane that halves it
        let on = |turn: f64| {
            let inside = d * turn.signum();
            if turn == 0.0 || inside >= 0.0 {
                0.0
            } else {
                d.abs() * fmath::tan(0.5 * turn.abs())
            }
        };
        let mut left = total + on(*before) + on(*after);
        for (turn, other, from_end, reach) in [
            (
                *before,
                &sides[(k + n - 1) % n].1,
                false,
                total + on(*after),
            ),
            (*after, &sides[(k + 1) % n].1, true, total + on(*before)),
        ] {
            let inside = d * turn.signum();
            if turn == 0.0 || inside <= 0.0 {
                continue;
            }
            // the other side is swept straight on past its far end, but where the path ends
            // there: beside nothing
            let open = !closed && (if from_end { k + 2 == n } else { k == 1 });
            let far = if from_end {
                let l = other.last().unwrap();
                let (at, way) = l.place(l.length, 0.0);
                Bit {
                    at,
                    way,
                    length: 1e4,
                    bend: 0.0,
                }
            } else {
                let f = other[0];
                Bit {
                    at: f.at,
                    way: f.way + PI,
                    length: 1e4,
                    bend: 0.0,
                }
            };
            let nearer = |s: f64| {
                let q = place(if from_end { total - s } else { s });
                let far_bit = if from_end { other.len() - 1 } else { 0 };
                let to = other.iter().enumerate().map(|(i, b)| {
                    let (off, s) = b.near(q);
                    let gone = if from_end { s > b.length } else { s < 0.0 };
                    if open && i == far_bit && gone {
                        f64::INFINITY
                    } else {
                        off
                    }
                });
                let past = if open { f64::INFINITY } else { far.distance(q) };
                to.fold(past, f64::min) < inside * (1.0 - 1e-13)
            };
            let steps = 256;
            let first = (1..=steps).find(|&i| !nearer(reach * f64::from(i) / f64::from(steps)));
            left -= first.map_or(reach, |i| {
                let mut lo = reach * f64::from(i - 1) / f64::from(steps);
                let mut hi = reach * f64::from(i) / f64::from(steps);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if nearer(mid) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                hi
            });
        }
        all += left.max(0.0);
    }
    all
}

/// The integral of `f` over `[a, b]` by Simpson's rule, halved where two halves say otherwise.
pub(crate) fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    fn half(
        f: &dyn Fn(f64) -> f64,
        [a, b]: [f64; 2],
        [fa, fm, fb]: [f64; 3],
        whole: f64,
        tol: f64,
        deep: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (fl, fr) = (f(0.5 * (a + m)), f(0.5 * (m + b)));
        let h = (b - a) / 12.0;
        let (l, r) = (h * (fa + 4.0 * fl + fm), h * (fm + 4.0 * fr + fb));
        let off = l + r - whole;
        if deep == 0 || off.abs() <= 15.0 * tol {
            return l + r + off / 15.0;
        }
        half(f, [a, m], [fa, fl, fm], l, 0.5 * tol, deep - 1)
            + half(f, [m, b], [fm, fr, fb], r, 0.5 * tol, deep - 1)
    }
    // eighths, so a kink in the middle is not missed
    (0..8)
        .map(|i| {
            let at = |i: i32| a + (b - a) * f64::from(i) / 8.0;
            let (a, b) = (at(i), at(i + 1));
            let v = [f(a), f(0.5 * (a + b)), f(b)];
            let whole = (b - a) / 6.0 * (v[0] + 4.0 * v[1] + v[2]);
            half(f, [a, b], v, whole, 1e-8, 26)
        })
        .sum()
}

/// A profile: `x` to the left of the path, `y` up.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Shape {
    /// From, to, height.
    Bar(f64, f64, f64),
    /// Centre, outer and inner radius (0 for a rod).
    Tube(f64, f64, f64),
    /// A polygon and its holes.
    Poly(&'static [[f64; 2]], &'static [&'static [[f64; 2]]]),
}

impl Shape {
    fn region(self, res: Resolution) -> Region {
        let q = Point2::new;
        match self {
            Self::Bar(a, b, h) => {
                let c = [q(a, 0.0), q(b, 0.0), q(b, h), q(a, h)];
                let segs = (0..4)
                    .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                    .collect();
                Region::new(segs, vec![], res).unwrap()
            }
            Self::Poly(outer, holes) => {
                let ring = |c: &[[f64; 2]]| {
                    (0..c.len())
                        .map(|i| {
                            let (a, b) = (c[i], c[(i + 1) % c.len()]);
                            Segment::line(q(a[0], a[1]), q(b[0], b[1]))
                        })
                        .collect::<Vec<_>>()
                };
                Region::new(ring(outer), holes.iter().map(|h| ring(h)).collect(), res).unwrap()
            }
            Self::Tube(c, outer, inner) => {
                let ring = |r: f64| {
                    let (a, b) = (q(c + r, 0.0), q(c - r, 0.0));
                    vec![
                        Segment::arc(q(c, 0.0), a, b, Sense::Forward),
                        Segment::arc(q(c, 0.0), b, a, Sense::Forward),
                    ]
                };
                let holes = if inner > 0.0 {
                    vec![ring(inner)]
                } else {
                    vec![]
                };
                Region::new(ring(outer), holes, res).unwrap()
            }
        }
    }

    pub(crate) fn volume(self, length: &dyn Fn(f64) -> f64) -> f64 {
        match self {
            Self::Bar(a, b, h) => {
                // the path itself is a kink
                let at = 0.0f64.clamp(a, b);
                h * (integral(length, a, at) + integral(length, at, b))
            }
            Self::Poly(outer, holes) => {
                // between two vertices the width is straight in the level
                let ring = |c: &[[f64; 2]]| {
                    let mut stops: Vec<f64> = c.iter().map(|p| p[0]).chain([0.0]).collect();
                    stops.sort_by(f64::total_cmp);
                    let (lo, hi) = c
                        .iter()
                        .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p[0]), h.max(p[0])));
                    stops
                        .windows(2)
                        .filter(|w| w[1] - w[0] > 1e-12 && w[0] >= lo && w[1] <= hi)
                        .map(|w| {
                            let wide = |d: f64| {
                                (0..c.len())
                                    .map(|i| {
                                        let (a, b) = (c[i], c[(i + 1) % c.len()]);
                                        if (a[0] < d) == (b[0] < d) {
                                            return 0.0;
                                        }
                                        let y = a[1] + (b[1] - a[1]) * (d - a[0]) / (b[0] - a[0]);
                                        if a[0] < b[0] { -y } else { y }
                                    })
                                    .sum::<f64>()
                                    .abs()
                            };
                            let (p, q) = (w[0], w[1]);
                            let (l, r) = (0.75 * p + 0.25 * q, 0.25 * p + 0.75 * q);
                            let (wl, wr) = (wide(l), wide(r));
                            let at = |d: f64| wl + (wr - wl) * (d - l) / (r - l);
                            integral(&|d| at(d) * length(d), p, q)
                        })
                        .sum::<f64>()
                };
                ring(outer) - holes.iter().map(|h| ring(h)).sum::<f64>()
            }
            Self::Tube(c, outer, inner) => {
                let disc = |r: f64| {
                    let f = |t: f64| {
                        let (sin, cos) = fmath::sin_cos(t);
                        2.0 * r * r * cos * cos * length(c + r * sin)
                    };
                    let at = fmath::asin((-c / r).clamp(-1.0, 1.0));
                    integral(&f, -FRAC_PI_2, at) + integral(&f, at, FRAC_PI_2)
                };
                disc(outer) - if inner > 0.0 { disc(inner) } else { 0.0 }
            }
        }
    }
}

pub(crate) struct Built {
    pub(crate) volume: f64,
    /// What the full check says, empty where it is clean.
    pub(crate) found: String,
    /// The places the body is said to touch itself at, each with its warning's vertex.
    pinched: Vec<(Point3, Option<Point3>)>,
    /// Its vertices.
    corners: Vec<Point3>,
    /// How many of its warnings only repeat another.
    repeats: usize,
}

fn built(path: &[Go], closed: bool, shape: Shape, proofs: Proofs) -> Result<Built, MakeError> {
    built_leaning(path, closed, shape, 0.0, proofs)
}

/// [`built`], the profile turned by `lean` about the upright through the path's start: what stands
/// to the left stands `sin(lean)` of its distance ahead as well.
pub(crate) fn built_leaning(
    path: &[Go],
    closed: bool,
    shape: Shape,
    lean: f64,
    proofs: Proofs,
) -> Result<Built, MakeError> {
    let (sin, cos) = fmath::sin_cos(lean);
    let normal = Vec3::new(cos, -sin, 0.0);
    let plane = Frame::new(Point3::ORIGIN, normal, Vec3::new(sin, cos, 0.0)).unwrap();
    built_on(path, closed, shape, &plane, proofs)
}

/// `shape` on `plane` at the start of `path`.
pub(crate) fn built_on(
    path: &[Go],
    closed: bool,
    shape: Shape,
    plane: &Frame,
    proofs: Proofs,
) -> Result<Built, MakeError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bits: Vec<Bit> = sides(path, closed).into_iter().flat_map(|s| s.1).collect();
    let on = |q: [f64; 2]| Point3::new(q[0], q[1], 0.0);
    let pieces: Vec<Piece> = bits
        .iter()
        .enumerate()
        .map(|(k, b)| {
            let to = match bits.get(k + 1) {
                Some(next) => next.at,
                None if closed => [0.0, 0.0],
                None => b.place(b.length, 0.0).0,
            };
            if b.bend == 0.0 {
                Piece::Line {
                    from: on(b.at),
                    to: on(to),
                }
            } else {
                Piece::Arc {
                    centre: on(b.place(0.0, 1.0 / b.bend).0),
                    axis: if b.bend > 0.0 {
                        UnitVec3::Z
                    } else {
                        -UnitVec3::Z
                    },
                    start: on(b.at),
                    angle: b.length * b.bend.abs(),
                }
            }
        })
        .collect();
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let made = sweep(
        &shape.region(doc.resolution()),
        plane,
        &path,
        &PathFrame::Shaped(scx_make::Shape::PLAIN),
        cx,
    )?;
    let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-9).unwrap());
    let mass = scx_mass::mass(
        &made.body,
        &spec,
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let said = made.warnings();
    let mut once = said.to_vec();
    once.sort_unstable();
    once.dedup();
    let pinched = said.iter().filter_map(|w| match (w.kind, w.entity) {
        (WarningKind::Pinched { at: [x, y, z] }, e) => {
            let vertex = match e {
                Entity::Vertex(v) => made.body.vertex(v).map(scx_brep::Vertex::point),
                _ => None,
            };
            Some((Point3::new(x.mm(), y.mm(), z.mm()), vertex))
        }
        _ => None,
    });
    Ok(Built {
        volume: mass.volume,
        pinched: pinched.collect(),
        corners: made.body.vertices().map(scx_brep::Vertex::point).collect(),
        repeats: said.len() - once.len(),
        found: if found.is_clean() {
            String::new()
        } else {
            format!("{:?}, undecided {:?}", found.list, found.undecided)
        },
    })
}

fn truth(path: &[Go], closed: bool, shape: Shape) -> f64 {
    let sides = sides(path, closed);
    shape.volume(&|d| moved(&sides, closed, d))
}

/// A half disc of radius `r` closed by its diameter.
fn half_disc(r: f64) -> Vec<Go> {
    let c = Go::Corner(FRAC_PI_2);
    vec![Go::Line(2.0 * r), c, Go::Arc(r, PI), c]
}

pub(crate) const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// A sheet 1e-4 high with a tongue on it 0.001 wide and 1 high, from 0.499 inside the path on.
const TONGUE: Shape = Shape::Poly(
    &[
        [0.0, 0.0],
        [0.5, 0.0],
        [0.5, 1.0],
        [0.499, 1.0],
        [0.499, 1e-4],
        [0.0, 1e-4],
    ],
    &[],
);

/// A bar from -7 to 0 with a bore along it.
const HOLLOW: Shape = Shape::Poly(
    &[[-7.0, 0.0], [0.0, 0.0], [0.0, 3.0], [-7.0, 3.0]],
    &[&[[-6.0, 0.5], [-6.0, 2.5], [-1.0, 2.5], [-1.0, 0.5]]],
);

/// `path` under `shape` in both modes: the full check finds nothing and the volume is the truth's.
#[track_caller]
fn right(path: &[Go], closed: bool, shape: Shape) {
    let want = truth(path, closed, shape);
    for proofs in MODES {
        let b = built(path, closed, shape, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?} {path:?} {shape:?}: {e}, truth {want}"));
        assert_eq!(b.found, "", "{proofs:?} {path:?} {shape:?}");
        assert_eq!(b.repeats, 0, "{proofs:?} {path:?} {shape:?}");
        assert!(
            (b.volume - want).abs() < 1e-8 * want,
            "{proofs:?} {path:?} {shape:?}: {} for {want}",
            b.volume
        );
    }
}

/// The profile reaches inside a corner beside an arc: a sweep cut on the plane there was short
/// (a half disc of radius 30 under a bar 14 wide by 2 % of its volume) without a word. The runs
/// meet on the parabola where they are equally far from both sides (PF11426).
#[test]
fn a_bar_round_a_half_disc_keeps_what_lies_inside_its_corners() {
    right(&half_disc(30.0), true, Shape::Bar(0.0, 14.0, 3.0));
    right(&half_disc(30.0), true, Shape::Bar(-4.0, 14.0, 3.0));
}

/// A half disc of radius 1 under a bar 0.4 to either side has one plan at every height, whichever
/// piece the sweep starts at. Outside, half a disc of radius 1.4 over a strip of 2.8 by 0.4; inside,
/// what a disc of radius 0.6 has past `y = 0.4` is left out. Cut on the planes it came to 4.015670
/// at height 1 and to 200 times 4.011060 at 200, the end of a cutting box left in the body.
#[test]
fn a_bar_round_a_small_half_disc_has_one_plan_at_every_height() {
    let left = 0.36 * fmath::acos(2.0 / 3.0) - 0.4 * 0.2_f64.sqrt();
    let plan = FRAC_PI_2 * 1.96 + 2.8 * 0.4 - left;
    let mut from_the_arc = half_disc(1.0);
    from_the_arc.rotate_left(2);
    for path in [half_disc(1.0), from_the_arc] {
        for height in [1.0, 200.0] {
            for proofs in MODES {
                let b = built(&path, true, Shape::Bar(-0.4, 0.4, height), proofs).unwrap();
                assert_eq!(b.found, "", "{proofs:?} {path:?} {height}");
                let off = (b.volume / height - plan).abs();
                assert!(
                    off < 1e-9 * plan,
                    "{proofs:?} {path:?} {height}: {}",
                    b.volume
                );
            }
        }
    }
}

/// A wall 4.093 high inside a half disc of radius 41.52, in three widths (#2714): the widest lost
/// material at its corners without a word. Whichever piece the path starts at, and whichever way it
/// runs, what is left open is the piece of a disc of radius `41.52 - width` past the line `width`
/// inside the diameter.
#[test]
fn a_wall_inside_a_half_disc_is_whole_from_either_end_and_either_way_round() {
    let (big, height) = (41.52, 4.093);
    for (width, volume) in [(2.0, 1688.8011), (10.0, 7232.2026), (18.668, 10776.5518)] {
        let r = big - width;
        let open = r * r * fmath::acos(width / r) - width * (r * r - width * width).sqrt();
        let want = height * (FRAC_PI_2 * big * big - open);
        assert!((want - volume).abs() < 5e-5, "{width}: {want}");
        for turn in [1.0, -1.0] {
            let c = Go::Corner(turn * FRAC_PI_2);
            let (line, arc) = (Go::Line(2.0 * big), Go::Arc(big, turn * PI));
            let wall = if turn > 0.0 {
                Shape::Bar(0.0, width, height)
            } else {
                Shape::Bar(-width, 0.0, height)
            };
            for path in [[line, c, arc, c], [arc, c, line, c]] {
                for proofs in MODES {
                    let b = built(&path, true, wall, proofs).unwrap();
                    assert_eq!(b.found, "", "{proofs:?} {path:?} {width}");
                    assert_eq!(b.repeats, 0, "{proofs:?} {path:?} {width}");
                    let off = (b.volume - want).abs();
                    assert!(
                        off < 1e-8 * want,
                        "{proofs:?} {path:?} {width}: {} for {want}",
                        b.volume
                    );
                }
            }
        }
    }
}

/// A round profile outside the path that only touches it: the plane is exact there, and the
/// rounding of its reach, some 1e-15 inside, is no ground to refuse the corner.
#[test]
fn a_round_profile_that_touches_the_path_from_outside_is_cut_on_the_plane() {
    let (arc, c) = (Go::Arc(40.0, -1.2), Go::Corner(FRAC_PI_2));
    let rod = Shape::Tube(-2.0, 2.0, 0.0);
    for path in [[arc, c, Go::Line(20.0)], [Go::Line(20.0), c, arc]] {
        let want = truth(&path, false, rod);
        for proofs in MODES {
            let b = built(&path, false, rod, proofs).unwrap();
            assert_eq!(b.found, "", "{proofs:?} {path:?}");
            let off = (b.volume - want).abs();
            assert!(off < 1e-8 * want, "{proofs:?} {path:?}: {}", b.volume);
        }
    }
}

/// A leaning profile round an arc, a line of length 1 and a line back: the plane at the first
/// corner would cut what is swept on past the second one, where nothing else is (0.0403 of
/// 83.1943, silently). Refused by name.
#[test]
fn a_leaning_profile_cut_past_the_next_corner_is_refused_by_name() {
    let path = [
        Go::Arc(2.1, 1.2),
        Go::Corner(FRAC_PI_2),
        Go::Line(1.0),
        Go::Corner(-FRAC_PI_2),
        Go::Line(15.0),
    ];
    let leaning = Shape::Poly(&[[-2.0, 0.0], [1.0, 0.0], [2.0, 1.5], [-1.0, 1.5]], &[]);
    for proofs in MODES {
        let made = built(&path, false, leaning, proofs);
        let named = matches!(
            made,
            Err(MakeError::Unsupported(
                scx_make::Unsupported::CornerCurved { corner: 0 }
            ))
        );
        assert!(named, "{proofs:?}: {:?}", made.map(|b| b.volume));
    }
}

/// The same where the arc bends away from the line: the parabola opens the other way.
#[test]
fn a_bar_past_an_arc_that_bends_away_keeps_what_lies_inside_the_corner() {
    let path = [Go::Line(24.0), Go::Corner(FRAC_PI_2), Go::Arc(33.0, -1.4)];
    right(&path, false, Shape::Bar(0.0, 9.0, 4.0));
}

/// The little there is of a profile at the level the flat cut loses the most at: a tongue 0.001
/// wide beside a tight arc, 7.3e-5 of 2.1.
#[test]
fn a_thin_tongue_past_a_tight_arc_keeps_what_lies_inside_the_corner() {
    let c = Go::Corner(FRAC_PI_2);
    right(
        &[Go::Line(2000.0), c, Go::Arc(2.0, FRAC_PI_2)],
        false,
        TONGUE,
    );
    right(
        &[Go::Arc(2.0, FRAC_PI_2), c, Go::Line(2000.0)],
        false,
        TONGUE,
    );
}

/// Two arcs of unlike radii meet on an ellipse; the profile is a ring, its hole's walls cut there
/// too.
#[test]
fn a_tube_past_a_corner_between_two_arcs_keeps_what_lies_inside_it() {
    let path = [
        Go::Arc(33.0, 1.1),
        Go::Corner(FRAC_PI_2),
        Go::Arc(47.0, 0.9),
    ];
    right(&path, false, Shape::Tube(0.0, 6.0, 5.0));
}

/// The pin's `a_sweep_round_a_half_disc_keeps_the_corners_between_the_line_and_the_arc` (its
/// #40620): a half disc of radius 41.52 under bars from the path in, on both sides of it and away
/// from it, a rod, and a bar wider than half the radius, which fills it. One solid, its faces the
/// walls and two caps: nothing is left of the corners' cuts.
#[test]
fn the_half_disc_of_the_pin_s_issue_is_whole_under_every_profile() {
    let r = 41.52;
    right(&half_disc(r), true, Shape::Bar(0.0, 18.668, 4.093));
    right(&half_disc(r), true, Shape::Bar(-3.0, 18.668, 4.093));
    right(&half_disc(r), true, Shape::Bar(5.0, 12.0, 4.093));
    right(&half_disc(r), true, Shape::Tube(9.0, 4.0, 0.0));
    right(&half_disc(r), true, Shape::Bar(0.0, 0.7 * r, 4.093));
}

/// The pin's `a_sweep_meets_beside_an_arc_that_bends_away_and_between_two_arcs`.
#[test]
fn a_bar_is_whole_beside_an_arc_that_bends_away_and_between_two_arcs() {
    let bar = Shape::Bar(0.0, 8.0, 5.0);
    let c = Go::Corner(FRAC_PI_2);
    right(&[Go::Line(20.0), c, Go::Arc(30.0, -FRAC_PI_2)], false, bar);
    // up at (30, 30), then round (30, -20) back to the left: a quarter turn at the corner
    right(
        &[Go::Arc(30.0, FRAC_PI_2), c, Go::Arc(50.0, 1.0)],
        false,
        bar,
    );
}

/// The pin's `a_sweep_joins_where_its_mitre_is_a_hair_off_the_plane`: a line and two arcs, the
/// second corner's curve 6e-5 off the plane halving it. The pin cuts that one on the plane; one
/// law holds here. Its volume is the pin's, 759.1232960058.
#[test]
fn a_corner_whose_curve_is_a_hair_off_the_plane_is_cut_on_the_curve() {
    let path = [
        Go::Line(43.112_072_006_282_77),
        Go::Corner(-1.005_872_103_990_828_7),
        Go::Arc(118.412_374_807_527_5, 0.042_011_210_042_177_86),
        Go::Corner(1.137_348_983_262_101_5),
        Go::Arc(113.915_570_409_646_73, 0.250_984_348_303_625),
    ];
    let bar = Shape::Bar(
        -1.563_640_601_702_376_3,
        0.856_084_613_184_390_4,
        4.082_567_013_570_767,
    );
    assert!((truth(&path, false, bar) - 759.123_296_005_8).abs() < 1e-6);
    right(&path, false, bar);
}

/// The pin's `a_sweep_with_a_mitre_near_the_plane_is_checked_where_it_is_made`: an arc of radius
/// 20,000, nearly straight, and one of 100.
#[test]
fn a_bar_past_a_nearly_straight_arc_is_cut_on_the_curve() {
    for r in [2e4, 100.0] {
        let path = [Go::Line(40.0), Go::Corner(FRAC_PI_2), Go::Arc(r, 40.0 / r)];
        right(&path, false, Shape::Bar(0.0, 8.0, 3.0));
    }
}

/// The pin's `a_sweep_round_a_circle_closed_by_a_short_chord_keeps_both_its_ends`: a circle of
/// radius 20 closed by a chord 1 long.
#[test]
fn a_bar_round_a_circle_closed_by_a_short_chord_is_whole() {
    let half = fmath::asin(0.025);
    let c = Go::Corner(half);
    let path = [Go::Line(1.0), c, Go::Arc(20.0, 2.0 * PI - 2.0 * half), c];
    right(&path, true, Shape::Bar(0.0, 15.0, 4.0));
}

/// The pin's `a_sweep_fills_an_outline_whose_sides_end_facing_each_other`: a quarter disc and a
/// tombstone under a bar wider than half their height.
#[test]
fn a_bar_fills_an_outline_whose_sides_end_facing_each_other() {
    let c = Go::Corner(FRAC_PI_2);
    let quarter = |r: f64| vec![Go::Line(r), c, Go::Arc(r, FRAC_PI_2), c, Go::Line(r), c];
    for r in [8.0, 6.0] {
        right(&quarter(r), true, Shape::Bar(0.0, 0.6 * r, 3.0));
    }
    let arch = [
        Go::Line(30.0),
        c,
        Go::Arc(10.0, FRAC_PI_2),
        Go::Line(20.0),
        c,
        Go::Line(10.0),
        c,
    ];
    // two of its sides face each other all along: refused by name, as before the curve (the volume
    // is 835.619449)
    for proofs in MODES {
        let made = built(&arch, true, Shape::Bar(0.0, 6.0, 3.0), proofs);
        let named = matches!(
            made,
            Err(MakeError::Unsupported(
                scx_make::Unsupported::CornerWallLost { piece: 1 }
            ))
        );
        assert!(named, "{proofs:?}: {:?}", made.map(|b| b.volume));
    }
}

/// A corner of 5 degrees between a line and an arc of radius 3, under a bar 2 wide: the volume up to
/// the plane halving the corner is within 1e-6 of the right one, 66.937933077, so the place where
/// the runs meet is asked as well. The bar's inner side runs on `y = 2` beside the line and on the
/// circle of radius 1 about the arc's centre; the two cross 0.1108 back along the line, 0.0235
/// farther than the plane.
#[test]
fn a_small_corner_s_runs_meet_where_their_walls_cross() {
    let (r, d) = (3.0, 2.0);
    let corner = 5.0_f64.to_radians();
    let (sin, cos) = fmath::sin_cos(corner);
    let back = r * sin - ((r - d) * (r - d) - (d - r * cos) * (d - r * cos)).sqrt();
    assert!(
        (back - d * fmath::tan(0.5 * corner) - 0.023_5).abs() < 1e-4,
        "{back}"
    );
    let (line, arc, turn) = (Go::Line(20.0), Go::Arc(r, 1.2), Go::Corner(corner));
    // the corner, and the unit direction from it back along the line and that to the inside
    let (sin, cos) = fmath::sin_cos(1.2);
    let (out_sin, out_cos) = fmath::sin_cos(1.2 + corner);
    for (path, at, along, inside) in [
        ([line, turn, arc], [20.0, 0.0], [-1.0, 0.0], [0.0, 1.0]),
        (
            [arc, turn, line],
            [r * sin, r * (1.0 - cos)],
            [out_cos, out_sin],
            [-out_sin, out_cos],
        ),
    ] {
        right(&path, false, Shape::Bar(0.0, d, 1.5));
        for proofs in MODES {
            let b = built(&path, false, Shape::Bar(0.0, d, 1.5), proofs).unwrap();
            for z in [0.0, 1.5] {
                let on = |k: usize| at[k] + along[k] * back + inside[k] * d;
                let want = Point3::new(on(0), on(1), z);
                let off = b.corners.iter().map(|c| c.distance(want));
                let off = off.fold(f64::INFINITY, f64::min);
                assert!(off < 1e-6, "{proofs:?} {path:?}: {off:e} from {want:?}");
            }
        }
    }
}

/// A bar as wide as the arc's radius, which bends away and ends soon: near the corner a part of the
/// straight run lies past the arc's free end, beside no point of it. It is cut on the curve there
/// too, or a tongue of it would stay out past that end. solidcore builds the same, 86.238223434.
///
/// The reference: the line `y = d` keeps what is left of its crossing with the circle of radius
/// `r + d` about the arc's centre, and the arc what it turns on past the crossing.
#[test]
fn a_run_is_cut_on_the_curve_past_the_other_side_s_free_end_too() {
    let (r, turn, corner) = (3.0, 1.2, 150.0_f64.to_radians());
    let (sin, cos) = fmath::sin_cos(corner);
    let (x, y) = (20.0 + r * sin, -r * cos);
    let length = |d: f64| {
        let out = r + d;
        let back = (out * out - (d - y) * (d - y)).sqrt();
        let turned = corner + FRAC_PI_2 - (PI - fmath::asin((d - y) / out));
        x - back + out * (turn - turned)
    };
    let want = 1.5 * integral(&length, 0.0, 3.0);
    assert!((want - 86.238_223_434).abs() < 1e-8, "{want}");
    let path = [Go::Line(20.0), Go::Corner(corner), Go::Arc(r, -turn)];
    for proofs in MODES {
        let b = built(&path, false, Shape::Bar(0.0, 3.0, 1.5), proofs).unwrap();
        assert_eq!(b.found, "", "{proofs:?}");
        assert!((b.volume - want).abs() < 1e-8 * want, "{}", b.volume);
    }
}

/// A tube round a half disc whose sizes meet: its bore reaches half the disc's radius in, so the
/// bore's wall touches itself in one point, halfway up the disc. That is the part asked for: it is
/// built, and says so once, naming the vertex there (PF8581). solidcore builds it too.
#[test]
fn a_tube_that_touches_itself_in_one_point_is_built_and_says_so_once() {
    let b = built(
        &half_disc(3.0),
        true,
        Shape::Tube(0.0, 2.0, 1.5),
        Proofs::Sample,
    )
    .unwrap();
    assert!((b.volume - 80.292_950_556).abs() < 1e-7, "{}", b.volume);
    let [(at, vertex)] = b.pinched[..] else {
        panic!("{:?}", b.pinched);
    };
    let place = Point3::new(3.0, 1.5, 0.0);
    assert!(at.distance(place) < 1e-6, "{at:?}");
    assert!(vertex.is_some_and(|v| v.distance(at) < 1e-6), "{vertex:?}");
}

/// The arc may come after a short line: the walls meet on the plane as far as the line reaches and
/// on the curve from there. The cut on the plane was refused there (PF10913's guard).
#[test]
fn a_corner_a_short_line_before_an_arc_is_cut_on_the_curve() {
    for (short, r) in [(0.5, 8.0), (1.0, 40.0)] {
        let path = [
            Go::Line(15.0),
            Go::Corner(FRAC_PI_2),
            Go::Line(short),
            Go::Arc(r, 1.2),
        ];
        right(&path, false, Shape::Bar(-1.0, 2.0, 1.5));
    }
}

/// A side shorter than its mitre, then the other way: the runs' meeting curve leaves the side by
/// its far end, where it is another curve. No cut there is known to be right: refused by name.
#[test]
fn a_corner_whose_curve_passes_a_short_side_s_end_is_refused_by_name() {
    let path = [
        Go::Arc(90.0, 0.4),
        Go::Corner(FRAC_PI_2),
        Go::Line(4.0),
        Go::Corner(-FRAC_PI_2),
        Go::Line(25.0),
    ];
    for proofs in MODES {
        let made = built(&path, false, Shape::Bar(5.0, 9.0, 3.0), proofs);
        let named = matches!(
            made,
            Err(MakeError::Unsupported(
                scx_make::Unsupported::CornerCurved { corner: 0 }
            ))
        );
        assert!(named, "{proofs:?}: {:?}", made.map(|b| b.volume));
    }
}

/// An arc that turns back past the plane halving the corner: the cut there takes its end off
/// (R 40 beside a line at 175 degrees, by 1.6e-3 of the volume). At 120
/// degrees the cut does not reach so far round the same arc, and it is built.
#[test]
fn an_arc_that_turns_back_behind_the_corner_is_refused_by_name() {
    let outside = Shape::Bar(-3.0, 0.0, 1.5);
    let path = |deg: f64| {
        let c = Go::Corner(deg.to_radians());
        vec![Go::Line(20.0), c, Go::Arc(40.0, 1.2)]
    };
    for proofs in MODES {
        assert!(
            matches!(
                built(&path(175.0), false, outside, proofs),
                Err(MakeError::Unsupported(
                    scx_make::Unsupported::CornerCurved { corner: 0 }
                ))
            ),
            "{proofs:?}"
        );
        let b = built(&path(120.0), false, outside, proofs).unwrap();
        let want = truth(&path(120.0), false, outside);
        assert_eq!(b.found, "", "{proofs:?}");
        assert!(
            (b.volume - want).abs() < 1e-8 * want,
            "{proofs:?}: {} for {want}",
            b.volume
        );
    }
}

/// What the flat cut builds right is built as before: the profile outside the corner, arcs that
/// mirror each other in the plane, corners between lines away from an arc, and a bar from the
/// path in whose short side ends inside the mitre: what is cut from either run lies in the other.
#[test]
fn a_corner_whose_walls_meet_on_the_plane_is_built() {
    let c = Go::Corner(FRAC_PI_2);
    let outside = Shape::Bar(-7.0, 0.0, 3.0);
    let across = Shape::Bar(-4.0, 6.0, 3.0);
    for proofs in MODES {
        for (path, closed, shape) in [
            (half_disc(30.0), true, outside),
            (vec![Go::Line(24.0), c, Go::Arc(33.0, 1.1)], false, outside),
            (vec![Go::Line(24.0), c, Go::Arc(33.0, 1.1)], false, HOLLOW),
            (
                vec![Go::Arc(33.0, 1.1), c, Go::Arc(33.0, 1.1)],
                false,
                Shape::Tube(0.0, 6.0, 5.0),
            ),
            (vec![Go::Line(24.0), c, Go::Arc(33.0, -1.4)], false, outside),
            (
                vec![Go::Arc(33.0, 1.1), c, Go::Arc(33.0, 1.1)],
                false,
                across,
            ),
            (
                vec![Go::Arc(33.0, -0.8), c, Go::Arc(33.0, -0.8)],
                false,
                across,
            ),
            (
                vec![Go::Line(24.0), c, Go::Line(18.0), Go::Arc(33.0, 0.7)],
                false,
                across,
            ),
            (
                vec![Go::Line(15.0), c, Go::Line(0.5), Go::Arc(8.0, 1.2)],
                false,
                Shape::Bar(0.0, 2.0, 1.5),
            ),
            // (the curve within the resolution of the plane)
            (
                vec![Go::Line(40.0), c, Go::Arc(36_000.0, 40.0 / 36_000.0)],
                false,
                Shape::Bar(-1.0, 1.0, 3.0),
            ),
        ] {
            let b = built(&path, closed, shape, proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} {path:?} {shape:?}: {e}"));
            assert_eq!(b.found, "", "{proofs:?} {path:?}");
            let want = truth(&path, closed, shape);
            assert!(
                (b.volume - want).abs() < 1e-8 * want,
                "{proofs:?} {path:?} {shape:?}: {} for {want}",
                b.volume
            );
        }
    }
}

/// The reference itself, against closed forms: a half disc of radius `r` moved `d` in is the
/// line `y = d` and an arc of radius `r - d`, which cross `sqrt((r - d)^2 - d^2)` either side.
#[test]
fn the_reference_is_the_half_disc_s_closed_form() {
    let (r, w, h) = (30.0f64, 14.0f64, 3.0f64);
    let left = {
        let (q, d) = (r - w, w);
        let x = ((q - d) * (q + d)).sqrt();
        q * q * fmath::acos(d / q) - d * x
    };
    let want = h * (FRAC_PI_2 * r * r - left);
    let got = truth(&half_disc(r), true, Shape::Bar(0.0, w, h));
    assert!((got - want).abs() < 1e-6 * want, "{got} for {want}");
}
