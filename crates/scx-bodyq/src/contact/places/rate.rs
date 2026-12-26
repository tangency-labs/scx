// Written for solidcorex. Apache-2.0.
//! The rate of a gap under a small motion of the second body.
//!
//! For one nearest pair with the unit direction `n` from the first body's point to the second's
//! point `b`, moving the second body by a shift `t` and a small turn `w` about `o` changes the
//! distance at the rate `n . (t + w x (b - o))`. As `n . (w x n) = 0`, `b` may be any point of the
//! line through the pair, so the first body's point serves as well.
//!
//! A run and an area hold many pairs, and the rate is the least over them. Along a curve it is the
//! least of a function of one parameter, found by halving ([`least_over`]). Over an area it is on
//! the area's boundary: `n` is constant on a plane, and along a ruling of a cylinder or a cone,
//! where the function is linear, so it has no least value inside. On a sphere it may be inside, at
//! the one point the closed form gives ([`Way::Ball`]), and on a torus anywhere, so there the
//! bracket may stay open ([`Way::Tube`]).
//!
//! All that is so for the pairs that are nearest. Those listed are the ones that may be, by the
//! rounding of the coordinates, so the rate is at least the least over all of them. It is at most
//! the least over a tie ([`Tied`]) where that is what is nearest, and any pair in no tie may be
//! nearest alone: the upper end is the greatest of all these.

use core::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

use scx_brep::{Brep, Entity, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};

use super::super::{ROUND, exact};
use super::Place;
use super::shape::Shape;
use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::{edge_foot, face_foot};

/// The most cuts [`least_over`] makes. A smooth function settles in some 50; one that does not is
/// answered by the bracket reached.
const CUTS: usize = 4096;

/// The width a least value is found to, as a share of the numbers it is made of.
const FINE: f64 = 64.0 * f64::EPSILON;

/// A small motion of the second body: the shift `t` and then the turn `w` about a point, both per
/// unit of the motion.
///
/// The rate of a gap is per unit of the motion as it is given: per millimetre for a shift along a
/// unit vector, per radian for a turn along a unit vector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SmallMotion {
    /// The shift.
    pub shift: Vec3,
    /// The turn: its axis times its angle in radians, counter-clockwise about the axis.
    pub turn: Vec3,
    /// A point the turn leaves in place.
    pub about: Point3,
}

impl SmallMotion {
    /// A shift alone.
    #[must_use]
    pub const fn shifted(shift: Vec3) -> Self {
        Self {
            shift,
            turn: Vec3::ZERO,
            about: Point3::ORIGIN,
        }
    }

    /// A turn alone, about the line through `about` along `turn`.
    #[must_use]
    pub const fn turned(turn: Vec3, about: Point3) -> Self {
        Self {
            shift: Vec3::ZERO,
            turn,
            about,
        }
    }

    /// The opposite motion.
    #[must_use]
    pub fn opposite(&self) -> Self {
        Self {
            shift: -self.shift,
            turn: -self.turn,
            about: self.about,
        }
    }

    /// The velocity of the point `p` of the second body.
    #[must_use]
    pub fn velocity(&self, p: Point3) -> Vec3 {
        self.shift + self.turn.cross(p - self.about)
    }

    fn is_finite(&self) -> bool {
        self.shift.is_finite() && self.turn.is_finite() && self.about.is_finite()
    }

    /// The size of the numbers a rate at a point `reach` from the turn's centre is made of.
    fn size(&self, reach: f64) -> f64 {
        self.shift.length() + self.turn.length() * reach
    }
}

/// An enclosure of a rate, which may be of either sign: at least `lower` and at most `upper`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RateBracket {
    lower: f64,
    upper: f64,
}

impl RateBracket {
    /// The rate is at least this.
    #[must_use]
    pub const fn lower(&self) -> f64 {
        self.lower
    }

    /// The rate is at most this.
    #[must_use]
    pub const fn upper(&self) -> f64 {
        self.upper
    }

    /// `upper - lower`.
    #[must_use]
    pub fn width(&self) -> f64 {
        self.upper - self.lower
    }
}

/// How fast a gap changes for a small motion and for the opposite one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GapRate {
    /// For the motion.
    pub along: RateBracket,
    /// For the opposite motion.
    pub against: RateBracket,
}

/// The pairs of points of a place, or a part of them, with their normals.
#[derive(Debug, Clone)]
pub(super) struct Track {
    pub(super) way: Way,
    /// How far, in millimetres, a point or an end of it may lie from the true one.
    pub(super) off: f64,
    /// How far its unit normal may lie from the true one.
    pub(super) skew: f64,
    /// The tie its pairs are proved to be in, `None` where any one may be nearest alone.
    pub(super) tie: Option<Tied>,
    /// Whether its pairs are proved to be there, on both trims. One that is not says nothing of a
    /// tie others are proved to be in: it is in that, or it is no pair.
    pub(super) sure: bool,
    /// Its pairs are no nearer than this.
    pub(super) from: f64,
}

/// Pairs proved to be equally far apart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Tied {
    /// Those of one find of a place, by its number.
    Of(usize),
    /// All that are exactly this far apart.
    Gap(f64),
}

/// How the pairs of a [`Track`] lie.
#[derive(Debug, Clone)]
pub(super) enum Way {
    /// One pair.
    Point {
        /// The unit normal, from the first body to the second.
        n: Vec3,
        /// A point of the line through the pair.
        at: Point3,
    },
    /// Pairs along a curve, with one normal.
    Along {
        n: Vec3,
        curve: Curve,
        from: f64,
        to: f64,
    },
    /// Pairs round an axis, the normal turning with them.
    Round {
        centre: Point3,
        /// Two unit vectors square to the axis and to each other, and the axis, right-handed.
        axes: [Vec3; 3],
        radius: f64,
        /// The normal's parts away from the axis and along it.
        n: [f64; 2],
        from: f64,
        to: f64,
    },
    /// Pairs along a curve on a shape, with the shape's normal times `sign`.
    Bent {
        shape: Shape,
        sign: f64,
        curve: Curve,
        from: f64,
        to: f64,
    },
    /// The inside of an area of two concentric spheres, the normal `sign` times the direction from
    /// the centre.
    Ball {
        centre: Point3,
        radius: f64,
        sign: f64,
        covers: Vec<Cover>,
    },
    /// The inside of an area of two tori about one circle, the normal `sign` times the direction
    /// from the circle.
    Tube {
        centre: Point3,
        axes: [Vec3; 3],
        major: f64,
        minor: f64,
        sign: f64,
        covers: Vec<Cover>,
    },
    /// A touch with no common normal.
    Bare { a: Entity, b: Entity },
}

/// A face or an edge, kept to ask whether it holds a point.
#[derive(Clone)]
pub(super) struct Cover {
    pub(super) body: Brep,
    pub(super) entity: Entity,
}

impl core::fmt::Debug for Cover {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "Cover({})", self.entity)
    }
}

impl Cover {
    /// Whether the foot of `p` lies in it, `None` where it is on the border but for a rounding. A
    /// vertex is the foot of every point.
    fn holds(&self, p: Point3) -> Option<bool> {
        // perf: a closed form on the kinds an area is found on, once a rate and side
        let (mut own, stop) = (Budget::unlimited(), Stop::new());
        match self.entity {
            Entity::Face(f) => {
                let foot = self
                    .body
                    .face(f)
                    .and_then(|f| face_foot(f, p, &mut own, &stop).ok());
                match foot.and_then(|f| f.side) {
                    Some(UvSide::Inside) => Some(true),
                    Some(UvSide::Near) => None,
                    _ => Some(false),
                }
            }
            Entity::Edge(e) => {
                let e = self.body.edge(e)?;
                let [start, end] = e.ends();
                if start == end {
                    return Some(true);
                }
                // (its ends are not told from its inside here)
                match edge_foot(e, p, &mut own, &stop) {
                    Ok(Some(_)) => None,
                    _ => Some(false),
                }
            }
            _ => Some(true),
        }
    }

    /// Whether all of `covers` hold `p`, as [`Self::holds`].
    fn all_hold(covers: &[Self], p: Point3) -> Option<bool> {
        let mut all = Some(true);
        for c in covers {
            match c.holds(p) {
                Some(true) => {}
                Some(false) => return Some(false),
                None => all = None,
            }
        }
        all
    }
}

/// The tie a track counts to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    /// None.
    Alone,
    /// One of a place, or of all places at one distance.
    Tie(Option<usize>, u64),
}

/// The rates of tracks that may be nearest, for one motion.
struct Rates {
    /// The least of all.
    lower: f64,
    /// The greatest of those that may be nearest alone.
    upper: f64,
    /// For each tie the least upper end of what is proved to be in it, and the greatest rate in it.
    ties: BTreeMap<Key, [f64; 2]>,
}

impl Default for Rates {
    fn default() -> Self {
        Self {
            lower: f64::INFINITY,
            upper: f64::NEG_INFINITY,
            ties: BTreeMap::new(),
        }
    }
}

impl Rates {
    /// Takes in a track of the tie `key`, `sure` where it is proved to be in it, whose least rate is `x`, and `y` for the opposite motion.
    fn take(&mut self, (key, sure): (Key, bool), x: Ivl, y: Ivl) {
        // an area that holds neither has its least and its greatest at its border
        if x.lo == f64::INFINITY && y.lo == f64::INFINITY {
            return;
        }
        self.lower = self.lower.min(x.lo);
        // the greatest is the opposite of the least the other way
        match key {
            Key::Alone => self.upper = self.upper.max(-y.lo),
            Key::Tie(..) => {
                let none = [f64::INFINITY, f64::NEG_INFINITY];
                let [least, most] = self.ties.entry(key).or_insert(none);
                if sure {
                    *least = least.min(x.hi);
                }
                *most = most.max(-y.lo);
            }
        }
    }

    /// The rate of the gap: at least the least of all, and at most the greatest of those that may
    /// be nearest, where those of a tie are nearest together or not at all.
    fn bracket(&self) -> Ivl {
        // a tie nothing is proved to be in counts as pairs that may be nearest alone
        let tied = self.ties.values().map(|&[least, most]| match () {
            () if most == f64::NEG_INFINITY => least,
            () => least.min(most),
        });
        Ivl::new(self.lower, tied.fold(self.upper, f64::max))
    }
}

/// The rate of a gap of at most `most` whose nearest places are `places`
/// ([`super::NearestPlaces::rate`]).
pub(super) fn gap_rate<'p>(
    places: impl Iterator<Item = &'p Place>,
    most: f64,
    motion: &SmallMotion,
) -> Result<GapRate, BodyqError> {
    let not_finite = BodyqError::Refused(BodyqRefusal::NotFinite);
    if !motion.is_finite() {
        return Err(not_finite);
    }
    let back = motion.opposite();
    let mut rates = [Rates::default(), Rates::default()];
    for (at, place) in places.enumerate() {
        // a place holds what is stored beside its nearest pair too, which may be farther than the gap
        let near = |t: &&Track| t.from <= most;
        let any = place.tracks.iter().any(|t| near(&t));
        for track in place.tracks.iter().filter(|t| !any || near(t)) {
            let [x, y] = [track.least(motion)?, track.least(&back)?];
            let key = match track.tie {
                None => Key::Alone,
                Some(Tied::Gap(d)) => Key::Tie(None, d.to_bits()),
                Some(Tied::Of(find)) => Key::Tie(Some(at), find as u64),
            };
            let [along, against] = &mut rates;
            along.take((key, track.sure), x, y);
            against.take((key, track.sure), y, x);
        }
    }
    let [along, against] = rates.map(|r| r.bracket());
    let bracket = |x: Ivl| {
        x.is_finite()
            .then_some(RateBracket {
                lower: x.lo,
                upper: x.hi,
            })
            .ok_or(not_finite)
    };
    Ok(GapRate {
        along: bracket(along)?,
        against: bracket(against)?,
    })
}

impl Track {
    /// An enclosure of the least rate over the pairs.
    fn least(&self, m: &SmallMotion) -> Result<Ivl, BodyqError> {
        let (reach, x) = match &self.way {
            Way::Bare { a, b } => {
                return Err(BodyqError::Refused(BodyqRefusal::NoCommonNormal {
                    a: *a,
                    b: *b,
                }));
            }
            Way::Point { n, at } => (
                at.distance(m.about),
                level(m, exact(*n), exact(*at - m.about)),
            ),
            Way::Along { n, curve, from, to } => {
                let n = exact(*n);
                // the point enters by its part along n x w alone
                let across = n.cross(exact(m.turn));
                let base = n.dot(exact(m.shift));
                let o = exact(m.about.to_vec());
                let f = |t: Ivl| {
                    let j = curve.enclose_derivs_over::<1>(t);
                    let [d] = j.d;
                    Some((base + (j.point.to_vec() - o).dot(across), d.dot(across)))
                };
                let far = reach_of(curve, *from, *to, m.about);
                (far, least_over(f, *from, *to, m.size(far)))
            }
            Way::Round {
                centre,
                axes: [ex, ey, a],
                radius,
                n: [away, up],
                from,
                to,
            } => {
                let (ex, ey, a) = (exact(*ex), exact(*ey), exact(*a));
                let (away, up, r) = (Ivl::from(*away), Ivl::from(*up), Ivl::from(*radius));
                let (t, w) = (exact(m.shift), exact(m.turn));
                let q = exact(*centre - m.about);
                // with e the direction from the axis, n = away e + up a and b = centre + r e: the
                // rate is a constant and a part linear in e
                let still = a.dot(t) * up + q.dot(a.cross(w)) * up;
                let turning = t * away + w.cross(q) * away + a.cross(w) * (r * up);
                let (vx, vy) = (ex.dot(turning), ey.dot(turning));
                let f = |phi: Ivl| {
                    let (s, c) = phi.sin_cos();
                    Some((still + vx * c + vy * s, vy * c - vx * s))
                };
                let far = centre.distance(m.about) + radius;
                (far, least_over(f, *from, *to, m.size(far)))
            }
            Way::Bent {
                shape,
                sign,
                curve,
                from,
                to,
            } => {
                let sign = Ivl::from(*sign);
                let (t, w) = (exact(m.shift), exact(m.turn));
                let o = exact(m.about.to_vec());
                let f = |at: Ivl| {
                    let j = curve.enclose_derivs_over::<1>(at);
                    let [d] = j.d;
                    let near = shape.near(j.point.to_vec());
                    let bend = near.bend?;
                    let n = bend.n * sign;
                    let dn = bend.times(d) * sign;
                    let q = j.point.to_vec() - o;
                    let value = n.dot(t) + q.dot(n.cross(w));
                    let slope = dn.dot(t) + d.dot(n.cross(w)) + q.dot(dn.cross(w));
                    Some((value, slope))
                };
                let far = reach_of(curve, *from, *to, m.about);
                (far, least_over(f, *from, *to, m.size(far)))
            }
            Way::Ball {
                centre,
                radius,
                sign,
                covers,
            } => {
                let far = centre.distance(m.about) + radius;
                let v = m.velocity(*centre);
                let least = -v.length();
                let inside = v.normalized().map_or(Some(true), |v| {
                    Cover::all_hold(covers, *centre - v.as_vec() * (sign * radius))
                });
                match inside {
                    Some(true) => (far, Ivl::from(least)),
                    None => {
                        let least = self.widened(Ivl::from(least), m, far);
                        return Ok(Ivl::new(least.lo, f64::INFINITY));
                    }
                    // the function has no other least value on the sphere, so the area's is on its
                    // boundary, which other tracks hold
                    Some(false) => return Ok(Ivl::new(f64::INFINITY, f64::INFINITY)),
                }
            }
            Way::Tube { .. } => return Ok(self.tube(m)),
        };
        Ok(self.widened(x, m, reach))
    }

    /// `x` widened by what the points and the normal may be off, and by rounding, `reach` the
    /// distance of the farthest point from the turn's centre.
    fn widened(&self, x: Ivl, m: &SmallMotion, reach: f64) -> Ivl {
        let by = self.skew * m.size(reach)
            + self.off * m.turn.length()
            + ROUND * m.size(reach + m.about.to_vec().length());
        x + Ivl::new(-by, by)
    }

    /// [`Self::least`] of a [`Way::Tube`]: a lower bound over the whole torus, reached where the
    /// two faces hold the point it is at.
    fn tube(&self, m: &SmallMotion) -> Ivl {
        let Way::Tube {
            centre,
            axes: [ex, ey, a],
            major,
            minor,
            sign,
            covers,
        } = &self.way
        else {
            return Ivl::whole();
        };
        let (x, y, z) = (exact(*ex), exact(*ey), exact(*a));
        let (t, w, q) = (exact(m.shift), exact(m.turn), exact(*centre - m.about));
        let (big, sign_i) = (Ivl::from(*major), Ivl::from(*sign));
        // round the axis the least is where the turning part points straight back
        let parts = |theta: Ivl| {
            let (s, c) = theta.sin_cos();
            let (away, up) = (c * sign_i, s * sign_i);
            let still = z.dot(t) * up + q.dot(z.cross(w)) * up;
            let turning = t * away + w.cross(q) * away + z.cross(w) * (big * up);
            (still, x.dot(turning), y.dot(turning))
        };
        let f = |theta: Ivl| {
            let (still, vx, vy) = parts(theta);
            Some((still - (vx.square() + vy.square()).sqrt(), Ivl::whole()))
        };
        let far = centre.distance(m.about) + major + minor;
        let turn = core::f64::consts::TAU;
        let (least, at) = least_at(f, 0.0, turn, m.size(far));
        let least = self.widened(least, m, far);
        let (_, vx, vy) = parts(Ivl::from(at));
        let back = fmath::atan2(-vy.mid(), -vx.mid());
        let e = *ex * fmath::cos(back) + *ey * fmath::sin(back);
        let p = *centre + e * (major + minor * fmath::cos(at)) + *a * (minor * fmath::sin(at));
        if Cover::all_hold(covers, p) == Some(true) {
            least
        } else {
            Ivl::new(least.lo, f64::INFINITY)
        }
    }
}

/// The rate at a pair with normal `n` through the point `q` from the turn's centre.
fn level(m: &SmallMotion, n: Vec3<Ivl>, q: Vec3<Ivl>) -> Ivl {
    n.dot(exact(m.shift)) + q.dot(n.cross(exact(m.turn)))
}

/// How far the points of `curve` over `from..to` are from `o` at most.
fn reach_of(curve: &Curve, from: f64, to: f64, o: Point3) -> f64 {
    let p = curve.point_over(Ivl::new(from, to)).to_vec() - exact(o.to_vec());
    p.norm().hi
}

/// A stretch of [`least_over`], the least lower bound first.
struct Stretch {
    lower: f64,
    from: f64,
    to: f64,
}

impl PartialEq for Stretch {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Stretch {}

impl PartialOrd for Stretch {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Stretch {
    fn cmp(&self, o: &Self) -> Ordering {
        o.lower
            .total_cmp(&self.lower)
            .then_with(|| o.from.total_cmp(&self.from))
    }
}

/// An enclosure of the least value over `from..to` of the function whose values and slopes `f`
/// encloses, found by halving to a width of [`FINE`] times `size`, or as near as [`CUTS`] cuts
/// come. The lower end is minus infinity where `f` encloses nothing.
fn least_over(f: impl Fn(Ivl) -> Option<(Ivl, Ivl)>, from: f64, to: f64, size: f64) -> Ivl {
    least_at(f, from, to, size).0
}

/// [`least_over`], and a parameter where the upper end is reached.
fn least_at(f: impl Fn(Ivl) -> Option<(Ivl, Ivl)>, from: f64, to: f64, size: f64) -> (Ivl, f64) {
    let mut best = (f64::INFINITY, from);
    let point = |t: f64, best: &mut (f64, f64)| {
        let v = f(Ivl::from(t)).map_or(Ivl::whole(), |(v, _)| v);
        if v.hi < best.0 {
            *best = (v.hi, t);
        }
        v
    };
    let ends = point(from, &mut best).lo.min(point(to, &mut best).lo);
    let stretch = |from: f64, to: f64, best: &mut (f64, f64)| {
        let mid = 0.5 * (from + to);
        let at = point(mid, best);
        let lower = match f(Ivl::new(from, to)) {
            None => f64::NEG_INFINITY,
            // one way all along: the least is at an end
            Some((_, slope)) if slope.lo >= 0.0 || slope.hi <= 0.0 => {
                point(from, best).lo.min(point(to, best).lo)
            }
            Some((v, slope)) => {
                let half = Ivl::new(from, to) - Ivl::from(mid);
                v.lo.max((at + slope * half).lo)
            }
        };
        Stretch { lower, from, to }
    };
    let mut heap = BinaryHeap::from([stretch(from, to, &mut best)]);
    let mut least = f64::NEG_INFINITY;
    for _ in 0..CUTS {
        let Some(top) = heap.pop() else { break };
        least = top.lower;
        let mid = 0.5 * (top.from + top.to);
        if best.0 - top.lower <= FINE * size || !(top.from < mid && mid < top.to) {
            break;
        }
        least = f64::NEG_INFINITY;
        let halves = [(top.from, mid), (mid, top.to)];
        heap.extend(halves.map(|(a, b)| stretch(a, b, &mut best)));
        least = least.max(heap.peek().map_or(f64::NEG_INFINITY, |s| s.lower));
    }
    let lower = if from < to { least } else { ends };
    (Ivl::new(lower.min(best.0), best.0), best.1)
}
