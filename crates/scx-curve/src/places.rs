// Written for solidcorex. Apache-2.0.
//! The places where two curves come near each other, proved to be all of them
//! ([`Curve::proved_places`], research 88 `PF853`).
//!
//! **The search.** A pair of pieces is set aside when one direction parts the hulls of their
//! control points ([`crate::proximity`]) by more than the reach. Otherwise the longer piece
//! is halved, until both are [`LEAF`] reaches long. Pieces left beside each other are one
//! place.
//!
//! **One meeting.** A chord between two points of a curve lies in the cone of its tangents
//! ([`Curve::tangent_cone`]). Two curves whose cones share no line therefore meet at most
//! once in a place. Where an end of both is there, the cones need only share no direction
//! away from it: two curves that run on smoothly from each other meet at that end alone.

use std::f64::consts::PI;

use scx_num::budget::{Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::Curve;
use crate::proximity::{Reparam, TangentCone, angle, hull_points, mid_and_rounding};

/// How many reaches long a piece is when it is no longer halved.
pub(crate) const LEAF: f64 = 64.0;

/// The most pairs of pieces looked at: a crossing takes about a hundred, and curves that run
/// along each other would take one for every piece of the stretch.
pub(crate) const MAX_PAIRS: usize = 2048;

/// The pairs looked at before a search that has not finished asks whether it is sure to give
/// up ([`Curve::places_unless`]): past what a crossing or two take.
pub(crate) const DOOMED_AT: usize = 256;

/// The angle, in radians, by which two cones must part. Two curves that cross at it and are
/// both moved by the reach still meet within 40 reaches.
const PART: f64 = 0.05;

/// One place where two curves come near each other ([`Curve::proved_places`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Place {
    /// Its part of each curve's interval.
    pub at: [Extent1d; 2],
    /// Whether an end of both intervals is there, within the reach of each other.
    pub ends: bool,
}

/// A piece of a curve with its hull.
struct Piece {
    over: (f64, f64),
    hull: Vec<Point3>,
    pad: f64,
    size: f64,
}

impl Piece {
    fn of(curve: &Curve, over: (f64, f64)) -> Option<Self> {
        let (hull, rounding) = hull_points(curve, over.0, over.1)?;
        Self::from_hull(over, hull, rounding)
    }

    fn from_hull(over: (f64, f64), hull: Vec<Point3>, rounding: f64) -> Option<Self> {
        let first = *hull.first()?;
        let size = hull
            .iter()
            .fold(0.0_f64, |m, p| m.max((*p - first).length()));
        let far = hull.iter().fold(0.0_f64, |m, p| m.max(p.to_vec().length()));
        let pad = 2.0 * rounding + gamma(8) * far;
        (size.is_finite() && pad.is_finite()).then_some(Self {
            over,
            hull,
            pad,
            size,
        })
    }

    fn ends(&self) -> Option<[Point3; 2]> {
        Some([*self.hull.first()?, *self.hull.last()?])
    }

    /// Whether this piece is proved to lie within `r` of `at`.
    fn inside(&self, at: Point3, r: f64) -> bool {
        self.hull
            .iter()
            .all(|p| ((*p - at).length() + self.pad) * (1.0 + gamma(8)) <= r)
    }

    /// Whether every point of this piece is proved further than `reach` from every point of
    /// `other`: they lie that far apart along one direction, whichever it is.
    fn apart(&self, other: &Self, reach: f64) -> bool {
        let (Some(a), Some(b)) = (self.ends(), other.ends()) else {
            return false;
        };
        let w = between(a, b);
        let len = w.length();
        if len.is_nan() || len <= reach {
            return false;
        }
        let n = w * (1.0 / len);
        // from a point of the piece, so that the products are of its own size
        let along = |p: &Point3| (*p - a[0]).dot(n);
        let near = self
            .hull
            .iter()
            .map(along)
            .fold(f64::NEG_INFINITY, f64::max);
        let far = other.hull.iter().map(along).fold(f64::INFINITY, f64::min);
        far - near > (reach + self.pad + other.pad) * (1.0 + gamma(8))
    }

    fn halves(&self, curve: &Curve) -> Option<[Self; 2]> {
        let (a, b) = self.over;
        let mid = 0.5 * (a + b);
        if !(a < mid && mid < b) {
            return None;
        }
        Some([Self::of(curve, (a, mid))?, Self::of(curve, (mid, b))?])
    }
}

/// A curve's pieces, the whole first, each with the index of its first half once it is halved:
/// a piece is halved once, however many pieces of the other curve it is held against.
pub(crate) struct Pieces<'a> {
    curve: &'a Curve,
    all: Vec<(Piece, Option<usize>)>,
    // Only on a line, indexed like all. Each end's own rounding is
    // needed when the other end falls away after a split.
    line_rounding: Vec<[f64; 2]>,
}

impl<'a> Pieces<'a> {
    pub(crate) fn of(curve: &'a Curve, over: Extent1d) -> Option<Self> {
        let span = (over.min(), over.max());
        let mut line_rounding = Vec::new();
        let whole = if let Curve::Line(line) = curve
            && span.0 < span.1
        {
            let at = |t| mid_and_rounding(line.point_over(Ivl::from(t)));
            let [(p, x), (q, y)] = [at(span.0)?, at(span.1)?];
            line_rounding.push([x, y]);
            Piece::from_hull(span, vec![p, q], x.max(y))?
        } else {
            Piece::of(curve, span)?
        };
        Some(Self {
            curve,
            all: vec![(whole, None)],
            line_rounding,
        })
    }

    fn get(&self, i: usize) -> Option<&Piece> {
        self.all.get(i).map(|(p, _)| p)
    }

    fn halves(&mut self, i: usize) -> Option<[usize; 2]> {
        let (piece, halved) = self.all.get(i)?;
        if let Some(k) = *halved {
            return Some([k, k + 1]);
        }
        // perf: on a line, only the midpoint needs enclosing. Preserve
        // the same hull and pad as two independent calls to Piece::of.
        let halves = if let Curve::Line(line) = self.curve {
            let (a, b) = piece.over;
            let mid = 0.5 * (a + b);
            if !(a < mid && mid < b) {
                return None;
            }
            let [p, q] = piece.ends()?;
            let [x, y] = *self.line_rounding.get(i)?;
            let (m, z) = mid_and_rounding(line.point_over(Ivl::from(mid)))?;
            let halves = [
                Piece::from_hull((a, mid), vec![p, m], x.max(z))?,
                Piece::from_hull((mid, b), vec![m, q], z.max(y))?,
            ];
            self.line_rounding.extend([[x, z], [z, y]]);
            halves
        } else {
            piece.halves(self.curve)?
        };
        let k = self.all.len();
        self.all.extend(halves.map(|h| (h, None)));
        self.all.get_mut(i)?.1 = Some(k);
        Some([k, k + 1])
    }
}

/// The pairs got by halving the longer of `a` and `b`.
fn split(x: &mut Pieces<'_>, y: &mut Pieces<'_>, [i, j]: [usize; 2]) -> Option<[[usize; 2]; 2]> {
    if x.get(i)?.size >= y.get(j)?.size {
        x.halves(i).map(|h| h.map(|h| [h, j]))
    } else {
        y.halves(j).map(|h| h.map(|h| [i, h]))
    }
}

/// The ranges of two pieces, one of each curve.
pub(crate) type Beside = [(f64, f64); 2];

/// The pairs of pieces, each [`LEAF`] reaches long at most, that are not proved further than
/// `reach` apart. `None` where a piece has no hull or cannot be halved, or `go`, asked for
/// each pair looked at, says no.
pub(crate) fn near<E>(
    x: &mut Pieces<'_>,
    y: &mut Pieces<'_>,
    reach: f64,
    mut go: impl FnMut() -> Result<bool, E>,
) -> Result<Option<Vec<Beside>>, E> {
    let mut left = Vec::new();
    let mut work = vec![[0, 0]];
    while let Some(pair) = work.pop() {
        if !go()? {
            return Ok(None);
        }
        let (Some(a), Some(b)) = (x.get(pair[0]), y.get(pair[1])) else {
            return Ok(None);
        };
        if a.apart(b, reach) {
            continue;
        }
        if a.size.max(b.size) <= LEAF * reach {
            left.push([a.over, b.over]);
            continue;
        }
        let Some(halves) = split(x, y, pair) else {
            return Ok(None);
        };
        work.extend(halves);
    }
    Ok(Some(left))
}

/// From the segment `a` to the segment `b` where they are nearest: the direction tried, so
/// it need not be exact.
fn between(a: [Point3; 2], b: [Point3; 2]) -> Vec3 {
    let foot = |p: Point3, [s, e]: [Point3; 2]| scx_num::line::nearest_on_segment(p, s, e).0;
    let mut tries = vec![
        foot(a[0], b) - a[0],
        foot(a[1], b) - a[1],
        b[0] - foot(b[0], a),
        b[1] - foot(b[1], a),
    ];
    let (u, v, w) = (a[1] - a[0], b[1] - b[0], a[0] - b[0]);
    let (uu, uv, vv, uw, vw) = (u.dot(u), u.dot(v), v.dot(v), u.dot(w), v.dot(w));
    let det = uu * vv - uv * uv;
    if det > 0.0 {
        let (s, t) = ((uv * vw - vv * uw) / det, (uu * vw - uv * uw) / det);
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            tries.push((b[0] + v * t) - (a[0] + u * s));
        }
    }
    tries
        .into_iter()
        .min_by(|p, q| p.length().total_cmp(&q.length()))
        .unwrap_or(Vec3::ZERO)
}

/// Whether the cones' directions part, `turn` taking each to the one compared.
fn part(a: &TangentCone, b: &TangentCone, turn: f64) -> f64 {
    angle(a.axis, b.axis * turn) - a.half_angle - b.half_angle
}

impl Curve {
    /// Every place where this curve over `over` comes within `reach` of `other` over
    /// `other_over`, in this curve's order, and the two proved to meet at most once in each
    /// (module docs). No place where the curves are proved apart. `None` proves nothing: the
    /// curves touch, run along each other, cross at a small angle, or pass too near to tell.
    /// The two parts of a closed curve beside its seam are two places.
    ///
    /// # Errors
    ///
    /// [`Stopped`] when `stop` is set.
    pub fn proved_places(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        stop: &Stop,
    ) -> Result<Option<Vec<Place>>, Stopped> {
        self.places_unless(over, other, other_over, reach, stop, |_| Ok(false))
    }

    /// [`Curve::proved_places`], and once its search has looked at [`DOOMED_AT`] pairs
    /// without finishing, `doomed` is asked, with the pieces' `pad`, whether the search is
    /// proved to give up. `true` ends it there with `None`, the answer it would give. `doomed`
    /// must say `true` only when that is proved, as [`Curve::runs_along`] is.
    ///
    /// # Errors
    ///
    /// [`Stopped`] when `stop` is set, and those of `doomed`.
    pub(crate) fn places_unless<E: From<Stopped>>(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        stop: &Stop,
        doomed: impl FnOnce(f64) -> Result<bool, E>,
    ) -> Result<Option<Vec<Place>>, E> {
        let (Some(x), Some(y)) = (Pieces::of(self, over), Pieces::of(other, other_over)) else {
            return Ok(None);
        };
        if !(reach > 0.0 && reach.is_finite()) {
            return Ok(None);
        }
        let pad = x
            .get(0)
            .zip(y.get(0))
            .map_or(f64::INFINITY, |(a, b)| a.pad.max(b.pad));
        if self.straight_along(over, other, other_over, reach)
            || self.runs_along(over, other, other_over, reach, pad)
        {
            stop.check()?;
            return Ok(None);
        }
        self.searched(x, y, other, over, other_over, reach, stop, pad, doomed)
    }

    /// [`Curve::proved_places`] by the search alone, the pieces made.
    #[expect(
        clippy::too_many_arguments,
        reason = "the search's own inputs, read at once"
    )]
    fn searched<E: From<Stopped>>(
        &self,
        mut x: Pieces<'_>,
        mut y: Pieces<'_>,
        other: &Self,
        over: Extent1d,
        other_over: Extent1d,
        reach: f64,
        stop: &Stop,
        pad: f64,
        doomed: impl FnOnce(f64) -> Result<bool, E>,
    ) -> Result<Option<Vec<Place>>, E> {
        let mut seen = 0;
        let mut doomed = Some(doomed);
        let left = near(&mut x, &mut y, reach, || {
            stop.check()?;
            seen += 1;
            if seen == DOOMED_AT
                && let Some(ask) = doomed.take()
                && ask(pad)?
            {
                return Ok(false);
            }
            Ok::<_, E>(seen <= MAX_PAIRS)
        })?;
        let Some(left) = left else {
            return Ok(None);
        };
        let mut places = Vec::new();
        for [p, q] in joined(left) {
            let (Some(ca), Some(cb)) = (self.tangent_cone(p.0, p.1), other.tangent_cone(q.0, q.1))
            else {
                return Ok(None);
            };
            let (Some(pe), Some(qe)) = (Extent1d::new(p.0, p.1), Extent1d::new(q.0, q.1)) else {
                return Ok(None);
            };
            // an end of both there, each direction then taken away from it
            let end = |t: (f64, f64), e: Extent1d, k: usize| match k {
                0 => t.0 == e.min(),
                _ => t.1 == e.max(),
            };
            let shared = [(0, 0), (0, 1), (1, 0), (1, 1)]
                .into_iter()
                .find(|&(i, j)| {
                    end(p, over, i)
                        && end(q, other_over, j)
                        && matches!(
                            (ca.ends.get(i), cb.ends.get(j)),
                            (Some(x), Some(y)) if x.distance(*y) <= reach
                        )
                });
            let line = part(&ca, &cb, 1.0).min(part(&ca, &cb, -1.0));
            let parts = match shared {
                Some((i, j)) if i == j => part(&ca, &cb, 1.0),
                Some(_) => part(&ca, &cb, -1.0),
                None => line,
            };
            if !(PART..=PI).contains(&parts) {
                return Ok(None);
            }
            places.push(Place {
                at: [pe, qe],
                ends: shared.is_some(),
            });
        }
        places.sort_by(|x, y| x.at[0].min().total_cmp(&y.at[0].min()));
        Ok(Some(places))
    }

    /// Whether this curve over `over` and `other` over `other_over` are two straight segments
    /// ([`Curve::as_line`]) that the search of [`Curve::proved_places`] is sure to leave
    /// unproved (row SD36): decided up front, so that the search, which would halve the two
    /// down to pieces [`LEAF`] reaches long all along where they run together until it runs
    /// out of pairs, is not made. The answer is the same, `None`; only its cost differs.
    ///
    /// An end of each lies within half the reach of the other's, so the pieces that hold
    /// those two points are never set aside (their hulls hold the points, and a piece is set
    /// aside only when every point of it is proved more than the reach from every point of
    /// the other), and the search either gives up or ends with a place holding both. A
    /// segment's cone over any part of it is its own direction, within the cone's half angle
    /// ([`Curve::tangent_cone`]), so the cones of that place part by no more than the
    /// segments' directions do, turned as the place's shared end turns them: the same way
    /// where it has none or the ends of one name (both starts, both ends), the other way
    /// where it has a start of one and the end of the other. Each turn that place could be
    /// asked with (a shared end needs the two ends within the reach, so every pair of ends
    /// within twice the reach is counted) parts the directions by less than half of
    /// [`PART`], so the place is refused whichever it is, as are a cone that cannot be had
    /// and a search that gives up.
    /// Whether this curve over `over` and `other` over `other_over` are proved to run within
    /// half the reach of each other over a stretch too long for the search of
    /// [`Curve::proved_places`] to finish within its pairs (row SD36): decided up front, and
    /// the search, which would run to [`MAX_PAIRS`] and give up, is not made. The answer is
    /// the same, `None`; only its cost differs. `pad` bounds the rounding of the pieces'
    /// hulls, and must be within the reach.
    ///
    /// **The condition.** A monotone map from this curve's parameters to the other's under
    /// which each point `t` of a stretch of `over`, mapped into `other_over`, has the other's
    /// point there within half the reach, the stretch's points spanning more than
    /// `4 LEAF MAX_PAIRS` reaches. Nothing in it is about bases or tangents: the search gives
    /// up before it looks at a cone. Any two curves that meet it are refused by the search:
    /// the pair of pieces holding `t` and its mapped point is made at every halving (the
    /// first pair holds both, and halving one piece makes a pair with each half), and is
    /// never set aside (its hulls hold the two points, and a pair is set aside only when
    /// every point of one is proved more than the reach from every point of the other), so
    /// a search that finishes leaves one for every point of the stretch. Its pieces are at
    /// most [`LEAF`] reaches from their first hull point, so the points of each are within
    /// about twice that of each other: the left pieces that cover the stretch number at
    /// least its span over that, twice [`MAX_PAIRS`] (rounding and all), more pairs than
    /// the search looks at.
    ///
    /// **The bound.** For two NURBS curves the stray at the mapped parameter is bounded by
    /// [`Reparam::stray_bounds`], for any pair of one degree whose knot ranges a shift or a
    /// reversal takes one onto the other, whatever their knots and weights; the span is
    /// taken from the stretch's middle and ends. Other pairs are left to the search, which
    /// gives the same answer at its own cost.
    fn runs_along(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        pad: f64,
    ) -> bool {
        let (Self::Nurbs(a), Self::Nurbs(b)) = (self, other) else {
            return false;
        };
        if pad.is_nan() || pad > reach {
            return false;
        }
        let domain = a.domain();
        let pairs = f64::from(u32::try_from(MAX_PAIRS).unwrap_or(u32::MAX));
        let span = 4.0 * LEAF * reach * pairs;
        Reparam::stray_bounds(a, b).any(|(map, gap)| {
            if gap.is_nan() || gap > 0.5 * reach {
                return false;
            }
            let points: Vec<Point3> = [over.min(), over.mid(), over.max()]
                .into_iter()
                .filter(|&t| {
                    domain.contains_value(t, 0.0) && {
                        let s = map.enclose(t);
                        other_over.min() <= s.lo && s.hi <= other_over.max()
                    }
                })
                .map(|t| self.point(t))
                .collect();
            points
                .iter()
                .any(|p| points.iter().any(|q| p.distance(*q) > span))
        })
    }

    fn straight_along(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
    ) -> bool {
        let (Some(a), Some(b)) = (self.as_line(), other.as_line()) else {
            return false;
        };
        let (u, v) = (a.direction(), b.direction());
        let (same, back) = (angle(u, v), angle(u, -v));
        let ends = [
            [self.point(over.min()), self.point(over.max())],
            [other.point(other_over.min()), other.point(other_over.max())],
        ];
        let mut near = false;
        let mut refused = same.min(back) < 0.5 * PART;
        for (i, p) in ends[0].iter().enumerate() {
            for (j, q) in ends[1].iter().enumerate() {
                let d = p.distance(*q);
                near |= d <= 0.5 * reach;
                if d <= 2.0 * reach {
                    refused &= if i == j { same } else { back } < 0.5 * PART;
                }
            }
        }
        near && refused
    }
}

impl Curve {
    /// Whether every place where this curve over `over` comes within `reach` of `other` over
    /// `other_over` is proved to lie within `within` of `at`, on both curves. Two curves that
    /// touch have no places [`Curve::proved_places`] can tell apart, but they part as the
    /// square of the distance from the touch: with a `reach` well below `within` it is the
    /// only one.
    ///
    /// # Errors
    ///
    /// [`Stopped`] when `stop` is set.
    #[allow(clippy::too_many_arguments)]
    pub fn meets_only_at(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        at: Point3,
        within: f64,
        stop: &Stop,
    ) -> Result<bool, Stopped> {
        let (Some(mut x), Some(mut y)) = (Pieces::of(self, over), Pieces::of(other, other_over))
        else {
            return Ok(false);
        };
        if !(reach >= 0.0 && reach.is_finite() && within > 0.0) {
            return Ok(false);
        }
        let mut work = vec![[0, 0]];
        let mut seen = 0;
        while let Some(pair) = work.pop() {
            stop.check()?;
            seen += 1;
            if seen > MAX_PAIRS {
                return Ok(false);
            }
            let (Some(a), Some(b)) = (x.get(pair[0]), y.get(pair[1])) else {
                return Ok(false);
            };
            if (a.inside(at, within) && b.inside(at, within)) || a.apart(b, reach) {
                continue;
            }
            if a.size.max(b.size) <= within / LEAF {
                return Ok(false);
            }
            let Some(halves) = split(&mut x, &mut y, pair) else {
                return Ok(false);
            };
            work.extend(halves);
        }
        Ok(true)
    }
}

/// How often a piece is halved to clear a plane, and the most pieces left at once
/// ([`Curve::plane_crossings`]).
const PLANE_HALVINGS: usize = 16;
const PLANE_PIECES: usize = 8;

impl Curve {
    /// The most times this curve over `over` is proved to cross the plane through `at` square
    /// to `n`: 0 where its hull is clear of the plane, 1 where the stretch that is not clear
    /// runs one way along `n`, every tangent nearer to `n`, or to its reverse, than square.
    /// `None` proves nothing.
    #[must_use]
    pub fn plane_crossings(&self, over: Extent1d, at: Point3, n: Vec3) -> Option<usize> {
        let clear = |x: &Piece| {
            let far = x
                .hull
                .iter()
                .fold(0.0_f64, |m, p| m.max((*p - at).length()));
            let pad = (x.pad + gamma(8) * (far + at.to_vec().length())) * n.length();
            let off = |p: &Point3| (*p - at).dot(n);
            x.hull.iter().all(|p| off(p) > pad) || x.hull.iter().all(|p| off(p) < -pad)
        };
        let mut left = vec![Piece::of(self, (over.min(), over.max()))?];
        for _ in 0..PLANE_HALVINGS {
            left.retain(|x| !clear(x));
            let (Some(first), Some(last)) = (left.first(), left.last()) else {
                return Some(0);
            };
            let one_way = self
                .tangent_cone(first.over.0, last.over.1)
                .is_some_and(|c| {
                    // the cone holds every tangent (rounding included), so one clear of square
                    // by the angle's own rounding runs one way: the curve parting from another
                    // curve's cone by `PART` is not asked of a plane (row PF2841: a round's
                    // rail circle meets a sphere's seam plane 0.036 rad off square)
                    (angle(c.axis, n) - 0.5 * PI).abs() > c.half_angle + gamma(8) * PI
                });
            if one_way {
                return Some(1);
            }
            if left.len() > PLANE_PIECES {
                return None;
            }
            let mut next = Vec::with_capacity(2 * left.len());
            for x in &left {
                next.extend(x.halves(self)?);
            }
            left = next;
        }
        None
    }
}

/// The pairs of ranges, those that touch in both made one.
pub(crate) fn joined(pairs: Vec<Beside>) -> Vec<Beside> {
    let mut out: Vec<Beside> = Vec::new();
    for mut x in pairs {
        while let Some(i) = out
            .iter()
            .position(|y| x.iter().zip(y).all(|(p, q)| p.0 <= q.1 && q.0 <= p.1))
        {
            let y = out.swap_remove(i);
            for (p, q) in x.iter_mut().zip(y) {
                *p = (p.0.min(q.0), p.1.max(q.1));
            }
        }
        out.push(x);
    }
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::vector3d::{Point3, Vec3};

    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::Pieces;
    use crate::{Curve, Line};

    const REACH: f64 = 1e-5;

    fn segment(p: Point3, q: Point3) -> Curve {
        Curve::Line(Line::new(p, q - p).unwrap())
    }

    /// Each half needs its own pad, even when its far end rounded less
    /// than the point left behind. Compare with fresh hulls at every cut.
    #[test]
    fn line_halves_keep_their_own_rounding() {
        let line = segment(Point3::new(0.1, -0.003, 4.1), Point3::new(-1.3, 5.7, 0.125));
        let over = Extent1d::new(-3.4, 8.2).unwrap();
        let mut pieces = Pieces::of(&line, over).unwrap();
        let mut row = vec![0];
        for _ in 0..8 {
            let mut next = Vec::new();
            for p in row {
                for child in pieces.halves(p).unwrap() {
                    let half = pieces.get(child).unwrap();
                    let (a, b) = half.over;
                    let (points, rounding) = super::hull_points(&line, a, b).unwrap();
                    let far = points
                        .iter()
                        .fold(0.0_f64, |m, p| m.max(p.to_vec().length()));
                    assert_eq!(half.hull, points);
                    assert_eq!(half.pad, 2.0 * rounding + super::gamma(8) * far);
                    next.push(child);
                }
            }
            row = next;
        }
    }

    /// The search's own answer over `[0, 1]`, without the up-front refusal.
    fn searched(a: &Curve, b: &Curve) -> Option<usize> {
        let one = Extent1d::new(0.0, 1.0).unwrap();
        searched_over(a, one, b, one)
    }

    fn searched_over(a: &Curve, over: Extent1d, b: &Curve, other: Extent1d) -> Option<usize> {
        let (x, y) = (Pieces::of(a, over).unwrap(), Pieces::of(b, other).unwrap());
        let never = |_| Ok::<_, scx_num::budget::Stopped>(false);
        a.searched(x, y, b, over, other, REACH, &Stop::new(), 0.0, never)
            .unwrap()
            .map(|p| p.len())
    }

    /// The 6848 ring's ellipse as a NURBS curve, traced back where `back`, moved by `up`,
    /// with the knots `extra` inserted (the same curve on another basis) and its degree
    /// raised by `raise`.
    fn ellipse(back: bool, up: f64, extra: &[f64], raise: usize) -> Curve {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let mut points = vec![
            [28.4, 0.0, up],
            [28.4, 15.2, up],
            [0.0, 15.2, up],
            [-28.4, 15.2, up],
            [-28.4, 0.0, up],
            [-28.4, -15.2, up],
            [0.0, -15.2, up],
            [28.4, -15.2, up],
            [28.4, 0.0, up],
        ];
        if back {
            points.reverse();
        }
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
        let mut n =
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap();
        for &u in extra {
            n = n.insert_knot(u, 1).unwrap();
        }
        if raise > 0 {
            n = n.elevate(raise).unwrap();
        }
        Curve::Nurbs(Arc::new(n))
    }

    /// Row SD36: curves that keep within half the reach of each other at a shift or reversal
    /// of their parameters, over a stretch too long for the search's pairs, are refused by
    /// the search alone, on one basis or on two (knots inserted in one, in the other, or in
    /// both) and on two degrees; every pair refused up front is one of them. The up-front
    /// test takes those of one degree, and leaves to the search a copy moved past half the
    /// reach, a stretch too short, and the pair on two degrees.
    #[test]
    fn curves_running_together_are_refused_up_front_as_by_the_search() {
        let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let whole = e(0.0, 4.0);
        let same = |extra: &[f64]| ellipse(false, 0.0, extra, 0);
        let back = |extra: &[f64]| ellipse(true, 0.0, extra, 0);
        let moved = |back: bool, up: f64, extra: &[f64]| ellipse(back, up * REACH, extra, 0);
        // (a, b, over, other, up front, meets the condition)
        for (k, (a, b, over, other, refused, meets)) in [
            (same(&[]), back(&[]), whole, whole, true, true),
            (same(&[]), same(&[]), whole, whole, true, true),
            (same(&[]), back(&[]), e(0.5, 2.5), e(1.0, 4.0), true, true),
            (same(&[]), same(&[0.5, 2.7]), whole, whole, true, true),
            (
                same(&[]),
                back(&[1.25, 1.25, 3.875]),
                whole,
                whole,
                true,
                true,
            ),
            (
                same(&[]),
                moved(false, 0.3, &[0.25]),
                whole,
                whole,
                true,
                true,
            ),
            (
                same(&[1.5]),
                back(&[2.25, 3.5]),
                e(0.2, 3.1),
                whole,
                true,
                true,
            ),
            (
                same(&[]),
                ellipse(true, 0.0, &[], 1),
                whole,
                whole,
                false,
                true,
            ),
            (same(&[]), moved(true, 0.6, &[]), whole, whole, false, false),
            (same(&[]), back(&[]), e(1.0, 1.001), whole, false, false),
        ]
        .into_iter()
        .enumerate()
        {
            let pad = Pieces::of(&a, over).unwrap().get(0).unwrap().pad;
            let up_front = a.runs_along(over, &b, other, REACH, pad);
            assert_eq!(up_front, refused, "case {k}");
            assert!(!up_front || meets, "case {k}");
            if meets {
                assert_eq!(searched_over(&a, over, &b, other), None, "case {k}");
            }
        }
    }

    /// Row SD36: two straight segments refused up front are refused by the search too, and
    /// the up-front test takes the pairs that run together.
    #[test]
    fn straight_segments_refused_up_front_are_refused_by_the_search() {
        let one = Extent1d::new(0.0, 1.0).unwrap();
        let o = Point3::new(30.0, -12.0, 0.4);
        let (x, y) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(-0.8, 0.6, 0.0));
        let at = |s: f64, h: f64| o + x * s + y * h;
        let turn = |r: f64, l: f64| o + (x * fmath::cos(r) + y * fmath::sin(r)) * l;
        let cases = [
            // one segment twice, the same way and back, and the shorter along the longer
            (
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                true,
            ),
            (
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                segment(at(1.6, 0.0), at(0.0, 0.0)),
                true,
            ),
            (
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                segment(at(0.0, 0.0), at(3.2, 0.0)),
                true,
            ),
            (
                segment(at(3.2, 0.0), at(0.0, 0.0)),
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                true,
            ),
            // one end shared, at an angle too small for the cones to part
            (
                segment(o, turn(0.0, 2.0)),
                segment(o, turn(0.01, 2.0)),
                true,
            ),
            // one end shared at a wide angle, and one segment going on from the other: one
            // place, at that end
            (
                segment(o, turn(0.0, 2.0)),
                segment(o, turn(0.5, 2.0)),
                false,
            ),
            (
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                segment(at(1.6, 0.0), at(3.2, 0.0)),
                false,
            ),
            // side by side, three reaches apart: no end near
            (
                segment(at(0.0, 0.0), at(1.6, 0.0)),
                segment(at(0.0, 3.0 * REACH), at(1.6, 3.0 * REACH)),
                false,
            ),
        ];
        for (k, (a, b, refused)) in cases.iter().enumerate() {
            let up_front = a.straight_along(one, b, one, REACH);
            assert_eq!(up_front, *refused, "case {k}");
            if up_front {
                assert_eq!(searched(a, b), None, "case {k}");
            }
        }
        assert_eq!(searched(&cases[5].0, &cases[5].1), Some(1));
        assert_eq!(searched(&cases[6].0, &cases[6].1), Some(1));
    }
}
