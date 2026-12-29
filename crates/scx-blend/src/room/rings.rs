// Written for solidcorex. Apache-2.0.
//! Whether two rings of a face, both bounded by faces the blend made, lie on the wrong side of each
//! other (row `PF11386`): [`inside_out`].
//!
//! What is said here as proved is read from enclosures ([`Curve::enclose_over`] and the like, the
//! stored parameters as they are) and never from a rounded foot, middle or product. A rounded value
//! only says where to look: which way to hold two edges apart, and where a place outside may be.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Edge, EdgeId, EdgeShape, Face, FaceId, FaceRecord, LoopRecord, PaidRegion, Use, UseGeom,
    UvSide, VertexId,
};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, circle_beyond, circles_clear};

use super::held;
use crate::insert::clear::boxes_apart;
use crate::keep_features::stored;
use crate::{InsertError, MadeFace};

/// How many entities (a use, a vertex) one unit of work reads.
const READ_PER_UNIT: usize = 16;

/// How many stored poles of a loop's pcurves make a unit, read once.
const POLES_PER_UNIT: usize = 4;

/// How many pieces two edges, or a place and an edge, may take to be told apart: a hundredth of the
/// edge long, along a gap as narrow.
const PIECES: u32 = 1024;

/// How many patches of a net one place outside may be enclosed over, and how many poles they may have
/// in all: a place at a knot of both directions meets four, one read far from its curve's origin any
/// number.
const PATCHES: usize = 16;
const PATCH_POLES: usize = 4096;

/// The budget the reading is charged to, and the caller's stop, asked before each charge.
pub(super) struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Entities walked over and not paid for yet, less than make a unit.
    walked: usize,
    /// The units after which the stop is set, for a test.
    #[cfg(test)]
    halt: u64,
}

impl<'a> Meter<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            walked: 0,
            #[cfg(test)]
            halt: u64::MAX,
        }
    }

    /// Takes `n` units, before what they pay for.
    fn pay(&mut self, n: u64) -> Result<(), InsertError> {
        #[cfg(test)]
        if self.budget.used() >= self.halt {
            self.stop.set();
        }
        self.stop.check().map_err(|_| InsertError::Stopped)?;
        Ok(self.budget.charge(n)?)
    }

    /// Pays for a walk over `n` entities. What makes no whole unit is kept for the next walk: one short
    /// loop costs nothing, many are paid together.
    fn walk(&mut self, n: usize) -> Result<(), InsertError> {
        let all = self.walked.saturating_add(n);
        self.walked = all % READ_PER_UNIT;
        self.pay((all / READ_PER_UNIT) as u64)
    }

    /// The region `rec` bounds, each step of its reading paid for.
    fn region(&mut self, rec: FaceRecord) -> Result<PaidRegion, InsertError> {
        PaidRegion::read(rec, &mut |n| self.pay(n))
    }

    /// Where all of `cell` lies against `region`; `None` where that is not told.
    fn side(&mut self, region: &PaidRegion, cell: Extent2d) -> Result<Option<UvSide>, InsertError> {
        region.side_cell(cell, &mut |n| self.pay(n))
    }
}

/// What one enclosure of `curve` over `[a, b]` reads: the knot spans of a net's that it meets.
fn spans(curve: &Curve, a: f64, b: f64) -> u64 {
    let Curve::Nurbs(n) = curve else {
        return 1;
    };
    let past = n.knots().partition_point(|&k| k <= a);
    let to = n.knots().partition_point(|&k| k < b);
    1 + to.saturating_sub(past) as u64
}

/// What building the boundary of `uses` reads whatever comes of it.
fn stored_units(uses: &[Use<'_>]) -> u64 {
    let poles: usize = uses.iter().map(|u| stored(u.record())).sum();
    (uses.len() + poles.div_ceil(POLES_PER_UNIT)) as u64
}

/// The place of `curve` at `t`, enclosed.
fn spot(curve: &Curve, t: f64) -> [Ivl; 3] {
    let p = curve.enclose_over(t, t);
    [p.x, p.y, p.z]
}

/// The ends of `curve` over `over`, enclosed.
fn ends(curve: &Curve, over: Extent1d) -> [[Ivl; 3]; 2] {
    [over.min(), over.max()].map(|t| spot(curve, t))
}

fn dot(p: [Ivl; 3], n: Vec3) -> Ivl {
    p[0] * Ivl::from(n.x) + p[1] * Ivl::from(n.y) + p[2] * Ivl::from(n.z)
}

fn wide(p: Vec3) -> [Ivl; 3] {
    [p.x, p.y, p.z].map(Ivl::from)
}

fn length(v: [Ivl; 3]) -> Ivl {
    (v[0].square() + v[1].square() + v[2].square()).sqrt()
}

/// How far a straight edge between `ends` reaches along `n`: its places are between its ends.
fn reaches(ends: [[Ivl; 3]; 2], n: Vec3) -> Ivl {
    let [a, b] = ends.map(|p| dot(p, n));
    a.hull(b)
}

/// The rings of a loop: itself, or, where it comes back to a vertex, its parts between the visits.
/// Two rims made to touch at a point are one loop so, and their rings may have passed each other
/// there as those of two loops may. A loop with an edge run both ways (a seam, a slit) is left whole:
/// its parts bound nothing alone. So is one whose parts are not holes and at most one ring about
/// them, proved: two pieces of a face that meet at a corner are each outside the other, and off a
/// plane nothing tells them from two rims that have passed each other.
fn rings<'a>(
    face: Face<'a>,
    l: scx_brep::Loop<'a>,
    meter: &mut Meter<'_>,
) -> Result<Vec<Vec<Use<'a>>>, InsertError> {
    let n = l.uses().len();
    // two walks, and the faces at each edge
    meter.walk(3 * n)?;
    let edges: BTreeSet<EdgeId> = l.uses().map(|u| u.edge().id()).collect();
    let starts: BTreeSet<VertexId> = l.uses().map(|u| u.start().id()).collect();
    if edges.len() < n || starts.len() == n || !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(vec![l.uses().collect()]);
    }
    let mut rings = Vec::new();
    // the uses gone along and not closed yet, and where in them each vertex stands
    let (mut open, mut at) = (Vec::<Use<'_>>::new(), BTreeMap::new());
    for u in l.uses() {
        if let Some(&from) = at.get(&u.start().id()) {
            let ring = open.split_off(from);
            for gone in &ring {
                at.remove(&gone.start().id());
            }
            rings.push(ring);
        }
        at.insert(u.start().id(), open.len());
        open.push(u);
    }
    rings.push(open);
    let mut outer = 0;
    for ring in &rings {
        meter.pay(stored_units(ring))?;
        match meter.region(alone(face, ring))?.is_bounded() {
            Some(o) => outer += u32::from(o),
            None => outer = 2,
        }
        if outer > 1 {
            return Ok(vec![l.uses().collect()]);
        }
    }
    Ok(rings)
}

/// The record of the face `ring` would bound alone on the surface of `face`.
fn alone(face: Face<'_>, ring: &[Use<'_>]) -> FaceRecord {
    let rec = face.record();
    let ring = LoopRecord::new(ring.iter().map(|u| u.record().clone()).collect());
    FaceRecord::new(rec.surface.clone(), rec.sides, vec![ring])
}

/// Of a ring's uses, those the face ends at: not an edge run both ways (a seam, a slit), which has the
/// face on either side, nor the pole between a seam's two runs. A round's rim may cross a seam that is
/// cut only later, and the piece of it in the rim's hole says nothing of the loops.
fn bounding(uses: Vec<Use<'_>>) -> Vec<Use<'_>> {
    let mut runs: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in &uses {
        *runs.entry(u.edge().id()).or_default() += 1;
    }
    let n = uses.len();
    let both = |i: usize| {
        let edge = uses.get(i % n).map(|u| u.edge().id());
        edge.filter(|e| runs.get(e).is_some_and(|&k| k > 1))
    };
    let ends: Vec<bool> = (uses.iter().enumerate())
        .map(|(i, u)| {
            let pole = matches!(u.edge().shape(), EdgeShape::Collapsed)
                && both(i + n - 1).is_some_and(|e| both(i + 1) == Some(e));
            both(i).is_none() && !pole
        })
        .collect();
    let kept = uses.into_iter().zip(ends).filter(|k| k.1);
    kept.map(|k| k.0).collect()
}

/// An edge that is a curve, over its interval, with its box.
type Side<'a> = (&'a Curve, Extent1d, Option<Extent3d>);

/// A ring of a face ([`rings`]) that the blend bounds, as [`inside_out`] reads it.
struct Rails<'a> {
    /// Its uses that bound the face ([`bounding`]).
    uses: Vec<Use<'a>>,
    /// The loop of the face it is of, by index.
    of: usize,
    /// A face the blend made, across one of its edges.
    across: FaceId,
    /// Its edges that are curves.
    edges: Vec<Side<'a>>,
    /// Whether every edge is such a curve.
    all: bool,
    /// The region it bounds alone.
    region: PaidRegion,
    /// Its box in uv, a hair wider on a plane; `None`: it may be anywhere.
    drawn: Option<Extent2d>,
    /// Whether it is proved a hole that runs round no closed direction of the surface: what it bounds is
    /// all there is outside it, so all outside its box and the box's copies whole turns away.
    hole: bool,
    ring: Option<Ring>,
    convex: Option<Convex>,
}

/// A loop in a plane that runs once round one circle.
struct Ring {
    circle: Curve,
    /// How far the loop may stray from it, proved.
    slack: f64,
    /// Whether the region the loop bounds is the circle's inside.
    holds: bool,
}

/// The outer ring of a flat face with straight sides and no corner that turns in.
struct Convex {
    /// Of each side the way out of the face across it, about a unit long, and the least that the
    /// side reaches that way.
    sides: Vec<(Vec3, f64)>,
    /// The sine of half its sharpest corner: a place beyond no side by more than `e` is within
    /// `e / sharp` of the face.
    sharp: f64,
}

impl<'a> Rails<'a> {
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn new(
        face: Face<'a>,
        uses: Vec<Use<'a>>,
        across: FaceId,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Self, InsertError> {
        meter.pay(uses.len() as u64)?;
        // copied, and read
        meter.pay(stored_units(&uses))?;
        for u in &uses {
            if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
                meter.pay(spans(curve, interval.min(), interval.max()))?;
            }
        }
        let of = uses.first().map_or(0, |u| u.lp().index());
        let region = meter.region(alone(face, &uses))?;
        let drawn = region.drawn_box();
        let domain = face.surface().domain();
        let once = drawn.is_some_and(|b| {
            let within = |long: f64, period: Option<f64>| period.is_none_or(|p| long < 0.75 * p);
            within(b.x_length(), domain.u.period()) && within(b.y_length(), domain.v.period())
        });
        let hole = once && region.is_bounded() == Some(false);
        let plane = matches!(face.surface(), Surface::Plane(_));
        let drawn = if plane {
            drawn.and_then(|b| b.expanded(zone))
        } else {
            drawn
        };
        let uses = bounding(uses);
        let edges: Vec<_> = (uses.iter())
            .filter_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => {
                    Some((curve, *interval, u.edge().bounding_box()))
                }
                EdgeShape::Collapsed => None,
            })
            .collect();
        let mut new = Self {
            all: edges.len() == uses.len(),
            uses,
            of,
            across,
            edges,
            region,
            drawn,
            hole,
            ring: None,
            convex: None,
        };
        if new.all && plane {
            new.ring = Ring::of(&new, zone, meter)?;
            new.convex = Convex::of(&new, zone, meter)?;
        }
        Ok(new)
    }

    /// Whether the centre of the circle `ring` runs round is proved inside the region `self` bounds alone,
    /// `Some(false)` where it is proved outside. Only on a plane.
    fn holds_centre(
        &self,
        ring: &Curve,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, InsertError> {
        let (Surface::Plane(plane), Curve::Circle(c)) = (&self.region.record().surface, ring)
        else {
            return Ok(None);
        };
        let Some(at) = Extent3d::from_point(c.frame().origin()) else {
            return Ok(None);
        };
        let [u, v] = plane.foot_over(&at, 0.0);
        let Some(cell) = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi) else {
            return Ok(None);
        };
        Ok(match meter.side(&self.region, cell)? {
            Some(UvSide::Inside) => Some(true),
            Some(UvSide::Outside) => Some(false),
            _ => None,
        })
    }

    /// Whether the centre of this ring's circle is proved inside the region `other` bounds.
    fn centre_in(&self, other: &Self, meter: &mut Meter<'_>) -> Result<bool, InsertError> {
        Ok(match &self.ring {
            Some(ring) => other.holds_centre(&ring.circle, meter)? == Some(true),
            None => false,
        })
    }

    /// Whether this ring, of lines and arcs, is proved to go nowhere outside the convex `outer` by
    /// more than `reach`. Then `outer` is nowhere deeper in it than that either: a ball about a place
    /// of a side stands out of that side by its whole radius.
    fn between_sides(&self, outer: &Self, reach: f64) -> bool {
        let Some(convex) = outer.convex.as_ref().filter(|_| self.all) else {
            return false;
        };
        let mut edges = self.edges.iter();
        edges.all(|&(curve, over, _)| convex.holds(curve, over, reach))
    }
}

/// The most a line or a circle's arc reaches along `n`, enclosed from above: at its ends and, of an
/// arc, at the circle's crest that way unless that is proved off the arc.
fn farthest(curve: &Curve, over: Extent1d, n: Vec3) -> Ivl {
    let most = reaches(ends(curve, over), n);
    let Curve::Circle(c) = curve else {
        return most;
    };
    let o = dot(wide(c.frame().origin().to_vec()), n);
    let r = Ivl::from(c.radius().mm());
    let [x, y] = [*c.frame().x(), *c.frame().y()].map(|d| dot(wide(d), n));
    let crest = r * (x.square() + y.square()).sqrt();
    // the arc is within `half` of its stored middle, and the crest farther from it than that where
    // the middle reaches less far than the cosine of `half` of the way
    let mid = over.mid();
    let half = [
        Ivl::difference(mid, over.min()),
        Ivl::difference(over.max(), mid),
    ];
    let half = half.map(|h| h.hi).into_iter().fold(0.0, f64::max);
    let off = half < 3.0 && {
        let middle = dot(spot(curve, mid), n) - o;
        // the cosine's own rounding is far below the 1e-9
        middle.hi < (crest * Ivl::from(scx_num::fmath::cos(half) - 1e-9)).lo
    };
    if off { most } else { most.hull(o + crest) }
}

impl Ring {
    /// The circle all edges of `l` run along, within the zone: a circle's own, and of a net (a
    /// curvature-continuous round's rail) the one through three of its points with the distance
    /// proved between them ([`Curve::runs_along_arc`]). The region the loop bounds must be proved
    /// the side of the circle's centre its area says, so a loop that does not go round is none.
    // perf: PF11386: a net's rail is bounded span by span
    fn of(l: &Rails<'_>, zone: f64, meter: &mut Meter<'_>) -> Result<Option<Self>, InsertError> {
        let mut ring: Option<(Curve, f64)> = None;
        for &(curve, over, _) in &l.edges {
            meter.pay(1)?;
            let (circle, slack) = match curve {
                Curve::Circle(_) => (curve.clone(), 0.0),
                Curve::Nurbs(n) => {
                    meter.pay(n.points().len() as u64)?;
                    let Some((c, _, within)) = curve.runs_along_arc(over, zone) else {
                        return Ok(None);
                    };
                    (Curve::Circle(c), within)
                }
                _ => return Ok(None),
            };
            ring = match ring {
                None => Some((circle, slack)),
                // a further edge's circle against the first one's
                Some((first, sum)) => {
                    let Some((lo, hi)) = circle_beyond(&circle, &first) else {
                        return Ok(None);
                    };
                    let sum = sum.max(slack + hi.max(-lo));
                    Some((first, sum))
                }
            };
        }
        let Some((circle, slack)) = ring.filter(|r| r.1 <= zone) else {
            return Ok(None);
        };
        let holds = match (l.holds_centre(&circle, meter)?, l.region.is_bounded()) {
            (Some(true), Some(true)) => true,
            (Some(false), Some(false)) => false,
            _ => return Ok(None),
        };
        Ok(Some(Self {
            circle,
            slack,
            holds,
        }))
    }

    /// Whether no place of this loop lies outside the region `other` bounds by more than `zone`,
    /// proved over the whole turn: on the line through the two centres is the farthest one.
    fn within(&self, other: &Self, zone: f64) -> bool {
        circle_beyond(&self.circle, &other.circle).is_some_and(|(least, most)| {
            let out = if other.holds { most } else { -least };
            let sum = Ivl::from(out) + Ivl::from(self.slack) + Ivl::from(other.slack);
            sum.hi <= zone
        })
    }

    /// Whether no line or circle of `edges` comes nearer to the centre of this ring, a hole's, than
    /// its radius less `reach`: none is deeper in the hole. Nor is a place of the hole farther than
    /// `reach` beyond them, where its centre is on their inner side.
    fn stands_off(&self, edges: &[Side<'_>], reach: f64) -> bool {
        let Curve::Circle(hole) = &self.circle else {
            return false;
        };
        if self.holds {
            return false;
        }
        let o = hole.frame().origin();
        let short = Ivl::from(self.slack) - Ivl::from(reach);
        edges.iter().all(|&(curve, over, _)| match curve {
            Curve::Line(_) => {
                // all of it is past the plane through its place nearest to the centre, square to the
                // way there
                let [a, b] = [over.min(), over.max()].map(|t| curve.point(t));
                let d = b - a;
                let t = ((o - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
                let n = a + d * t - o;
                let past = reaches(ends(curve, over), n) - dot(wide(o.to_vec()), n);
                let need = (Ivl::from(hole.radius().mm()) + short) * length(wide(n));
                past.lo >= need.hi
            }
            // the whole circle, whichever part of it the edge is
            Curve::Circle(_) => {
                circle_beyond(curve, &self.circle).is_some_and(|(least, _)| least >= short.hi)
            }
            _ => false,
        })
    }
}

impl Convex {
    /// Whether a line or an arc is proved to go nowhere outside the face by more than `reach`.
    fn holds(&self, curve: &Curve, over: Extent1d, reach: f64) -> bool {
        // past a sharp corner a place may be far from the face and barely beyond either side; the
        // other half is for corners that turn in by a rounding (`Convex::of`)
        let beyond = 0.5 * reach * self.sharp;
        matches!(curve, Curve::Line(_) | Curve::Circle(_))
            && (self.sides.iter())
                .all(|&(out, side)| (farthest(curve, over, out) - Ivl::from(side)).hi <= beyond)
    }

    /// `None` where an edge is no line, there are more than `MOST`, a corner turns in by more than a
    /// hundredth of the zone, or the ring is not proved the outer.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn of(l: &Rails<'_>, zone: f64, meter: &mut Meter<'_>) -> Result<Option<Self>, InsertError> {
        /// Each side is read against each corner.
        const MOST: usize = 64;
        let n = l.edges.len();
        if !(3..=MOST).contains(&n) || !l.edges.iter().all(|e| matches!(e.0, Curve::Line(_))) {
            return Ok(None);
        }
        // the first pays for the last loop, some ten sums a corner and side
        meter.pay((n + n * n / READ_PER_UNIT) as u64)?;
        if l.region.is_bounded() != Some(true) {
            return Ok(None);
        }
        let corners: Vec<_> = (l.edges.iter()).map(|e| ends(e.0, e.1)).collect();
        // a place inside, if no corner turns in
        let mid = corners
            .iter()
            .flatten()
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| {
                s + Vec3::new(p[0].mid(), p[1].mid(), p[2].mid())
            });
        let mid = mid / (2 * n) as f64;
        let mut sides = Vec::with_capacity(n);
        for (&(curve, over, _), &corners) in l.edges.iter().zip(&corners) {
            let [a, b] = [over.min(), over.max()].map(|t| curve.point(t));
            let (d, w) = (b - a, a.to_vec() - mid);
            let out = w - d * (w.dot(d) / d.dot(d));
            let long = out.length();
            if long.is_nan() || long <= 0.0 {
                return Ok(None);
            }
            let out = out / long;
            sides.push((out, reaches(corners, out).lo));
        }
        // two sides that meet turn by the angle between their ways out
        let next = sides.iter().cycle().skip(1);
        let half = sides
            .iter()
            .zip(next)
            .map(|(a, b)| 0.5 * (a.0 + b.0).length());
        let sharp = half.fold(1.0, f64::min);
        let rounding = 0.01 * zone * sharp;
        let flat = sides.iter().all(|&(out, side)| {
            let mut corners = corners.iter().flatten();
            corners.all(|&p| (dot(p, out) - Ivl::from(side)).hi <= rounding)
        });
        Ok((flat && sharp > 1e-6).then_some(Self { sides, sharp }))
    }
}

/// Whether two loops are proved to have no place in common: each pair of their edges by their
/// boxes, as two circles ([`circles_clear`]) or lines ([`lines_apart`]), or by the boxes of their
/// pieces, halved the longer first. `false` where a pair is not proved so in [`PIECES`] pairs of
/// pieces.
///
/// # Errors
///
/// A spent budget and a stop.
fn parted(a: &Rails<'_>, b: &Rails<'_>, meter: &mut Meter<'_>) -> Result<bool, InsertError> {
    if !(a.all && b.all) {
        return Ok(false);
    }
    // an enclosure of the points over a piece, and its size
    let hull = |c: &Curve, t: (f64, f64)| {
        let p = c.enclose_over(t.0, t.1);
        let size = [p.x, p.y, p.z].map(|x| x.hi - x.lo);
        (p, size.into_iter().fold(0.0, f64::max))
    };
    for &(ca, ta, ba) in &a.edges {
        for &(cb, tb, bb) in &b.edges {
            meter.pay(1)?;
            if ba.zip(bb).is_some_and(|(x, y)| x.min_distance(&y) > 0.0)
                || circles_clear(ca, cb).is_some_and(|d| d > 0.0)
                || lines_apart(ca, ta, cb, tb)
            {
                continue;
            }
            let mut open = vec![((ta.min(), ta.max()), (tb.min(), tb.max()))];
            let mut asked = 0;
            while let Some((ta, tb)) = open.pop() {
                asked += 1;
                if asked > PIECES {
                    return Ok(false);
                }
                meter.pay(spans(ca, ta.0, ta.1) + spans(cb, tb.0, tb.1))?;
                let ((p, size_a), (q, size_b)) = (hull(ca, ta), hull(cb, tb));
                let apart = |x: Ivl, y: Ivl| x.hi < y.lo || y.hi < x.lo;
                if apart(p.x, q.x) || apart(p.y, q.y) || apart(p.z, q.z) {
                    continue;
                }
                let halves = if size_a >= size_b {
                    halved(ta).map(|h| h.map(|t| (t, tb)))
                } else {
                    halved(tb).map(|h| h.map(|t| (ta, t)))
                };
                let Some(halves) = halves else {
                    return Ok(false);
                };
                open.extend(halves);
            }
        }
    }
    Ok(true)
}

/// The halves of `[t.0, t.1]`, where a number lies between.
fn halved(t: (f64, f64)) -> Option<[(f64, f64); 2]> {
    let mid = t.0.midpoint(t.1);
    (t.0 < mid && mid < t.1).then_some([(t.0, mid), (mid, t.1)])
}

/// Whether two lines are proved apart: along the way square to `a` from it to `b`'s middle, `a`
/// ends before `b` begins. `false` unless both are lines.
fn lines_apart(a: &Curve, ta: Extent1d, b: &Curve, tb: Extent1d) -> bool {
    let (Curve::Line(l), Curve::Line(_)) = (a, b) else {
        return false;
    };
    let d = l.direction();
    let to = b.point(tb.mid()) - a.point(ta.mid());
    let n = to - d * (to.dot(d) / d.dot(d));
    let [a, b] = [ends(a, ta), ends(b, tb)].map(|e| reaches(e, n));
    a.hi < b.lo || b.hi < a.lo
}

/// What [`inside_out`] says of a face.
pub(super) enum Passed {
    /// No loop is anywhere outside what the others bound by more than the zone, proved.
    None,
    /// One is, proved.
    Refused(InsertError),
    /// No such place was proved, and none proved absent: [`Owed::RimsApart`].
    ///
    /// [`Owed::RimsApart`]: scx_num::cert::Owed::RimsApart
    Doubt,
}

/// Whether two rings of a face ([`rings`]: its loops, and the parts of one that comes back to a
/// vertex), each bounded by faces the blend made (`new`), lie on the wrong side of each other (row
/// PF11386): a tube's flat end where its two rims' rounds need more than the wall holds. The rounds'
/// rails have passed each other, the loop that was outside is the inside one, and nothing is left
/// between them. The rails of a circular round are circles, and the round then crosses the other in a
/// way [`breaks`](super::breaks) proves; a curvature-continuous one is a net, and that pair stays
/// undecided there. So the loops are asked themselves, as [`swallowed`](super::swallowed) asks one the
/// blend does not bound.
///
/// **Proved clear**, over the whole of a loop and not at places of it: against another loop, where
/// both run round circles in a plane, in closed form ([`Ring::within`]), or a round hole stands off
/// lines and arcs ([`Ring::stands_off`]), or a loop of lines and arcs goes nowhere outside a convex
/// one ([`Rails::between_sides`]); against the rest, where it has no place in common with any
/// ([`parted`]) and one of its points is proved inside the region they bound.
///
/// **Refused**: one point of a loop proved outside what the others bound, and proved further than the
/// zone from every edge of theirs ([`farther`]), is proof enough, since the face's region is within
/// theirs. (Further than two zones from a ring joined to it at a vertex: up to there the insert makes
/// two rims one, row PF10289. That width is its, not chosen here, and goes to one zone with it, row
/// PF10945.) It is looked for only on a loop not proved clear: at seventeen places of each edge and,
/// where they come near the others, at the deepest between them ([`deepest`]).
///
/// **In doubt**: a loop neither proved clear nor proved outside. The blend is built and owes
/// [`Owed::RimsApart`](scx_num::cert::Owed::RimsApart).
///
/// A loop is asked against every other but those proved holes that stand apart from it: a hole's region
/// is all there is outside it, so a loop whose box in the face's own uv, whatever whole turns away, does
/// not meet the hole's is within it. How far apart two loops are in space says nothing off a plane, nor
/// which is the larger.
///
/// # Errors
///
/// A spent budget and a stop: each loop and edge read, pair of boxes and point asked is paid for
/// before it is read, and the stop asked with it.
// perf: PF11386: only on a face with two loops or more that the blend bounds: their boxes swept along
// one direction, each pair near each other proved clear, and only where that fails a search
pub(super) fn inside_out(
    face: Face<'_>,
    made: &[MadeFace],
    new: &BTreeSet<FaceId>,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Passed, InsertError> {
    let by = |ring: &[Use<'_>], meter: &mut Meter<'_>| -> Result<_, InsertError> {
        for fin in ring.iter().flat_map(|u| u.edge().fins()) {
            meter.walk(1)?;
            if new.contains(&fin.face) {
                return Ok(Some(fin.face));
            }
        }
        Ok(None)
    };
    let mut bounded = Vec::new();
    for l in face.loops() {
        for ring in rings(face, l, meter)? {
            if let Some(across) = by(&ring, meter)? {
                bounded.push((across, ring));
            }
        }
    }
    if bounded.len() < 2 {
        return Ok(Passed::None);
    }
    let mut loops = Vec::with_capacity(bounded.len());
    for (across, ring) in bounded {
        loops.push(Rails::new(face, ring, across, zone, meter)?);
    }
    let near = neighbours(&mut loops, face.surface(), meter)?;
    let mut known: BTreeMap<(usize, usize), bool> = BTreeMap::new();
    let mut doubt = false;
    for (i, (l, near)) in loops.iter().zip(&near).enumerate() {
        // the loops this one is not proved clear of as one ring of another
        let mut open = Vec::new();
        let mut apart = true;
        for (k, o) in near.iter().filter_map(|&k| Some((k, loops.get(k)?))) {
            meter.pay(1)?;
            let rings = l.ring.as_ref().zip(o.ring.as_ref());
            let reach = width(l, o, zone);
            if rings.is_some_and(|(l, o)| l.within(o, reach)) {
                continue;
            }
            // a hole against straight sides, either way round
            meter.pay((l.edges.len() + o.edges.len()) as u64)?;
            let clear = |hole: &Rails<'_>, side: &Rails<'_>| {
                let ring = hole.ring.as_ref();
                side.all && ring.is_some_and(|r| r.stands_off(&side.edges, reach))
            };
            if clear(o, l) || (clear(l, o) && l.centre_in(o, meter)?) {
                continue;
            }
            for (inner, outer) in [(l, o), (o, l)] {
                let sides = outer.convex.as_ref().map_or(0, |c| c.sides.len());
                meter.walk(4 * sides * inner.edges.len())?;
            }
            if l.between_sides(o, reach) || o.between_sides(l, reach) {
                continue;
            }
            open.push(o);
            let pair = (i.min(k), i.max(k));
            if !apart {
                continue;
            }
            apart = if let Some(&told) = known.get(&pair) {
                told
            } else {
                let told = parted(l, o, meter)?;
                known.insert(pair, told);
                told
            };
        }
        if open.is_empty() {
            continue;
        }
        match outside(face, l, &open, apart, zone, meter)? {
            Found::Clear => {}
            Found::Doubt => doubt = true,
            Found::Outside(at) => {
                return Ok(Passed::Refused(refusal(face, made, l, &open, at, meter)?));
            }
        }
    }
    Ok(if doubt { Passed::Doubt } else { Passed::None })
}

/// How far a place of `l` may lie beyond `o`: the zone, or, of two rings the insert joined at a
/// vertex, its own width of two zones, which ends with row PF10945 (one limit, D190).
const fn width(l: &Rails<'_>, o: &Rails<'_>, zone: f64) -> f64 {
    if l.of == o.of { 2.0 * zone } else { zone }
}

/// What [`outside`] says of a loop.
enum Found {
    Clear,
    Doubt,
    Outside(Point3),
}

/// Whether a place of `l` is proved outside the region that `open`, the loops it is not proved clear
/// of, bound, farther from each than it may lie ([`width`]); or none is, where `l` has no place in
/// common with them (`apart`).
///
/// # Errors
///
/// A spent budget and a stop.
fn outside(
    face: Face<'_>,
    l: &Rails<'_>,
    open: &[&Rails<'_>],
    apart: bool,
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Found, InsertError> {
    // what they bound together, of one the region it was read as
    let both;
    let bound = if let [one] = open {
        &one.region
    } else {
        for o in open {
            meter.pay(stored_units(&o.uses))?;
        }
        let rec = face.record();
        let of = open.iter().flat_map(|o| &o.region.record().loops);
        let rec = FaceRecord::new(rec.surface.clone(), rec.sides, of.cloned().collect());
        both = meter.region(rec)?;
        &both
    };
    let pcurves = || {
        l.uses.iter().filter_map(|u| match &u.record().geom {
            UseGeom::Pcurve { curve, interval } => Some((curve, *interval)),
            UseGeom::Point(_) => None,
        })
    };
    if apart {
        for (curve, interval) in pcurves() {
            if is_on(bound, curve, interval.mid(), UvSide::Inside, meter)?.is_some() {
                return Ok(Found::Clear);
            }
        }
    }
    // the edges of the rings joined to this one at a vertex, or of the others
    let beyond = |joined: bool| {
        let of = open.iter().filter(move |o| (o.of == l.of) == joined);
        of.flat_map(|o| &o.uses).map(|u| u.edge())
    };
    for (curve, interval) in pcurves() {
        let place = |t: f64| held(face.surface(), curve.point(t), zone);
        let margin = |t: f64, meter: &mut Meter<'_>| -> Result<(f64, Point3), InsertError> {
            meter.pay(1)?;
            let uv = place(t);
            let at = face.surface().point(uv);
            let joined = near_to(at, beyond(true), meter)?;
            let off = near_to(at, beyond(false), meter)?;
            let told = match Extent2d::from_point(uv) {
                Some(cell) => meter.side(bound, cell)?,
                None => None,
            };
            let side = match told {
                Some(UvSide::Outside) if off.min(joined).is_finite() => {
                    -off.min((joined - zone).max(0.0))
                }
                Some(UvSide::Inside) => off.min(joined),
                _ => 0.0,
            };
            Ok((side, at))
        };
        let proved = |t: f64, meter: &mut Meter<'_>| -> Result<bool, InsertError> {
            // a pole or an end is a place of the curves beside it
            let edges = open.iter().flat_map(|o| {
                let limit = width(l, o, zone);
                o.edges.iter().map(move |&(c, over, _)| (c, over, limit))
            });
            is_past(bound, curve, t, edges, meter)
        };
        if let Some(at) = deepest(interval, zone, margin, proved, meter)? {
            return Ok(Found::Outside(at));
        }
    }
    Ok(Found::Doubt)
}

/// The refusal of `l`, a place of which is outside `open` at `at`: it names the loop crossed, the one
/// whose rail is nearest.
fn refusal(
    face: Face<'_>,
    made: &[MadeFace],
    l: &Rails<'_>,
    open: &[&Rails<'_>],
    at: Point3,
    meter: &mut Meter<'_>,
) -> Result<InsertError, InsertError> {
    // two searches of them
    meter.walk(2 * made.len())?;
    let edge_of = |f: FaceId| made.iter().find(|m| m.face() == f).map(MadeFace::edge);
    let mut crossed: Option<(f64, FaceId)> = None;
    for o in open {
        let off = near_to(at, o.uses.iter().map(|u| u.edge()), meter)?;
        if crossed.is_none_or(|c| off < c.0) {
            crossed = Some((off, o.across));
        }
    }
    let pair = crossed.and_then(|c| edge_of(c.1)).zip(edge_of(l.across));
    Ok(match pair {
        Some((a, b)) => InsertError::BandsCross {
            edges: [a.min(b), a.max(b)],
            face: face.id(),
            at,
            past_ends: Vec::new(),
            near_ends: Vec::new(),
        },
        None => InsertError::Consumed {
            face: face.id(),
            loops: face.loops().len(),
        },
    })
}

/// Of each of `loops`, put in order along a direction of `surface`, the others it is asked against: all
/// but those proved holes whose boxes in uv are apart from its own, whatever whole turns away.
///
/// # Errors
///
/// A spent budget and a stop.
fn neighbours(
    loops: &mut [Rails<'_>],
    surface: &Surface,
    meter: &mut Meter<'_>,
) -> Result<Vec<BTreeSet<usize>>, InsertError> {
    let domain = surface.domain();
    // round a closed direction the least of a box says nothing of who comes next
    let along: Option<fn(&Extent2d) -> Extent1d> = if domain.u.period().is_none() {
        Some(Extent2d::x_interval)
    } else if domain.v.period().is_none() {
        Some(Extent2d::y_interval)
    } else {
        None
    };
    let run = |l: &Rails<'_>| {
        let run = along.zip(l.drawn).map(|(along, b)| along(&b));
        run.map_or((f64::NEG_INFINITY, f64::INFINITY), |e| (e.min(), e.max()))
    };
    meter.pay(loops.len() as u64)?;
    loops.sort_by(|a, b| run(a).0.total_cmp(&run(b).0));
    let mut near: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); loops.len()];
    let mut ask = |a: usize, of: usize| {
        if let Some(n) = near.get_mut(a) {
            n.insert(of);
        }
    };
    let apart = |a: &Rails<'_>, b: &Rails<'_>| {
        let boxes = a.drawn.zip(b.drawn);
        boxes.is_some_and(|(a, b)| boxes_apart(a, b, surface))
    };
    for (i, a) in loops.iter().enumerate() {
        if !a.hole {
            meter.pay(loops.len() as u64)?;
            for (k, b) in loops.iter().enumerate().filter(|&(k, _)| k != i) {
                ask(k, i);
                if !b.hole || !apart(a, b) {
                    ask(i, k);
                }
            }
            continue;
        }
        let to = run(a).1;
        for (k, b) in loops.iter().enumerate().skip(i + 1) {
            meter.pay(1)?;
            if run(b).0 > to {
                break;
            }
            if !apart(a, b) {
                ask(i, k);
                ask(k, i);
            }
        }
    }
    Ok(near)
}

/// About how far `p` is from the nearest of `edges`, as their feet are evaluated: where to look, and
/// no bound either way. Infinite where no foot is found. An edge whose box is farther than one found
/// is not asked.
fn near_to<'a>(
    p: Point3,
    edges: impl Iterator<Item = Edge<'a>>,
    meter: &mut Meter<'_>,
) -> Result<f64, InsertError> {
    let mut least = f64::INFINITY;
    for edge in edges {
        meter.pay(1)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let bx = edge.bounding_box();
        if bx.is_some_and(|b| b.min_distance_to_point(p) > least) {
            continue;
        }
        let foot = match curve.invert_within(p, Some(interval), meter.budget, meter.stop) {
            Ok(Inversion::Inside(f) | Inversion::Outside(f)) => f.point,
            Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => continue,
        };
        least = least.min((p - foot).length());
    }
    Ok(least)
}

/// The box in uv that holds the place of `curve` at the stored parameter `t`, where all of it is proved
/// on `side` of `region`. The place is not moved onto the surface's domain: of holes alone nothing is
/// told past its end.
///
/// # Errors
///
/// A spent budget and a stop.
fn is_on(
    region: &PaidRegion,
    curve: &Curve2,
    t: f64,
    side: UvSide,
    meter: &mut Meter<'_>,
) -> Result<Option<Extent2d>, InsertError> {
    // at a knot the spans on either side
    meter.pay(match curve {
        Curve2::OnChart(on) => 1 + on.spans_over(t, t) as u64,
        _ => 2,
    })?;
    let at = curve.enclose_over(t, t);
    let Some(cell) = Extent2d::from_bounds(at.x.lo, at.y.lo, at.x.hi, at.y.hi) else {
        return Ok(None);
    };
    Ok((meter.side(region, cell)? == Some(side)).then_some(cell))
}

/// Whether the place of the pcurve `curve` at `t` is proved outside `region` and farther from each of
/// `edges` than its limit.
///
/// # Errors
///
/// A spent budget and a stop.
fn is_past<'a>(
    region: &PaidRegion,
    curve: &Curve2,
    t: f64,
    edges: impl Iterator<Item = (&'a Curve, Extent1d, f64)>,
    meter: &mut Meter<'_>,
) -> Result<bool, InsertError> {
    let Some(cell) = is_on(region, curve, t, UvSide::Outside, meter)? else {
        return Ok(false);
    };
    let Some(p) = enclosed(&region.record().surface, cell, meter)? else {
        return Ok(false);
    };
    for (curve, over, limit) in edges {
        if !farther(p, curve, over, limit, meter)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The places of `surface` over `cell`, enclosed; `None` where they have no enclosure, and where it would
/// read more than [`PATCHES`] patches of a net, or [`PATCH_POLES`] of their poles. A unit for the search
/// of the knots that tells, then one for each pole, before the first patch is read.
///
/// # Errors
///
/// A spent budget and a stop.
fn enclosed(
    surface: &Surface,
    cell: Extent2d,
    meter: &mut Meter<'_>,
) -> Result<Option<[Ivl; 3]>, InsertError> {
    let each = match surface {
        Surface::Nurbs(n) => (n.degree(ParamAxis::U) + 1) * (n.degree(ParamAxis::V) + 1),
        _ => 1,
    };
    meter.pay(1)?;
    let Some(patches) = surface.jet_parts(cell, PATCHES.min(PATCH_POLES / each)) else {
        return Ok(None);
    };
    meter.pay((patches * each) as u64)?;
    let p = surface.jet_over(cell).map(|j| [j.p.x, j.p.y, j.p.z]);
    Ok(p.filter(|p| p.iter().all(|c| c.is_finite())))
}

/// Whether every place of `curve` over `over` is proved farther from `p` than `limit`: by the boxes of
/// its pieces, halved where they come nearer. `false` where [`PIECES`] of them do not show it.
///
/// # Errors
///
/// A spent budget and a stop.
fn farther(
    p: [Ivl; 3],
    curve: &Curve,
    over: Extent1d,
    limit: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, InsertError> {
    let least = Ivl::from(limit).square().hi;
    let mut open = vec![(over.min(), over.max())];
    let mut asked = 0;
    while let Some(t) = open.pop() {
        asked += 1;
        if asked > PIECES {
            return Ok(false);
        }
        meter.pay(spans(curve, t.0, t.1))?;
        let q = curve.enclose_over(t.0, t.1);
        let [x, y, z] = [p[0] - q.x, p[1] - q.y, p[2] - q.z].map(|d| Ivl::from(d.mig()).square());
        if (x + y + z).lo > least {
            continue;
        }
        let Some(halves) = halved(t) else {
            return Ok(false);
        };
        open.extend(halves);
    }
    Ok(true)
}

/// A place of an edge over `over` where `margin`, its distance from other loops' rails, negative
/// outside what they bound, is about under `-zone` and `proved` says so; `None` where none is found.
/// Seventeen places are read, the stored ends among them; round each that is the least among its
/// neighbours and near the rails for the way to them, the least margin is closed in on (golden
/// section). The margin changes by no more than the way along the edge, so a place farther from the
/// rails than from both its neighbours has no crossing up to them, but for the edge's bend between two
/// places. After a place that was not proved only one a tenth deeper is asked again.
fn deepest(
    over: Extent1d,
    zone: f64,
    margin: impl Fn(f64, &mut Meter<'_>) -> Result<(f64, Point3), InsertError>,
    proved: impl Fn(f64, &mut Meter<'_>) -> Result<bool, InsertError>,
    meter: &mut Meter<'_>,
) -> Result<Option<Point3>, InsertError> {
    const PARTS: u32 = 16;
    const STEPS: usize = 24;
    let (from, to) = (over.min(), over.max());
    let mut asked = zone;
    let mut told = |t: f64, m: f64, meter: &mut Meter<'_>| -> Result<bool, InsertError> {
        if m >= -asked {
            return Ok(false);
        }
        asked = 1.1 * -m;
        proved(t, meter)
    };
    let mut read: Vec<(f64, f64, Point3)> = Vec::new();
    for k in 0..=PARTS {
        let t = match k {
            0 => from,
            PARTS => to,
            _ => (from + over.length() * f64::from(k) / f64::from(PARTS)).clamp(from, to),
        };
        let (m, at) = margin(t, meter)?;
        if told(t, m, meter)? {
            return Ok(Some(at));
        }
        read.push((t, m, at));
    }
    for (k, &(t, m, at)) in read.iter().enumerate() {
        let sides = [k.checked_sub(1), k.checked_add(1)].map(|i| i.and_then(|i| read.get(i)));
        let least = sides.iter().flatten().all(|n| m <= n.1);
        let near = sides
            .iter()
            .flatten()
            .any(|n| m <= 2.0 * (n.2 - at).length());
        if !least || !near {
            continue;
        }
        let [mut a, mut b] = sides.map(|n| n.map_or(t, |n| n.0));
        let golden = 0.5 * (5f64.sqrt() - 1.0);
        let place =
            |a: f64, b: f64| [b - golden * (b - a), a + golden * (b - a)].map(|t| t.clamp(a, b));
        let [mut c, mut d] = place(a, b);
        let (mut fc, mut fd) = (margin(c, meter)?, margin(d, meter)?);
        for _ in 0..STEPS {
            for (t, f) in [(c, fc), (d, fd)] {
                if told(t, f.0, meter)? {
                    return Ok(Some(f.1));
                }
            }
            if fc.0 <= fd.0 {
                (b, d, fd) = (d, c, fc);
                c = place(a, b)[0];
                fc = margin(c, meter)?;
            } else {
                (a, c, fc) = (c, d, fd);
                d = place(a, b)[1];
                fd = margin(d, meter)?;
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests;
