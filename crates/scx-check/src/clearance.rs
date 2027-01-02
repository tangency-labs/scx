// Written for solidcorex. Apache-2.0.
//! Vertex clearance (research 74 §3.3, the vertex half of `CF2b`'s planned clearance; built
//! by RP1, research 75 §13): two vertices of one body within coincidence of each other.
//!
//! Coincidence is 04's merged-points rule as `scx-stitch` reads it: two vertices are one
//! point when their distance is within the larger of their reaches (each recorded accuracy,
//! at least the resolution's zone). A body with such a pair breaks clearance, and a stitch
//! refuses the same pair (`StitchRefusal::VerticesWithinCoincidence`).
//!
//! **Method.** The vertices binned in a grid of cubes of side twice the body's widest
//! reach; a pair within that reach lies in one cube or two adjacent ones, since the
//! coordinates' quotients by the side differ by at most a half (and a rounding). Each vertex
//! is tested against the later vertices (in id order) of its own and its 26 neighbouring
//! cubes. An axis-aligned body puts whole faces in one `x` slice, which a sort along one
//! axis would test pair by pair; the grid tests only points within two sides of each other.
//! A body whose coordinates are past `2^52` sides falls back to one cube (every pair). The
//! distance is enclosed in intervals from the stored points, so the bracket holds the true
//! distance. A finding needs the upper bound within the allowance; a bracket that straddles
//! it is undecided ([`Why::Precision`]); at the resolution itself two are two ([`Limit`]). Spread-out vertices cost `O(V log V)`; vertices
//! crowded within the widest reach cost up to `O(V²)` pair tests, each charged one budget
//! unit. It runs after the gaps, on what they left of the budget.

use std::cell::OnceCell;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::point_grid::PointGrid;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Since, Vertex, VertexId, ends_rounding};
use scx_curve::{Curve, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_num::tol::{least_apart_along, rounding_along};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Bracket, GapError, Short, curve_curve_gap, point_curve_gap};

use crate::cross::{length, off_curve};
use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, NEAR, reach};

/// Every pair of vertices of `body` within coincidence, the lower id first. Each candidate
/// pair (in one cube or neighbouring ones) costs one unit; once the budget runs out, every
/// candidate left is undecided ([`Why::Exhausted`], the bracket `[0, inf)`), as a gap search
/// out of its share is (74 R6). Never a false finding, and never an error but the stop.
///
/// With `moved`, the vertices an edit made or changed in id order, only the pairs with one of them: the two
/// others stand as they stood.
pub(crate) fn run(
    body: &Brep,
    moved: Option<&[VertexId]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    if moved.is_some_and(<[_]>::is_empty) {
        return Ok(Found::default());
    }
    let (res, far) = (body.resolution(), Extent::of(body, stop));
    let mut items: Vec<(VertexId, Point3, f64, _)> = body
        .vertices()
        .map(|v| (v.id(), v.point(), reach(v.accuracy(), res), v.accuracy()))
        .collect();
    // A charge past the limit would still count its work, so the remaining budget is read
    // first and the work stays within the limit.
    let n = items.len() as u64;
    let mut starved = budget.remaining() < n || budget.charge(n).is_err();
    let widest = items.iter().map(|it| it.2).fold(0.0, f64::max);
    if let Some(moved) = moved {
        // perf: only what is about the moved ones is binned
        let near = about(moved.iter().filter_map(|&v| body.vertex(v)), 2.0 * widest);
        items.retain(|it| near(it.1));
    }
    let grid = PointGrid::new(items.iter().map(|it| it.1), widest);
    let mut out = Found::default();
    for (i, &(a, p, ra, da)) in items.iter().enumerate() {
        if i % 1024 == 0 {
            stop.check().map_err(|_| CheckError::Cancelled)?;
        }
        for j in grid.near(p).filter(|&j| j > i) {
            let Some(&(b, q, rb, db)) = items.get(j) else {
                continue;
            };
            if ![a, b].iter().any(|v| is_in(moved, v)) {
                continue;
            }
            let limit = Limit::new(ra.max(rb), res, &far).knowing(ends_rounding([da, db], res));
            let allowed = limit.reach();
            let (a, b) = if a < b { (a, b) } else { (b, a) };
            starved = starved || budget.remaining() < 1 || budget.charge(1).is_err();
            if starved {
                if let Some(distance) = Bracket::new(0.0, f64::INFINITY) {
                    out.undecided.push(Undecided::VerticesWithinCoincidence {
                        a,
                        b,
                        distance,
                        allowed: Length::from_mm(allowed),
                        why: Why::Exhausted,
                    });
                }
                continue;
            }
            let Some(distance) = distance(p, q) else {
                continue;
            };
            match limit.points(p, q, budget) {
                Place::Two => {}
                Place::One => out.list.push(Finding::VerticesWithinCoincidence {
                    a,
                    b,
                    distance,
                    allowed: Length::from_mm(allowed),
                }),
                Place::Open => out.undecided.push(Undecided::VerticesWithinCoincidence {
                    a,
                    b,
                    distance,
                    allowed: Length::from_mm(allowed),
                    why: Why::Precision,
                }),
            }
        }
    }
    stop.check().map_err(|_| CheckError::Cancelled)?;
    Ok(out)
}

/// Whether `id` is one of `some`, in order; any is where there is no such list.
fn is_in<I: Ord>(some: Option<&[I]>, id: &I) -> bool {
    some.is_none_or(|s| s.binary_search(id).is_ok())
}

/// Whether a place lies in the box of `vertices` grown by `by`.
fn about<'a>(vertices: impl Iterator<Item = Vertex<'a>>, by: f64) -> impl Fn(Point3) -> bool {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in vertices {
        let p = v.point();
        for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip([p.x, p.y, p.z]) {
            (*lo, *hi) = (lo.min(x - by), hi.max(x + by));
        }
    }
    move |p| {
        let at = [p.x, p.y, p.z].into_iter().zip(lo.into_iter().zip(hi));
        at.into_iter().all(|(x, (lo, hi))| lo <= x && x <= hi)
    }
}

/// How far apart two entities stand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Place {
    /// Nearer than two places are.
    One,
    /// Two places.
    Two,
    /// Not told.
    Open,
}

/// How far out a body's places stand: the largest `|x|`, `|y|` and `|z|` found, each for itself. A
/// thickness is drawn from the body's own places, so their rounding along it is its rounding, wherever its two
/// sides end up (a floor `25 - 24.99999` thick stands at zero).
///
/// Read from the vertices and three points of each edge, when first asked and once: what bulges past those is
/// missed, so they are a size for the rounding, no bound of the body. Not from the body's box, whose first read is
/// stored in the body, and a check leaves the body as it was.
#[derive(Debug)]
pub(crate) struct Extent<'a> {
    body: Option<(&'a Brep, &'a Stop)>,
    at: OnceCell<[f64; 3]>,
}

/// How many vertices or edges are read between two looks at the stop.
const POLL: usize = 256;

impl<'a> Extent<'a> {
    /// `body`'s, when it is asked. Whoever asks looks at `stop` before it ends: a read it cut short is `None`.
    pub(crate) const fn of(body: &'a Brep, stop: &'a Stop) -> Self {
        Self {
            body: Some((body, stop)),
            at: OnceCell::new(),
        }
    }

    /// One already read.
    pub(crate) fn known(at: [f64; 3]) -> Self {
        Self {
            body: None,
            at: OnceCell::from(at),
        }
    }

    /// The three, paid for by a unit a vertex and an edge when they are first read; `None` where the budget has not
    /// that much, or the stop is up.
    fn read(&self, budget: &mut Budget) -> Option<[f64; 3]> {
        if let Some(at) = self.at.get() {
            return Some(*at);
        }
        let (body, stop) = self.body?;
        let units = (body.vertices().len() + body.edges().len()) as u64;
        if budget.remaining() < units || budget.charge(units).is_err() {
            return None;
        }
        let mut at = Far::default();
        for (i, v) in body.vertices().enumerate() {
            if i % POLL == 0 && stop.is_set() {
                return None;
            }
            at.vertex(v);
        }
        for (i, e) in body.edges().enumerate() {
            if i % POLL == 0 && stop.is_set() {
                return None;
            }
            at.edge(e);
        }
        Some(*self.at.get_or_init(|| at.0))
    }
}

/// The largest `|x|`, `|y|` and `|z|` of what was read ([`Extent`]).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Far([f64; 3]);

impl Far {
    fn point(&mut self, p: Point3) {
        for (m, x) in self.0.iter_mut().zip([p.x, p.y, p.z]) {
            *m = m.max(x.abs());
        }
    }

    fn vertex(&mut self, v: Vertex<'_>) {
        self.point(v.point());
    }

    fn edge(&mut self, e: Edge<'_>) {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let long = interval.max() - interval.min();
            for k in [0.25, 0.5, 0.75] {
                self.point(curve.point(interval.min() + long * k));
            }
        }
    }

    /// Whether this is as far out as `other` along each axis where `other` and `another` differ.
    fn covers_the_difference(&self, other: &Self, another: &Self) -> bool {
        let pairs = other.0.iter().zip(&another.0);
        (self.0.iter().zip(pairs)).all(|(m, (a, b))| a == b || (m >= a && m >= b))
    }
}

/// Whether `body`'s places stand exactly as far out as `base`'s ([`Extent`]), given what differs ([`Brep::changed_since`]).
/// Where they do, a question about entities that are as they were has `base`'s answer. A unit for each vertex and edge
/// come to; no where the budget has not that much, so that everything is asked.
///
/// perf: what the two share is read only until it stands as far out as what they do not, mostly a few corners.
pub(crate) fn same_extent(
    (body, base): (&Brep, &Brep),
    since: &Since,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    let all_new = since.vertices.len() == body.vertices().len();
    if all_new && since.edges.len() == body.edges().len() {
        // nothing is as it was, so there is no answer to take
        return Ok(false);
    }
    let mut read = 0_usize;
    let mut pay = |n: usize| {
        read += n;
        if read >= POLL {
            read = 0;
            stop.check().map_err(|_| CheckError::Cancelled)?;
        }
        let n = n as u64;
        Ok::<_, CheckError>(budget.remaining() >= n && budget.charge(n).is_ok())
    };
    let (mut now, mut was) = (Far::default(), Far::default());
    let (mut new_vertices, mut new_edges) = (0, 0);
    for &v in &since.vertices {
        if !pay(1)? {
            return Ok(false);
        }
        body.vertex(v).into_iter().for_each(|v| now.vertex(v));
        match base.vertex(v) {
            Some(v) => was.vertex(v),
            None => new_vertices += 1,
        }
    }
    for &e in &since.edges {
        if !pay(1)? {
            return Ok(false);
        }
        body.edge(e).into_iter().for_each(|e| now.edge(e));
        match base.edge(e) {
            Some(e) => was.edge(e),
            None => new_edges += 1,
        }
    }
    // What is gone is looked for only where the counts say something is.
    if base.vertices().len() + new_vertices > body.vertices().len() {
        for v in base.vertices() {
            if !pay(1)? {
                return Ok(false);
            }
            if body.vertex(v.id()).is_none() {
                was.vertex(v);
            }
        }
    }
    if base.edges().len() + new_edges > body.edges().len() {
        for e in base.edges() {
            if !pay(1)? {
                return Ok(false);
            }
            if body.edge(e.id()).is_none() {
                was.edge(e);
            }
        }
    }
    let mut shared = Far::default();
    if shared.covers_the_difference(&now, &was) {
        return Ok(true);
    }
    for v in body.vertices() {
        if !pay(1)? {
            return Ok(false);
        }
        if since.vertices.binary_search(&v.id()).is_err() {
            shared.vertex(v);
            if shared.covers_the_difference(&now, &was) {
                return Ok(true);
            }
        }
    }
    for e in body.edges() {
        if !pay(1)? {
            return Ok(false);
        }
        if since.edges.binary_search(&e.id()).is_err() {
            shared.edge(e);
            if shared.covers_the_difference(&now, &was) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// When two entities are one place. Where one states an accuracy past the resolution, within that. Else two
/// that stand exactly the resolution apart are two (Brett's D190, row `PF10945`), and what is recorded
/// under it by no more than the rounding of the body's places along their difference counts as at it
/// ([`least_apart_along`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Limit<'a> {
    res: Resolution,
    /// The wider reach of the two, no less than the resolution.
    reach: f64,
    far: &'a Extent<'a>,
    /// The largest `|x|`, `|y|` and `|z|` the two are stored with, where that may be past the body ([`Self::drawn`]).
    stored: [f64; 3],
    /// The rounding the two record of themselves, of numbers the body no longer holds ([`Self::knowing`]).
    known: f64,
}

/// The largest `|x|`, `|y|` and `|z|` a place of `curve` is summed from, for the curves whose numbers can lie far
/// from their places: a flat arc's centre, a line's origin. Nothing for the others, whose places are read.
fn stored_at(curve: &Curve) -> [f64; 3] {
    match curve {
        Curve::Line(l) => {
            let o = l.origin();
            [o.x, o.y, o.z].map(f64::abs)
        }
        Curve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius().mm());
            let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
            [(o.x, x.x, y.x), (o.y, x.y, y.y), (o.z, x.z, y.z)]
                .map(|(o, x, y)| o.abs().max(r * fmath::hypot(x, y)))
        }
        _ => [0.0; 3],
    }
}

impl<'a> Limit<'a> {
    /// For two entities of a body `far` out, the wider of whose reaches is `reach`.
    pub(crate) fn new(reach: f64, res: Resolution, far: &'a Extent<'a>) -> Self {
        let reach = reach.max(res.zone().mm());
        Self {
            res,
            reach,
            far,
            stored: [0.0; 3],
            known: 0.0,
        }
    }

    /// The same for two edges on `curves`: what a curve is stored with rounds as the body's places do, and may lie
    /// far past them. A lens 1e-5 wide on a chord of 0.77 has its arc's centre 7411 off, whose last place alone is
    /// 9e-13: its width is stored to that, and to no less.
    pub(crate) fn drawn(self, curves: &[&Curve]) -> Self {
        let mut stored = self.stored;
        for c in curves {
            for (m, x) in stored.iter_mut().zip(stored_at(c)) {
                *m = m.max(x);
            }
        }
        Self { stored, ..self }
    }

    /// How far out the two are drawn, axis by axis: the body's places, and the numbers of their own curves.
    fn at(&self, budget: &mut Budget) -> Option<[f64; 3]> {
        let mut at = self.far.read(budget)?;
        for (m, x) in at.iter_mut().zip(self.stored) {
            *m = m.max(x);
        }
        Some(at)
    }

    /// The same for two vertices, or two edges by their vertices, that record a rounding, `known` together
    /// ([`ends_rounding`]): a body cut from a larger one is smaller than the numbers it was made of, and what
    /// those put under the resolution is at it, as for an edge between the two ([`scx_brep::shortest_edge`]).
    pub(crate) const fn knowing(self, known: f64) -> Self {
        Self { known, ..self }
    }

    /// The distance from which two are two whatever they were drawn at.
    pub(crate) const fn reach(self) -> f64 {
        self.reach
    }

    /// Whether one of the two states an accuracy past the resolution.
    fn wide(self) -> bool {
        self.reach > self.res.zone().mm()
    }

    /// Two entities whose distance lies in `[lo, hi]`, their nearest places parted along `n`. Not told where the
    /// budget ends before the extent is read.
    pub(crate) fn read(self, [lo, hi]: [f64; 2], n: Vec3, budget: &mut Budget) -> Place {
        if self.wide() {
            return if lo > self.reach {
                Place::Two
            } else if hi <= self.reach {
                Place::One
            } else {
                Place::Open
            };
        }
        if lo >= self.reach {
            return Place::Two;
        }
        // At one point, however far out, there is no way they are parted in.
        if hi <= 0.0 || n.length() == 0.0 {
            return Place::One;
        }
        let Some(at) = self.at(budget) else {
            return Place::Open;
        };
        match self.bar(n, budget) {
            Some(bar) if lo >= bar => Place::Two,
            Some(bar) if hi < bar => Place::One,
            None if hi < self.reach - 2.0 * rounding_along(n, at).mm() => Place::One,
            _ => Place::Open,
        }
    }

    /// The distance from which two parted along `n` are two; `None` where that is not told.
    pub(crate) fn bar(self, n: Vec3, budget: &mut Budget) -> Option<f64> {
        if self.wide() {
            return Some(self.reach);
        }
        let told = least_apart_along(self.res, n, self.at(budget)?)?;
        Some(told.mm().min(self.reach - self.known))
    }

    /// The body's extent as a vector: the direction in which the rounding is the most, its length.
    fn worst(self, budget: &mut Budget) -> Option<([f64; 3], Vec3)> {
        let at = self.at(budget)?;
        Some((at, Vec3::new(at[0], at[1], at[2])))
    }

    /// The distance from which two are two whichever way they are parted: the resolution less the least
    /// rounding of the three axes, and any way's is no less than that. The reach itself where some way is not told
    /// ([`least_apart_along`]): two nearer than it may be parted that way.
    pub(crate) fn any_way(self, budget: &mut Budget) -> f64 {
        let Some(([x, y, z], worst)) = self.worst(budget) else {
            return self.reach;
        };
        if self.bar(worst, budget).is_none() {
            return self.reach;
        }
        let n = if x <= y && x <= z {
            Vec3::X
        } else if y <= z {
            Vec3::Y
        } else {
            Vec3::Z
        };
        self.bar(n, budget).unwrap_or(self.reach)
    }

    /// Whether two no nearer than `lo` are two, whichever way they are parted.
    pub(crate) fn clears(self, lo: f64, budget: &mut Budget) -> bool {
        if self.wide() {
            lo > self.reach
        } else {
            // As in read(), the resolution itself always suffices. Asking
            // for a finer threshold first can spend the pair's entire
            // remaining grant on the body's extent, even on a clear gap.
            lo >= self.reach || lo >= self.any_way(budget)
        }
    }

    /// The distance under which two are one place whichever way they are parted; `None` where there is none.
    pub(crate) fn one_any_way(self, budget: &mut Budget) -> Option<f64> {
        if self.wide() {
            return Some(self.reach);
        }
        let (at, worst) = self.worst(budget)?;
        let off = 2.0 * rounding_along(worst, at).mm();
        // At the origin itself there is no rounding.
        let least = self.reach - if worst.length() > 0.0 { off } else { 0.0 };
        let least = least.min(self.reach - self.known);
        (least > 0.0).then_some(least)
    }

    /// What the rounding takes off the resolution for a difference along each axis alone ([`least_apart_along`]).
    fn shares(self, budget: &mut Budget) -> Option<[Ivl; 3]> {
        let at = self.at(budget)?;
        let one = |n| Ivl::from(2.0) * Ivl::from(rounding_along(n, at).mm());
        Some([Vec3::X, Vec3::Y, Vec3::Z].map(one))
    }

    /// Whether two entities are two that lie on either side of a slab `lo` thick across `n`: every difference `d` of
    /// their places reaches `lo` or more along `n`, and which of them is the shortest is not known. So the bar is not
    /// `n`'s own: one that leans off it is longer, but may be told by less rounding.
    ///
    /// With `r_i` the rounding along each axis ([`Self::shares`]), `n` and `e = d / |d|` unit and `x = |e - n|`,
    /// `|d| >= lo / (e . n) >= lo (1 + x^2 / 2)`, and `d`'s rounding is `sum r_i |e_i| >= sum r_i (|n_i| - |e_i - n_i|)`
    /// over whichever axes are counted. By Cauchy the two together are no less than
    /// `lo + sum (r_i |n_i| - r_i^2 / (2 lo))` for every `x`: the axes where that is above zero count.
    pub(crate) fn parted(self, lo: f64, n: [Ivl; 3], budget: &mut Budget) -> bool {
        if self.wide() || !(lo > 0.0 && lo < self.reach) {
            return self.clears(lo, budget);
        }
        if self.clears(lo, budget) {
            return true;
        }
        let long = length(n).hi;
        let Some(r) = self.shares(budget) else {
            return false;
        };
        let steep = length(r).hi;
        if !(long > 0.0 && long.is_finite() && steep.is_finite()) {
            return false;
        }
        // Where the rounding is too much of the resolution to be told by, only what is that long is two: such an `e`
        // leans off `n` by what the rounding grows, no faster than `|r|`.
        let much = self.res.zone().mm() / 16.0;
        if steep >= much {
            let own = r
                .iter()
                .zip(&n)
                .fold(Ivl::from(0.0), |sum, (r, n)| sum + *r * Ivl::from(n.mag()))
                / length(n);
            let lean = ((Ivl::from(much) - own) / Ivl::from(steep)).lo.max(0.0);
            let there = Ivl::from(lo) * (Ivl::from(1.0) + Ivl::from(lean).square() / 2.0.into());
            if there.lo < self.reach {
                return false;
            }
        }
        let mut most = Ivl::from(lo);
        for (r, n) in r.into_iter().zip(n) {
            let share =
                r * Ivl::from(n.mig()) / Ivl::from(long) - r.square() / Ivl::from(lo) / 2.0.into();
            most = most + Ivl::from(share.lo.max(0.0));
        }
        most.lo >= self.reach
    }

    /// Whether two places are two whose difference lies in `d` and is no shorter than `least`, for every such
    /// difference: the shortest there can be, and the least rounding any of them has.
    pub(crate) fn parted_over(self, least: f64, d: [Ivl; 3], budget: &mut Budget) -> bool {
        let long = length(d);
        let lo = long.lo.max(least);
        if self.clears(lo, budget) {
            return true;
        }
        if self.wide() || !(lo > 0.0 && long.hi.is_finite()) {
            return false;
        }
        let Some(r) = self.shares(budget) else {
            return false;
        };
        let (mut few, mut most) = (Ivl::from(0.0), Ivl::from(0.0));
        for (r, d) in r.into_iter().zip(d) {
            few = few + r * Ivl::from(d.mig());
            most = most + r * Ivl::from(d.mag());
        }
        let told = (most / Ivl::from(lo)).hi < self.res.zone().mm() / 16.0;
        told && (Ivl::from(lo) + few / Ivl::from(long.hi)).lo >= self.reach
    }

    /// Whether two entities no farther apart than `gap` says are one place: by the difference of `p` and `q`, a
    /// place on either, where nothing states a wider accuracy.
    pub(crate) fn touches(self, gap: Bracket, p: Point3, q: Point3, budget: &mut Budget) -> bool {
        if self.wide() {
            return gap.upper() <= self.reach;
        }
        self.points(p, q, budget) == Place::One
    }

    /// [`Self::read`] for two points.
    pub(crate) fn points(self, p: Point3, q: Point3, budget: &mut Budget) -> Place {
        distance(p, q).map_or(Place::Open, |d| {
            self.read([d.lower(), d.upper()], q - p, budget)
        })
    }
}

/// Every pair of edges of `body` with the same two vertices (the same one, for closed edges)
/// that lie within coincidence of each other, the lower id first (row `PF1801`, the edge
/// half of the clearance): each within the wider of the two edges' reaches, `allowed`, of
/// the other along its whole length. Two entities within the larger of the resolution and
/// their accuracies are one place (docs/09; Brett's 12-10 sub-resolution ruling, clause
/// (a)), as two vertices are: they are one edge held twice (`PF1770`: each copy with its
/// own two faces, their ends at a corner the merge moved 0.0098 off one copy's line, at an
/// edge reach of 0.0098). Edges further apart than that are two edges, however near: a lens
/// or sliver at or above the resolution is a face of the result and stays (clause (e),
/// row `PF2816`; the Boolean's lens collapse proves at the same bar, `PF2788`). Until
/// `PF2816` this was the reaches summed, which read a lens up to twice the resolution wide
/// as one edge.
///
/// **Method.** Edges with a curve are grouped by their sorted vertex pair: only edges in
/// one group are paired, so a body with none sharing both ends pays one sort. For each pair,
/// the middle of each edge against the other edge first (`scx_surface::point_curve_gap`):
/// two arcs of one circle split at two vertices are clear there. A pair not cleared is
/// asked the certified one-sided Hausdorff distance both ways
/// (`scx_surface::curve_curve_gap`); the finding needs both upper bounds within `allowed`.
/// A search that straddles the allowance or ends first is undecided. One budget unit per
/// pair plus the searches' own points; once the budget runs out the pairs left are
/// undecided ([`Why::Exhausted`]).
///
/// With `touched`, the edges an edit made or changed ([`Brep::edges_since`]) in id order, only the pairs with
/// one of them.
pub(crate) fn edges(
    body: &Brep,
    touched: Option<&[EdgeId]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let (res, far) = (body.resolution(), Extent::of(body, stop));
    let mut groups: BTreeMap<[VertexId; 2], Vec<Edge<'_>>> = BTreeMap::new();
    let ends = |e: Edge<'_>| {
        let [p, q] = e.ends();
        [p.min(q), p.max(q)]
    };
    let few = match touched.filter(|t| is_few(body, t)) {
        Some(few) => lone_stars(body, few, stop)?,
        None => None,
    };
    if let Some(few) = few {
        for (pair, at) in few {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            if let Entry::Vacant(group) = groups.entry(pair)
                && let Some(v) = body.vertex(at)
            {
                group.insert(star(v).filter(|&o| ends(o) == pair).collect());
            }
        }
    } else {
        for e in body.edges().filter(is_drawn) {
            groups.entry(ends(e)).or_default().push(e);
        }
    }
    let mut out = Found::default();
    for group in groups.values().filter(|g| g.len() > 1) {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        for (i, &a) in group.iter().enumerate() {
            for &b in group.iter().skip(i + 1) {
                if ![a, b].iter().any(|e| is_in(touched, &e.id())) {
                    continue;
                }
                let (a, b) = if a.id() < b.id() { (a, b) } else { (b, a) };
                let allowed = reach(a.accuracy(), res).max(reach(b.accuracy(), res));
                let limit = Limit::new(allowed, res, &far).drawn(&curves([a, b]));
                let mm = Length::from_mm(allowed);
                let undecided = |gap, why| Undecided::EdgesWithinCoincidence {
                    a: a.id(),
                    b: b.id(),
                    gap,
                    allowed: mm,
                    why,
                };
                if budget.remaining() < 1 || budget.charge(1).is_err() {
                    if let Some(gap) = Bracket::new(0.0, f64::INFINITY) {
                        out.undecided.push(undecided(gap, Why::Exhausted));
                    }
                    continue;
                }
                match twins(a, b, limit, budget, stop)? {
                    Twins::Apart => {}
                    Twins::Within(gap) => out.list.push(Finding::EdgesWithinCoincidence {
                        a: a.id(),
                        b: b.id(),
                        gap,
                        allowed: mm,
                    }),
                    Twins::Open(gap, why) => out.undecided.push(undecided(gap, why)),
                }
            }
        }
    }
    stop.check().map_err(|_| CheckError::Cancelled)?;
    Ok(out)
}

/// Whether so few edges of `body` are `touched` that what is round each is looked up, rather than every edge
/// grouped.
fn is_few(body: &Brep, touched: &[EdgeId]) -> bool {
    touched.len() < body.edges().len() / 8
}

/// The vertex pairs of the edges `touched` that have a curve, each with the one of its two vertices fewer edges
/// end at. `None` where the edges at those come to more than the body has: every edge is grouped then.
///
/// perf: the stars are counted no further than that, so a hub with a side of every face of a fan is not read
/// once for each of them. The caller has paid for a look at each edge of the body.
fn lone_stars(
    body: &Brep,
    touched: &[EdgeId],
    stop: &Stop,
) -> Result<Option<BTreeMap<[VertexId; 2], VertexId>>, CheckError> {
    let mut left = body.edges().len();
    let mut out = BTreeMap::new();
    for e in (touched.iter())
        .filter_map(|&e| body.edge(e))
        .filter(is_drawn)
    {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let [p, q] = e.ends();
        let Entry::Vacant(at) = out.entry([p.min(q), p.max(q)]) else {
            continue;
        };
        let (Some(a), Some(b)) = (body.vertex(p), body.vertex(q)) else {
            continue;
        };
        let (mut of_a, mut of_b) = (a.edges(), b.edges());
        let fewer = loop {
            if of_a.next().is_none() {
                break p;
            }
            if of_b.next().is_none() {
                break q;
            }
            let Some(less) = left.checked_sub(1) else {
                return Ok(None);
            };
            left = less;
        };
        at.insert(fewer);
    }
    Ok(Some(out))
}

/// Whether the edges at both ends of each of the edges `touched` come to no more than the body has: past that
/// every edge is grouped by its ends instead of looked up.
fn are_few_about(body: &Brep, touched: &[EdgeId], stop: &Stop) -> Result<bool, CheckError> {
    let mut left = body.edges().len();
    for e in touched.iter().filter_map(|&e| body.edge(e)) {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        for v in [e.start(), e.end()] {
            let at = v.edges().take(left + 1).count();
            let Some(less) = left.checked_sub(at) else {
                return Ok(false);
            };
            left = less;
        }
    }
    Ok(true)
}

/// Whether the edge has a curve.
fn is_drawn(e: &Edge<'_>) -> bool {
    matches!(e.shape(), EdgeShape::Curve { .. })
}

/// The edges with a curve at `v`, in id order, one closed there once.
fn star(v: Vertex<'_>) -> impl Iterator<Item = Edge<'_>> {
    let mut all: Vec<Edge<'_>> = v.edges().filter(is_drawn).collect();
    all.sort_unstable_by_key(|e| e.id());
    all.dedup_by_key(|e| e.id());
    all.into_iter()
}

/// How two edges of one vertex pair lie (see [`edges`]).
enum Twins {
    /// A point of one is proved further than the allowance from the other.
    Apart,
    /// Each is proved within the allowance of the other: the larger one-sided distance.
    Within(Bracket),
    /// Neither: the bracket reached and why it stayed open.
    Open(Bracket, Why),
}

/// The curves of those edges that have one.
fn curves<'a, const N: usize>(edges: [Edge<'a>; N]) -> Vec<&'a Curve> {
    let of = |e: Edge<'a>| match e.shape() {
        EdgeShape::Curve { curve, .. } => Some(curve),
        EdgeShape::Collapsed => None,
    };
    edges.into_iter().filter_map(of).collect()
}

/// Whether `a` and `b` lie within the limit of each other along their whole lengths: within its reach, and
/// each at its middle nearer than two places are ([`middle`]).
fn twins(
    a: Edge<'_>,
    b: Edge<'_>,
    limit: Limit<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Twins, CheckError> {
    let (
        EdgeShape::Curve {
            curve: ca,
            interval: ia,
        },
        EdgeShape::Curve {
            curve: cb,
            interval: ib,
        },
    ) = (a.shape(), b.shape())
    else {
        return Ok(Twins::Apart);
    };
    let allowed = limit.reach();
    let aim = Aim::Decide {
        allowance: allowed,
        width: NEAR * allowed,
    };
    let read = |r| read_gap(r, allowed);
    // The middles first: the cheap way two edges of one pair part. One middle undecided
    // does not stop the other's: an arc's middle 1e-10 past the allowance from a line is
    // decided by the line's closed form where the line's middle against the arc is a search
    // that closes only to its width (PF2788's 1.00001e-5 sliver).
    let (mut open, mut told) = (None, true);
    for (c, i, other, j) in [(ca, ia, cb, ib), (cb, ib, ca, ia)] {
        match middle(c.point(i.mid()), other, j, limit, budget, stop)? {
            Err(Twins::Open(g, why)) => open = open.or(Some(Twins::Open(g, why))),
            Err(t) => return Ok(t),
            Ok(t) => told &= t,
        }
    }
    // One place of either that is two with the other edge parts them, and an arc cut off its middle has it
    // elsewhere: asked where the middles leave the pair open, and where the search does or ends about the reach.
    // perf: two inversions and two points an arc, only there.
    // `None` where none does and one of the places can't be told.
    let parted = |budget: &mut Budget| -> Result<Option<bool>, CheckError> {
        let mut all = true;
        if limit.wide() {
            return Ok(Some(false));
        }
        for (c, i, other, j) in [(ca, ia, cb, ib), (cb, ib, ca, ia)] {
            let places = outmost(c, i, other);
            all &= places.is_some();
            for p in places.into_iter().flatten().flatten() {
                if let Err(Twins::Apart) = middle(p, other, j, limit, budget, stop)? {
                    return Ok(Some(true));
                }
            }
        }
        Ok(all.then_some(false))
    };
    if (open.is_some() || !told) && parted(budget)? == Some(true) {
        return Ok(Twins::Apart);
    }
    if let Some(t) = open {
        return Ok(t);
    }
    let mut most: Option<Bracket> = None;
    for (c, i, other, j) in [(ca, ia, cb, ib), (cb, ib, ca, ia)] {
        match read(curve_curve_gap(c, i, other, j, aim, budget, stop))? {
            Ok(g) => {
                most = Some(match most {
                    Some(m) if m.upper() >= g.upper() => m,
                    _ => g,
                });
            }
            Err(Twins::Open(..)) if told && parted(budget)? == Some(true) => {
                return Ok(Twins::Apart);
            }
            Err(t) => return Ok(t),
        }
    }
    let about = told && most.is_some_and(|g| g.upper() >= 0.5 * allowed);
    let asked = if about { parted(budget)? } else { Some(false) };
    if asked == Some(true) {
        return Ok(Twins::Apart);
    }
    Ok(within(most, told && asked.is_some()))
}

/// The places of the arc `c` over `i` straight out from a line or a circle, either way, that lie inside it: where it
/// stands farthest from the other, or nearest. Places to ask at, which prove nothing themselves. Two circles about one
/// centre have none, as each is everywhere as far from the other; however little their centres are off, they have
/// two, and the gap differs by twice that between them. `None` where the way out can't be told: a centre too far off
/// for a double.
pub(crate) fn outmost(c: &Curve, i: &Extent1d, other: &Curve) -> Option<[Option<Point3>; 2]> {
    let Curve::Circle(arc) = c else {
        return Some([None; 2]);
    };
    let (o, r) = (arc.frame().origin(), arc.radius().mm());
    let out = match other {
        Curve::Line(l) => {
            let (d, w) = (l.direction(), l.origin() - o);
            w - d * (w.dot(d) / d.dot(d))
        }
        Curve::Circle(k) => k.frame().origin() - o,
        _ => return Some([None; 2]),
    };
    let n = arc.frame().z().as_vec();
    let out = out - n * out.dot(n);
    if out.max_dimension() == 0.0 {
        return Some([None; 2]);
    }
    let (_, out) = out.length_and_unit()?;
    let at = |r: f64| match c.invert(o + out.as_vec() * r, Some(i)) {
        Ok(Inversion::Inside(foot)) => Some(Some(c.point(foot.at))),
        Ok(Inversion::Outside(foot)) if foot.at.is_finite() => Some(None),
        _ => None,
    };
    Some([at(r)?, at(-r)?])
}

/// Two proved within the reach of each other: one place where their middles were `told` so.
fn within(most: Option<Bracket>, told: bool) -> Twins {
    most.map_or(Twins::Apart, |g| {
        if told {
            Twins::Within(g)
        } else {
            Twins::Open(g, Why::Precision)
        }
    })
}

/// The point `p` of one edge against `curve` over `over`: `Ok(true)` where it is nearer than two places are,
/// `Ok(false)` where it is within the reach and whether it stands the resolution off is not told, else the
/// pair's answer. A point within the reach, or that the search leaves at it, is asked again against the limit
/// along the way to its foot ([`Limit`]).
// perf: PF10945: one inversion and one more point search, only for a point about the reach or nearer.
fn middle(
    p: Point3,
    curve: &Curve,
    over: &Extent1d,
    limit: Limit<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<bool, Twins>, CheckError> {
    let ask = |allowance: f64, budget: &mut Budget| {
        let aim = Aim::Decide {
            allowance,
            width: NEAR * allowance,
        };
        read_gap(
            point_curve_gap(p, curve, over, aim, budget, stop),
            allowance,
        )
    };
    let first = ask(limit.reach(), budget)?;
    // A line's or a circle's distance in closed form, no farther than its edge: told where the search closes only to
    // its width, or ends on its own rounding.
    if let Ok(g) | Err(Twins::Open(g, _)) = first
        && !limit.wide()
        && g.upper() >= 0.5 * limit.reach()
        && let Some(off) = off_curve(p, curve)
    {
        match seek(p, curve, over, off, limit, budget, stop)? {
            Sought::Off => return Ok(Err(Twins::Apart)),
            Sought::At(_) => return Ok(Ok(true)),
            Sought::Open(_) => {}
        }
    }
    let g = match first {
        Ok(g) | Err(Twins::Open(g, Why::AtAllowance)) => g,
        Err(t) => return Ok(Err(t)),
    };
    if limit.wide() {
        return Ok(first.map(|_| true));
    }
    // Clear of the limit whichever way it stands.
    if g.upper() < 0.5 * limit.reach() {
        return Ok(Ok(true));
    }
    let units = match curve {
        Curve::Nurbs(n) => n.points().len() as u64,
        _ => 1,
    };
    if budget.remaining() < units || budget.charge(units).is_err() {
        return Ok(Err(Twins::Open(g, Why::Exhausted)));
    }
    let Ok(Inversion::Inside(foot)) = curve.invert(p, Some(over)) else {
        return Ok(first.map(|_| false));
    };
    let q = curve.point(foot.at);
    if limit.points(p, q, budget) == Place::One {
        return Ok(Ok(true));
    }
    let Some(bar) = limit.bar(q - p, budget) else {
        return Ok(first.map(|_| false));
    };
    // Every place of the edge at half the foot's own rounding under the resolution or farther, where the search says
    // so; then no place of it may be told by less, whichever way it stands.
    let g = match ask(bar.midpoint(limit.reach()), budget)? {
        Ok(_) => return Ok(first.map(|_| false)),
        Err(Twins::Apart) => bar.midpoint(limit.reach()),
        Err(Twins::Open(g, _)) => g.lower(),
        Err(t) => return Ok(Err(t)),
    };
    let off = Off {
        lo: g,
        across: None,
    };
    Ok(match seek(p, curve, over, off, limit, budget, stop)? {
        Sought::Off => Err(Twins::Apart),
        Sought::At(_) => Ok(true),
        Sought::Open(_) => first.map(|_| false),
    })
}

/// What is known of how far a place stands from the whole of a curve: no nearer than `lo`, and where every place of
/// the curve reaches that far along one way, that way.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Off {
    pub(crate) lo: f64,
    pub(crate) across: Option<[Ivl; 3]>,
}

/// What [`seek`] finds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Sought {
    /// Every place of the edge is proved to be two with the place.
    Off,
    /// The place at this parameter is one with it.
    At(f64),
    /// Neither, and why.
    Open(Why),
}

/// How many times a piece is halved at most, and how many pieces in all: one a halving about the nearest place, a few
/// times over.
const HALVINGS: u32 = 40;
const HALVED: u32 = 4 * HALVINGS;

/// The halvings from which a piece is also asked whether it runs away from the place all along.
const RUNS: u32 = 8;

/// The most spans of a spline enclosed between two looks at the stop.
const SPANS: usize = 256;

/// Whether every place of `curve` over `over` is two with `p`, or one is not: the edge halved until each piece's
/// box stands far enough off `p` whichever way within the box ([`Limit::parted_over`]), the middle of each piece that
/// does not asked on the way. A piece of many spans is first cut at its middle knot, unread. Charged before by the
/// spans it encloses, with a look at the stop for each piece.
pub(crate) fn seek(
    p: Point3,
    curve: &Curve,
    over: &Extent1d,
    off: Off,
    limit: Limit<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sought, CheckError> {
    if off.across.is_some_and(|n| limit.parted(off.lo, n, budget)) {
        return Ok(Sought::Off);
    }
    let knots = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let mut left = vec![(over.min(), over.max(), 0)];
    let mut halved = 0;
    while let Some((lo, hi, cuts)) = left.pop() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let (i, j) = (
            knots.partition_point(|&k| k <= lo),
            knots.partition_point(|&k| k < hi),
        );
        let inner = knots.get(i..j).unwrap_or_default();
        let units = match inner.get(inner.len() / 2) {
            Some(&k) if inner.len() >= SPANS && lo < k && k < hi => {
                if budget.remaining() < 1 || budget.charge(1).is_err() {
                    return Ok(Sought::Open(Why::Exhausted));
                }
                left.extend([(lo, k, cuts), (k, hi, cuts)]);
                continue;
            }
            _ => (inner.len() as u64 + 1).saturating_mul(enclosure_units(curve)),
        };
        if budget.remaining() < units || budget.charge(units).is_err() {
            return Ok(Sought::Open(Why::Exhausted));
        }
        let q = curve.enclose_over(lo, hi);
        let d = [(q.x, p.x), (q.y, p.y), (q.z, p.z)].map(|(q, p)| q - Ivl::from(p));
        if limit.parted_over(off.lo, d, budget) {
            continue;
        }
        let m = lo.midpoint(hi);
        if limit.points(p, curve.point(m), budget) == Place::One {
            return Ok(Sought::At(m));
        }
        // A piece that runs away from the place all along is nearest at its end: the edge that starts exactly the
        // resolution off at an angle is told there, which no halving does (its first piece holds nearer places).
        // One that leaves it square, as an arc does past the wall it is tangent to, turns there, and rounding hides
        // to which side. So with `away` the half of the derivative of the squared distance, that is nowhere
        // under its value at an end by more than twice what `away` has the wrong way times the piece.
        if cuts >= RUNS {
            if budget.remaining() < units || budget.charge(units).is_err() {
                return Ok(Sought::Open(Why::Exhausted));
            }
            let [c] = curve.enclose_jet_over(lo, hi).d;
            let away = d[0] * c.x + d[1] * c.y + d[2] * c.z;
            let (up, down) = ((-away.lo).max(0.0), away.hi.max(0.0));
            let (t, back) = if up <= down { (lo, up) } else { (hi, down) };
            if back.is_finite() {
                let q = curve.point_over(Ivl::from(t));
                let at = [(q.x, p.x), (q.y, p.y), (q.z, p.z)].map(|(q, p)| q - Ivl::from(p));
                let mut least = length(at).lo;
                if back > 0.0 {
                    let under = Ivl::from(2.0) * Ivl::from(back) * (Ivl::from(hi) - Ivl::from(lo));
                    let left = Ivl::from(least).square() - under;
                    least = if left.lo > 0.0 { left.sqrt().lo } else { 0.0 };
                }
                if limit.parted_over(least.max(off.lo), d, budget) {
                    continue;
                }
                if limit.points(p, curve.point(t), budget) == Place::One {
                    return Ok(Sought::At(t));
                }
            }
        }
        halved += 1;
        if cuts >= HALVINGS || halved > HALVED || m <= lo || m >= hi {
            return Ok(Sought::Open(Why::Precision));
        }
        left.extend([(lo, m, cuts + 1), (m, hi, cuts + 1)]);
    }
    Ok(Sought::Off)
}

/// A one-sided distance read against `allowed`: the bracket when proved within it, else the
/// pair's answer, apart when proved past it ([`twins`], [`along`]).
fn read_gap(
    r: Result<Bracket, GapError>,
    allowed: f64,
) -> Result<Result<Bracket, Twins>, CheckError> {
    match r {
        Ok(g) => match g.exceeds(allowed) {
            Some(true) => Ok(Err(Twins::Apart)),
            Some(false) => Ok(Ok(g)),
            None => Ok(Err(Twins::Open(g, Why::AtAllowance))),
        },
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(CheckError::Cancelled),
        Err(GapError::Undecided { reached, why }) => Ok(Err(match reached.exceeds(allowed) {
            Some(true) => Twins::Apart,
            _ => Twins::Open(
                reached,
                match why {
                    Short::Exhausted(_) => Why::Exhausted,
                    _ => Why::Precision,
                },
            ),
        })),
        Err(_) => Ok(Err(Bracket::new(0.0, f64::INFINITY)
            .map_or(Twins::Apart, |w| Twins::Open(w, Why::Enclosure)))),
    }
}

/// Every edge of `body` that lies within coincidence of a chain of two other edges joined at
/// a vertex, from the edge's one vertex to its other (row `PF2767`): each point of the edge
/// within the allowance of the chain and each point of the chain within it of the edge, the
/// allowance the edge's reach plus the narrower of the chain's two. They are one edge held
/// twice, its second copy split at the joint: PF2763's open lens, an edge of the head's rim
/// along the shank's rim split by the shank's seam end, which [`edges`] (one edge against
/// one) cannot see. Only an open edge is paired, and a chain's two edges are open and
/// distinct. The allowance is the wider of the edge's reach and the narrower of the
/// chain's two, as [`edges`] reads one edge against one (row `PF2816`): each point of the
/// edge is matched against one chain edge, and the narrower of the two keeps the reading
/// conservative over the chain. The joint must be proved further than the allowance (past
/// the `AtAllowance` width, [`NEAR`]) from both of the edge's vertices: a copy split away
/// from its ends. A chain one of whose edges is shorter than that is the edge and a face
/// narrowing to a vertex (a sliver's short end, a thin triangle), which the vertex and degenerate edge findings read; it is not asked.
///
/// **Method.** The open edges with a curve, grouped by their sorted vertex pair and listed
/// at each of their two vertices. For each vertex `v` and each two of its edges whose far
/// ends `p` and `q` differ, the edges of `p` and `q` are each asked against that chain: a
/// body with no three vertices so joined pays one walk over each vertex's edge pairs. Each
/// candidate is cleared cheaply first: the joint and the middle of each chain edge against
/// the edge (`scx_surface::point_curve_gap`), each a point of the chain, so one past the
/// allowance proves the two apart. Then the certified one-sided Hausdorff distances
/// (`scx_surface::curve_curve_gap`): each chain edge against the whole edge, and the edge,
/// cut at the foot of the joint, each part against the chain edge from its end. The cut
/// only decides which part is asked against which chain edge: each point of the edge is
/// within the larger bound of the chain, whatever the cut, so the proof does not rest on the
/// foot (nor its rounding). The finding needs all four within the allowance. A search that
/// straddles the allowance or ends first, or a joint whose foot falls outside the edge, is
/// undecided. One budget unit per candidate plus the searches' own points; once the budget
/// runs out the candidates left are undecided ([`Why::Exhausted`]).
///
/// With `touched`, the edges an edit made or changed ([`Brep::edges_since`]) in id order, only the candidates
/// with one of them, as the edge or in the chain.
pub(crate) fn chains(
    body: &Brep,
    touched: Option<&[EdgeId]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let (res, far) = (body.resolution(), Extent::of(body, stop));
    let mut out = Found::default();
    // The edges `x` and `y` that join at `v`, `x` from `p` and `y` from `q`, against `e` from one to the other.
    let mut ask = |v: Vertex<'_>, [(p, x), (q, y)]: [(VertexId, Edge<'_>); 2], e: Edge<'_>| {
        let joint = v.point();
        // The chain from the edge's start: `x` runs from `p`.
        let chain = if e.ends()[0] == p { [x, y] } else { [y, x] };
        let allowed =
            reach(e.accuracy(), res).max(reach(x.accuracy(), res).min(reach(y.accuracy(), res)));
        let limit = Limit::new(allowed, res, &far).drawn(&curves([e, x, y]));
        // A copy split away from its ends: the joint proved further than the
        // allowance, past its `AtAllowance` width, from both of the edge's
        // vertices. A chain one of whose edges closes within that is the edge
        // and a face narrowing to a vertex there (a sliver's or a wedge's short
        // end), which the vertex and degenerate edge findings read; not asked.
        let apart = |w: VertexId| {
            body.vertex(w)
                .and_then(|w| distance(joint, w.point()))
                .and_then(|d| d.exceeds(allowed * (1.0 + NEAR)))
                == Some(true)
        };
        if !(apart(p) && apart(q)) {
            return Ok(());
        }
        let mm = Length::from_mm(allowed);
        let ids = chain.map(Edge::id);
        let undecided = |gap, why| Undecided::EdgeAlongChain {
            edge: e.id(),
            chain: ids,
            gap,
            allowed: mm,
            why,
        };
        if budget.remaining() < 1 || budget.charge(1).is_err() {
            if let Some(gap) = Bracket::new(0.0, f64::INFINITY) {
                out.undecided.push(undecided(gap, Why::Exhausted));
            }
            return Ok(());
        }
        match along(e, chain, joint, limit, budget, stop)? {
            Twins::Apart => {}
            Twins::Within(gap) => out.list.push(Finding::EdgeAlongChain {
                edge: e.id(),
                chain: ids,
                gap,
                allowed: mm,
            }),
            Twins::Open(gap, why) => out.undecided.push(undecided(gap, why)),
        }
        Ok::<(), CheckError>(())
    };
    if let Some(few) = touched.filter(|t| is_few(body, t))
        && are_few_about(body, few, stop)?
    {
        for (v, [x, y], e) in triangles(body, few, stop)? {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            let (Some(at), Some(x), Some(y), Some(e)) =
                (body.vertex(v), body.edge(x), body.edge(y), body.edge(e))
            else {
                continue;
            };
            ask(at, [x, y].map(|x| (far_end(x, v), x)), e)?;
        }
        stop.check().map_err(|_| CheckError::Cancelled)?;
        return Ok(out);
    }
    let mut by_pair: BTreeMap<[VertexId; 2], Vec<Edge<'_>>> = BTreeMap::new();
    let mut star: BTreeMap<VertexId, Vec<(VertexId, Edge<'_>)>> = BTreeMap::new();
    for e in body.edges() {
        let [p, q] = e.ends();
        if p == q || !is_drawn(&e) {
            continue;
        }
        by_pair.entry([p.min(q), p.max(q)]).or_default().push(e);
        star.entry(p).or_default().push((q, e));
        star.entry(q).or_default().push((p, e));
    }
    for (&v, around) in &star {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let Some(v) = body.vertex(v) else {
            continue;
        };
        for (i, &(p, x)) in around.iter().enumerate() {
            for &(q, y) in around.iter().skip(i + 1) {
                if p == q {
                    continue;
                }
                let Some(group) = by_pair.get(&[p.min(q), p.max(q)]) else {
                    continue;
                };
                for &e in group {
                    if [x, y, e].iter().any(|e| is_in(touched, &e.id())) {
                        ask(v, [(p, x), (q, y)], e)?;
                    }
                }
            }
        }
    }
    stop.check().map_err(|_| CheckError::Cancelled)?;
    Ok(out)
}

/// The end of `e` that is not `v`.
fn far_end(e: Edge<'_>, v: VertexId) -> VertexId {
    let [p, q] = e.ends();
    if p == v { q } else { p }
}

/// The edges of [`star`] that end elsewhere, each with where.
fn spokes(v: Vertex<'_>) -> impl Iterator<Item = (VertexId, EdgeId)> {
    let from = v.id();
    star(v)
        .map(move |e| (far_end(e, from), e.id()))
        .filter(move |(to, _)| *to != from)
}

/// A vertex, two edges that join there in id order, and one between their far ends.
type Corner = (VertexId, [EdgeId; 2], EdgeId);

/// The corners of each three edges with a curve between three vertices, one of them in `touched`.
fn triangles(body: &Brep, touched: &[EdgeId], stop: &Stop) -> Result<BTreeSet<Corner>, CheckError> {
    let mut out = BTreeSet::new();
    for t in touched
        .iter()
        .filter_map(|&e| body.edge(e))
        .filter(is_drawn)
    {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let [p, q] = t.ends();
        let (Some(at_p), Some(at_q), true) = (body.vertex(p), body.vertex(q), p != q) else {
            continue;
        };
        let mut from_q: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for (to, e) in spokes(at_q) {
            from_q.entry(to).or_default().push(e);
        }
        for (r, s) in spokes(at_p).filter(|(r, _)| *r != q) {
            for &u in from_q.get(&r).into_iter().flatten() {
                let t = t.id();
                for (v, a, b, e) in [(r, s, u, t), (p, t, s, u), (q, t, u, s)] {
                    out.insert((v, [a.min(b), a.max(b)], e));
                }
            }
        }
    }
    Ok(out)
}

/// Whether edge `e` and the chain `[first, last]` joined at `joint` (from `e`'s start) lie
/// within `allowed` of each other along their whole lengths (see [`chains`]).
fn along(
    e: Edge<'_>,
    [first, last]: [Edge<'_>; 2],
    joint: Point3,
    limit: Limit<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Twins, CheckError> {
    let (
        EdgeShape::Curve {
            curve: ce,
            interval: ie,
        },
        EdgeShape::Curve {
            curve: c1,
            interval: i1,
        },
        EdgeShape::Curve {
            curve: c2,
            interval: i2,
        },
    ) = (e.shape(), first.shape(), last.shape())
    else {
        return Ok(Twins::Apart);
    };
    let allowed = limit.reach();
    let aim = Aim::Decide {
        allowance: allowed,
        width: NEAR * allowed,
    };
    // perf: a mesh's every triangle is three candidates; a straight edge parts from its
    // triangle's third vertex at a bound in closed form, before the search below (tri sheet
    // of 10920 edges: the chains cost +15.4% of its full check without it).
    if let Curve::Line(l) = ce
        && line_below(joint, l) > allowed
    {
        return Ok(Twins::Apart);
    }
    // The joint and the chain's middles first, each a point of the chain: the cheap way an
    // edge and a chain of the same two ends part (two sides of a triangle).
    let mids = [joint, c1.point(i1.mid()), c2.point(i2.mid())];
    let mut told = true;
    for at in mids {
        match middle(at, ce, ie, limit, budget, stop)? {
            Ok(t) => told &= t,
            Err(t) => return Ok(t),
        }
    }
    let open =
        |why| Ok(Bracket::new(0.0, f64::INFINITY).map_or(Twins::Apart, |w| Twins::Open(w, why)));
    let Ok(Inversion::Inside(foot)) = ce.invert(joint, Some(ie)) else {
        return open(Why::Enclosure);
    };
    let (Some(head), Some(tail)) = (
        Extent1d::new(ie.min(), foot.at),
        Extent1d::new(foot.at, ie.max()),
    ) else {
        return open(Why::Enclosure);
    };
    let mut most: Option<Bracket> = None;
    for (a, ia, b, ib) in [
        (c1, i1, ce, ie),
        (c2, i2, ce, ie),
        (ce, &head, c1, i1),
        (ce, &tail, c2, i2),
    ] {
        match read_gap(curve_curve_gap(a, ia, b, ib, aim, budget, stop), allowed)? {
            Ok(g) => {
                most = Some(match most {
                    Some(m) if m.upper() >= g.upper() => m,
                    _ => g,
                });
            }
            Err(t) => return Ok(t),
        }
    }
    Ok(within(most, told))
}
/// A certified lower bound on the distance from `p` to the whole of line `l` (so to any
/// part of it): `|(p - o) x d| / |d|` in intervals from the stored origin and direction.
fn line_below(p: Point3, l: &scx_curve::Line) -> f64 {
    let (o, d) = (l.origin(), l.direction());
    let w = [
        Ivl::from(p.x) - Ivl::from(o.x),
        Ivl::from(p.y) - Ivl::from(o.y),
        Ivl::from(p.z) - Ivl::from(o.z),
    ];
    let d = [Ivl::from(d.x), Ivl::from(d.y), Ivl::from(d.z)];
    let [w0, w1, w2] = w;
    let [d0, d1, d2] = d;
    let c = [w1 * d2 - w2 * d1, w2 * d0 - w0 * d2, w0 * d1 - w1 * d0];
    // The square of `x` from below: its smallest magnitude squared, rounded out.
    let sq = |x: Ivl| {
        let low = if x.lo <= 0.0 && x.hi >= 0.0 {
            0.0
        } else {
            x.lo.abs().min(x.hi.abs())
        };
        Ivl::from(low) * Ivl::from(low)
    };
    let num = sq(c[0]) + sq(c[1]) + sq(c[2]);
    let den = d0 * d0 + d1 * d1 + d2 * d2;
    let q = num / den;
    if q.lo.is_finite() {
        q.sqrt().lo.max(0.0)
    } else {
        0.0
    }
}

/// The enclosed distance between two stored points; `None` when it overflows.
fn distance(p: Point3, q: Point3) -> Option<Bracket> {
    let d = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    let (x, y, z) = (d(p.x, q.x), d(p.y, q.y), d(p.z, q.z));
    let n = (x * x + y * y + z * z).sqrt();
    if !(n.lo.is_finite() && n.hi.is_finite()) {
        return None;
    }
    Bracket::new(n.lo.max(0.0), n.hi)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::panic, clippy::unwrap_used)]

    use super::*;

    #[test]
    fn a_clear_gap_leaves_the_extent_for_a_pair_that_needs_it() {
        let doc = scx_brep::Document::default();
        let size = [40.0, 30.0, 20.0].map(Length::from_mm);
        let body = scx_testkit::bodies::made::block(&scx_num::frame::Frame::WORLD, size, &doc)
            .unwrap()
            .body;
        let stop = Stop::new();
        let far = Extent::of(&body, &stop);
        let cost = (body.edges().len() + body.vertices().len()) as u64;
        let mut budget = Budget::new(cost);
        let t = body.resolution().zone().mm();
        let limit = Limit::new(t, body.resolution(), &far);
        assert!(limit.clears(2.0 * t, &mut budget));
        assert!(limit.clears(t, &mut budget));
        assert!(!Limit::new(2.0 * t, body.resolution(), &far).clears(2.0 * t, &mut budget));
        assert_eq!(budget.used(), 0);
        assert!(far.at.get().is_none());
        assert!(!limit.clears(0.5 * t, &mut budget));
        assert_eq!(budget.used(), cost);
    }

    /// A distance without a direction clears under the resolution only where every direction is told: with one axis
    /// far out it is the resolution itself, beside a control all small.
    #[test]
    fn a_distance_without_a_direction_keeps_the_doubt_of_the_worst() {
        const T: f64 = 1e-5;
        let far_out = f64::from(1 << 30);
        for (at, told) in [
            ([10.0, 10.0, far_out], false),
            ([far_out, 10.0, 10.0], false),
            ([10.0; 3], true),
        ] {
            let far = Extent::known(at);
            let limit = Limit::new(T, Resolution::default(), &far);
            let mut budget = Budget::unlimited();
            let under = T - 1e-14;
            let worst = Vec3::new(at[0], at[1], at[2]);
            assert_eq!(limit.bar(worst, &mut budget).is_some(), told);
            assert_eq!(limit.clears(under, &mut budget), told, "{at:?}");
            assert_eq!(limit.any_way(&mut budget) < T, told, "{at:?}");
            assert!(limit.clears(T, &mut budget), "{at:?}");
            assert!(!limit.clears(0.9 * T, &mut budget), "{at:?}");
            // what no direction calls two places
            let one = limit.one_any_way(&mut budget).unwrap();
            assert!(one < limit.any_way(&mut budget), "{at:?}");
        }
    }

    /// Two circles have a farthest and a nearest place however little their centres are off, and none about one.
    #[test]
    fn the_places_straight_out_are_read_at_any_offset() {
        let circle = |x: f64, r: f64| {
            let f = scx_num::frame::Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::Y).unwrap();
            let sense = scx_num::frame::Sense::Forward;
            Curve::Circle(scx_curve::Circle::new(f, Length::from_mm(r), sense).unwrap())
        };
        let over = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        for x in [1e-200, 1e-15, 9.95e-13, 1.005e-12, 1.0] {
            let [Some(p), Some(q)] = outmost(&circle(0.0, 3.0), &over, &circle(x, 2.0)).unwrap()
            else {
                panic!("{x}");
            };
            assert!(
                (p.x - 3.0).abs() < 1e-14 && (q.x + 3.0).abs() < 1e-14,
                "{x}"
            );
        }
        let about = outmost(&circle(0.0, 3.0), &over, &circle(0.0, 2.0));
        assert_eq!(about, Some([None; 2]));
        let far = outmost(&circle(-1e308, 3.0), &over, &circle(1e308, 2.0));
        assert_eq!(far, None);
    }

    /// The nearest place of the whole line or circle lies past the edge's end, 9.977e-6 off and leaning along an axis 80 km
    /// out: told by the rounding there, it would be two. The edge's own nearest is its end, 9.995e-6 off square to that
    /// axis: one. With the end at the resolution it is two.
    #[test]
    fn a_support_s_nearest_place_past_the_end_tells_nothing_of_the_edge() {
        const T: f64 = 1e-5;
        let far = Extent::known([8e7, 1.0, 1.0]);
        let limit = Limit::new(T, Resolution::default(), &far);
        let (nx, ny) = (0.06, (1.0 - 0.06_f64 * 0.06).sqrt());
        for (off, two) in [(0.9995 * T, false), (T, true)] {
            let (near, s) = (off * ny, off * nx);
            let line = Curve::Line(
                scx_curve::Line::new(Point3::new(0.0, off, 0.0), Vec3::new(ny, -nx, 0.0)).unwrap(),
            );
            let centre = Point3::new(nx * (near + 1.0), ny * (near + 1.0), 0.0);
            let frame =
                scx_num::frame::Frame::new(centre, Vec3::Z, Vec3::new(-nx, -ny, 0.0)).unwrap();
            let sense = scx_num::frame::Sense::Forward;
            let circle = scx_curve::Circle::new(frame, Length::from_mm(1.0), sense).unwrap();
            for (curve, over) in [
                (line, Extent1d::new(-1.0, 0.0).unwrap()),
                (Curve::Circle(circle), Extent1d::new(-0.5, -s).unwrap()),
            ] {
                let mut budget = Budget::new(1 << 20);
                let p = Point3::ORIGIN;
                let got = middle(p, &curve, &over, limit, &mut budget, &Stop::new()).unwrap();
                assert_eq!(matches!(got, Err(Twins::Apart)), two, "{off:e} {curve:?}");
                assert_eq!(matches!(got, Ok(true)), !two, "{off:e} {curve:?}");
            }
        }
    }

    /// An edge that starts beside a place and runs off at a slant is nearest at its end, not square to its line: two
    /// where that end is exactly the resolution off, though its rounding is of coordinates near 10, and one a
    /// thousandth nearer.
    #[test]
    fn an_edge_that_starts_the_resolution_off_at_a_slant_is_another() {
        let far = Extent::known([10.0, 8.0, 14.0]);
        let limit = Limit::new(1e-5, Resolution::default(), &far);
        let p = Point3::new(
            9.059_600_338_755_125,
            7.059_331_749_329_502,
            14.011_645_354_215_249,
        );
        let across = Vec3::new(0.36, 0.48, 0.8);
        for (off, two) in [(1e-5, true), (0.999e-5, false)] {
            let q = p + across * off;
            // 45 degrees off the way across, forth and back
            let on = Vec3::new(0.8, -0.6, 0.0);
            let (way, back) = (across + on, (across + on) * -1.0);
            let line = |o: Point3, d: Vec3| Curve::Line(scx_curve::Line::new(o, d).unwrap());
            // a circle through `q`, its centre straight on along `way`'s own normal
            let square = (across - on).normalized().unwrap();
            let r = 3.0;
            let up = across.cross(on);
            let frame =
                scx_num::frame::Frame::new(q + square.as_vec() * r, up, square.as_vec() * -1.0);
            let sense = scx_num::frame::Sense::Forward;
            let circle = scx_curve::Circle::new(frame.unwrap(), Length::from_mm(r), sense).unwrap();
            let circle = Curve::Circle(circle);
            // the way round on which it leaves the place
            let turn = if circle.point(0.1).distance(p) > circle.point(-0.1).distance(p) {
                Extent1d::new(0.0, 0.5)
            } else {
                Extent1d::new(-0.5, 0.0)
            };
            for (curve, over) in [
                (line(q, way), Extent1d::new(0.0, 14.0)),
                (line(q, back), Extent1d::new(-14.0, 0.0)),
                (circle, turn),
            ] {
                let mut budget = Budget::new(1 << 20);
                let off = Off {
                    lo: 0.0,
                    across: None,
                };
                let got = seek(
                    p,
                    &curve,
                    &over.unwrap(),
                    off,
                    limit,
                    &mut budget,
                    &Stop::new(),
                );
                let got = got.unwrap();
                assert_eq!(got == Sought::Off, two, "{curve:?}: {got:?}");
                assert_eq!(matches!(got, Sought::At(_)), !two, "{curve:?}: {got:?}");
            }
        }
    }

    /// A dense edge is paid for by its spans, and a stop between two parts of it ends the read.
    #[test]
    fn a_dense_edge_is_paid_for_by_its_spans() {
        let n = 100_000_u32;
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(|k| f64::from(k) / f64::from(n)));
        knots.push(1.0);
        let points = (0..=n)
            .map(|k| [f64::from(k) / f64::from(n), 1.0, 0.0])
            .collect();
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let c = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let c = Curve::Nurbs(std::sync::Arc::new(c));
        let far = Extent::known([1.0; 3]);
        let limit = Limit::new(1e-5, Resolution::default(), &far);
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let off = Off {
            lo: 0.0,
            across: None,
        };
        let ask = |budget: &mut Budget| {
            seek(Point3::ORIGIN, &c, &over, off, limit, budget, &Stop::new()).unwrap()
        };
        let mut whole = Budget::unlimited();
        assert_eq!(ask(&mut whole), Sought::Off);
        assert!(whole.used() >= u64::from(n), "{}", whole.used());
        let mut short = Budget::new(1000);
        assert_eq!(ask(&mut short), Sought::Open(Why::Exhausted));
        assert!(short.used() <= 1000);
    }

    /// A lens 1e-5 wide on a chord of 0.77 is stored 2.5e-13 under it: its arc's centre is 7411 off. That is the
    /// rounding of the stored number, so the two edges stand. What is under by more goes, and with a centre so far off that its rounding reaches the resolution's sixteenth it is
    /// not told.
    #[test]
    fn a_flat_arc_s_own_centre_counts_in_its_rounding() {
        const T: f64 = 1e-5;
        let arc = |r: f64| {
            let origin = Point3::new(0.385, T - r, 0.0);
            let frame = scx_num::frame::Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
            let r = Length::from_mm(r);
            Curve::Circle(scx_curve::Circle::new(frame, r, scx_num::frame::Sense::Forward).unwrap())
        };
        let far = Extent::known([0.77, T, 0.0]);
        let plain = Limit::new(T, Resolution::default(), &far);
        let mut budget = Budget::unlimited();
        let mut read = |limit: Limit<'_>, d: f64| limit.read([d, d], Vec3::Y, &mut budget);
        // the body's own places tell nothing of the arc's centre
        let stored = T - 2.6e-13;
        assert_eq!(read(plain, stored), Place::One);
        let near = arc(7_411.250_005);
        assert_eq!(read(plain.drawn(&[&near]), stored), Place::Two);
        // the allowance is the stored numbers' rounding and no more
        assert_eq!(read(plain.drawn(&[&near]), T - 1e-10), Place::One);
        // along z the centre has no share
        let mut budget = Budget::unlimited();
        assert_eq!(
            plain
                .drawn(&[&near])
                .read([stored; 2], Vec3::Z, &mut budget),
            Place::One
        );
        let off = arc(1e9);
        let mut read = |d: f64| plain.drawn(&[&off]).read([d, d], Vec3::Y, &mut budget);
        assert_eq!(read(stored), Place::Open);
        assert_eq!(read(T), Place::Two);
    }

    /// The bodies the scoped searches are held against the full ones on: triangles, blocks touching along
    /// edges, one of those edges held twice, and that copy cut in two.
    fn bodies() -> Vec<Brep> {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        let doc = Document::default();
        let body = |k, size| generate(k, 1, size).unwrap().draft.finish(&doc).unwrap().0;
        let mut out: Vec<Brep> = [(Kind::TriSheet, 3), (Kind::Block, 2), (Kind::Cone, 3)]
            .map(|(k, size)| body(k, size))
            .into();
        let touching = body(Kind::Touching, 1);
        let e = (touching.edges().find(|e| e.fins().len() == 4))
            .unwrap()
            .id();
        let split = [0, 1].into_iter().find_map(|first| {
            let mut d = touching.edit();
            let fins = d.adjacency_mut(e).unwrap().fins.clone();
            let two = |at: usize| [at, at + 1].map(|k| *fins.get((first + k) % 4).unwrap());
            let geom = d.edge_mut(e).unwrap().clone();
            let copy = d.add_edge(geom).unwrap();
            d.adjacency_mut(e).unwrap().fins = two(0).to_vec();
            d.adjacency_mut(copy).unwrap().fins = two(2).to_vec();
            for fin in two(2) {
                let face = d.face_mut(fin.face).unwrap();
                for u in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    if u.edge == e && u.sense == fin.sense {
                        u.edge = copy;
                    }
                }
            }
            Some((d.finish(&doc).ok()?.0, copy))
        });
        let (split, copy) = split.unwrap();
        let EdgeShape::Curve { interval, .. } = split.edge(copy).unwrap().shape() else {
            unreachable!()
        };
        let mut d = split.edit();
        d.split_edge(copy, interval.mid()).unwrap();
        out.extend([touching, d.finish(&doc).unwrap().0, split]);
        out
    }

    /// Each edge and each two edges changed: the pairs and chains with one of them, of those found in all.
    #[test]
    fn the_scoped_edge_searches_find_what_the_full_ones_do() {
        let stop = Stop::new();
        let (mut twins, mut along) = (0, 0);
        for b in bodies() {
            let ids: Vec<EdgeId> = b.edges().map(Edge::id).collect();
            let mut free = Budget::unlimited();
            let pairs = edges(&b, None, &mut free, &stop).unwrap();
            let chained = chains(&b, None, &mut free, &stop).unwrap();
            assert!(pairs.undecided.is_empty() && chained.undecided.is_empty());
            twins += pairs.list.len();
            along += chained.list.len();
            // so many changed that every edge is grouped: all of them, and three in four
            for some in [&ids[..], &ids[ids.len() / 4..]] {
                assert!(!is_few(&b, some));
                let got = edges(&b, Some(some), &mut free, &stop).unwrap().list;
                let one = |f: &&Finding| match f {
                    Finding::EdgesWithinCoincidence { a, b, .. } => {
                        [a, b].iter().any(|e| some.contains(e))
                    }
                    Finding::EdgeAlongChain { edge, chain, .. } => {
                        some.contains(edge) || chain.iter().any(|e| some.contains(e))
                    }
                    _ => unreachable!(),
                };
                let kept = |all: &[Finding]| all.iter().filter(one).copied().collect::<Vec<_>>();
                assert_eq!(got, kept(&pairs.list));
                let got = chains(&b, Some(some), &mut free, &stop).unwrap().list;
                assert_eq!(got, kept(&chained.list));
            }
            for (i, &x) in ids.iter().enumerate() {
                for &y in ids.iter().skip(i).step_by(3) {
                    let mut some = vec![x, y];
                    some.dedup();
                    let has = |all: &[EdgeId]| all.iter().any(|e| some.contains(e));
                    let of = |all: &[Finding]| -> Vec<Finding> {
                        let kept = all.iter().filter(|f| match f {
                            Finding::EdgesWithinCoincidence { a, b, .. } => has(&[*a, *b]),
                            Finding::EdgeAlongChain { edge, chain, .. } => {
                                has(&[*edge, chain[0], chain[1]])
                            }
                            _ => unreachable!(),
                        });
                        kept.copied().collect()
                    };
                    let got = edges(&b, Some(&some), &mut free, &stop).unwrap();
                    assert_eq!(got.list, of(&pairs.list), "{some:?}");
                    let got = chains(&b, Some(&some), &mut free, &stop).unwrap();
                    assert_eq!(got.list, of(&chained.list), "{some:?}");
                }
            }
        }
        assert!(twins > 0 && along > 0, "{twins} {along}");
    }

    /// The candidates themselves, looked up round the changed edges and picked from all: as many are paid
    /// for, though none is a finding.
    #[test]
    fn the_scoped_edge_searches_ask_the_same_candidates() {
        let stop = Stop::new();
        for b in bodies() {
            let all: Vec<EdgeId> = b.edges().map(Edge::id).collect();
            let grouped = triangles(&b, &all, &stop).unwrap();
            for &x in &all {
                let of = |c: &&Corner| c.1.contains(&x) || c.2 == x;
                let expected: BTreeSet<Corner> = grouped.iter().filter(of).copied().collect();
                assert_eq!(triangles(&b, &[x], &stop).unwrap(), expected, "{x}");
            }
        }
    }

    /// Vertices with wide reaches, each and each two of them moved: the pairs with one, of all.
    #[test]
    fn the_scoped_vertex_search_finds_what_the_full_one_does() {
        use scx_brep::Document;
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::Accuracy;
        use scx_testkit::bodies::{Kind, generate};
        let stop = Stop::new();
        for acc in [0.5, 3.0, 40.0] {
            let mut d = generate(Kind::Block, 1, 2).unwrap().draft;
            let ids: Vec<VertexId> = d.vertices().map(Vertex::id).collect();
            for &v in ids.iter().step_by(4) {
                d.vertex_mut(v).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
                    basis: Basis::Measured,
                }));
            }
            let b = d.finish(&Document::default()).unwrap().0;
            let mut free = Budget::unlimited();
            let all = run(&b, None, &mut free, &stop).unwrap().list;
            assert!(acc < 40.0 || !all.is_empty());
            for &x in &ids {
                for &y in ids.iter().filter(|y| **y >= x) {
                    let mut some = vec![x, y];
                    some.dedup();
                    let got = run(&b, Some(&some), &mut free, &stop).unwrap().list;
                    let kept = all.iter().filter(|f| match f {
                        Finding::VerticesWithinCoincidence { a, b, .. } => {
                            some.contains(a) || some.contains(b)
                        }
                        _ => unreachable!(),
                    });
                    assert_eq!(got, kept.copied().collect::<Vec<_>>(), "{acc} {some:?}");
                }
            }
        }
    }

    /// The quick answer is that of both extents read whole: for the bodies of the scoped searches with an
    /// edge cut in two, either way round, and for each two of them.
    #[test]
    fn the_extents_are_the_same_where_both_read_whole_are() {
        let stop = Stop::new();
        let whole = |b: &Brep| Extent::of(b, &stop).read(&mut Budget::unlimited()).unwrap();
        let mut told = [0, 0];
        let mut ask = |now: &Brep, base: &Brep| {
            let since = now.changed_since(base).unwrap();
            let shares = since.vertices.len() < now.vertices().len()
                || since.edges.len() < now.edges().len();
            let same = shares && whole(now) == whole(base);
            let mut free = Budget::unlimited();
            assert_eq!(
                same_extent((now, base), &since, &mut free, &stop).unwrap(),
                same
            );
            // unpaid, it is not told
            let got = same_extent((now, base), &since, &mut Budget::new(0), &stop).unwrap();
            assert!(!got || (same && since.is_empty()));
            told[usize::from(same)] += 1;
        };
        let all = bodies();
        for (i, b) in all.iter().enumerate() {
            ask(b, b);
            for other in all.iter().skip(i + 1) {
                ask(b, other);
                ask(other, b);
            }
            let doc = scx_brep::Document::default();
            for e in b.edges() {
                let EdgeShape::Curve { interval, .. } = e.shape() else {
                    continue;
                };
                // one more vertex and edge, inside the body
                let mut d = b.edit();
                if d.split_edge(e.id(), interval.mid()).is_ok()
                    && let Ok((cut, _)) = d.finish(&doc)
                {
                    ask(&cut, b);
                    ask(b, &cut);
                }
            }
        }
        assert!(told[0] > 20 && told[1] > 20, "{told:?}");
    }
}
