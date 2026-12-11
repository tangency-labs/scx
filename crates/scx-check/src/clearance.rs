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
//! it is undecided ([`Why::Precision`]). Spread-out vertices cost `O(V log V)`; vertices
//! crowded within the widest reach cost up to `O(V²)` pair tests, each charged one budget
//! unit. It runs after the gaps, on what they left of the budget.

use std::collections::BTreeMap;

use scx_brep::{Brep, Edge, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Bracket, GapError, Short, curve_curve_gap, point_curve_gap};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, NEAR, reach};

/// Every pair of vertices of `body` within coincidence, the lower id first. Each candidate
/// pair (in one cube or neighbouring ones) costs one unit; once the budget runs out, every
/// candidate left is undecided ([`Why::Exhausted`], the bracket `[0, inf)`), as a gap search
/// out of its share is (74 R6). Never a false finding, and never an error but the stop.
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let res = body.resolution();
    let items: Vec<(VertexId, Point3, f64)> = body
        .vertices()
        .map(|v| (v.id(), v.point(), reach(v.accuracy(), res)))
        .collect();
    // A charge past the limit would still count its work, so the remaining budget is read
    // first and the work stays within the limit.
    let n = items.len() as u64;
    let mut starved = budget.remaining() < n || budget.charge(n).is_err();
    let widest = items.iter().map(|it| it.2).fold(0.0, f64::max);
    let grid = Grid::new(items.iter().map(|it| it.1), widest);
    let mut out = Found::default();
    for (i, &(a, p, ra)) in items.iter().enumerate() {
        if i % 1024 == 0 {
            stop.check().map_err(|_| CheckError::Cancelled)?;
        }
        for j in grid.near(p).filter(|&j| j > i) {
            let Some(&(b, q, rb)) = items.get(j) else {
                continue;
            };
            let allowed = ra.max(rb);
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
            match distance.exceeds(allowed) {
                Some(true) => {}
                Some(false) => out.list.push(Finding::VerticesWithinCoincidence {
                    a,
                    b,
                    distance,
                    allowed: Length::from_mm(allowed),
                }),
                None => out.undecided.push(Undecided::VerticesWithinCoincidence {
                    a,
                    b,
                    distance,
                    allowed: Length::from_mm(allowed),
                    why: Why::Precision,
                }),
            }
        }
    }
    Ok(out)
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
pub(crate) fn edges(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let res = body.resolution();
    let mut groups: BTreeMap<[VertexId; 2], Vec<Edge<'_>>> = BTreeMap::new();
    for e in body.edges() {
        if matches!(e.shape(), EdgeShape::Curve { .. }) {
            let [p, q] = e.ends();
            groups
                .entry(if p <= q { [p, q] } else { [q, p] })
                .or_default()
                .push(e);
        }
    }
    let mut out = Found::default();
    for group in groups.values().filter(|g| g.len() > 1) {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        for (i, &a) in group.iter().enumerate() {
            for &b in group.iter().skip(i + 1) {
                let (a, b) = if a.id() < b.id() { (a, b) } else { (b, a) };
                let allowed = reach(a.accuracy(), res).max(reach(b.accuracy(), res));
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
                match twins(a, b, allowed, budget, stop)? {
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
    Ok(out)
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

/// Whether `a` and `b` lie within `allowed` of each other along their whole lengths.
fn twins(
    a: Edge<'_>,
    b: Edge<'_>,
    allowed: f64,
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
    let aim = Aim::Decide {
        allowance: allowed,
        width: NEAR * allowed,
    };
    let read = |r| read_gap(r, allowed);
    // The middles first: the cheap way two edges of one pair part. One middle undecided
    // does not stop the other's: an arc's middle 1e-10 past the allowance from a line is
    // decided by the line's closed form where the line's middle against the arc is a search
    // that closes only to its width (PF2788's 1.00001e-5 sliver).
    let mut open = None;
    for (c, i, other, j) in [(ca, ia, cb, ib), (cb, ib, ca, ia)] {
        let mid = c.point(i.mid());
        match read(point_curve_gap(mid, other, j, aim, budget, stop))? {
            Err(Twins::Open(g, why)) => open = open.or(Some(Twins::Open(g, why))),
            Err(t) => return Ok(t),
            Ok(_) => {}
        }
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
            Err(t) => return Ok(t),
        }
    }
    Ok(most.map_or(Twins::Apart, Twins::Within))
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
pub(crate) fn chains(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let res = body.resolution();
    let mut by_pair: BTreeMap<[VertexId; 2], Vec<Edge<'_>>> = BTreeMap::new();
    let mut star: BTreeMap<VertexId, Vec<(VertexId, Edge<'_>)>> = BTreeMap::new();
    for e in body.edges() {
        let [p, q] = e.ends();
        if p == q || !matches!(e.shape(), EdgeShape::Curve { .. }) {
            continue;
        }
        by_pair.entry([p.min(q), p.max(q)]).or_default().push(e);
        star.entry(p).or_default().push((q, e));
        star.entry(q).or_default().push((p, e));
    }
    let mut out = Found::default();
    for (&v, around) in &star {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let Some(joint) = body.vertex(v).map(scx_brep::Vertex::point) else {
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
                    // The chain from the edge's start: `x` runs from `p`.
                    let chain = if e.ends()[0] == p { [x, y] } else { [y, x] };
                    let allowed = reach(e.accuracy(), res)
                        .max(reach(x.accuracy(), res).min(reach(y.accuracy(), res)));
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
                        continue;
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
                        continue;
                    }
                    match along(e, chain, joint, allowed, budget, stop)? {
                        Twins::Apart => {}
                        Twins::Within(gap) => out.list.push(Finding::EdgeAlongChain {
                            edge: e.id(),
                            chain: ids,
                            gap,
                            allowed: mm,
                        }),
                        Twins::Open(gap, why) => out.undecided.push(undecided(gap, why)),
                    }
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
    allowed: f64,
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
    let aim = Aim::Decide {
        allowance: allowed,
        width: NEAR * allowed,
    };
    // perf: a mesh's every triangle is three candidates; a straight edge parts from its
    // triangle's third vertex at a bound in closed form, before the search below (tri sheet
    // of 10920 edges: the chains cost +15.4% of its full check without it).
    if let scx_curve::Curve::Line(l) = ce
        && line_below(joint, l) > allowed
    {
        return Ok(Twins::Apart);
    }
    // The joint and the chain's middles first, each a point of the chain: the cheap way an
    // edge and a chain of the same two ends part (two sides of a triangle).
    let mids = [joint, c1.point(i1.mid()), c2.point(i2.mid())];
    for at in mids {
        if let Err(t) = read_gap(point_curve_gap(at, ce, ie, aim, budget, stop), allowed)? {
            return Ok(t);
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
    Ok(most.map_or(Twins::Apart, Twins::Within))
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

/// Points binned in cubes of side twice a reach, by index.
struct Grid {
    side: f64,
    /// `None`: one cube holds every point.
    cells: Option<BTreeMap<[i64; 3], Vec<usize>>>,
    all: Vec<usize>,
}

/// Past this many sides a coordinate's quotient is no longer an exact integer's neighbour.
const EXACT: f64 = 4_503_599_627_370_496.0;

impl Grid {
    fn new(points: impl Iterator<Item = Point3>, reach: f64) -> Self {
        let side = 2.0 * reach;
        let points: Vec<Point3> = points.collect();
        let all: Vec<usize> = (0..points.len()).collect();
        let mut cells: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
        for (i, &p) in points.iter().enumerate() {
            let Some(key) = cell(p, side) else {
                return Self {
                    side,
                    cells: None,
                    all,
                };
            };
            cells.entry(key).or_default().push(i);
        }
        Self {
            side,
            cells: Some(cells),
            all,
        }
    }

    /// The indices in the cube of `p` and its 26 neighbours: every point within the reach.
    fn near(&self, p: Point3) -> impl Iterator<Item = usize> + '_ {
        let (keys, all): (Vec<[i64; 3]>, &[usize]) = match (&self.cells, cell(p, self.side)) {
            (Some(_), Some([x, y, z])) => {
                let mut keys = Vec::with_capacity(27);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            keys.push([x + dx, y + dy, z + dz]);
                        }
                    }
                }
                (keys, &[])
            }
            _ => (Vec::new(), &self.all),
        };
        let cells = self.cells.as_ref();
        all.iter().copied().chain(
            keys.into_iter()
                .filter_map(move |k| cells.and_then(|c| c.get(&k)))
                .flatten()
                .copied(),
        )
    }
}

/// The cube of `p`; `None` past [`EXACT`] sides or for a zero side.
fn cell(p: Point3, side: f64) -> Option<[i64; 3]> {
    if side <= 0.0 || !side.is_finite() {
        return None;
    }
    let k = |c: f64| {
        let q = (c / side).floor();
        #[expect(
            clippy::cast_possible_truncation,
            reason = "within 2^52, checked just before"
        )]
        (q.is_finite() && q.abs() < EXACT).then_some(q as i64)
    };
    Some([k(p.x)?, k(p.y)?, k(p.z)?])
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
