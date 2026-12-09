// Written for solidcorex. Apache-2.0.
//! Tube clearance (research 74 §3.3's `TubeNotClear`, 09 §6.3; research 88 row PT30): a
//! vertex ball or an edge tube wide past the ratio limit may cover the gaps it was raised
//! for, but must reach no topology it does not bound.
//!
//! **Who is asked.** The limit is [`MAX_ACCURACY_RATIO`] times the resolution's zone.
//!
//! - A vertex whose reach is at or past it. Under [`Scope::Full`] only up to
//!   [`PAST_RATIO`] times it: past that the gaps check finds [`Finding::WideVertex`] and no
//!   clearance excuses it (the pin's Test #82 with `GROWTH_PAST_RATIO`). An imported or
//!   stitched body is asked at any width (09 §6: a raise past the ratio is a warning, and
//!   clearance is what holds it).
//! - An edge whose reach is at or past it, under [`Scope::Import`] and [`Scope::Stitched`].
//!   Under [`Scope::Full`] such an edge is [`Finding::WideEdge`].
//!
//! Every other entity costs one comparison, so a body with none pays nothing more.
//!
//! **What a ball must clear.** Every face that does not meet the vertex and every edge
//! that does not end at it, except the vertex's neighbourhood (the pin's
//! `vertex_neighbourhood_edges`): the *anchors* are the curve ends at the vertex, each with
//! its edge's reach (the vertex's point with the zone when no curve ends there), and an
//! edge is a neighbour when it ends at the vertex or comes within an anchor's reach plus
//! its own of an anchor. A face is a neighbour when one of its edges is, or an anchor lies
//! within the two reaches of it (a pole touching another face's interior). The vertex's
//! own reach never widens the neighbourhood: a wide ball must not excuse what it reaches.
//!
//! **What a tube must clear.** Every face the edge does not bound and that does not meet
//! either of its vertices, and every edge that shares no vertex with it (the pin's
//! `edge_tube_reaches`).
//!
//! **One search, proved both ways** ([`contact`]). Two entities touch when their distance is
//! within the sum of their reaches (09 §3: distances add). The search takes pairs of pieces
//! (a point, a curve's parameter span, a face's uv cell) and their certified boxes
//! ([`Curve::point_over`], [`Surface::box_over`](scx_surface::Surface::box_over)): a pair
//! whose boxes are further apart than the allowance is clear; a cell the face's region
//! proves outside ([`Face::side_of_cell`]) holds none of the face; otherwise a point of each
//! piece (a curve's middle, a cell's centre the region proves inside), enclosed, gives an
//! upper bound, and one within the allowance is contact. Else the piece with the larger box
//! is split (a span in halves, a cell across its longer side in space, [`cell_halves`]). A
//! pair that cannot be split, a box that
//! cannot be had, the pair cap ([`PAIRS`]) and the budget leave the pair undecided, never
//! clear: nothing is sampled into a pass. The pin's separate drop-point, trimmed-face
//! classification, surface-cell, plane-cell and curve-interval proofs are this one search.
//!
//! **Each ball or tube is reported once**, at the first entity it is not proved clear of
//! (faces, then edges, in id order), as [`Finding::TubeNotClear`] or
//! [`Undecided::TubeNotClear`]. Reads only.

use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Bracket, Surface};

use crate::error::CheckError;
use crate::findings::{Finding, Scope, Undecided, Why};
use crate::gaps::{Found, NEAR, reach};

/// How far past the ratio limit a vertex may be excused by clearance under [`Scope::Full`]
/// (the pin's `GROWTH_PAST_RATIO`): past this many times the limit it is
/// [`Finding::WideVertex`].
pub(crate) const PAST_RATIO: f64 = 2.0;

/// The most piece pairs one search takes (the pin's `TUBE_PAIRS`; its 512 surface cells of
/// a vertex ball are the same search here).
const PAIRS: usize = 2048;

/// The ratio limit of `res`, in millimetres.
pub(crate) fn limit(res: Resolution) -> f64 {
    res.zone().mm() * MAX_ACCURACY_RATIO
}

/// Every ball and tube of `body` that `scope` asks, on what is left of `budget`.
pub(crate) fn run(
    body: &Brep,
    scope: Scope,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let res = body.resolution();
    let limit = limit(res);
    let mut out = balls(body, scope, budget, stop)?;
    if scope != Scope::Full {
        for e in body.edges() {
            let re = reach(e.accuracy(), res);
            if re >= limit {
                stop.check().map_err(|_| CheckError::Cancelled)?;
                tube(body, e, re, res, budget, stop, &mut out)?;
            }
        }
    }
    Ok(out)
}

/// Every vertex ball of `body` that `scope` asks (the first part of [`run`]), on what is
/// left of `budget`.
pub(crate) fn balls(
    body: &Brep,
    scope: Scope,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let res = body.resolution();
    let limit = limit(res);
    let mut out = Found {
        list: Vec::new(),
        undecided: Vec::new(),
    };
    for v in body.vertices() {
        let rv = reach(v.accuracy(), res);
        let past = scope == Scope::Full && rv > PAST_RATIO * limit;
        if rv >= limit && !past {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            ball(body, v.id(), rv, res, budget, stop, &mut out)?;
        }
    }
    Ok(out)
}

/// The ball of a vertex or the tube of an edge alone, at its reach whatever its width
/// ([`crate::tube_clearance`]); nothing for a face or an entity the body lacks.
pub(crate) fn one(
    body: &Brep,
    entity: Entity,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let res = body.resolution();
    let mut out = Found {
        list: Vec::new(),
        undecided: Vec::new(),
    };
    match entity {
        Entity::Vertex(v) => {
            if let Some(vx) = body.vertex(v) {
                ball(
                    body,
                    v,
                    reach(vx.accuracy(), res),
                    res,
                    budget,
                    stop,
                    &mut out,
                )?;
            }
        }
        Entity::Edge(e) => {
            if let Some(e) = body.edge(e) {
                tube(
                    body,
                    e,
                    reach(e.accuracy(), res),
                    res,
                    budget,
                    stop,
                    &mut out,
                )?;
            }
        }
        _ => {}
    }
    Ok(out)
}

/// What a search proved of two pieces against an allowance.
#[derive(Debug, Clone, Copy)]
enum Contact {
    /// Every pair of their pieces is further apart than the allowance.
    Clear,
    /// A point of each is within it.
    Within(Bracket),
    /// Neither: the bracket of what was reached (`None` only where `[0, inf)` itself
    /// cannot be built, which it always can), and why.
    Open(Option<Bracket>, Why),
}

impl Contact {
    /// The bracket reached, if any.
    fn bracket(&self) -> Option<Bracket> {
        match self {
            Self::Clear => None,
            Self::Within(b) => Some(*b),
            Self::Open(b, _) => *b,
        }
    }
}

/// A piece of an entity a box can bound.
#[derive(Clone, Copy)]
enum Piece<'a> {
    /// A point.
    Point(Point3),
    /// A curve's points over `[a, b]` (a point where `a == b`).
    Span(&'a Curve, f64, f64),
    /// A face's points over a uv cell.
    Cell(Face<'a>, Extent2d),
}

impl Piece<'_> {
    /// A certified box of the piece; `None` when it cannot be had.
    fn bound(self) -> Option<Point3<Ivl>> {
        let b = match self {
            Self::Point(p) => ivl3(p),
            Self::Span(c, a, b) if a < b => c.enclose_over(a, b),
            Self::Span(c, a, _) => c.point_over(Ivl::from(a)),
            Self::Cell(f, cell) => {
                let e = f.surface().box_over(cell)?;
                Point3::new(
                    Ivl::new(e.x_min(), e.x_max()),
                    Ivl::new(e.y_min(), e.y_max()),
                    Ivl::new(e.z_min(), e.z_max()),
                )
            }
        };
        [b.x, b.y, b.z].iter().all(|c| c.is_finite()).then_some(b)
    }

    /// A point of the entity in the piece, enclosed; `None` when none is proved (a cell
    /// whose centre the region does not prove inside).
    fn sample(self) -> Option<Point3<Ivl>> {
        match self {
            Self::Point(p) => Some(ivl3(p)),
            Self::Span(c, a, b) => Some(c.point_over(Ivl::from(0.5 * (a + b)))),
            Self::Cell(f, cell) => {
                let uv = cell.mid();
                if f.contains_uv(uv) != Some(UvSide::Inside) {
                    return None;
                }
                let e = f.surface().box_over(Extent2d::from_point(uv)?)?;
                Some(Point3::new(
                    Ivl::new(e.x_min(), e.x_max()),
                    Ivl::new(e.y_min(), e.y_max()),
                    Ivl::new(e.z_min(), e.z_max()),
                ))
            }
        }
        .filter(|p| [p.x, p.y, p.z].iter().all(|c| c.is_finite()))
    }

    /// Whether the region proves the piece holds none of the face.
    fn outside(self) -> bool {
        matches!(self, Self::Cell(f, cell) if f.side_of_cell(cell) == Some(UvSide::Outside))
    }

    /// The halves of a span, a cell's halves ([`cell_halves`]); none for a point or a piece
    /// too small to cut.
    fn split(self) -> Vec<Self> {
        match self {
            Self::Point(_) => Vec::new(),
            Self::Span(c, a, b) => {
                let m = 0.5 * (a + b);
                if a < m && m < b {
                    vec![Self::Span(c, a, m), Self::Span(c, m, b)]
                } else {
                    Vec::new()
                }
            }
            Self::Cell(f, cell) => cell_halves(f.surface(), cell)
                .into_iter()
                .map(|c| Self::Cell(f, c))
                .collect(),
        }
    }
}

/// A cell's sides measured in space (the pin's `polygon_lengths`, #26354, which reads the
/// piece's control polygon): the polylines through the surface's points at the cell's lower,
/// middle and upper parameter of one direction, along its middle line of the other (u across,
/// then v along; five points, the centre shared). They depend only on the points' distances
/// from one another, so a cell is measured the same wherever the body sits and however it is
/// turned. `None` where a point is not finite.
fn side_lengths(surface: &Surface, cell: Extent2d) -> Option<(f64, f64)> {
    let (lo, mid, hi) = (cell.min(), cell.mid(), cell.max());
    let at = |u: f64, v: f64| {
        let p = surface.point(Point2::new(u, v));
        [p.x, p.y, p.z].iter().all(|c| c.is_finite()).then_some(p)
    };
    let centre = at(mid.x, mid.y)?;
    let line = |a: Point3, c: Point3| (centre - a).length() + (c - centre).length();
    let across_u = line(at(lo.x, mid.y)?, at(hi.x, mid.y)?);
    let along_v = line(at(mid.x, lo.y)?, at(mid.x, hi.y)?);
    Some((across_u, along_v))
}

/// The cells a cell is split into (the pin's `surface_cell_halves`, #26354): halved across
/// its longer side in space ([`side_lengths`]), or in four where the sides are equal or not
/// known; none where a side to halve is too narrow to have a middle. A long narrow cell (a
/// strip along a helix, a long tube) is cut along its length only: halving its narrow side as
/// well doubles the cells near a point at each level for nothing, and turned off the axes such
/// a cell's box stays wide until its length is cut, so a search within its pairs in place
/// would run out of them after a rigid motion. Any split is sound; this one decides how fast
/// the boxes shrink.
fn cell_halves(surface: &Surface, cell: Extent2d) -> Vec<Extent2d> {
    let (lo, mid, hi) = (cell.min(), cell.mid(), cell.max());
    let (split_u, split_v) = match side_lengths(surface, cell) {
        Some((across_u, along_v)) => (across_u >= along_v, along_v >= across_u),
        None => (true, true),
    };
    if (split_u && !(lo.x < mid.x && mid.x < hi.x)) || (split_v && !(lo.y < mid.y && mid.y < hi.y))
    {
        return Vec::new();
    }
    let halves = |split: bool, lo: f64, mid: f64, hi: f64| {
        if split {
            vec![(lo, mid), (mid, hi)]
        } else {
            vec![(lo, hi)]
        }
    };
    let mut out = Vec::with_capacity(4);
    for (u0, u1) in halves(split_u, lo.x, mid.x, hi.x) {
        for &(v0, v1) in &halves(split_v, lo.y, mid.y, hi.y) {
            if let Some(c) = Extent2d::from_bounds(u0, v0, u1, v1) {
                out.push(c);
            }
        }
    }
    out
}

fn ivl3(p: Point3) -> Point3<Ivl> {
    Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z))
}

/// The least distance between two boxes, rounded down.
fn least(a: Point3<Ivl>, b: Point3<Ivl>) -> f64 {
    let g = |x: Ivl, y: Ivl| Ivl::from((x - y).mig());
    let (x, y, z) = (g(a.x, b.x), g(a.y, b.y), g(a.z, b.z));
    (x * x + y * y + z * z).sqrt().lo.max(0.0)
}

/// The greatest distance between two boxes, rounded up.
fn most(a: Point3<Ivl>, b: Point3<Ivl>) -> f64 {
    let g = |x: Ivl, y: Ivl| Ivl::from((x - y).mag());
    let (x, y, z) = (g(a.x, b.x), g(a.y, b.y), g(a.z, b.z));
    (x * x + y * y + z * z).sqrt().hi
}

/// The diagonal of a box, a size to choose which piece to split.
fn size(b: Point3<Ivl>) -> f64 {
    let w = |c: Ivl| c.hi - c.lo;
    scx_num::fmath::hypot(scx_num::fmath::hypot(w(b.x), w(b.y)), w(b.z))
}

/// Whether `a` and `b` are within `allowed` of each other (see the module doc). Each pair of
/// pieces costs one unit of `budget`.
fn contact(
    a: Piece<'_>,
    b: Piece<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Contact, CheckError> {
    let mut pairs = vec![(a, b)];
    let mut asked = 0_usize;
    // the least lower bound of a pair left undecided, the least upper bound found
    let (mut floor, mut best) = (f64::INFINITY, f64::INFINITY);
    let mut why: Option<Why> = None;
    let open = |floor: f64, best: f64, why: Why| {
        Contact::Open(Bracket::new(floor.min(best).max(0.0), best), why)
    };
    while let Some((p, q)) = pairs.pop() {
        if asked.is_multiple_of(64) {
            stop.check().map_err(|_| CheckError::Cancelled)?;
        }
        if asked >= PAIRS || budget.remaining() < 1 || budget.charge(1).is_err() {
            // the pairs not taken bound nothing below
            return Ok(open(0.0, best, Why::Exhausted));
        }
        asked += 1;
        if p.outside() || q.outside() {
            continue;
        }
        let (Some(bp), Some(bq)) = (p.bound(), q.bound()) else {
            floor = 0.0;
            why.get_or_insert(Why::Enclosure);
            continue;
        };
        let lo = least(bp, bq);
        if lo > allowed {
            continue;
        }
        if let (Some(sp), Some(sq)) = (p.sample(), q.sample()) {
            let up = most(sp, sq);
            best = best.min(up);
            if up <= allowed
                && let Some(b) = Bracket::new(lo.min(up), up)
            {
                return Ok(Contact::Within(b));
            }
        }
        let (sp, sq) = (size(bp), size(bq));
        if sp.max(sq) <= NEAR * allowed {
            floor = floor.min(lo);
            why.get_or_insert(Why::AtAllowance);
            continue;
        }
        let (hp, hq) = (p.split(), q.split());
        if !hp.is_empty() && (sp >= sq || hq.is_empty()) {
            pairs.extend(hp.into_iter().map(|h| (h, q)));
        } else if !hq.is_empty() {
            pairs.extend(hq.into_iter().map(|h| (p, h)));
        } else {
            floor = floor.min(lo);
            why.get_or_insert(Why::Precision);
        }
    }
    Ok(match why {
        Some(why) => open(floor, best, why),
        None => Contact::Clear,
    })
}

/// `[0, inf)`.
fn unbounded() -> Option<Bracket> {
    Bracket::new(0.0, f64::INFINITY)
}

/// The whole of a face, as one piece; `None` for a face whose uv box cannot be had.
fn whole_face(f: Face<'_>) -> Option<Piece<'_>> {
    f.uv_box().map(|cell| Piece::Cell(f, cell))
}

/// The whole of an edge's curve; `None` for a collapsed edge (a point at its vertex, which
/// the vertex pairs of [`crate::clearance`] answer).
fn whole_edge(e: Edge<'_>) -> Option<Piece<'_>> {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some(Piece::Span(curve, interval.min(), interval.max()))
        }
        EdgeShape::Collapsed => None,
    }
}

/// A face's reach: its accuracy, at least the zone.
fn face_reach(f: Face<'_>, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    f.accuracy().map_or(zone, |a| a.length().mm().max(zone))
}

/// Whether a use of the face meets the vertex.
fn face_meets(f: Face<'_>, v: VertexId) -> bool {
    f.uses().any(|u| u.edge().ends().contains(&v))
}

/// Records what one search left of a ball or tube; `true` when it is done (not clear).
fn report(c: Contact, entity: Entity, reaches: Entity, allowed: f64, out: &mut Found) -> bool {
    let allowed = Length::from_mm(allowed);
    match c {
        Contact::Clear => return false,
        Contact::Within(distance) => out.list.push(Finding::TubeNotClear {
            entity,
            reaches,
            distance,
            allowed,
        }),
        Contact::Open(distance, why) => {
            if let Some(distance) = distance.or_else(unbounded) {
                out.undecided.push(Undecided::TubeNotClear {
                    entity,
                    reaches,
                    distance,
                    allowed,
                    why,
                });
            }
        }
    }
    true
}

/// The neighbourhood of a vertex: its anchors, and its neighbour edges once known.
struct Neighbourhood<'a> {
    anchors: Vec<(Piece<'a>, f64)>,
}

impl<'a> Neighbourhood<'a> {
    fn of(body: &'a Brep, v: VertexId, res: Resolution) -> Self {
        let mut anchors = Vec::new();
        if let Some(vx) = body.vertex(v) {
            for e in vx.edges() {
                if let EdgeShape::Curve { curve, interval } = e.shape() {
                    let re = reach(e.accuracy(), res);
                    let [s, t] = e.ends();
                    for (end, at) in [(s, interval.min()), (t, interval.max())] {
                        if end == v {
                            anchors.push((Piece::Span(curve, at, at), re));
                        }
                    }
                }
            }
            if anchors.is_empty() {
                anchors.push((Piece::Point(vx.point()), res.zone().mm()));
            }
        }
        Self { anchors }
    }

    /// Whether `target` (of reach `rt`) touches an anchor: `Ok(true)` proved, `Ok(false)`
    /// proved clear of every anchor, `Err(why)` when an anchor's search is undecided.
    fn touches(
        &self,
        target: Piece<'_>,
        rt: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<bool, Why>, CheckError> {
        let mut open = None;
        for &(anchor, ra) in &self.anchors {
            match contact(anchor, target, ra + rt, budget, stop)? {
                Contact::Within(_) => return Ok(Ok(true)),
                Contact::Open(_, why) => open = open.or(Some(why)),
                Contact::Clear => {}
            }
        }
        Ok(open.map_or(Ok(false), Err))
    }
}

/// The ball of `v` (reach `rv`) against every face and edge it does not meet.
fn ball(
    body: &Brep,
    v: VertexId,
    rv: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let Some(vx) = body.vertex(v) else {
        return Ok(());
    };
    let centre = Piece::Point(vx.point());
    let near = Neighbourhood::of(body, v, res);
    // A neighbour edge: ends at `v`, or touches an anchor. `Err(why)` while undecided.
    let mut neighbours: std::collections::BTreeMap<scx_brep::EdgeId, Result<bool, Why>> =
        std::collections::BTreeMap::new();
    let mut neighbour =
        |e: Edge<'_>, budget: &mut Budget| -> Result<Result<bool, Why>, CheckError> {
            if e.ends().contains(&v) {
                return Ok(Ok(true));
            }
            if let Some(&known) = neighbours.get(&e.id()) {
                return Ok(known);
            }
            let found = match whole_edge(e) {
                Some(piece) => near.touches(piece, reach(e.accuracy(), res), budget, stop)?,
                None => Ok(false),
            };
            neighbours.insert(e.id(), found);
            Ok(found)
        };
    let entity = Entity::Vertex(v);
    for f in body.faces() {
        if face_meets(f, v) {
            continue;
        }
        let rf = face_reach(f, res);
        let allowed = rv + rf;
        let Some(piece) = whole_face(f) else {
            let c = Contact::Open(unbounded(), Why::Enclosure);
            report(c, entity, Entity::Face(f.id()), allowed, out);
            return Ok(());
        };
        let c = contact(centre, piece, allowed, budget, stop)?;
        if matches!(c, Contact::Clear) {
            continue;
        }
        // A neighbour face: one of its edges is a neighbour, or an anchor touches it.
        let mut uncertain = None;
        let mut adjacent = false;
        for u in f.uses() {
            match neighbour(u.edge(), budget)? {
                Ok(true) => {
                    adjacent = true;
                    break;
                }
                Err(why) => uncertain = uncertain.or(Some(why)),
                Ok(false) => {}
            }
        }
        if !adjacent {
            match near.touches(piece, rf, budget, stop)? {
                Ok(true) => adjacent = true,
                Err(why) => uncertain = uncertain.or(Some(why)),
                Ok(false) => {}
            }
        }
        if adjacent {
            continue;
        }
        let c = match uncertain {
            Some(why) => Contact::Open(c.bracket(), why),
            None => c,
        };
        report(c, entity, Entity::Face(f.id()), allowed, out);
        return Ok(());
    }
    for e in body.edges() {
        if e.ends().contains(&v) {
            continue;
        }
        let Some(piece) = whole_edge(e) else {
            continue;
        };
        let allowed = rv + reach(e.accuracy(), res);
        let c = contact(centre, piece, allowed, budget, stop)?;
        if matches!(c, Contact::Clear) {
            continue;
        }
        match neighbour(e, budget)? {
            Ok(true) => continue,
            Ok(false) => {
                report(c, entity, Entity::Edge(e.id()), allowed, out);
            }
            Err(why) => {
                let c = Contact::Open(c.bracket(), why);
                report(c, entity, Entity::Edge(e.id()), allowed, out);
            }
        }
        return Ok(());
    }
    Ok(())
}

/// The tube of `e` (reach `re`) against every face and edge it does not meet.
fn tube(
    body: &Brep,
    e: Edge<'_>,
    re: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let Some(source) = whole_edge(e) else {
        return Ok(());
    };
    let ends = e.ends();
    let entity = Entity::Edge(e.id());
    let own: Vec<_> = e.uses().map(|u| u.face().id()).collect();
    for f in body.faces() {
        if own.contains(&f.id()) || ends.iter().any(|&v| face_meets(f, v)) {
            continue;
        }
        let allowed = re + face_reach(f, res);
        let c = match whole_face(f) {
            Some(piece) => contact(source, piece, allowed, budget, stop)?,
            None => Contact::Open(unbounded(), Why::Enclosure),
        };
        if report(c, entity, Entity::Face(f.id()), allowed, out) {
            return Ok(());
        }
    }
    for o in body.edges() {
        if o.id() == e.id() || o.ends().iter().any(|v| ends.contains(v)) {
            continue;
        }
        let Some(piece) = whole_edge(o) else {
            continue;
        };
        let allowed = re + reach(o.accuracy(), res);
        let c = contact(source, piece, allowed, budget, stop)?;
        if report(c, entity, Entity::Edge(o.id()), allowed, out) {
            return Ok(());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;

    /// The pin's #26354 wall: a round wall of radius 2 and length 100 about the z axis of the
    /// frame through `(12.3, -45.6, 78.9)` turned `turn` degrees about x (0: the axes'), and a
    /// map from the wall's own coordinates to space.
    fn long_wall(turn: f64) -> (Brep, scx_brep::FaceId, impl Fn(Vec3) -> Point3) {
        let t = turn.to_radians();
        let (s, c) = scx_num::fmath::sin_cos(t);
        let z = Vec3::new(0.0, -s, c);
        let origin = Point3::new(12.3, -45.6, 78.9);
        let frame = Frame::new(origin, z, Vec3::X).unwrap();
        let y = z.cross(Vec3::X);
        let made = scx_testkit::bodies::made::cylinder(
            &frame,
            Length::from_mm(2.0),
            Length::from_mm(100.0),
            &Document::default(),
        )
        .unwrap();
        let wall = made.faces.wall;
        (made.body, wall, move |p: Vec3| {
            origin + Vec3::X * p.x + y * p.y + z * p.z
        })
    }

    /// The pin's #26354 test (`a_ball_clear_of_a_long_round_wall_stays_clear_when_both_are_turned_and_moved`):
    /// a point 0.01 outside the long wall halfway along is proved clear of it at 0.009 and
    /// within it at 0.011, in place and with the wall and the point turned 37 degrees and
    /// moved. A cell cut in four every time ran out of pairs turned.
    #[test]
    fn a_ball_clear_of_a_long_round_wall_stays_clear_when_both_are_turned_and_moved() {
        let stop = Stop::new();
        for turn in [0.0, 37.0] {
            let (body, wall, place) = long_wall(turn);
            let face = body.face(wall).unwrap();
            let centre = Piece::Point(place(Vec3::new(0.0, 2.01, 50.0)));
            let piece = whole_face(face).unwrap();
            let mut budget = Budget::new(100_000);
            let c = contact(centre, piece, 0.009, &mut budget, &stop).unwrap();
            assert!(matches!(c, Contact::Clear), "{turn}: {c:?}");
            let c = contact(centre, piece, 0.011, &mut budget, &stop).unwrap();
            assert!(matches!(c, Contact::Within(_)), "{turn}: {c:?}");
        }
    }

    /// The pin's #26354 test (`an_edge_tube_clear_of_a_long_round_wall_stays_clear_when_both_are_turned_and_moved`):
    /// a straight edge 2 long parallel to the long wall and 0.1 outside it halfway along is
    /// proved clear of it at 0.05 and within it at 0.11, in place and turned 37 degrees and
    /// moved with the wall.
    #[test]
    fn an_edge_tube_clear_of_a_long_round_wall_stays_clear_when_both_are_turned_and_moved() {
        let stop = Stop::new();
        for turn in [0.0, 37.0] {
            let (body, wall, place) = long_wall(turn);
            let face = body.face(wall).unwrap();
            let line = Curve::Line(
                scx_curve::Line::through(
                    place(Vec3::new(0.0, 2.1, 49.0)),
                    place(Vec3::new(0.0, 2.1, 51.0)),
                )
                .unwrap(),
            );
            let span = Piece::Span(&line, 0.0, 1.0);
            let piece = whole_face(face).unwrap();
            let mut budget = Budget::new(100_000);
            let c = contact(span, piece, 0.05, &mut budget, &stop).unwrap();
            assert!(matches!(c, Contact::Clear), "{turn}: {c:?}");
            let c = contact(span, piece, 0.11, &mut budget, &stop).unwrap();
            assert!(matches!(c, Contact::Within(_)), "{turn}: {c:?}");
        }
    }

    /// A cell is halved across its longer side in space only, and in four where the sides
    /// match: the long wall's whole cell (a turn round, 4 r = 8 by the three-point polyline,
    /// against 100 along) is cut along its length, whatever its placement.
    #[test]
    fn a_long_cell_is_halved_along_its_length_only() {
        for turn in [0.0, 37.0] {
            let (body, wall, _) = long_wall(turn);
            let face = body.face(wall).unwrap();
            let cell = face.uv_box().unwrap();
            let halves = cell_halves(face.surface(), cell);
            assert_eq!(halves.len(), 2, "{turn}");
            for h in &halves {
                assert_eq!(h.min().x, cell.min().x, "{turn}");
                assert_eq!(h.max().x, cell.max().x, "{turn}");
            }
        }
    }

    #[test]
    fn boxes_apart_are_clear_and_a_shared_point_is_contact() {
        let mut budget = Budget::new(1000);
        let stop = Stop::new();
        let a = Piece::Point(Point3::new(0.0, 0.0, 0.0));
        let b = Piece::Point(Point3::new(3.0, 4.0, 0.0));
        let c = contact(a, b, 4.9, &mut budget, &stop).unwrap();
        assert!(matches!(c, Contact::Clear), "{c:?}");
        let c = contact(a, b, 5.1, &mut budget, &stop).unwrap();
        let Contact::Within(d) = c else {
            panic!("{c:?}");
        };
        assert!(d.lower() <= 5.0 && 5.0 <= d.upper());
    }
}
