// Written for solidcorex. Apache-2.0.
//! 3-D sketch wires: the planar loops they close in planes of their own, and the round of a
//! corner between two 3-D lines (research 88 PT40; the pin's sketch `profiles3d` and
//! `wire_fillet`).
//!
//! With 3-D Sketch on, drawn curves (wires) may leave the sketch plane. When such curves
//! close a loop that lies in one plane, possibly together with ordinary in-plane lines (which
//! then lie along the plane's intersection with the sketch plane), the loop is a profile in
//! its own plane. [`find_planar_3d_profiles`] lifts the in-plane lines into space, adds the
//! wire segments, finds the planes the points span, and runs [`find_profiles`] on the edges
//! lying in each plane (projected into it), so holes nest as they do in the sketch plane. A
//! profile bounded entirely by in-plane lines is left out: it is already one of the 2-D
//! profiles. [`round_corner`] and [`fillet_corner`] are the geometry of the pin's Sketch
//! Fillet on two drawn 3-D lines: the arc in the plane of the two lines tangent to both.
//!
//! Wire points are read in the frame of the sketch plane passed in; linked world-space wires
//! take no part (the caller leaves them out).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `profiles3d::find_planar_3d_profiles(&Sketch, Plane)` | [`find_planar_3d_profiles`] over [`PlaneLine`]s and [`Wire3`]s (no sketch model: the scx sketch is the solver only) |
//! | `Nodes`, `canonical`, `push_plane`, `add_spanning_plane`, `add_cycle_planes`, `bridges`, `find_root` | private, whole |
//! | the temporary `Sketch` the plane's edges are traced in | [`find_profiles`] over [`Segment::line`] pieces |
//! | `find_profiles` result `centroid` | [`Profile3D::centroid`], the polygon centroid of the region |
//! | `Plane::from_normal` | [`Plane3::from_normal`] |
//! | `wire_fillet::round` | [`round_corner`] (whole) |
//! | `wire_fillet::Sketch::fillet_drawn_lines`, its radius and setback refusals and the arc test | [`fillet_corner`] and [`arc_from_3_points`]: the geometry and its typed refusals ([`CornerRefusal`]); the corner's constraints (`own_points`, the kept point, Tangent, `PointOnLine`) are moved over the 3-D wire constraint model by `scx_sketch::wire::fillet_lines` |
//! | `wire::arc_from_3_points` | [`arc_from_3_points`] (whole) |
//! | `SketchError::Invalid(String)` | [`CornerRefusal`] |
//!
//! Every decision here is the pin's tolerance rule ([`MERGE_TOL`] for nodes and plane
//! membership), not a certified one: the profile loops themselves are certified regions.
//! The area and ids of a profile are reported as the pin does. Piece ids of a loop are in
//! piece order, not loop order (the pin lists them in the order its tracing met them).

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet, HashMap};

use scx_algo::geom::datum::sketch_plane;
use scx_base::hash::FixedState;
use scx_base::union_find;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Hull1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::{atan2, hypot, sin_cos};
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Alignment, Point3, Vec3};

use crate::profiles::{ProfilesError, find_profiles};
use crate::region::Region;
use crate::segment::Segment;

/// End points within this (mm) are one node; plane coincidence is tested to it too.
pub const MERGE_TOL: f64 = 1e-5;
/// Total lifted segments allowed: the most the 2-D tracing run on each plane's edges takes
/// (the pin's `MAX_PROFILE_EDGES`).
pub const MAX_EDGES: usize = 50_000;
/// Distinct planes considered.
pub const MAX_PLANES: usize = 256;
/// A face smaller than this (mm²) is round-off, not a profile.
pub const MIN_AREA: f64 = 1e-9;
/// Lines closer than this (radians) to one straight line, or to lying on each other, have no
/// corner to round (the pin's `NO_CORNER`).
pub const NO_CORNER: f64 = 1e-6;
/// The largest coordinate or radius a sketch holds.
pub const MAX_COORD: f64 = 1e9;
/// How close (mm) two points of one corner are to be one (the pin's wire solver `MEET`).
pub const MEET: f64 = 1e-9;
/// The pin's wire solver `ACCEPT`: a joint apart by more than this is not solved.
pub const ACCEPT: f64 = 1e-6;

/// A sketch plane: an origin and two orthonormal in-plane axes (right-handed with the
/// normal `x × y`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane3 {
    /// Its origin.
    pub origin: Point3,
    /// Its sketch x axis (unit).
    pub x: Vec3,
    /// Its sketch y axis (unit).
    pub y: Vec3,
}

impl Plane3 {
    /// The plane through `origin` with the given axes, re-orthonormalised; `None` if
    /// degenerate or not finite.
    #[must_use]
    pub fn new(origin: Point3, x: Vec3, y: Vec3) -> Option<Self> {
        let x = Vec3::from(x.normalized()?);
        let n = Vec3::from(x.cross(y).normalized()?);
        let y = Vec3::from(n.cross(x).normalized()?);
        origin.is_finite().then_some(Self { origin, x, y })
    }

    /// The plane through `origin` with normal `n`, its axes by the app's rule ([`sketch_plane`]).
    #[must_use]
    pub fn from_normal(origin: Point3, n: Vec3) -> Option<Self> {
        let frame = sketch_plane(origin, n).ok()?;
        Some(Self {
            origin,
            x: *frame.x(),
            y: *frame.y(),
        })
    }

    /// The unit normal `x × y`.
    #[must_use]
    pub fn normal(&self) -> Vec3 {
        self.x.cross(self.y)
    }

    /// The world point at plane coordinates `(u, v)`.
    #[must_use]
    pub fn to_world(&self, p: Point2) -> Point3 {
        self.origin + self.x * p.x + self.y * p.y
    }

    /// The plane coordinates of a world point.
    #[must_use]
    pub fn to_local(&self, p: Point3) -> Point2 {
        let d = p - self.origin;
        Point2::new(d.dot(self.x), d.dot(self.y))
    }
}

/// An in-plane line of the sketch (not construction, not a centreline, not infinite), with
/// the id of its curve.
#[derive(Debug, Clone, PartialEq)]
pub struct PlaneLine {
    /// The curve's id.
    pub id: String,
    /// One end, in the sketch plane's coordinates.
    pub a: Point2,
    /// The other end.
    pub b: Point2,
}

/// A drawn 3-D wire: its polyline in the sketch plane's frame (component space).
#[derive(Debug, Clone, PartialEq)]
pub struct Wire3 {
    /// The wire's id.
    pub id: String,
    /// Its points; consecutive pairs are its segments.
    pub points: Vec<Point3>,
}

/// A closed loop of sketch curves lying in a plane of its own, with the ids of the curves
/// bounding it. The region is in the plane's own coordinates (`plane.origin + u·plane.x +
/// v·plane.y`); the centroid is in the frame the sketch plane was given in.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile3D {
    /// The profile's plane.
    pub plane: Plane3,
    /// The region, in the plane's coordinates.
    pub region: Region,
    /// Curve ids of the outer loop (a wire that contributes several segments is listed once).
    pub outer_curves: Vec<String>,
    /// Curve ids of each hole loop.
    pub hole_curves: Vec<Vec<String>>,
    /// The area.
    pub area: f64,
    /// The centroid, in space.
    pub centroid: Point3,
}

/// Why [`find_planar_3d_profiles`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Profiles3dError {
    /// The 2-D tracing of one plane's edges has no answer.
    Plane(ProfilesError),
}

impl core::fmt::Display for Profiles3dError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Plane(e) => write!(f, "tracing a plane's edges failed: {e}"),
        }
    }
}

impl core::error::Error for Profiles3dError {}

/// A lifted segment: node indices and the curve it came from.
struct Edge3 {
    a: usize,
    b: usize,
    id: String,
    from_wire: bool,
}

/// Node set with end points merged within [`MERGE_TOL`] (a uniform grid, one node per cell).
struct Nodes {
    pts: Vec<Point3>,
    cells: Cells,
}

/// The grid's cells. Only looked up (never walked), so the order of the cells is free: the
/// nodes' order is `pts`. Up to [`SMALL_LIMIT`] nodes an ordered map holds them, which costs
/// less than hashing three words on each of 27 probes; past it a hash map (the fixed hash).
enum Cells {
    Small(BTreeMap<(i64, i64, i64), Vec<usize>>),
    Large(HashMap<(i64, i64, i64), Vec<usize>, FixedState>),
}

/// Up to this many nodes the ordered map is cheaper than the hash map.
const SMALL_LIMIT: usize = 64;

impl Cells {
    fn get(&self, key: &(i64, i64, i64)) -> Option<&Vec<usize>> {
        match self {
            Self::Small(m) => m.get(key),
            Self::Large(m) => m.get(key),
        }
    }

    fn file(&mut self, key: (i64, i64, i64), id: usize) {
        match self {
            Self::Small(m) => m.entry(key).or_default().push(id),
            Self::Large(m) => m.entry(key).or_default().push(id),
        }
    }

    /// Moves to the hash map, keeping every cell.
    fn grow(&mut self) {
        if let Self::Small(m) = self {
            let mut h = HashMap::with_capacity_and_hasher(2 * SMALL_LIMIT, FixedState);
            h.extend(core::mem::take(m));
            *self = Self::Large(h);
        }
    }
}

impl Nodes {
    fn new() -> Self {
        Self {
            pts: Vec::new(),
            cells: Cells::Small(BTreeMap::new()),
        }
    }

    fn cell(v: f64) -> i64 {
        (v / MERGE_TOL).floor() as i64
    }

    fn at(&self, i: usize) -> Option<Point3> {
        self.pts.get(i).copied()
    }

    fn add(&mut self, p: Point3) -> usize {
        let key = (Self::cell(p.x), Self::cell(p.y), Self::cell(p.z));
        for dx in [-1, 0, 1] {
            for dy in [-1, 0, 1] {
                for dz in [-1, 0, 1] {
                    if let Some(ids) = self.cells.get(&(key.0 + dx, key.1 + dy, key.2 + dz))
                        && let Some(&near) = ids.iter().find(|&&i| {
                            self.at(i)
                                .is_some_and(|q| q.is_finite() && p.distance(q) <= MERGE_TOL)
                        })
                    {
                        return near;
                    }
                }
            }
        }
        if self.pts.len() >= SMALL_LIMIT {
            self.cells.grow();
        }
        self.cells.file(key, self.pts.len());
        self.pts.push(p);
        self.pts.len() - 1
    }
}

/// A candidate plane: unit normal, signed offset (`n·p` for its points), and one point on it.
struct Candidate {
    n: Vec3,
    off: f64,
    anchor: Point3,
}

fn dot_p(n: Vec3, p: Point3) -> f64 {
    n.dot(p.to_vec())
}

/// The plane with its normal's sign made canonical (the first dominant component positive), so
/// the same plane found from different triples compares equal.
fn canonical(n: Vec3, off: f64) -> (Vec3, f64) {
    let flip =
        n.z < -1e-12 || (n.z.abs() <= 1e-12 && (n.y < -1e-12 || (n.y.abs() <= 1e-12 && n.x < 0.0)));
    if flip { (-n, -off) } else { (n, off) }
}

/// Planar closed loops the 3-D sketch curves take part in, in planes of their own.
///
/// `plane` is the sketch's plane in the frame the caller works in; `wires` are read in the
/// same frame. Returns nothing without wires to work with. A plane needs at least three
/// edges on it, one of them from a wire; profiles bounded only by `lines` are dropped.
///
/// # Errors
///
/// [`Profiles3dError::Plane`] where tracing one plane's edges has no answer (an undecided
/// meet, the budget or the stop).
pub fn find_planar_3d_profiles(
    lines: &[PlaneLine],
    wires: &[Wire3],
    plane: Plane3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Profile3D>, Profiles3dError> {
    if wires.is_empty() {
        return Ok(Vec::new());
    }
    // Lift the in-plane lines into space and add the wire segments. Only lines can lie on a
    // plane other than the sketch's own (curves in two planes lie on their intersection).
    let mut nodes = Nodes::new();
    let mut edges: Vec<Edge3> = Vec::new();
    let mut plane_line_ids: BTreeSet<&str> = BTreeSet::new();
    for line in lines {
        let (a, b) = (plane.to_world(line.a), plane.to_world(line.b));
        if a.distance(b) > MERGE_TOL && edges.len() < MAX_EDGES {
            let (a, b) = (nodes.add(a), nodes.add(b));
            edges.push(Edge3 {
                a,
                b,
                id: line.id.clone(),
                from_wire: false,
            });
            plane_line_ids.insert(line.id.as_str());
        }
    }
    for w in wires {
        for pair in w.points.windows(2) {
            if let [p, q] = *pair
                && p.distance(q) > MERGE_TOL
                && edges.len() < MAX_EDGES
            {
                let (a, b) = (nodes.add(p), nodes.add(q));
                edges.push(Edge3 {
                    a,
                    b,
                    id: w.id.clone(),
                    from_wire: true,
                });
            }
        }
    }
    if edges.is_empty() {
        return Ok(Vec::new());
    }
    // The planes the nodes span, deduplicated. The sketch plane itself is a candidate too
    // (flat 3-D loops take part there); profiles bounded only by in-plane curves are dropped
    // below, so nothing is listed twice.
    let mut candidates: Vec<Candidate> = Vec::new();
    add_cycle_planes(&edges, &nodes.pts, &mut candidates);
    candidates.sort_by(|x, y| {
        x.n.x
            .total_cmp(&y.n.x)
            .then(x.n.y.total_cmp(&y.n.y))
            .then(x.n.z.total_cmp(&y.n.z))
            .then(x.off.total_cmp(&y.off))
    });

    let mut out: Vec<Profile3D> = Vec::new();
    let mut seen: BTreeSet<(i64, i64, i64, i64, String)> = BTreeSet::new();
    for cand in &candidates {
        let on = |p: Point3| (dot_p(cand.n, p) - cand.off).abs() <= MERGE_TOL;
        let edges_on: Vec<&Edge3> = edges
            .iter()
            .filter(|e| nodes.at(e.a).is_some_and(on) && nodes.at(e.b).is_some_and(on))
            .collect();
        if edges_on.len() < 3 || !edges_on.iter().any(|e| e.from_wire) {
            continue;
        }
        // Project the plane's edges into it and let the ordinary 2-D tracing close and nest them.
        let Some(basis) = Plane3::from_normal(cand.anchor, cand.n) else {
            continue;
        };
        let mut pieces: Vec<Segment> = Vec::new();
        let mut owners: Vec<&str> = Vec::new();
        let mut bad = false;
        for e in &edges_on {
            let (Some(p), Some(q)) = (nodes.at(e.a), nodes.at(e.b)) else {
                bad = true;
                break;
            };
            if e.a == e.b {
                continue;
            }
            pieces.push(Segment::line(basis.to_local(p), basis.to_local(q)));
            owners.push(e.id.as_str());
        }
        if bad {
            continue;
        }
        let found = find_profiles(&pieces, res, budget, stop).map_err(Profiles3dError::Plane)?;
        for prof in found.profiles {
            let area = prof.region.area();
            if area < MIN_AREA {
                continue;
            }
            let ids_of = |piece_ids: &[usize]| {
                let mut seen_ids: BTreeSet<&str> = BTreeSet::new();
                piece_ids
                    .iter()
                    .filter_map(|&i| owners.get(i).copied())
                    .filter(|id| seen_ids.insert(id))
                    .map(str::to_string)
                    .collect::<Vec<String>>()
            };
            let outer = ids_of(&prof.outer_pieces);
            let holes: Vec<Vec<String>> = prof.hole_pieces.iter().map(|h| ids_of(h)).collect();
            // A loop bounded only by in-plane lines is already one of the sketch's 2-D profiles.
            if outer
                .iter()
                .chain(holes.iter().flatten())
                .all(|id| plane_line_ids.contains(id.as_str()))
            {
                continue;
            }
            let key = (
                (cand.n.x * 1e6).round() as i64,
                (cand.n.y * 1e6).round() as i64,
                (cand.n.z * 1e6).round() as i64,
                (cand.off * 1e4).round() as i64,
                {
                    let mut ids: Vec<&str> = outer
                        .iter()
                        .map(String::as_str)
                        .chain(holes.iter().flatten().map(String::as_str))
                        .collect();
                    ids.sort_unstable();
                    ids.join("|")
                },
            );
            if !seen.insert(key) {
                continue;
            }
            let c = centroid(&prof.region);
            out.push(Profile3D {
                plane: basis,
                centroid: basis.to_world(c),
                region: prof.region,
                outer_curves: outer,
                hole_curves: holes,
                area,
            });
        }
    }
    Ok(out)
}

/// The centroid of a region whose loops are straight lines (the signed polygon formula over
/// the outer loop and the holes).
fn centroid(region: &Region) -> Point2 {
    let (mut a2, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for l in core::iter::once(region.outer()).chain(region.holes()) {
        for s in l.segments() {
            let (p, q) = (s.start(), s.end());
            let w = p.x * q.y - q.x * p.y;
            a2 += w;
            cx += (p.x + q.x) * w;
            cy += (p.y + q.y) * w;
        }
    }
    if a2 == 0.0 {
        Point2::new(0.0, 0.0)
    } else {
        Point2::new(cx / (3.0 * a2), cy / (3.0 * a2))
    }
}

/// Adds the plane through three points if it is new and there is room.
fn push_plane(a: Point3, b: Point3, c: Point3, candidates: &mut Vec<Candidate>) {
    if candidates.len() >= MAX_PLANES {
        return;
    }
    let (ab, ac) = (b - a, c - a);
    let n = ab.cross(ac);
    let len = n.length();
    if len < 1e-12 || len < 1e-9 * ab.length().max(1e-300) * ac.length().max(1e-300) {
        return;
    }
    let (n, off) = canonical(n / len, dot_p(n, a) / len);
    if candidates
        .iter()
        .any(|p| (p.n.dot(n) - 1.0).abs() < 1e-9 && (p.off - off).abs() < 1e-6)
    {
        return;
    }
    candidates.push(Candidate { n, off, anchor: a });
}

/// The plane through the first point, the one farthest from it, and the one farthest from
/// their line: the plane a planar point set lies in, found from the points themselves.
fn add_spanning_plane(ids: &[usize], pts: &[Point3], candidates: &mut Vec<Candidate>) {
    let p = |i: usize| pts.get(i).copied();
    let Some(a) = ids.first().and_then(|&i| p(i)) else {
        return;
    };
    let dist = |i: usize, f: &dyn Fn(Point3) -> f64| p(i).map_or(0.0, f);
    let Some(b) = ids
        .iter()
        .copied()
        .max_by(|&i, &j| dist(i, &|q| q.distance(a)).total_cmp(&dist(j, &|q| q.distance(a))))
        .and_then(p)
    else {
        return;
    };
    let chord = b - a;
    let Some(c) = ids
        .iter()
        .copied()
        .max_by(|&i, &j| {
            dist(i, &|q| chord.cross(q - a).length())
                .total_cmp(&dist(j, &|q| chord.cross(q - a).length()))
        })
        .and_then(p)
    else {
        return;
    };
    push_plane(a, b, c, candidates);
}

/// Candidate planes from the graph's cycles. A closed loop only uses edges that lie on a
/// cycle, so edges that do not (a wire hanging off the loop, a branch leading elsewhere) are
/// dropped first: they cannot bound anything, and however many there are they cannot crowd a
/// loop's plane out. Each remaining connected piece gives the plane its points span (a planar
/// loop of any length lies wholly in it), and each corner gives the plane through it and its
/// two neighbours (a loop lies in the plane of any of its corners, and a plane holding only
/// part of a wire, one tooth of a zigzag, is found the same way). Nothing is thinned, so the
/// work is linear in the edges plus the pairs of cycle edges meeting at a node.
fn add_cycle_planes(edges: &[Edge3], pts: &[Point3], candidates: &mut Vec<Candidate>) {
    let n = pts.len();
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (i, e) in edges.iter().enumerate() {
        if e.a == e.b {
            continue;
        }
        if let Some(l) = adj.get_mut(e.a) {
            l.push((e.b, i));
        }
        if let Some(l) = adj.get_mut(e.b) {
            l.push((e.a, i));
        }
    }
    let bridge = bridges(&adj, edges.len());
    // Neighbours over cycle edges only, and the pieces they connect.
    let mut near: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut parent: Vec<usize> = (0..n).collect();
    for (i, e) in edges.iter().enumerate() {
        if e.a == e.b || bridge.get(i).copied().unwrap_or(true) {
            continue;
        }
        if let Some(l) = near.get_mut(e.a) {
            l.push(e.b);
        }
        if let Some(l) = near.get_mut(e.b) {
            l.push(e.a);
        }
        // Not `union_find::join`, which keeps the lower root: here the second node's root wins, and
        // that is to stay. The roots set the order of the pieces, and the first of two pieces in one
        // plane gives the plane its origin, the one a profile gets. Saved sketches hang on it.
        let (ra, rb) = (
            union_find::root(&mut parent, e.a),
            union_find::root(&mut parent, e.b),
        );
        if let Some(slot) = parent.get_mut(ra) {
            *slot = rb;
        }
    }
    let on_a_cycle = near.iter().enumerate().filter(|(_, l)| !l.is_empty());
    for ids in union_find::groups(&mut parent, on_a_cycle.map(|(v, _)| (v, v))) {
        add_spanning_plane(&ids, pts, candidates);
    }
    for (v, l) in near.iter_mut().enumerate() {
        l.sort_unstable();
        l.dedup();
        let Some(&c) = pts.get(v) else { continue };
        for (i, &x) in l.iter().enumerate() {
            for &y in l.iter().skip(i + 1) {
                if candidates.len() >= MAX_PLANES {
                    return;
                }
                if let (Some(&a), Some(&b)) = (pts.get(x), pts.get(y)) {
                    // A nearly straight corner gives a plane that is mostly round-off.
                    let (u, w) = (a - c, b - c);
                    if u.cross(w).length() > 1e-4 * u.length() * w.length() {
                        push_plane(c, a, b, candidates);
                    }
                }
            }
        }
    }
}

/// Which edges are bridges (on no cycle): an iterative depth-first search with low-links, so
/// a long chain cannot overflow the stack. Parallel edges are told apart by their index.
fn bridges(adj: &[Vec<(usize, usize)>], edge_count: usize) -> Vec<bool> {
    let n = adj.len();
    let mut bridge = vec![false; edge_count];
    let mut disc = vec![usize::MAX; n];
    let mut low = vec![0usize; n];
    let mut clock = 0usize;
    for root in 0..n {
        if disc.get(root).copied() != Some(usize::MAX) {
            continue;
        }
        // (node, edge it was reached by, next neighbour to look at)
        let mut stack: Vec<(usize, usize, usize)> = vec![(root, usize::MAX, 0)];
        if let Some(d) = disc.get_mut(root) {
            *d = clock;
        }
        if let Some(l) = low.get_mut(root) {
            *l = clock;
        }
        clock += 1;
        while let Some(&(v, via, k)) = stack.last() {
            if let Some(&(w, ei)) = adj.get(v).and_then(|l| l.get(k)) {
                if let Some(top) = stack.last_mut() {
                    top.2 += 1;
                }
                if ei == via {
                    continue;
                }
                match disc.get(w).copied() {
                    Some(usize::MAX) => {
                        if let Some(d) = disc.get_mut(w) {
                            *d = clock;
                        }
                        if let Some(l) = low.get_mut(w) {
                            *l = clock;
                        }
                        clock += 1;
                        stack.push((w, ei, 0));
                    }
                    Some(dw) => {
                        if let Some(l) = low.get_mut(v) {
                            *l = (*l).min(dw);
                        }
                    }
                    None => {}
                }
            } else {
                stack.pop();
                if let Some(&(p, _, _)) = stack.last() {
                    let lv = low.get(v).copied().unwrap_or(0);
                    if let Some(l) = low.get_mut(p) {
                        *l = (*l).min(lv);
                    }
                    if lv > disc.get(p).copied().unwrap_or(0)
                        && let Some(b) = bridge.get_mut(via)
                    {
                        *b = true;
                    }
                }
            }
        }
    }
    bridge
}

/// An exact 3-D circular arc: its centre, unit normal (the arc runs counter-clockwise about
/// it from `start` to `end`), radius and ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Arc3 {
    /// The centre.
    pub centre: Point3,
    /// The unit normal.
    pub normal: Vec3,
    /// The radius.
    pub radius: f64,
    /// Where it starts.
    pub start: Point3,
    /// Where it ends.
    pub end: Point3,
}

impl Arc3 {
    /// Whether a polyline from `first` to `last` runs from the arc's start to its end, each
    /// within `tol` (SolidCraft's `arc_plane::samples_span_arc`).
    #[must_use]
    pub fn spans(&self, first: Point3, last: Point3, tol: f64) -> bool {
        first.distance(self.start) <= tol && last.distance(self.end) <= tol
    }

    /// Which way the arc runs in the plane through `on` with unit normal `n`, seen from the
    /// side `n` points to, when it lies in it: its centre within `tol` of the plane, its
    /// normal within `max_angle` radians of `n` either way, and its radius finite and longer
    /// than `tol`. `None` when it does not (SolidCraft's `arc_plane::arc_sense_in_plane`, whose
    /// `reversed` is [`Sense::Reversed`]).
    #[must_use]
    pub fn sense_in_plane(&self, on: Point3, n: Vec3, tol: f64, max_angle: f64) -> Option<Sense> {
        let fits =
            self.radius.is_finite() && self.radius > tol && (self.centre - on).dot(n).abs() <= tol;
        match self.normal.alignment(n, max_angle) {
            Alignment::Same if fits => Some(Sense::Forward),
            Alignment::Opposite if fits => Some(Sense::Reversed),
            _ => None,
        }
    }

    /// The sweep from `start` to `end` counter-clockwise about the normal, in `(0, 2π]`.
    #[must_use]
    pub fn sweep(&self) -> f64 {
        let (u, v) = (self.start - self.centre, self.end - self.centre);
        let a = atan2(u.cross(v).dot(self.normal), u.dot(v));
        if a <= 0.0 { a + TAU } else { a }
    }

    /// The point at angle `t` from `start` about the normal.
    #[must_use]
    pub fn at(&self, t: f64) -> Point3 {
        let u = self.start - self.centre;
        let e = self.normal.cross(u);
        let (s, c) = sin_cos(t);
        self.centre + u * c + e * s
    }

    /// The box the arc fills: its ends, and on each axis its farthest points each way where they
    /// lie on it. The points of the arc keep to it within the rounding of the centre and radius.
    /// `None` when an end, the centre or the normal is not finite, or the start's distance from
    /// the centre is no radius of a sketch (above 1e-9, below [`MAX_COORD`]).
    #[must_use]
    pub fn extent(&self) -> Option<Extent3d> {
        let u = self.start - self.centre;
        let v = self.normal.cross(u);
        let finite = self.centre.is_finite() && self.end.is_finite() && v.is_finite();
        if !(finite && radius_in_range(u.length())) {
            return None;
        }
        let sweep = self.sweep();
        // Along an axis the arc is `c + u cos t + v sin t`: farthest at the angle of `(u, v)` and
        // half a turn on, `hypot(u, v)` either side of `c`.
        let side = |start: f64, end: f64, c: f64, u: f64, v: f64| {
            let (reach, high) = (hypot(u, v), atan2(v, u));
            let on_arc = |t: f64| t.rem_euclid(TAU) < sweep;
            let mut hull = Hull1d::EMPTY;
            hull.add(start);
            hull.add(end);
            if on_arc(high) {
                hull.add(c + reach);
            }
            if on_arc(high + PI) {
                hull.add(c - reach);
            }
            hull.finish()
        };
        let (a, b, c) = (self.start, self.end, self.centre);
        Some(Extent3d::from_intervals(
            side(a.x, b.x, c.x, u.x, v.x)?,
            side(a.y, b.y, c.y, u.y, v.y)?,
            side(a.z, b.z, c.z, u.z, v.z)?,
        ))
    }
}

fn radius_in_range(r: f64) -> bool {
    r.is_finite() && r > 1e-9 && r < MAX_COORD
}

/// The circular arc starting at `start`, passing through `through` and ending at `end`,
/// running counter-clockwise about its normal from `start` through `through` to `end`. `None`
/// when the points coincide, are collinear (no circle through them) or the circle is out of
/// range.
#[must_use]
pub fn arc_from_3_points(start: Point3, through: Point3, end: Point3) -> Option<Arc3> {
    let (b, c) = (through - start, end - start);
    if b.length_squared() < 1e-18 || c.length_squared() < 1e-18 {
        return None;
    }
    let n = b.cross(c);
    // Collinear points make |n| vanish relative to the chord lengths; scale the test with them.
    if n.length_squared() < 1e-18 * b.length_squared() * c.length_squared() {
        return None;
    }
    let normal = Vec3::from(n.normalized()?);
    let centre = start
        + (n.cross(b) * c.length_squared() + c.cross(n) * b.length_squared())
            * (0.5 / n.length_squared());
    let radius = centre.distance(start);
    if !centre.is_finite() || !radius_in_range(radius) {
        return None;
    }
    Some(Arc3 {
        centre,
        normal,
        radius,
        start,
        end,
    })
}

/// The round of a corner: where the arc leaves each line, the point of the arc nearest the
/// corner, and the length it takes off each line.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Round {
    /// Where the arc leaves the first line.
    pub on_a: Point3,
    /// The point of the arc nearest the corner.
    pub middle: Point3,
    /// Where the arc leaves the second line.
    pub on_b: Point3,
    /// The length it takes off each line.
    pub setback: f64,
}

/// Why a corner has no round.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CornerRefusal {
    /// A line of no length has no corner to round.
    NoLength,
    /// The lines continue each other in one straight line.
    Straight,
    /// The lines lie on each other.
    OnEachOther,
    /// The radius is not finite and positive.
    BadRadius,
    /// That radius is out of range for the corner (not finite).
    OutOfRange,
    /// The round needs `needs` of each line and must leave some of the line `which`
    /// (0 the first, 1 the second), which is `length` long.
    TooLarge {
        /// The length the round takes off each line.
        needs: f64,
        /// Which line is too short.
        which: usize,
        /// That line's length.
        length: f64,
    },
    /// The lines barely turn: the arc would be too slight for its three points to say what
    /// circle it is on.
    TooSlight,
}

impl core::fmt::Display for CornerRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoLength => f.write_str("a line of no length has no corner to round"),
            Self::Straight => f.write_str("the lines continue each other in one straight line"),
            Self::OnEachOther => f.write_str("the lines lie on each other"),
            Self::BadRadius => f.write_str("the radius is not finite and positive"),
            Self::OutOfRange => f.write_str("the radius is out of range for the corner"),
            Self::TooLarge {
                needs,
                which,
                length,
            } => write!(
                f,
                "the round needs {needs} of each line, but line {} is only {length} long",
                which + 1
            ),
            Self::TooSlight => f.write_str(
                "the lines barely turn: the arc would be too slight to say what circle it is on",
            ),
        }
    }
}

/// The arc of radius `r` that rounds the corner at `corner` between the lines running to
/// `far_a` and `far_b`. With θ the angle between the lines at the corner, it leaves each
/// line `r / tan(θ/2)` from the corner, and its centre is `r / sin(θ/2)` from the corner
/// along the bisector.
///
/// # Errors
///
/// [`CornerRefusal`]: a line of no length, lines that continue each other or lie on each
/// other (within [`NO_CORNER`] radians), then a radius that is not finite and positive, or
/// out of range.
pub fn round_corner(
    corner: Point3,
    far_a: Point3,
    far_b: Point3,
    r: f64,
) -> Result<Round, CornerRefusal> {
    let (Some(u), Some(v)) = ((far_a - corner).normalized(), (far_b - corner).normalized()) else {
        return Err(CornerRefusal::NoLength);
    };
    let (u, v) = (Vec3::from(u), Vec3::from(v));
    let angle = atan2(u.cross(v).length(), u.dot(v));
    if angle > PI - NO_CORNER {
        return Err(CornerRefusal::Straight);
    }
    if angle < NO_CORNER {
        return Err(CornerRefusal::OnEachOther);
    }
    // Asked after the corner, as the pin's `corner_round` does (#22494): a corner with no
    // arc is named as that whatever the radius.
    if !(r > 0.0 && r.is_finite()) {
        return Err(CornerRefusal::BadRadius);
    }
    let half = 0.5 * angle;
    let bisector = Vec3::from((u + v).normalized().ok_or(CornerRefusal::Straight)?);
    let (sin_h, cos_h) = sin_cos(half);
    let setback = r / (sin_h / cos_h);
    let centre = corner + bisector * (r / sin_h);
    let round = Round {
        on_a: corner + u * setback,
        middle: centre - bisector * r,
        on_b: corner + v * setback,
        setback,
    };
    if [round.on_a, round.middle, round.on_b]
        .iter()
        .all(|p| p.is_finite())
        && setback.is_finite()
    {
        Ok(round)
    } else {
        Err(CornerRefusal::OutOfRange)
    }
}

/// The round of the corner at `corner` between the lines to `far_a` and `far_b`, with the
/// refusals the pin's Sketch Fillet makes before it builds anything: a radius that is not
/// positive, a round that needs all of a line or more (`1e-7` of its length plus `1e-7` short),
/// and lines that barely turn, whose arc's three points no longer say what circle it is on.
/// The arc is returned with the round, running from the first line's end to the second's.
///
/// # Errors
///
/// [`CornerRefusal`].
pub fn fillet_corner(
    corner: Point3,
    far_a: Point3,
    far_b: Point3,
    r: f64,
) -> Result<(Round, Arc3), CornerRefusal> {
    if !(r.is_finite() && r > 0.0) {
        return Err(CornerRefusal::BadRadius);
    }
    let round = round_corner(corner, far_a, far_b, r)?;
    for (which, far) in [far_a, far_b].into_iter().enumerate() {
        let length = corner.distance(far);
        if round.setback >= length - 1e-7 * (1.0 + length) {
            return Err(CornerRefusal::TooLarge {
                needs: round.setback,
                which,
                length,
            });
        }
    }
    let arc =
        arc_from_3_points(round.on_a, round.middle, round.on_b).ok_or(CornerRefusal::TooSlight)?;
    Ok((round, arc))
}
