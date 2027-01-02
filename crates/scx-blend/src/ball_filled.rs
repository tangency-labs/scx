// Written for solidcorex. Apache-2.0.
//! Every edge of a convex part of plane faces rounded at the size where the rounds' ball fills
//! the part across: what is left is that ball, or the capsule about a segment (row `PF8765`, the
//! pin's `blend::ball_filled`, #34989).
//!
//! Rounding every edge of a convex part with one ball keeps the union of the balls inside it: the
//! part's inward offset by the radius, `E` (the points at least `r` deep under every face's
//! plane), grown by the ball again. Below the size that takes a face whole `E` is a solid, and the
//! rounds are built one by one. Where the ball fills the part across `E` has no volume: a polygon
//! (a plate rounded at half its thickness, which the rounds build), a segment or a point. There
//! each edge's two corner balls are one and no round has a length. [`Filled`] names `E` where it is
//! a point (the ball about it: a cube of side `2 r`) or a segment (the cylinder of the radius about
//! it, closed by the half balls at its ends: a square bar `2 r` across), and [`build`] puts that
//! body in the lump's place.
//!
//! **Read** ([`filled`]) from the faces' planes and the vertices alone, before anything is
//! planned. The part is convex where every vertex lies under every plane. `E`'s corners are
//! where three planes moved in by `r` meet, within the edges' accuracy of being under all the
//! others. Within that accuracy a size is the limit itself: corners that near each other are one,
//! and the radius taken is the limit's, the depth of the ball's centre. A segment's corners are each off
//! it by as much, so its line is taken from the planes along it ([`axis_among`]) and its ends from
//! the ones across it. Past the limit there is no `E`, and the rounds are refused as too large,
//! naming the limit where it is one of these ([`at_limit`]).
//!
//! Three planes nearly along one line may meet in no point that can be told, and that point may be
//! the only corner at one end of `E` (a bar a hair wider at one end). So the corners only propose:
//! the ball or capsule is taken where all of `E` is shown to lie at it ([`reaches`]), and any other
//! part goes to the usual rounds.
//!
//! A ball cut by one plane, its rim rounded, comes to the same: [`caps`].
//!
//! Differs from the pin: decided from the geometry up front, where the pin tries it after its own
//! refusal; a body of several solids is taken solid by solid; a net that is exactly a plane is one.
//!
//! Volumes: the ball `4 pi r^3 / 3`; the capsule over a segment `l` long, `pi r^2 l` more.

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId, FaceSide, Origin, RegionId, VertexId};
use scx_make::{Turn, revolve, sphere};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{ExactRound, Section};

use crate::insert::{Blended, MadeBlend, MadeFace, reported};
use crate::{BlendAsk, InsertError, Size};

/// Two directions whose cross product is no longer than this are one line's (the pin's).
const PARALLEL: f64 = 1.0e-9;

/// What the ball of every edge's round fills.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Filled {
    /// The ball about `centre`.
    Ball { centre: Point3, radius: f64 },
    /// The cylinder about the segment between `ends`, closed by the half balls at its ends.
    Capsule { ends: [Point3; 2], radius: f64 },
}

impl Filled {
    /// The ball's radius.
    pub(crate) const fn radius(self) -> f64 {
        match self {
            Self::Ball { radius, .. } | Self::Capsule { radius, .. } => radius,
        }
    }
}

/// One face's plane: its outward unit normal and offset, `n . x <= d` inside.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Under {
    pub(crate) n: Vec3,
    pub(crate) d: f64,
}

/// One convex solid, bounded by planes, or by a sphere and one plane ([`Cap`]).
pub(crate) struct Lump {
    pub(crate) region: RegionId,
    pub(crate) planes: Vec<Under>,
    pub(crate) faces: Vec<FaceId>,
    pub(crate) edges: BTreeSet<EdgeId>,
    pub(crate) vertices: BTreeSet<VertexId>,
    /// The largest accuracy of its edges.
    pub(crate) accuracy: f64,
}

/// The solids of `body` whose every edge `asks` round with one radius, with it, each convex
/// between planes; `None` where an asked edge is another's, or the asks are not such rounds.
fn lumps(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(Lump, f64)>>, InsertError> {
    let mut sizes: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for a in asks {
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return Ok(None);
        };
        for &e in &a.edges {
            if sizes.insert(e, r.mm()).is_some_and(|was| was != r.mm()) {
                return Ok(None);
            }
        }
    }
    let mut out = Vec::new();
    let mut held = 0;
    for region in body.regions().filter(|r| r.is_solid()) {
        let mut shells = region.shells();
        let (Some(shell), None) = (shells.next(), shells.next()) else {
            continue;
        };
        let faces: Vec<FaceId> = shell.faces().map(|(f, _)| f.id()).collect();
        let mut edges = BTreeSet::new();
        for f in &faces {
            let Some(f) = body.face(*f) else {
                return Ok(None);
            };
            edges.extend(f.uses().map(|u| u.edge().id()));
        }
        let Some(&size) = edges.first().and_then(|e| sizes.get(e)) else {
            continue;
        };
        if !edges.iter().all(|e| sizes.get(e) == Some(&size)) {
            return Ok(None);
        }
        // only a part whose every edge is asked costs work: any other request is charged as before
        budget.charge(1)?;
        held += edges.len();
        let mut lump = Lump {
            region: region.id(),
            planes: Vec::with_capacity(faces.len()),
            faces,
            edges,
            vertices: BTreeSet::new(),
            accuracy: 0.0,
        };
        for &e in &lump.edges {
            let Some(e) = body.edge(e) else {
                return Ok(None);
            };
            lump.vertices.extend([e.start().id(), e.end().id()]);
            lump.accuracy = lump.accuracy.max(crate::chain::accuracy(body, e));
        }
        for &f in &lump.faces {
            budget.charge(1)?;
            let Some(under) = under(body, f, &lump, budget, stop)? else {
                return Ok(None);
            };
            lump.planes.push(under);
        }
        out.push((lump, size));
    }
    Ok((held == sizes.len() && !out.is_empty()).then_some(out))
}

/// Face `f`'s plane, its outside the outside region: `None` where it is no plane, the solid lies
/// on both its sides or in another's hollow, or a vertex of the solid stands over it.
fn under(
    body: &Brep,
    f: FaceId,
    lump: &Lump,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Under>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Some(n) = crate::flat::exact_plane(body, f, budget, stop)? else {
        return Ok(None);
    };
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region().id());
    let n = match (front == lump.region, back == lump.region) {
        (true, false) if back == RegionId::OUTSIDE => -n,
        (false, true) if front == RegionId::OUTSIDE => n,
        _ => return Ok(None),
    };
    let at = match face.surface() {
        Surface::Plane(p) => p.frame().origin(),
        _ => match face.uses().next() {
            Some(u) => u.start().point(),
            None => return Ok(None),
        },
    };
    Ok(Under::holding(body, lump, n, at))
}

impl Under {
    /// The plane through `at` with the outward unit normal `n`; `None` where a vertex of `lump` stands
    /// over it.
    pub(crate) fn holding(body: &Brep, lump: &Lump, n: Vec3, at: Point3) -> Option<Self> {
        let under = Self {
            n,
            d: n.dot(at.to_vec()),
        };
        lump.vertices
            .iter()
            .all(|v| {
                body.vertex(*v)
                    .is_some_and(|v| under.over(v.point()) <= lump.accuracy)
            })
            .then_some(under)
    }

    /// How far `p` stands over the plane.
    pub(crate) fn over(self, p: Point3) -> f64 {
        self.n.dot(p.to_vec()) - self.d
    }
}

/// The point three planes meet in; `None` where two are nearly parallel.
pub(crate) fn meet(a: Under, b: Under, c: Under) -> Option<Point3> {
    let bc = b.n.cross(c.n);
    let det = a.n.dot(bc);
    (det.abs() >= PARALLEL)
        .then(|| (bc * a.d + c.n.cross(a.n) * b.d + a.n.cross(b.n) * c.d) * (1.0 / det))
        .map(|v| Point3::ORIGIN + v)
        .filter(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
}

/// A bound on how far `E` reaches from `p` along the unit `v`: of the points `x` that lie `r` deep
/// under every plane, and within `across` of `p` as the part's own do, the most `(x - p) . v` can
/// be. For any `l_i >= 0`, with `w` the sum of `l_i n_i`, `(x - p) . w` is at most the sum of
/// `l_i` times the room `p` has under the `i`th plane, and the rest of `v`, `v - w`, moves the bound
/// by its length times `across`. So whatever weights three planes give bound it, those of three
/// planes nearly along one line too, and the least bound holds. Infinite where none do.
fn reaches(
    planes: &[Under],
    r: f64,
    (p, v): (Point3, Vec3),
    across: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, InsertError> {
    // what rounding moves a plane's room by: its normal's and its offset's
    let size = p.to_vec().length() + across + r;
    let room = |q: Under| -q.over(p) - r + 16.0 * f64::EPSILON * (q.d.abs() + size);
    let mut least = f64::INFINITY;
    for (i, &a) in planes.iter().enumerate() {
        for (j, &b) in planes.iter().enumerate().skip(i + 1) {
            budget.charge(planes.len() as u64)?;
            stop.check()?;
            for &c in planes.iter().skip(j + 1) {
                let (bc, ca, ab) = (b.n.cross(c.n), c.n.cross(a.n), a.n.cross(b.n));
                let det = a.n.dot(bc);
                let [la, lb, lc] = [bc, ca, ab].map(|w| (v.dot(w) / det).max(0.0));
                let rest = (v - a.n * la - b.n * lb - c.n * lc).length()
                    + 16.0 * f64::EPSILON * (1.0 + la + lb + lc);
                let bound = la * room(a) + lb * room(b) + lc * room(c) + rest * across;
                // not a number for three planes along one line: no bound
                if bound < least {
                    least = bound;
                }
            }
        }
    }
    Ok(least)
}

/// Whether all of `E` lies at `fill`, asked at the radius `r`: across it within what the tolerance
/// moves its corners by, along it as far past its ends as [`capsule`] lets them be. `E` is read at
/// the smaller of `r` and the radius `fill` is made with: a size over the limit by less than the
/// tolerance has no `E`, which any bound would hold for, and a smaller radius's `E` holds a larger's.
fn holds_all(
    planes: &[Under],
    r: f64,
    fill: Filled,
    (tol, across): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let ([a, b], z, past, made) = match fill {
        Filled::Ball { centre, radius } => ([centre; 2], Vec3::Z, 4.0 * tol, radius),
        Filled::Capsule {
            ends: [a, b],
            radius,
        } => (
            [a, b],
            (b - a) * (1.0 / (b - a).length()),
            100.0 * tol,
            radius,
        ),
    };
    let r = r.min(made);
    let f = square_to(a, z)?;
    let [x, y, z] = [f.x(), f.y(), f.z()].map(scx_num::math::UnitVec3::as_vec);
    for (p, v, most) in [
        (b, z, past),
        (a, -z, past),
        (a, x, 4.0 * tol),
        (a, -x, 4.0 * tol),
        (a, y, 4.0 * tol),
        (a, -y, 4.0 * tol),
    ] {
        let far = reaches(planes, r, (p, v), across, budget, stop)?;
        if far.is_nan() || far > most {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How deep `p` lies under the shallowest of `planes`.
fn depth(planes: &[Under], p: Point3) -> f64 {
    planes
        .iter()
        .map(|q| -q.over(p))
        .fold(f64::INFINITY, f64::min)
}

/// `E` (module docs) of the solid under `planes` for the radius `r`, within `tol`.
// perf: every three planes against every plane, on a part whose every edge is rounded at a size
// `volume` lets through alone
pub(crate) fn filled(
    planes: &[Under],
    r: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Filled>, InsertError> {
    let moved: Vec<Under> = planes
        .iter()
        .map(|p| Under { n: p.n, d: p.d - r })
        .collect();
    let mut points: Vec<Point3> = Vec::new();
    for (i, &a) in moved.iter().enumerate() {
        for (j, &b) in moved.iter().enumerate().skip(i + 1) {
            budget.charge(moved.len() as u64)?;
            stop.check()?;
            for &c in moved.iter().skip(j + 1) {
                points.extend(meet(a, b, c).filter(|&p| moved.iter().all(|q| q.over(p) <= tol)));
            }
        }
    }
    let farthest = |from: Point3| {
        points
            .iter()
            .copied()
            .max_by(|x, y| (*x - from).length().total_cmp(&(*y - from).length()))
    };
    let Some(a) = points.first().and_then(|p| farthest(*p)) else {
        return Ok(None);
    };
    let Some(b) = farthest(a) else {
        return Ok(None);
    };
    // the middle of the corners that are one with `p`
    let middle = |p: Point3| {
        let near: Vec<Vec3> = points
            .iter()
            .filter(|q| (**q - p).length() <= tol)
            .map(|q| *q - p)
            .collect();
        #[allow(clippy::cast_precision_loss)] // a count of corners, exact
        let n = near.len().max(1) as f64;
        p + near.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, q| s + *q) * (1.0 / n)
    };
    let span = (b - a).length();
    if span <= tol {
        let centre = middle(a);
        let radius = depth(planes, centre);
        return Ok(((radius - r).abs() <= tol).then_some(Filled::Ball { centre, radius }));
    }
    let u = (b - a) * (1.0 / span);
    let on_line = points.iter().all(|&p| {
        let w = p - a;
        (w - u * w.dot(u)).length() <= tol
    });
    if !on_line {
        return Ok(None);
    }
    Ok(capsule(planes, [middle(a), middle(b)], (u, span), (r, tol)))
}

/// The capsule about the segment whose ends are near `ends`, `span` apart along the unit `u`.
fn capsule(
    planes: &[Under],
    ends: [Point3; 2],
    (u, span): (Vec3, f64),
    (r, tol): (f64, f64),
) -> Option<Filled> {
    let [a, b] = ends;
    let mid = a + (b - a) * 0.5;
    // the planes along the segment, and those that end it: each end is off it by up to the
    // tolerance, so `u` can lean by twice that over its length
    let (sides, caps): (Vec<Under>, Vec<Under>) = planes
        .iter()
        .partition(|q| q.n.dot(u).abs() * span <= 4.0 * tol);
    let (at, u, radius) = axis_among(&sides, mid, u)?;
    // each end where the ball of that radius touches the planes there
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for q in &caps {
        let along = q.n.dot(u);
        let s = -(q.over(at) + radius) / along;
        if along > 0.0 {
            hi = hi.min(s);
        } else {
            lo = lo.max(s);
        }
    }
    // the corners' own places, but for what the tolerance moves them on planes that lean
    let near = |s: f64, p: Point3| (s - (p - at).dot(u)).abs() <= 100.0 * tol;
    (near(lo, a) && near(hi, b) && (radius - r).abs() <= tol && hi - lo > tol).then(|| {
        Filled::Capsule {
            ends: [at + u * lo, at + u * hi],
            radius,
        }
    })
}

/// The axis of the largest cylinder among the planes `sides`, near the line through `mid` along
/// the unit `about`: a point of it, its unit direction (square to the two normals farthest from
/// parallel) and the radius. Across that the centre is the centre of the largest circle in the section, which
/// touches three of the sides. `None` for sides all parallel, or that hold no such circle.
fn axis_among(sides: &[Under], mid: Point3, about: Vec3) -> Option<(Point3, Vec3, f64)> {
    let mut square = Vec3::new(0.0, 0.0, 0.0);
    for (i, a) in sides.iter().enumerate() {
        for b in sides.iter().skip(i + 1) {
            let c = a.n.cross(b.n);
            if c.length() > square.length() {
                square = c;
            }
        }
    }
    let length = square.length();
    if length.is_nan() || length <= PARALLEL {
        return None;
    }
    let u = square * (square.dot(about).signum() / length);
    let n = sides.first()?.n;
    let across = n - u * n.dot(u);
    let x = across * (1.0 / across.length());
    let y = u.cross(x);
    // over the section through `mid`: `n . (x, y) + radius = d`, a plane each
    let section: Vec<Under> = sides
        .iter()
        .map(|q| Under {
            n: Vec3::new(q.n.dot(x), q.n.dot(y), 1.0),
            d: -q.over(mid),
        })
        .collect();
    let mut best: Option<(Point3, Vec3, f64)> = None;
    for (i, &a) in section.iter().enumerate() {
        for (j, &b) in section.iter().enumerate().skip(i + 1) {
            for &c in section.iter().skip(j + 1) {
                let Some(p) = meet(a, b, c) else { continue };
                let at = mid + x * p.x + y * p.y;
                let radius = depth(sides, at);
                if radius.is_finite() && best.is_none_or(|(_, _, r)| radius > r) {
                    best = Some((at, u, radius));
                }
            }
        }
    }
    best
}

/// No two points of the solid `lump` are farther apart than this.
fn widest(body: &Brep, lump: &Lump) -> f64 {
    let points = || lump.vertices.iter().filter_map(|v| body.vertex(*v));
    let Some(from) = points().next().map(scx_brep::Vertex::point) else {
        return f64::INFINITY;
    };
    let far = points().map(|v| (v.point() - from).length());
    2.0 * (far.fold(0.0, f64::max) + lump.accuracy)
}

/// Whether a ball of radius `r`, within `tol`, can fill the solid across: a convex solid of volume
/// `V` and area `A` has an inscribed radius of at least `V / A` and at most `3 V / A`. `None` of
/// the other sizes needs its corners read.
fn may_fill(body: &Brep, lump: &Lump, r: f64, tol: f64) -> bool {
    let from = lump
        .vertices
        .first()
        .and_then(|v| body.vertex(*v))
        .map_or(Point3::ORIGIN, scx_brep::Vertex::point);
    let (mut area, mut volume) = (0.0, 0.0);
    for (f, q) in lump.faces.iter().zip(&lump.planes) {
        let Some(l) = body.face(*f).and_then(|f| f.loops().next()) else {
            return false;
        };
        let twice = l
            .uses()
            .map(|u| (u.start().point() - from).cross(u.end().point() - from))
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, c| s + c);
        let a = 0.5 * twice.dot(q.n).abs();
        area += a;
        volume -= a * q.over(from) / 3.0;
    }
    let slack = tol + 1.0e-9 * r;
    (r + slack) * area >= volume && (r - slack) * area <= 3.0 * volume
}

/// The bodies the rounds `asks` leave where their ball fills each solid across (module docs).
/// `None` where it is another blend, or one solid of them is not filled so.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(Lump, Filled)>>, InsertError> {
    let Some(lumps) = lumps(body, asks, budget, stop)? else {
        return Ok(None);
    };
    let mut out = Vec::with_capacity(lumps.len());
    for (lump, r) in lumps {
        let tol = lump.accuracy;
        if !may_fill(body, &lump, r, tol) {
            return Ok(None);
        }
        let Some(fill) = filled(&lump.planes, r, tol, budget, stop)? else {
            return Ok(None);
        };
        if !holds_all(
            &lump.planes,
            r,
            fill,
            (tol, widest(body, &lump)),
            budget,
            stop,
        )? {
            return Ok(None);
        }
        out.push((lump, fill));
    }
    Ok(Some(out))
}

/// Whether `size`, the bound a face of `body` is taken at, is one where the ball fills the solid
/// across, so that the rounds build at it: a refusal of a larger one names it as it is.
///
/// # Errors
///
/// As [`ahead`].
pub(crate) fn at_limit(
    body: &Brep,
    asks: &[BlendAsk],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    Ok(ahead(body, &sized(asks, size), budget, stop)?.is_some())
}

/// `asks` with every radius `size` in place of its own.
pub(crate) fn sized(asks: &[BlendAsk], size: f64) -> Vec<BlendAsk> {
    asks.iter()
        .map(|a| BlendAsk {
            size: match a.size {
                Size::Radius(_) => Size::Radius(Length::from_mm(size)),
                ref other => other.clone(),
            },
            ..a.clone()
        })
        .collect()
}

/// Picks of cap rims read before the reading is charged: a request of a few costs the routes after it
/// nothing (#648).
const FREE_PICKS: usize = 64;

/// The picks on the edges between one plane face and one sphere, all of one radius.
struct Rim {
    dome: FaceId,
    size: f64,
    picks: BTreeSet<EdgeId>,
}

/// The picks of `asks` by the plane face they bound, where each is a round of an edge between a plane
/// and a sphere, of one radius on each flat; `None` at the first that is not.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a look at each pick, so any other request ends at its first; no walk of the body
fn rims(
    asks: &[BlendAsk],
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeMap<FaceId, Rim>>, InsertError> {
    let mut out: BTreeMap<FaceId, Rim> = BTreeMap::new();
    let picks = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |&e| (a, e)));
    for (i, (ask, edge)) in picks.enumerate() {
        stop.check()?;
        if i >= FREE_PICKS {
            budget.charge(1)?;
        }
        let (Size::Radius(size), Section::Circle) = (&ask.size, ask.section) else {
            return Ok(None);
        };
        let pair = body.edge_face_pair(edge).and_then(|[a, b]| {
            let (f, g) = (body.face(a)?, body.face(b)?);
            match (f.surface(), g.surface()) {
                (Surface::Plane(_), Surface::Sphere(_)) => Some((a, b)),
                (Surface::Sphere(_), Surface::Plane(_)) => Some((b, a)),
                _ => None,
            }
        });
        let Some((flat, dome)) = pair else {
            return Ok(None);
        };
        let size = size.mm();
        let rim = out.entry(flat).or_insert_with(|| Rim {
            dome,
            size,
            picks: BTreeSet::new(),
        });
        if rim.dome != dome || rim.size != size {
            return Ok(None);
        }
        rim.picks.insert(edge);
    }
    Ok((!out.is_empty()).then_some(out))
}

/// The caps a request turns into balls ([`caps`]).
#[derive(Default)]
struct Caps {
    filled: Vec<(Lump, Filled)>,
    /// The flats under the resolution that went, each with its record.
    gone: Vec<(FaceId, Removed)>,
}

/// The ball in place of each cap whose whole rim `asks` round: a solid between one sphere, of radius
/// `R`, and one plane, a half ball among them (#648, row `PF9849`). `None` for any other blend, and
/// where a cap keeps some of its faces.
///
/// The ball's centre lies within `R - r` of the sphere's and at least `r` under the flat. With the
/// sphere's centre `c` past the flat (below 0 inside) that is a lens `R - c - 2 r` high, on a disc of
/// radius `a`, `a^2 = (R + c) (R - c - 2 r)`, the flat left of the rounds. At `r = (R - c) / 2` it is
/// one point, no round has a length, and the ball about it is what is left.
///
/// - **Past the limit** by no more than the resolution the size is the limit, as for a cube: no larger
///   ball fits, nothing is lost, and the made face states the radius it has ([`MadeBlend::Filled`]).
/// - **Below it** the flat goes only where it is proved no wider (`2 a`) than the resolution, with a
///   warning and a record ([`Cap::rest`]). The height is read from the stored numbers with nothing
///   rounded on the way ([`Cap::high`]): where the body stands says nothing about it.
///
/// Caps of one request where one is at its limit and another keeps its faces go to the usual rounds.
///
/// # Errors
///
/// [`InsertError::TooLarge`] past the limit, naming it; a spent budget or a stop.
// perf: the picks looked up once each, then each cap's own edges walked, only where every one of them
// is a whole rim at its limit
fn caps(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Caps>, InsertError> {
    let Some(rims) = rims(asks, body, budget, stop)? else {
        return Ok(None);
    };
    let mut found = Vec::with_capacity(rims.len());
    let mut picked = 0;
    for (flat, rim) in &rims {
        stop.check()?;
        let Some(cap) = Cap::read(body, *flat, rim) else {
            return Ok(None);
        };
        picked += rim.picks.len();
        found.push((cap, rim));
    }
    // as in [`lumps`]: any other request is charged as before
    budget.charge(picked as u64)?;
    let zone = body.resolution().zone().mm();
    let (mut past, mut kept) = (None, false);
    let mut gone = Vec::new();
    for (cap, rim) in &found {
        stop.check()?;
        let high = cap.high(rim.size);
        if !high.is_finite() {
            return Ok(None);
        }
        if (high + Ivl::from(2.0 * zone)).hi < 0.0 {
            let edge = rim.picks.first().copied();
            past = past.or_else(|| edge.map(|e| (e, cap.limit())));
        } else if high.hi > 0.0 {
            match cap.rest(rim.size, high.hi, zone) {
                Some(rest) => gone.push((cap.flat, rest)),
                None => kept = true,
            }
        }
    }
    if let Some((edge, fits)) = past {
        return Err(InsertError::too_large(edge, fits));
    }
    if kept {
        return Ok(None);
    }
    let mut filled = Vec::with_capacity(found.len());
    for (cap, _) in found {
        filled.push(cap.filled(body, budget, stop)?);
    }
    Ok(Some(Caps { filled, gone }))
}

/// A solid between one sphere and one plane.
struct Cap {
    region: RegionId,
    flat: FaceId,
    dome: FaceId,
    centre: Point3,
    radius: f64,
    /// A point of the flat.
    on: Point3,
    /// The flat's unit normal, out of the solid.
    out: Vec3,
    /// How far the sphere's centre lies past the flat.
    past: Ivl,
}

impl Cap {
    /// The solid under `flat` as one, `rim` its whole rim: `None` where it has another face, a cavity,
    /// wires or a loop more on its flat, or an edge of the flat is not picked. No loop is walked.
    fn read(body: &Brep, flat: FaceId, rim: &Rim) -> Option<Self> {
        let (flat, dome) = (body.face(flat)?, body.face(rim.dome)?);
        let mut loops = flat.loops();
        let (Some(around), None) = (loops.next(), loops.next()) else {
            return None;
        };
        // each pick lies between the two faces, so it has one use here
        if around.len() != rim.picks.len() {
            return None;
        }
        let (Surface::Plane(plane), Surface::Sphere(sphere)) = (flat.surface(), dome.surface())
        else {
            return None;
        };
        // the solid behind the face's natural normal, or before it; nothing but the outside beyond
        let side = |f: scx_brep::Face<'_>| {
            let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().id());
            match (front, back) {
                (RegionId::OUTSIDE, r) => Some((r, true)),
                (r, RegionId::OUTSIDE) => Some((r, false)),
                _ => None,
            }
        };
        let (region, behind) = side(flat)?;
        if side(dome)? != (region, sphere.sense() == Sense::Forward) {
            return None;
        }
        let region = body.region(region).filter(|r| r.is_solid())?;
        let mut shells = region.shells();
        let (Some(shell), None) = (shells.next(), shells.next()) else {
            return None;
        };
        if shell.faces().take(3).count() != 2
            || shell.wires().len() != 0
            || shell.lone_vertices().len() != 0
        {
            return None;
        }
        let z = Vec3::from(plane.frame().z());
        let out = if behind { z } else { -z };
        let (centre, on) = (sphere.frame().origin(), plane.frame().origin());
        Some(Self {
            region: region.id(),
            flat: flat.id(),
            dome: dome.id(),
            centre,
            radius: sphere.radius().mm(),
            on,
            out,
            past: Expansion::height(on, out, centre),
        })
    }

    /// The radius of the largest ball in it.
    fn limit(&self) -> f64 {
        0.5 * (self.radius - self.past.mid())
    }

    /// `R - c - 2 r`, the height left to the centre of a ball of radius `r`: below 0 past the limit.
    /// The sum is exact and rounded once, so its bounds are narrow beside the height itself, and 0 is
    /// exactly 0, however far off the body stands; only the length of a stored normal that is not 1
    /// adds to them, in proportion to `c`.
    fn high(&self, r: f64) -> Ivl {
        let normal = vec3(self.out);
        let past = dot3(&difference3(self.centre, self.on), &normal);
        let sum = Expansion::of(self.radius).sub(&Expansion::of(2.0 * r));
        let sum = sum.sub(&past).enclosure();
        // `past` is `|n| c`, and `c = past - past (|n|^2 - 1) / (|n| (|n| + 1))`
        let long = dot3(&normal, &normal).sub(&Expansion::of(1.0));
        if long.sign() == 0 || past.sign() == 0 {
            return sum;
        }
        let one = Ivl::from(1.0);
        let length = dot3(&normal, &normal).enclosure().sqrt();
        sum + past.enclosure() * long.enclosure() / (length * (length + one))
    }

    /// The record of the flat that rounds of radius `r` leave, `high` at most the height left to their
    /// ball's centre; `None` where it is not proved to be under the resolution `zone`, in width and
    /// height.
    ///
    /// The volume is of the whole affected round, not of the flat: the body of the size asked holds
    /// the limit's ball, and is the union of the balls about a lens inside the disc of `a`, `high`
    /// thick. By Steiner's formula for that disc it is at most `4 pi r^3 / 3` and
    /// `pi a^2 h + 2 pi a (a + h) r + pi (pi a + h) r^2`; the limit's ball, of `r + h / 2`, is at
    /// least `4 pi r^3 / 3 + 2 pi r^2 h`. The difference is under `pi (a^2 h + 2 a (a + h) r +
    /// pi a r^2)`.
    fn rest(&self, r: f64, high: f64, zone: f64) -> Option<Removed> {
        let square = |x: Ivl| x * x;
        let (r, h) = (Ivl::from(r), Ivl::from(high));
        let over = Ivl::from(self.radius) + self.past;
        let a2 = over * h;
        // a lens over more than half its ball is wider than its disc
        if over.lo < high || high > zone || (Ivl::from(4.0) * a2).hi > square(Ivl::from(zone)).lo {
            return None;
        }
        let a = Ivl::from(a2.hi).sqrt();
        let pi = Ivl::outward_ulp(PI, PI);
        let bound = pi * (a2 * h + Ivl::from(2.0) * a * (a + h) * r + pi * a * square(r));
        Some(Removed {
            how: Removal::Collapsed,
            area: (pi * a2).hi,
            bound: bound.hi,
            owed: None,
        })
    }

    /// With the ball of the limit, which touches the dome's top and the flat under it. The sphere's
    /// seam and its poles go with it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn filled(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Lump, Filled), InsertError> {
        let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
        let faces = [self.flat, self.dome];
        for u in faces
            .iter()
            .filter_map(|f| body.face(*f))
            .flat_map(scx_brep::Face::uses)
        {
            budget.charge(1)?;
            stop.check()?;
            let e = u.edge();
            edges.insert(e.id());
            vertices.extend([e.start().id(), e.end().id()]);
        }
        let (radius, past) = (self.limit(), self.past.mid());
        let centre = self.centre - self.out * (past + radius);
        let lump = Lump {
            region: self.region,
            planes: vec![Under {
                n: self.out,
                d: self.out.dot(self.centre.to_vec()) - past,
            }],
            faces: faces.to_vec(),
            edges,
            vertices,
            accuracy: 0.0,
        };
        Ok((lump, Filled::Ball { centre, radius }))
    }
}

/// The rounds `asks` where their ball fills each solid across: the ball or the capsule in each
/// one's place. `None` for any other blend.
///
/// The faces come from the edges and vertices the ball stood at: a capsule's cylinder from the
/// edges along it, a ball from the corners it touches. Each asked edge has its round named
/// ([`MadeBlend::Filled`], row `PF9473`): the ball, a capsule's cylinder for an edge along it, its
/// half ball for one at that end.
///
/// # Errors
///
/// A spent budget or a stop, and the maker's or the draft's own cause, a defect.
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mut budget = cx.budget();
    let found = match caps(body, asks, &mut budget, cx.stop) {
        Ok(Some(found)) => Ok(Some(found)),
        Ok(None) => ahead(body, asks, &mut budget, cx.stop).map(|found| {
            found.map(|filled| Caps {
                filled,
                gone: Vec::new(),
            })
        }),
        Err(e) => Err(e),
    };
    cx.scratch.note_charged(budget.uncounted());
    let Some(Caps {
        filled: found,
        gone,
    }) = found?
    else {
        return Ok(None);
    };
    let mut draft = body.edit();
    let mut rounds = Vec::new();
    for (lump, fill) in &found {
        cx.stop.check()?;
        rounds.extend(put(body, &mut draft, lump, *fill, cx)?);
    }
    for (_, removed) in &gone {
        draft.note_removed(*removed);
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    let mut report = reported(&out, budget.used());
    report.warnings.extend(gone.iter().map(|(flat, r)| Warning {
        entity: Entity::Face(*flat),
        kind: WarningKind::FeatureRemoved { how: r.how },
    }));
    report.warnings.sort();
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        named(asks, &rounds),
        Vec::new(),
    )))
}

/// A made face for each asked edge, in ask order, from the face its round lies on in `rounds`. A
/// chain is one edge: no two edges of a convex part between planes run on smoothly.
pub(crate) fn named(asks: &[BlendAsk], rounds: &[(EdgeId, FaceId, MadeBlend)]) -> Vec<MadeFace> {
    let mut on: BTreeMap<EdgeId, (FaceId, &MadeBlend)> = BTreeMap::new();
    for (edge, face, blend) in rounds {
        on.entry(*edge).or_insert((*face, blend));
    }
    asks.iter()
        .enumerate()
        .flat_map(|(ask, a)| a.edges.iter().map(move |&edge| (ask, edge)))
        .enumerate()
        .filter_map(|(chain, (ask, edge))| {
            let &(face, blend) = on.get(&edge)?;
            Some(MadeFace {
                wedge: None,
                face,
                edge,
                chain,
                ask,
                blend: blend.clone(),
            })
        })
        .collect()
}

/// `lump` taken out of `draft` and the body of `fill` put in its place; each of its edges with the
/// face its round lies on.
fn put(
    body: &Brep,
    draft: &mut scx_brep::Draft,
    lump: &Lump,
    fill: Filled,
    cx: &mut Cx<'_>,
) -> Result<Vec<(EdgeId, FaceId, MadeBlend)>, InsertError> {
    let made = match fill {
        Filled::Ball { centre, radius } => {
            let z = lump.planes.first().map_or(Vec3::Z, |q| q.n);
            let frame = square_to(centre, z)?;
            sphere(&frame, Length::from_mm(radius), cx)
                .map_err(failed)?
                .body
        }
        Filled::Capsule {
            ends: [a, b],
            radius,
        } => {
            // the meridian: x out from the axis, y along it
            let along = b - a;
            let length = along.length();
            let side = square_to(a, along)?;
            let frame = Frame::new(a, side.x().cross(*side.z()), side.x().into())
                .ok_or(InsertError::BallFilled { cause: None })?;
            let at = |x: f64, y: f64| Point2::new(x, y);
            let segs = vec![
                Segment::arc(
                    at(0.0, 0.0),
                    at(0.0, -radius),
                    at(radius, 0.0),
                    Sense::Forward,
                ),
                Segment::line(at(radius, 0.0), at(radius, length)),
                Segment::arc(
                    at(0.0, length),
                    at(radius, length),
                    at(0.0, length + radius),
                    Sense::Forward,
                ),
                Segment::line(at(0.0, length + radius), at(0.0, -radius)),
            ];
            let region =
                Region::new(segs, Vec::new(), cx.doc.resolution()).map_err(|e| failed(e.into()))?;
            revolve(&region, &frame, Turn::Full, cx)
                .map_err(failed)?
                .body
        }
    };
    let full = |_| InsertError::Full;
    let shells: BTreeSet<_> = lump
        .faces
        .iter()
        .filter_map(|f| body.face(*f))
        .flat_map(|f| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id()))
        .collect();
    for &f in &lump.faces {
        draft.remove_face(f);
    }
    for &e in &lump.edges {
        draft.remove_edge(e);
    }
    for &v in &lump.vertices {
        draft.remove_vertex(v);
    }
    for s in shells {
        draft.remove_shell(s);
    }
    draft.remove_region(lump.region);
    let map = draft.append(&made).map_err(full)?;
    let mut rounds = Vec::new();
    for f in made.faces() {
        let Some(id) = map.face(f.id()) else { continue };
        for origin in origins(body, lump, fill, f.surface()) {
            draft.derive(id, origin)?;
        }
        let round = match f.surface() {
            Surface::Sphere(s) => ExactRound::Sphere(*s),
            Surface::Cylinder(c) => ExactRound::Cylinder(*c),
            _ => continue,
        };
        let blend = MadeBlend::Filled {
            round,
            size: scx_surface::blend::Size::Constant(Length::from_mm(fill.radius())),
        };
        let edges = lump
            .edges
            .iter()
            .filter(|e| lies_on(body, lump, **e, fill, f.surface()));
        rounds.extend(edges.map(|&e| (e, id, blend.clone())));
    }
    Ok(rounds)
}

/// Which of `ends`, a capsule's, the round of what the faces `beside` meet in ends at: the ball
/// stands at an end where it touches all their planes, so at both along a side and at one beside a
/// cap. Where it touches one of them at neither (a face the rounds take whole) the end that lies
/// less deep under them. Ends no further apart in depth than [`capsule`]'s sides are count alike.
fn held(
    body: &Brep,
    lump: &Lump,
    ends: [Point3; 2],
    beside: &dyn Fn(scx_brep::Face<'_>) -> bool,
) -> [bool; 2] {
    let mut over = [f64::INFINITY; 2];
    for (f, q) in lump.faces.iter().zip(&lump.planes) {
        if body.face(*f).is_some_and(beside) {
            for (o, c) in over.iter_mut().zip(ends) {
                *o = o.min(q.over(c));
            }
        }
    }
    let [a, b] = over;
    let slack = 4.0 * lump.accuracy;
    [a >= b - slack, b >= a - slack]
}

/// Which end of the capsule about `ends` the half ball `s` closes, as [`held`] says it.
fn own_end([a, b]: [Point3; 2], s: &scx_surface::Sphere) -> [bool; 2] {
    let c = s.frame().origin();
    let first = (a - c).length() < (b - c).length();
    [first, !first]
}

/// Whether the round of edge `e` is the face of `fill` on `surface`: a ball takes every edge; a
/// capsule's cylinder those it touches both faces of all along, and a half ball those it does so at
/// its own end alone ([`held`]). Where the rounds take a face whole and neither ball touches all the planes,
/// the two ends can count alike, and the cylinder is named although one plane is clear of it. Only
/// the name follows from it, no geometry.
fn lies_on(body: &Brep, lump: &Lump, e: EdgeId, fill: Filled, surface: &Surface) -> bool {
    let Filled::Capsule { ends, .. } = fill else {
        return true;
    };
    let at = held(body, lump, ends, &|f| f.uses().any(|u| u.edge().id() == e));
    match surface {
        Surface::Sphere(s) => at == own_end(ends, s),
        _ => at == [true; 2],
    }
}

/// The maker's cause `e`; a stop as itself.
fn failed(e: scx_make::MakeError) -> InsertError {
    match e {
        scx_make::MakeError::Stopped(_) => InsertError::Stopped,
        cause => InsertError::BallFilled {
            cause: Some(Box::new(cause)),
        },
    }
}

/// The frame about `at` whose z runs along `z`.
fn square_to(at: Point3, z: Vec3) -> Result<Frame, InsertError> {
    let x = if z.x.abs() < 0.9 * z.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    Frame::new(at, z, x).ok_or(InsertError::BallFilled { cause: None })
}

/// What the face on `surface` was made at: a cylinder along its edges ([`lies_on`]), a ball at the
/// corners it stands at, a capsule's at those of its own end ([`held`]).
fn origins(body: &Brep, lump: &Lump, fill: Filled, surface: &Surface) -> Vec<Origin> {
    let corners = |mine: &dyn Fn(VertexId) -> bool| {
        lump.vertices
            .iter()
            .filter(|v| mine(**v))
            .map(|v| Origin::Vertex(*v))
            .collect()
    };
    match (surface, fill) {
        (Surface::Sphere(s), Filled::Capsule { ends, .. }) => corners(&|v| {
            let meets = |f: scx_brep::Face<'_>| {
                f.uses()
                    .any(|u| [u.edge().start().id(), u.edge().end().id()].contains(&v))
            };
            held(body, lump, ends, &meets) == own_end(ends, s)
        }),
        (Surface::Cylinder(_), Filled::Capsule { .. }) => lump
            .edges
            .iter()
            .filter(|e| lies_on(body, lump, **e, fill, surface))
            .map(|e| Origin::Edge(*e))
            .collect(),
        // a cap has no corners: its rim made the ball
        (Surface::Sphere(_), Filled::Ball { .. }) if lump.planes.len() == 1 => lump
            .edges
            .iter()
            .filter(|&&e| body.edge_face_pair(e).is_some_and(|[a, b]| a != b))
            .map(|&e| Origin::Edge(e))
            .collect(),
        _ => corners(&|_| true),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The two poles split this rim. Its first arc alone must leave
    /// the entire budget available to the following routes.
    #[test]
    fn only_a_complete_hemisphere_rim_costs_work() {
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let mut cx = own.cx(&doc);
        let mm = Length::from_mm;
        let axis = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let ball = sphere(&axis, mm(10.), &mut cx).unwrap().body;
        let at = Frame::new(Point3::new(-20., -20., -20.), Vec3::Z, Vec3::X).unwrap();
        let base = scx_make::block(&at, [40., 40., 20.].map(mm), &mut cx)
            .unwrap()
            .body;
        let half = scx_boolean::boolean(&ball, &base, scx_boolean::BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let flat = half
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap();
        let mut ask = BlendAsk {
            edges: flat.uses().map(|u| u.edge().id()).collect(),
            size: Size::Radius(mm(5.)),
            section: Section::Circle,
        };
        let mut budget = Budget::new(0);
        let last = ask.edges.pop().unwrap();
        assert!(!ask.edges.is_empty());
        assert!(
            caps(&half, core::slice::from_ref(&ask), &mut budget, cx.stop)
                .unwrap()
                .is_none()
        );
        assert_eq!(budget.used(), 0);
        ask.edges.push(last);
        assert!(matches!(
            caps(&half, &[ask], &mut budget, cx.stop),
            Err(InsertError::Exhausted(_))
        ));
    }

    /// `n` half balls of 10 in a row, the first's rim in at least `pieces` edges; the rims.
    fn halves(n: usize, pieces: usize) -> (Brep, Vec<Vec<EdgeId>>) {
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let mut cx = own.cx(&doc);
        let mm = Length::from_mm;
        let mut one = |i: usize| {
            let x = 30.0 * f64::from(u32::try_from(i).unwrap());
            let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
            let ball = sphere(&at(x, 0.0, 0.0), mm(10.0), &mut cx).unwrap().body;
            let under = scx_make::block(
                &at(x - 20.0, -20.0, -20.0),
                [40., 40., 20.].map(mm),
                &mut cx,
            );
            let under = under.unwrap().body;
            let half =
                scx_boolean::boolean(&ball, &under, scx_boolean::BooleanOp::Subtract, &mut cx);
            half.unwrap().body
        };
        let mut draft = one(0).edit();
        for i in 1..n {
            draft.append(&one(i)).unwrap();
        }
        let (mut body, _) = draft.finish(&doc).unwrap();
        let rims = |b: &Brep| -> Vec<Vec<EdgeId>> {
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)))
                .map(|f| f.uses().map(|u| u.edge().id()).collect())
                .collect()
        };
        while rims(&body)[0].len() < pieces {
            let mut draft = body.edit();
            for &e in &rims(&body)[0] {
                let scx_brep::EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape()
                else {
                    panic!("a rim's edge is a curve");
                };
                draft.split_edge(e, interval.mid()).unwrap();
            }
            body = draft.finish(&doc).unwrap().0;
        }
        let rims = rims(&body);
        assert_eq!(rims.len(), n);
        (body, rims)
    }

    fn rounds(edges: &[EdgeId]) -> BlendAsk {
        BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(5.0)),
            section: Section::Circle,
        }
    }

    /// The work of [`caps`] on a grant of `grant`, with what came of it.
    fn work(b: &Brep, asks: &[BlendAsk], grant: u64) -> (u64, Result<Option<usize>, InsertError>) {
        let mut budget = Budget::new(grant);
        let made = caps(b, asks, &mut budget, &Stop::new());
        (budget.used(), made.map(|c| c.map(|c| c.filled.len())))
    }

    /// A rim in many edges: read only as far as it is picked, all but the first few picks charged where it
    /// is turned away too, and ended by a short grant or a stop.
    #[test]
    fn a_long_rim_is_charged_and_stops() {
        let (b, rims) = halves(1, 1024);
        let rim = &rims[0];
        let (n, free) = (rim.len(), FREE_PICKS);
        let whole = [rounds(rim)];
        let part = [rounds(&rim[1..])];
        assert!(matches!(work(&b, &part, 1 << 20), (w, Ok(None)) if w == (n - 1 - free) as u64));
        // a second pick of one edge is read as well
        let twice = [rounds(&rim[1..]), rounds(&rim[1..])];
        let read = (2 * (n - 1) - free) as u64;
        assert!(matches!(work(&b, &twice, 1 << 20), (w, Ok(None)) if w == read));
        let (all, made) = work(&b, &whole, 1 << 20);
        assert_eq!(made.unwrap(), Some(1));
        // the picks, then every use of the flat and of the dome
        let uses: usize = b.faces().map(|f| f.uses().count()).sum();
        assert_eq!(all, (n - free + n + uses) as u64);
        for asks in [&part, &whole] {
            assert!(matches!(
                work(&b, asks, 10).1,
                Err(InsertError::Exhausted(_))
            ));
        }
        for grant in [n as u64, (2 * n) as u64, all - 1] {
            let short = work(&b, &whole, grant).1;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        for asks in [&part, &whole] {
            let stopped = caps(&b, asks, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(InsertError::Stopped)));
        }
    }

    /// Many half balls, a pick for each: the work grows as their number, and what is not picked is not
    /// read.
    #[test]
    fn many_half_balls_cost_by_their_number() {
        let (b, rims) = halves(96, 1);
        let asks: Vec<BlendAsk> = rims.iter().map(|r| rounds(r)).collect();
        let (one, made) = work(&b, &asks[..1], 1 << 20);
        assert_eq!(made.unwrap(), Some(1));
        let (all, made) = work(&b, &asks, 1 << 20);
        assert_eq!(made.unwrap(), Some(96));
        let picks: usize = rims.iter().map(Vec::len).sum();
        assert_eq!(all, 96 * one + (picks - FREE_PICKS) as u64);
        assert!(matches!(
            work(&b, &asks, all / 2).1,
            Err(InsertError::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        let stopped = caps(&b, &asks, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }

    /// A bar's planes in mm: `z` within 10, `y` within `10 + k x`, `x` up to 100010, and a slanted
    /// cap that the ball of 10 about the origin does not reach.
    fn bar(k: f64) -> Vec<Under> {
        let u = |x: f64, y: f64, z: f64, d: f64| {
            let n = Vec3::new(x, y, z);
            let l = n.length();
            Under {
                n: n * (1.0 / l),
                d: d / l,
            }
        };
        vec![
            u(0.0, 0.0, 1.0, 10.0),
            u(0.0, 0.0, -1.0, 10.0),
            u(-k, 1.0, 0.0, 10.0),
            u(-k, -1.0, 0.0, 10.0),
            u(1.0, 0.0, 0.0, 100_010.0),
            u(-0.8, 0.6, 0.0, 80_010.0),
        ]
    }

    /// Sides that widen by 4e-10 a length meet, moved in, at the origin alone, where three planes'
    /// determinant is 8e-10: with that corner dropped the far end is all there is, and the capsule
    /// of 8e-5 there would stand for 100 m. The bound over all of `E` sees the rest.
    #[test]
    fn a_corner_that_cannot_be_told_is_not_left_out() {
        let tol = 1e-5;
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        let mut read = |k: f64, r: f64| {
            let planes = bar(k);
            let fill = filled(&planes, r, tol, &mut budget, &stop).unwrap()?;
            let whole = holds_all(&planes, r, fill, (tol, 400_100.0), &mut budget, &stop).unwrap();
            let long = match fill {
                Filled::Ball { .. } => 0.0,
                Filled::Capsule { ends: [a, b], .. } => (b - a).length(),
            };
            Some((whole, long))
        };
        // a size over the limit by less than the tolerance has no centre at all, and is made at the
        // limit's radius, where there are 100 m of them
        let over = 10.000_004_5;
        for (k, r) in [(4e-10, 10.0), (3e-11, over)] {
            let (whole, long) = read(k, r).unwrap();
            assert!(!whole && long < 1.0, "{k} {r}: {whole} {long}");
        }
        for (k, r) in [(1e-12, 10.0), (1e-15, 10.0), (1e-12, over), (1e-15, over)] {
            let got = read(k, r);
            assert!(
                got.is_none_or(|(whole, long)| !whole || long > 99_999.0),
                "{k} {r}: {got:?}"
            );
        }
        // with straight sides the segment is all of it, and with sides that widen by less than the
        // tolerance over the whole bar
        for (k, r) in [(0.0, 10.0), (0.0, 10.000_001), (3e-11, 10.0)] {
            let (whole, long) = read(k, r).unwrap();
            assert!(whole && long > 99_999.0, "{k} {r}: {whole} {long}");
        }
    }

    /// The same bar as a body, 200 m long, read as [`ahead`] reads it: its corners alone propose the
    /// little at the far end, and it is declined. (`blend_with` refuses this bar sooner, at its
    /// narrow end, row `PF3962`.)
    #[test]
    fn a_bar_a_hair_wider_at_one_end_is_not_its_end() {
        let k = 4e-10;
        let on = |side: f64| {
            let x = (0.6 * side * 10.0 - 80_010.0) / (0.8 - 0.6 * side * k);
            Point2::new(x, side * (10.0 + k * x))
        };
        let far = |side: f64| Point2::new(100_010.0, side * (10.0 + k * 100_010.0));
        let at = [on(-1.0), far(-1.0), far(1.0), on(1.0)];
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let settings = scx_brep::op::Settings::new();
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let frame = Frame::new(Point3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let bar = scx_make::extrude(
            &region,
            &frame,
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
            &mut cx,
        )
        .unwrap()
        .body;
        let asks = [BlendAsk {
            edges: bar.edges().map(scx_brep::Edge::id).collect(),
            size: Size::Radius(Length::from_mm(10.0)),
            section: Section::Circle,
        }];
        let mut budget = Budget::new(1_000_000);
        let found = lumps(&bar, &asks, &mut budget, &stop).unwrap().unwrap();
        let (lump, r) = &found[0];
        assert!(may_fill(&bar, lump, *r, lump.accuracy));
        let little = filled(&lump.planes, *r, lump.accuracy, &mut budget, &stop).unwrap();
        assert!(
            matches!(little, Some(Filled::Capsule { ends: [a, b], .. }) if (b - a).length() < 1.0),
            "{little:?}"
        );
        assert!(ahead(&bar, &asks, &mut budget, &stop).unwrap().is_none());
    }
}
