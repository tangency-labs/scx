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
//! Differs from the pin: decided from the geometry up front, where the pin tries it after its own
//! refusal; a body of several solids is taken solid by solid; a net that is exactly a plane is one.
//!
//! Volumes: the ball `4 pi r^3 / 3`; the capsule over a segment `l` long, `pi r^2 l` more.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide, Origin, RegionId, VertexId};
use scx_make::{Turn, revolve, sphere};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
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

/// One solid of the body, convex between planes.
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
    let found = ahead(body, asks, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let Some(found) = found? else {
        return Ok(None);
    };
    let mut draft = body.edit();
    let mut rounds = Vec::new();
    for (lump, fill) in &found {
        rounds.extend(put(body, &mut draft, lump, *fill, cx)?);
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    let report = reported(&out, budget.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        named(asks, &rounds),
        Vec::new(),
    )))
}

/// A made face for each asked edge, in ask order, from the face its round lies on in `rounds`. A
/// chain is one edge: no two edges of a convex part between planes run on smoothly.
pub(crate) fn named(asks: &[BlendAsk], rounds: &[(EdgeId, FaceId, MadeBlend)]) -> Vec<MadeFace> {
    asks.iter()
        .enumerate()
        .flat_map(|(ask, a)| a.edges.iter().map(move |&edge| (ask, edge)))
        .enumerate()
        .filter_map(|(chain, (ask, edge))| {
            let (_, face, blend) = rounds.iter().find(|r| r.0 == edge)?;
            Some(MadeFace {
                face: *face,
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
        _ => corners(&|_| true),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
