// Written for solidcorex. Apache-2.0.
//! A rim round with holes through it (the pin's #23106, which takes the round off with its
//! deletion of features): the round lies between a side `A` (a shaft's wall) and a plane `T`,
//! and hole walls cut it. `A` and `T` close to the sharp rim, as a ring's neighbours do, and
//! each hole wall runs on to the one of them it comes out through, where its mouth closes.
//!
//! **The gap's cycles** ([`read`]). `A` and `T` each have one: the whole rail of the round
//! ([`rail_of`]), or the rail *bitten* by a hole whose mouth lies across it, partly on the
//! face already. Every other cycle is a hole *pierced* through the round between the rails.
//! Two holes that overlap are one cycle with a wall of each, along the edges the walls meet in.
//!
//! **The mouths** ([`lay`]). A pierced hole's wall carries its seam on to the first of `A` and
//! `T` it meets; its mouth there is the closed section of the two surfaces through that point,
//! which must go once round the wall. A bitten mouth keeps the edges it has and takes the
//! section's arc across the gap, between the junctions, which lie on it and stay. Where two
//! walls share a mouth, the edge they meet in runs on to the face, and each wall's section ends
//! at the corners found there: a pierced pair has two, a pair that bites the top one, the mouth
//! edges it keeps running on along their own curves to it.
//!
//! **The side's seam** ([`seam_crossings`]). `A` is slit along its seam, which now runs up to
//! the sharp rim. A mouth on it is cut where the seam meets it, and the side's loop goes round
//! it: one part of the mouth on the way up, the other on the way down. A mouth the seam misses
//! is a loop of its own, as every mouth on `T` is.
//!
//! **What is proved.** The mouths on `A` lie between the old rail's plane and `T`, by the
//! control points of their traced curves; a bitten one's new arc meets that plane at its
//! junctions alone. The arcs of a mouth of two walls meet at its corners alone, by the exact
//! meetings of each with the other's wall. The walls' new parts lie in the hulls of their old
//! and new mouths, shown apart by a plane between each two. `T`'s loops are read as a region
//! once built. What is not shown leaves the gap refused as before.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Foot};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_surface::{Contact as Crossing, CurveSurfaceHit, Surface, intersect_curve, recognize};

use super::{
    Bound, Carry, Held, Ins, NewEdge, NewLoop, OpenArc, Plan, Reach, Run, bound_use, box_corners,
    closed_near, cut_at, enclose, extend, face_curves, grown_reach, growth, nth, open_arc,
    out_reversed, own_seam, placed, rail_of, rail_sense, runs_of, shared_ok, span_of, spoke_growth,
    within,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{NewCurve, Work, absent};

/// What a heal about an axis leaves alone: every point nearer the axis than `radius`, and what
/// is outside the [`Hull`] of all it fills and clears, where that is known. For a rim round the
/// radius is its tube circle's ([`Core::of`]); for flats on a taper see [`super::frustum`].
#[derive(Clone, Debug)]
pub(super) struct Core {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    hull: Option<Hull>,
}

/// The hull of two discs square to a [`Core`]'s axis (centre and radius) and of `points`.
#[derive(Clone, Debug)]
pub(super) struct Hull {
    pub(super) rims: [(Point3, f64); 2],
    pub(super) points: Vec<Point3>,
}

impl Core {
    /// The heal stays outside this cylinder, even where a single
    /// box around the whole rim takes in the shaft's centre.
    pub(super) fn cylinder(axis: &Frame, radius: f64) -> Self {
        Self {
            origin: axis.origin(),
            axis: axis.z().as_vec(),
            radius,
            hull: None,
        }
    }

    /// The whole carrier of a parallel bore can fit inside the core
    /// even when the corners of its bounding box do not.
    fn bore(&self, surface: &Surface, tol: f64) -> bool {
        let Surface::Cylinder(c) = surface else {
            return false;
        };
        let z = c.frame().z().as_vec();
        (z == self.axis || z == -self.axis) && self.inside(c.frame().origin(), c.radius().mm(), tol)
    }

    /// Whether a disc of `radius` about `p`, square to the axis, is shown to lie in the core by
    /// more than `tol`, whatever the numbers of `p` and the axis round to.
    fn inside(&self, p: Point3, radius: f64, tol: f64) -> bool {
        let far = Ivl::from(lines_apart(p, self.origin, self.axis).hi) + Ivl::from(radius);
        far.hi < (Ivl::from(self.radius) - Ivl::from(tol)).lo
    }

    pub(super) fn about(axis: &Frame, radius: f64, hull: Hull) -> Self {
        Self {
            origin: axis.origin(),
            axis: axis.z().as_vec(),
            radius,
            hull: Some(hull),
        }
    }

    /// The core of the deleted `faces`, all one torus rounding a shaft's rim from outside.
    fn of(body: &Brep, faces: &[FaceId]) -> Result<Option<Self>, LocalError> {
        let first = surface(body, *nth(faces, 0)?);
        let Some(Surface::Torus(t)) = first else {
            return Ok(None);
        };
        for &f in faces {
            if surface(body, f) != first || out_reversed(body, f)? {
                return Ok(None);
            }
        }
        Ok(Some(Self {
            origin: t.frame().origin(),
            axis: t.frame().z().as_vec(),
            radius: t.major().mm(),
            hull: None,
        }))
    }

    /// Whether a face on `surface` is clear of the heal by more than `tol`: its box, of world
    /// corners `corners`, lies in the core, or it is on a plane that misses the hull.
    pub(super) fn clears(&self, surface: &Surface, corners: &[Point3], tol: f64) -> bool {
        self.holds(corners, tol) || self.bore(surface, tol) || self.beside(surface, tol)
    }

    /// Whether `surface` is a plane with the whole hull strictly on one side of it: a disc
    /// reaches its radius times the sine between the two normals to either side of its centre.
    fn beside(&self, surface: &Surface, tol: f64) -> bool {
        let (Surface::Plane(p), Some(hull)) = (surface, &self.hull) else {
            return false;
        };
        let n = p.frame().z().as_vec();
        let lean = n.cross(self.axis).length();
        let height = |q: Point3| (q - p.frame().origin()).dot(n);
        let side = |s: f64| {
            hull.rims
                .iter()
                .all(|(c, r)| s * height(*c) - r * lean > tol)
                && hull.points.iter().all(|q| s * height(*q) > tol)
        };
        side(1.0) || side(-1.0)
    }

    /// Whether the box whose world corners are `corners` lies in the core by more than `tol`
    /// (the core is convex, so its corners say it).
    fn holds(&self, corners: &[Point3], tol: f64) -> bool {
        corners.iter().all(|p| self.inside(*p, 0.0, tol))
    }
}

/// How far apart the lines through `a` and `b` along `z` are, enclosed: the differences of the
/// points and the products are, and the length of `z`, a unit vector to rounding only.
pub(super) fn lines_apart(a: Point3, b: Point3, z: Vec3) -> Ivl {
    let [a, b] = [a, b].map(|p| p.to_vec().map(Ivl::from));
    let z = z.map(Ivl::from);
    (a - b).cross(z).norm() / z.norm()
}

/// A hole across the gap, from one cycle.
struct Mouth {
    /// The run of the face it bites, where it bites one, and the edges of the mouth there is
    /// already, at that run's end and at its start.
    bite: Option<(Run, [EdgeId; 2])>,
    /// The hole's walls' runs, in the cycle's order.
    walls: Vec<Run>,
    /// The walls' own seams inside their runs (each carry's run is the wall's index).
    inner: Vec<Carry>,
    /// The edge between each wall and the next, carried on to the new mouth. A pierced hole of
    /// one wall has its seam here: the run starts and ends at it.
    corners: Vec<Carry>,
}

/// How the round's rail on the side or the top lies.
enum Rail {
    /// Whole: the bound from the one vertex another edge ends at, and the rest.
    Whole(Bound, Vec<Bound>),
    Bitten(Mouth),
}

impl Rail {
    /// The rail's bounds, the first one first.
    fn bounds(&self) -> Vec<Bound> {
        match self {
            Self::Whole(b, rest) => core::iter::once(b).chain(rest).copied().collect(),
            Self::Bitten(m) => m
                .bite
                .iter()
                .flat_map(|(r, _)| &r.bounds)
                .copied()
                .collect(),
        }
    }

    fn mouth(&self) -> Option<&Mouth> {
        match self {
            Self::Whole(..) => None,
            Self::Bitten(m) => Some(m),
        }
    }
}

/// The gap of a rim round with holes through it.
struct Gap {
    side: Rail,
    top: Rail,
    pierced: Vec<Mouth>,
    /// Where a mouth may come out on the side: its numbers.
    shaft: Option<Shaft>,
}

/// A shaft whose rim is rounded.
#[derive(Clone, Copy)]
struct Shaft {
    /// Out of the material across the top, along the axis.
    up: Vec3,
    /// A point of the old rail on the side, and one of the top.
    low: Point3,
    high: Point3,
}

/// A vertex of the closure: one of the body's, or a new one by its index in
/// [`Places::fresh`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Node {
    Old(VertexId),
    New(usize),
}

/// New vertices' points, and the old ones' new points.
#[derive(Default)]
struct Places {
    fresh: Vec<Point3>,
    moved: BTreeMap<VertexId, Point3>,
}

impl Places {
    fn at(&self, body: &Brep, n: Node) -> Result<Point3, LocalError> {
        match n {
            Node::Old(v) => match self.moved.get(&v) {
                Some(p) => Ok(*p),
                None => place(body, v),
            },
            Node::New(i) => Ok(*nth(&self.fresh, i)?),
        }
    }

    fn add(&mut self, p: Point3) -> Node {
        self.fresh.push(p);
        Node::New(self.fresh.len() - 1)
    }
}

/// One wall's part of a new mouth: `curve` runs as the wall's uses run (read the way out).
struct Arc1 {
    wall: usize,
    curve: Curve,
    /// Where it is cut, its ends among them, in order: the parameter, the vertex, and the
    /// bound of the wall's run that stands from there on.
    stops: Vec<(f64, Node, usize)>,
}

impl Arc1 {
    /// Cuts the arc at `t`, at the new vertex `n`.
    fn cut(&mut self, t: f64, n: Node) {
        let at = self.stops.partition_point(|s| s.0 < t);
        let after = at.checked_sub(1).and_then(|i| self.stops.get(i));
        let after = after.map_or(0, |s| s.2);
        self.stops.insert(at, (t, n, after));
    }

    fn pieces(&self) -> impl Iterator<Item = Piece<'_>> {
        self.stops.windows(2).filter_map(|w| match w {
            [a, b] => Some(Piece {
                wall: self.wall,
                after: a.2,
                curve: &self.curve,
                t: [a.0, b.0],
                ends: [a.1, b.1],
            }),
            _ => None,
        })
    }

    /// Its span's hull.
    fn hull(&self) -> Result<Vec<Point3>, LocalError> {
        match (self.stops.first(), self.stops.last()) {
            (Some(a), Some(b)) => hull(&self.curve, a.0, b.0),
            _ => Err(LocalDefect::Boundary.into()),
        }
    }
}

/// A new edge of a mouth.
#[derive(Clone, Copy)]
struct Piece<'a> {
    wall: usize,
    after: usize,
    curve: &'a Curve,
    t: [f64; 2],
    ends: [Node; 2],
}

/// A mouth laid on the face `on` it comes out through: the walls' arcs in order, all the way
/// round where it is pierced, and from junction to junction where it bites `on`.
struct Laid<'m> {
    mouth: &'m Mouth,
    on: FaceId,
    arcs: Vec<Arc1>,
}

impl Laid<'_> {
    fn hull(&self) -> Result<Vec<Point3>, LocalError> {
        let mut out = Vec::new();
        for a in &self.arcs {
            out.extend(a.hull()?);
        }
        Ok(out)
    }
}

/// A place where the side's seam crosses a mouth: the seam's parameter, the mouth (an index
/// into the laid ones) and the vertex there.
#[derive(Clone, Copy)]
struct Crossed {
    t: f64,
    mouth: usize,
    node: Node,
}

fn surface(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

fn place(body: &Brep, v: VertexId) -> Result<Point3, LocalError> {
    Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
}

/// The edges at `v` on no deleted face.
fn off_gap(body: &Brep, gone: &BTreeSet<FaceId>, v: VertexId) -> Result<Vec<EdgeId>, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    Ok(vx
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .map(scx_brep::Edge::id)
        .collect())
}

/// The foot of `p` on `c`.
fn foot(work: &mut Work<'_, '_>, c: &Curve, p: Point3) -> Result<Foot, LocalError> {
    let inv = work.feet.invert(c, p, None, work.budget, work.stop)?;
    Ok(*inv.foot())
}

/// Points whose hull holds `c` over `[a, b]`.
fn hull(c: &Curve, a: f64, b: f64) -> Result<Vec<Point3>, LocalError> {
    if let Curve::Nurbs(n) = c {
        let d = n.domain();
        let near = NEAR * d.length();
        let mut part = NurbsCurve::clone(n);
        if b < d.max() - near {
            part = part.split(b).map_err(|_| LocalDefect::NoBox)?.0;
        }
        if a > d.min() + near {
            part = part.split(a).map_err(|_| LocalDefect::NoBox)?.1;
        }
        return Ok(part.points().iter().map(|p| Point3::from(*p)).collect());
    }
    let step = (b - a) / HULL_PARTS;
    let mut out = Vec::new();
    let mut t = a;
    while t < b - 0.5 * step {
        out.extend(box_corners(&enclose(c, t, t + step)?));
        t += step;
    }
    Ok(out)
}

/// The parts a conic is boxed in for its hull.
const HULL_PARTS: f64 = 32.0;

/// How near a knot or an end of its domain, over the domain's length, a closed curve is cut
/// there (rounding).
const NEAR: f64 = 1e-12;

/// The hull of the gap edge a bound names.
fn bound_hull(body: &Brep, b: &Bound) -> Result<Vec<Point3>, LocalError> {
    let e = bound_use(body, b)?.edge;
    match body.edge(e).ok_or_else(|| absent(e.into()))?.shape() {
        EdgeShape::Curve { curve, interval } => hull(curve, interval.min(), interval.max()),
        EdgeShape::Collapsed => Err(LocalDefect::Boundary.into()),
    }
}

/// How far `points` reach along `d` from `from`.
fn reach_along(points: &[Point3], from: Point3, d: Vec3) -> [f64; 2] {
    points
        .iter()
        .map(|p| (*p - from).dot(d))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], x| {
            [l.min(x), h.max(x)]
        })
}

/// Whether a plane stands between the hulls of `a` and `b`, more than `tol` from each other:
/// square to the line through their middles.
fn parted(a: &[Point3], b: &[Point3], tol: f64) -> bool {
    let mid = |p: &[Point3]| Extent3d::hull(p.iter().copied()).map(|b| b.mid());
    let (Some(ma), Some(mb)) = (mid(a), mid(b)) else {
        return false;
    };
    (mb - ma).normalized().is_some_and(|d| {
        reach_along(b, ma, d.as_vec())[0] - reach_along(a, ma, d.as_vec())[1] > tol
    })
}

/// The closure of a rim round with a hole through it; `None` for any other gap, or one it
/// does not prove. `rails` are the two cycles' [`rail_of`] where there are two.
pub(super) fn ring(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    rails: &[Option<(Bound, Vec<Bound>)>; 2],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    // NURBS hole walls proved cylinders are read as those (PF2072); kept only where the
    // route builds, and then written on them.
    let walls = cylinder_walls(work, &gone, cycles)?;
    for (f, s) in &walls {
        work.wide.insert(*f, s.clone());
    }
    let healed = match read(work, &gone, cycles, rails, plan) {
        Ok(Some(gap)) => heal(work, faces, &gone, &gap, reach, plan).map(|p| p.map(|p| (p, gap))),
        other => other.map(|_| None),
    };
    if !matches!(healed, Ok(Some(_))) {
        for f in walls.keys() {
            work.wide.remove(f);
        }
    }
    let Some((patch, gap)) = healed? else {
        return Ok(None);
    };
    for (f, s) in walls {
        work.wide.remove(&f);
        plan.exact.insert(f, s);
    }
    let mut reach = Reach::whole(patch);
    if gap.shaft.is_some() {
        reach.core = Core::of(work.body, faces)?;
    }
    Ok(Some(reach))
}

/// The NURBS faces round the gap's `cycles` (not deleted, each with its material outside its
/// natural normal, as a hole's wall) that `scx_surface::recognize` proves a cylinder within
/// the zone over their uv boxes: the walls [`read`] takes as cylinders. The pin reads a
/// NURBS wall by its general sections; here it is the exact surface it stands for, so the
/// mouths are laid on it (PF2072).
fn cylinder_walls(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    cycles: &[Vec<Bound>],
) -> Result<BTreeMap<FaceId, Surface>, LocalError> {
    let body = work.body;
    let mut out = BTreeMap::new();
    let Some(zone) = Accuracy::new(work.res.zone()) else {
        return Ok(out);
    };
    let faces: BTreeSet<FaceId> = cycles.iter().flatten().map(|b| b.face).collect();
    for f in faces {
        if gone.contains(&f) {
            continue;
        }
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        if !matches!(face.surface(), Surface::Nurbs(_)) || !out_reversed(body, f)? {
            continue;
        }
        let Some(over) = face.uv_box() else { continue };
        let found = recognize(face.surface(), &over, zone, work.budget, work.stop)
            .map_err(LocalDefect::Surface)?
            .filter(|r| r.side_holds(over, || face.uv_enclosure()));
        if let Some(found) = found
            && let s @ Surface::Cylinder(_) = found.surface
        {
            out.insert(f, s);
        }
    }
    Ok(out)
}

/// The last bound of each run of the cycle `c`.
fn run_ends(c: &[Bound]) -> impl Iterator<Item = &Bound> {
    c.iter()
        .zip(c.iter().cycle().skip(1))
        .filter(|(x, y)| x.face != y.face)
        .map(|(x, _)| x)
}

/// The gap's cycles told apart (module docs). The cheap tests come first: most gaps that get
/// here are none of these.
fn read(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    cycles: &[Vec<Bound>],
    rails: &[Option<(Bound, Vec<Bound>)>; 2],
    plan: &Plan,
) -> Result<Option<Gap>, LocalError> {
    let body = work.body;
    let rails = if let [_, _] = cycles {
        rails.to_vec()
    } else {
        let mut all = Vec::with_capacity(cycles.len());
        for c in cycles {
            all.push(rail_of(body, gone, c)?);
        }
        all
    };
    // The top is the only plane round the gap.
    let mut top = None;
    for (i, c) in cycles.iter().enumerate() {
        let one = c.first().filter(|f| c.iter().all(|b| b.face == f.face));
        for b in run_ends(c).chain(one) {
            if !matches!(surface(body, b.face), Some(Surface::Plane(_))) {
                continue;
            }
            if top.is_some() {
                return Ok(None);
            }
            top = Some((i, b.face));
        }
    }
    let Some((at_top, top)) = top else {
        return Ok(None);
    };
    let whole = |i: usize| rails.get(i).and_then(Option::as_ref);
    // A bitten top and a whole rail: the side is the rail's face. Otherwise it is the shaft
    // whose rim the round was.
    let mut found = None;
    if let [_, _] = cycles
        && whole(at_top).is_none()
        && let Some((b, _)) = whole(1 - at_top)
    {
        found = Some((1 - at_top, b.face, Shaft::of(work, b, top)?));
    } else {
        for (i, b) in cycles
            .iter()
            .enumerate()
            .flat_map(|(i, c)| c.iter().map(move |b| (i, b)))
        {
            if found.as_ref().is_some_and(|f| (f.0, f.1) == (i, b.face)) {
                continue;
            }
            if let Some(s) = Shaft::of(work, b, top)?
                && found.replace((i, b.face, Some(s))).is_some()
            {
                return Ok(None);
            }
        }
    }
    let Some((at_side, side, shaft)) = found.filter(|f| f.0 != at_top) else {
        return Ok(None);
    };
    let mut gap = Gap {
        side: Rail::Whole(*nth(nth(cycles, at_side)?, 0)?, Vec::new()),
        top: Rail::Whole(*nth(nth(cycles, at_top)?, 0)?, Vec::new()),
        pierced: Vec::new(),
        shaft,
    };
    for (i, (c, rail)) in cycles.iter().zip(&rails).enumerate() {
        let on = if i == at_side { side } else { top };
        let lies = match rail {
            Some((b, rest)) if i == at_side || i == at_top => {
                // Nothing but the side's seam ends at a whole rail.
                let off = off_gap(body, gone, b.from)?;
                let free = match off[..] {
                    [] => true,
                    [s] => i == at_side && shared_ok(body, plan, s, b.from)?,
                    _ => false,
                };
                free.then(|| Rail::Whole(*b, rest.clone()))
            }
            None if i == at_top => bitten(work, gone, c, on, Some(side), plan)?.map(Rail::Bitten),
            None if i == at_side => bitten(work, gone, c, on, None, plan)?.map(Rail::Bitten),
            _ => {
                let Some(m) = pierced(work, gone, c, [side, top], plan)? else {
                    return Ok(None);
                };
                gap.pierced.push(m);
                continue;
            }
        };
        let Some(lies) = lies else {
            return Ok(None);
        };
        if i == at_side {
            gap.side = lies;
        } else {
            gap.top = lies;
        }
    }
    Ok(Some(gap))
}

impl Shaft {
    /// The shaft whose wall the bound `b` is on, where that is a circle about its axis, and
    /// the plane `top` is square to the axis and faces away from it: a rim rounded from
    /// outside.
    fn of(work: &Work<'_, '_>, b: &Bound, top: FaceId) -> Result<Option<Self>, LocalError> {
        let body = work.body;
        let (Some(Surface::Cylinder(side)), Some(Surface::Plane(plane))) =
            (surface(body, b.face), surface(body, top))
        else {
            return Ok(None);
        };
        let e = bound_use(body, b)?.edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: Curve::Circle(rail),
            ..
        } = edge.shape()
        else {
            return Ok(None);
        };
        let (n, z) = (plane.frame().z().as_vec(), side.frame().z().as_vec());
        let r = side.radius().mm();
        let off = rail.frame().origin() - side.frame().origin();
        let square = |d: Vec3| d.cross(z).length() * r <= work.tol;
        if !square(n)
            || !square(rail.frame().z().as_vec())
            || (off - z * off.dot(z)).length() > work.tol
            || (rail.radius().mm() - r).abs() > work.tol
            || out_reversed(body, b.face)?
        {
            return Ok(None);
        }
        let (low, high) = (rail.frame().origin(), plane.frame().origin());
        let up = if out_reversed(body, top)? { -n } else { n };
        Ok(((high - low).dot(up) > work.tol).then_some(Self { up, low, high }))
    }

    /// Whether the hull of a mouth on the side lies below the top, and above the old rail or
    /// (`from_rail`) from it on.
    fn holds(&self, mouth: &[Point3], from_rail: bool, tol: f64) -> bool {
        let up = self.up;
        let [lo, hi] = reach_along(mouth, self.low, up);
        let room = if from_rail { -tol } else { tol };
        lo > room && hi < (self.high - self.low).dot(up) - tol
    }
}

/// Whether `f` is the wall of a round hole.
fn hole_wall(work: &Work<'_, '_>, f: FaceId) -> Result<bool, LocalError> {
    Ok(
        matches!(work.surface_of(f).ok(), Some(Surface::Cylinder(_)))
            && out_reversed(work.body, f)?,
    )
}

/// The hole that bites the face `on` (a plane, or the side): the cycle runs along `on` and
/// then across the round on the hole's wall, or on a plane on the walls of two holes that
/// overlap, from junction to junction on edges of the face and the wall, which do not move.
/// `other` is the rail's face, for a mouth across the sharp rim to be refused before any list
/// is made.
fn bitten(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
    on: FaceId,
    other: Option<FaceId>,
    plan: &Plan,
) -> Result<Option<Mouth>, LocalError> {
    let body = work.body;
    // The last bounds of the runs, from that of the face on: one wall, or two that overlap.
    let mut ends: Vec<&Bound> = run_ends(c).take(4).collect();
    if let Some(i) = ends.iter().position(|b| b.face == on) {
        ends.rotate_left(i);
    }
    let (run, first, last) = match ends[..] {
        [run, wall] => (run, wall, wall),
        [run, first, last] if other.is_some() && first.face != last.face => (run, first, last),
        _ => return Ok(None),
    };
    if run.face != on
        || [first, last]
            .iter()
            .any(|w| w.face == on || other == Some(w.face))
    {
        return Ok(None);
    }
    let two = first.face != last.face;
    let ok = |f: FaceId| {
        work.surface_of(f)
            .is_ok_and(|s| s.is_analytic() && !matches!(s, Surface::Sphere(_) | Surface::Torus(_)))
    };
    if !ok(first.face)
        || other.is_some_and(|f| !ok(f))
        || ((other.is_none() || two) && !hole_wall(work, first.face)?)
        || (two && !hole_wall(work, last.face)?)
    {
        return Ok(None);
    }
    // The junctions: each on one edge of the face and the wall, which does not move. On the
    // side the wall's own seam may end there too.
    let mouth_at = |v: VertexId, wall: FaceId| -> Result<Option<EdgeId>, LocalError> {
        let mut found = None;
        for e in off_gap(body, gone, v)? {
            let f = work.fins(e)?;
            if f == [on, wall] || f == [wall, on] {
                if found.replace(e).is_some() {
                    return Ok(None);
                }
            } else if other.is_some() || f != [wall; 2] {
                return Ok(None);
            }
        }
        Ok(found)
    };
    let Some(at_end) = mouth_at(run.to, first.face)? else {
        return Ok(None);
    };
    if other.is_some_and(|rail| mouth_crosses(body, at_end, rail, on, work.tol)) {
        return Ok(None);
    }
    let Some(at_start) = mouth_at(last.to, last.face)? else {
        return Ok(None);
    };
    if two && other.is_some_and(|rail| mouth_crosses(body, at_start, rail, on, work.tol)) {
        return Ok(None);
    }
    let Some(mut runs) = runs_of(c) else {
        return Ok(None);
    };
    let at = runs.iter().position(|r| r.face == on);
    runs.rotate_left(at.ok_or(LocalDefect::Boundary)?);
    let (mut bite, mut walls) = (None, Vec::new());
    for r in runs {
        if r.face == on {
            bite = Some((r, [at_end, at_start]));
        } else {
            walls.push(r);
        }
    }
    // Inside the runs: the wall's own seams.
    if let Some((r, _)) = &bite {
        for b in r.bounds.iter().take(r.bounds.len() - 1) {
            if !off_gap(body, gone, b.to)?.is_empty() {
                return Ok(None);
            }
        }
    }
    let Some(inner) = inner_seams(work, gone, &walls)? else {
        return Ok(None);
    };
    let Some(corners) = wall_corners(work, gone, walls.windows(2), plan)? else {
        return Ok(None);
    };
    Ok(Some(Mouth {
        bite,
        walls,
        inner,
        corners,
    }))
}

/// The edge each pair of walls that follow each other meet in, at the first one's end; `None`
/// where that is not all that ends there.
fn wall_corners<'r>(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    pairs: impl Iterator<Item = &'r [Run]>,
    plan: &Plan,
) -> Result<Option<Vec<Carry>>, LocalError> {
    let mut out = Vec::new();
    for (i, w) in pairs.enumerate() {
        let [a, b] = w else {
            return Err(LocalDefect::Boundary.into());
        };
        match off_gap(work.body, gone, a.junction)?[..] {
            [e] if [[a.face, b.face], [b.face, a.face]].contains(&work.fins(e)?)
                && shared_ok(work.body, plan, e, a.junction)? =>
            {
                out.push(own_seam(work.body, i, a.bounds.len() - 1, a.junction, e)?);
            }
            _ => return Ok(None),
        }
    }
    Ok(Some(out))
}

/// The walls' own seams inside their runs; `None` where anything else ends there.
fn inner_seams(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    walls: &[Run],
) -> Result<Option<Vec<Carry>>, LocalError> {
    let mut inner = Vec::new();
    for (i, r) in walls.iter().enumerate() {
        for (j, b) in r.bounds.iter().enumerate().take(r.bounds.len() - 1) {
            match off_gap(work.body, gone, b.to)?[..] {
                [] => {}
                [s] if work.fins(s)? == [r.face, r.face] => {
                    inner.push(own_seam(work.body, i, j, b.to, s)?);
                }
                _ => return Ok(None),
            }
        }
    }
    Ok(Some(inner))
}

/// The hole through the round between its rails: the whole cycle on one hole wall, a
/// cylinder, from its seam round to it, or on those of two holes that overlap.
fn pierced(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
    rails: [FaceId; 2],
    plan: &Plan,
) -> Result<Option<Mouth>, LocalError> {
    let body = work.body;
    let face = nth(c, 0)?.face;
    if c.iter().any(|b| b.face != face) {
        return two_pierced(work, gone, c, rails, plan);
    }
    if rails.contains(&face) || !hole_wall(work, face)? {
        return Ok(None);
    }
    let mut seam = None;
    for (i, b) in c.iter().enumerate() {
        match off_gap(body, gone, b.from)?[..] {
            [] => {}
            [s] if seam.is_none()
                && work.fins(s)? == [face; 2]
                && shared_ok(body, plan, s, b.from)? =>
            {
                seam = Some((i, s));
            }
            _ => return Ok(None),
        }
    }
    let Some((at, s)) = seam else {
        return Ok(None);
    };
    let mut bounds = c.to_vec();
    bounds.rotate_left(at);
    let first = *nth(&bounds, 0)?;
    Ok(Some(Mouth {
        bite: None,
        corners: vec![own_seam(body, 0, bounds.len() - 1, first.from, s)?],
        walls: vec![Run {
            face,
            bounds,
            junction: first.from,
        }],
        inner: Vec::new(),
    }))
}

/// [`pierced`], of two holes that overlap: a run on each wall, between the two edges the walls
/// meet in.
fn two_pierced(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
    rails: [FaceId; 2],
    plan: &Plan,
) -> Result<Option<Mouth>, LocalError> {
    let ends: Vec<FaceId> = run_ends(c).take(3).map(|b| b.face).collect();
    let [a, b] = ends[..] else {
        return Ok(None);
    };
    if a == b || rails.contains(&a) || rails.contains(&b) {
        return Ok(None);
    }
    if !hole_wall(work, a)? || !hole_wall(work, b)? {
        return Ok(None);
    }
    let Some(walls) = runs_of(c) else {
        return Ok(None);
    };
    let [x, y] = &walls[..] else {
        return Ok(None);
    };
    let round = [x.clone(), y.clone(), x.clone()];
    let Some(corners) = wall_corners(work, gone, round.windows(2), plan)? else {
        return Ok(None);
    };
    let Some(inner) = inner_seams(work, gone, &walls)? else {
        return Ok(None);
    };
    Ok(Some(Mouth {
        bite: None,
        walls,
        inner,
        corners,
    }))
}

/// Whether the mouth, a circle, crosses the circle the cylinder `rail` and the plane `top` meet
/// in, by more than `tol`: decided on the two circles before any section is made. `false` where
/// the two are not such circles, which the healed plane's loops decide.
fn mouth_crosses(body: &Brep, mouth: EdgeId, rail: FaceId, top: FaceId, tol: f64) -> bool {
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let (Some(Surface::Cylinder(side)), Some(Surface::Plane(plane)), Some(edge)) =
        (surface(rail), surface(top), body.edge(mouth))
    else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(hole),
        ..
    } = edge.shape()
    else {
        return false;
    };
    let (n, z) = (plane.frame().z().as_vec(), side.frame().z().as_vec());
    let (big, small) = (side.radius().mm(), hole.radius().mm());
    if n.cross(z).length() * big > tol {
        return false;
    }
    let off = hole.frame().origin() - side.frame().origin();
    let d = (off - z * off.dot(z)).length();
    d < big + small - tol && d > (big - small).abs() + tol
}

/// Closes the gap read: the ring where the side meets the top, then the mouths. Everything is
/// found before any of it is written to the plan; returns the box of what it adds.
fn heal(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    gone: &BTreeSet<FaceId>,
    gap: &Gap,
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let (side, top) = (gap.side.bounds(), gap.top.bounds());
    let (rail, crown) = (*nth(&side, 0)?, *nth(&top, 0)?);
    let sides = |f: FaceId| -> Result<[scx_brep::ShellId; 2], LocalError> {
        Ok(body.face(f).ok_or_else(|| absent(f.into()))?.record().sides)
    };
    let (f0, f1) = (sides(rail.face)?, sides(crown.face)?);
    if f0 != f1 && f0 != [f1[1], f1[0]] {
        return Ok(None);
    }
    let seam = match &gap.side {
        Rail::Whole(..) => match off_gap(body, gone, rail.from)?.first() {
            Some(&s) => Some(own_seam(body, 0, 0, rail.from, s)?),
            None => None,
        },
        Rail::Bitten(_) => {
            let Some(s) = line_seam(work, rail.face)? else {
                return Ok(None);
            };
            Some(own_seam(body, 0, 0, rail.from, s)?)
        }
    };
    let corners = work.work_box(&BTreeSet::new())?;

    // The ring where the side meets the top.
    let used = bound_use(body, &rail)?;
    let NewCurve::Pieces(pieces, _) = work.section(used.edge, rail.face, crown.face, &corners)?
    else {
        return Ok(None);
    };
    let p0 = place(body, rail.from)?;
    let Some(ring) = closed_near(&pieces, p0)?.filter(|pc| pc.contact != Contact::Tangent) else {
        return Ok(None);
    };
    let plane = work.surface_of(crown.face)?.clone();
    let p = match &seam {
        Some(c) => {
            let Some(p) = work.hit(&c.curve, &plane, p0, &corners)? else {
                return Ok(None);
            };
            p
        }
        None => ring.curve.point(ring.curve.invert(p0, None)?.foot().at),
    };
    if ring.curve.invert(p, None)?.foot().distance > work.tol {
        return Ok(None);
    }

    // The mouths, then where the side's seam crosses those on it.
    let mut places = Places::default();
    let bite = match gap.top.mouth() {
        Some(m) if m.corners.is_empty() => {
            let Some(b) = TopBite::of(work, m, &plane, &corners, &mut places)? else {
                return Ok(None);
            };
            Some(b)
        }
        _ => None,
    };
    let Some(mut laid) = lay(work, gap, [rail.face, crown.face], &corners, &mut places)? else {
        return Ok(None);
    };
    let mut crossed = Vec::new();
    let mut merged = None;
    if laid.iter().any(|l| l.on == rail.face)
        && let Some(c) = &seam
    {
        if !matches!(c.curve, Curve::Line(_)) || work.fins(c.seam)? != [rail.face; 2] {
            return Ok(None);
        }
        let end = matches!(gap.side, Rail::Whole(..)).then_some(rail.from);
        let Some(x) = seam_crossings(work, rail.face, c, p, &mut laid, &mut places)? else {
            return Ok(None);
        };
        crossed = x;
        // The seam ends where it first comes to a mouth.
        if let (Some(v), Some(first)) = (end, crossed.first().copied()) {
            let q = places.at(body, first.node)?;
            places.moved.insert(v, q);
            match first.node {
                Node::Old(w) => merged = Some((v, w)),
                new @ Node::New(_) => {
                    for l in &mut laid {
                        l.arcs
                            .iter_mut()
                            .flat_map(|a| &mut a.stops)
                            .filter(|s| s.1 == new)
                            .for_each(|s| s.1 = Node::Old(v));
                    }
                    if let Some(x) = crossed.first_mut() {
                        x.node = Node::Old(v);
                    }
                }
            }
        }
    }
    let at_ring = if crossed.is_empty() && matches!(gap.side, Rail::Whole(..)) {
        places.moved.insert(rail.from, p);
        Node::Old(rail.from)
    } else if matches!(gap.side, Rail::Bitten(_)) && crossed.is_empty() {
        return Ok(None);
    } else {
        places.add(p)
    };
    if !stand_apart(work, gap, bite.as_ref(), &laid)? {
        return Ok(None);
    }

    // The spokes: the side's seam, and the walls' seams and corners.
    let mut pairs: Vec<(EdgeId, Curve)> = Vec::new();
    let whole_seam = seam.iter().filter(|_| gap.side.mouth().is_none());
    let carried = gap
        .top
        .mouth()
        .into_iter()
        .chain(laid.iter().map(|l| l.mouth));
    for c in whole_seam.chain(carried.flat_map(|m| m.inner.iter().chain(&m.corners))) {
        if pairs.iter().all(|(e, _)| *e != c.seam) {
            pairs.push((c.seam, c.curve.clone()));
        }
    }
    let prior = placed(plan);
    let Some(extended) = extend(work, &pairs, &places.moved, &prior)? else {
        return Ok(None);
    };
    if !laid.is_empty() {
        for (e, (_, i)) in &extended {
            let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
            let EdgeShape::Curve {
                curve,
                interval: was,
            } = edge.shape()
            else {
                return Ok(None);
            };
            let off = |a: f64, b: f64| curve.point(a).distance(curve.point(b)) > work.tol;
            if (i.min() > was.min() && off(i.min(), was.min()))
                || (i.max() < was.max() && off(i.max(), was.max()))
            {
                return Ok(None);
            }
        }
    }
    let sense = rail_sense(
        body,
        &used,
        ring.curve.invert(p0, None)?.foot().at,
        &ring.curve,
    )?;
    let t0 = ring.curve.invert(p, None)?.foot().at;
    let Some(whole) = ring
        .curve
        .domain()
        .period()
        .and_then(|per| Extent1d::new(t0, t0 + per))
    else {
        return Ok(None);
    };
    if !reach.is_empty() {
        grown_mouths(
            work,
            faces,
            gap,
            &laid,
            &ring.curve,
            whole,
            &extended,
            reach,
        )?;
    }

    // Into the plan.
    let held = work.held;
    let mut patch = held.curve(&ring.curve, whole.min(), whole.max())?;
    for (e, (c, i)) in extended {
        if let Some(grown) = spoke_growth(body, held, e, &c, i, None)? {
            patch = patch.union(grown);
        }
        plan.spokes.insert(e, (c, i));
    }
    let mut write = Writer {
        plan,
        patch,
        held,
        holder: rail.from,
        fresh: places.fresh.iter().map(|p| (*p, Vec::new())).collect(),
    };
    for (v, q) in &places.moved {
        if merged.is_none_or(|(a, _)| a != *v) {
            write.plan.points.insert(*v, *q);
        }
    }
    if let Some((a, b)) = merged {
        write.plan.merges.insert(a, b);
    }
    if let Rail::Whole(b, rest) = &gap.side
        && crossed.is_empty()
    {
        for x in rest {
            write.plan.merges.insert(x.from, b.from);
        }
    }
    let ring_edge = write.edge(&ring.curve, [whole.min(), whole.max()], [at_ring; 2])?;
    // The top's use of the ring runs against the side's, both read the way out.
    if let Rail::Whole(b, _) = &gap.top {
        write.replace(&top, b.pos, vec![(ring_edge, sense.reversed())]);
    } else {
        write.plan.loops.push(NewLoop {
            face: crown.face,
            first: crown.lp == 0,
            uses: vec![(Ins::New(ring_edge), sense.reversed())],
        });
    }
    if let Some(b) = &bite {
        b.write(body, &mut write)?;
    }
    let mut new = Vec::with_capacity(laid.len());
    for l in &laid {
        new.push(write.mouth(l)?);
    }
    // The side's loop: up its seam and one side of each mouth on it, round the ring, and back
    // down the other.
    let (mut up, mut down) = (Vec::new(), Vec::new());
    if let Some(c) = &seam {
        let line = Seam {
            curve: &c.curve,
            top: c.curve.invert(p, None)?.foot().at,
        };
        let mut at = crossed.iter().peekable();
        if let Some(m) = gap.side.mouth() {
            let Some(x) = at.next() else {
                return Err(LocalDefect::Boundary.into());
            };
            let e = nth(&new, x.mouth)?;
            let (from, to) = (nth(&m.walls, 0)?, m.walls.last());
            let start = Node::Old(nth(&from.bounds, 0)?.from);
            let end = Node::Old(to.ok_or(LocalDefect::Boundary)?.junction);
            up.extend(e.back(x.node, end)?);
            down.extend(e.back(start, x.node)?);
            write.seam(&line, *x, at.peek().copied(), at_ring, [&mut up, &mut down])?;
        }
        while let Some(x) = at.next() {
            let Some(y) = at.next() else {
                return Err(LocalDefect::Boundary.into());
            };
            let e = nth(&new, x.mouth)?;
            up.extend(e.back(y.node, x.node)?);
            let mut under = e.back(x.node, y.node)?;
            under.append(&mut down);
            down = under;
            write.seam(&line, *y, at.peek().copied(), at_ring, [&mut up, &mut down])?;
        }
    }
    let mut run = up;
    run.push((ring_edge, sense));
    run.extend(down);
    write.replace(&side, rail.pos, run);
    for (i, (l, e)) in laid.iter().zip(&new).enumerate() {
        if let Some((r, mouth)) = l.mouth.bite.as_ref().filter(|_| l.on == crown.face) {
            write.replace(&r.bounds, nth(&r.bounds, 0)?.pos, e.against());
            write.plan.open.extend(mouth);
        } else if crossed.iter().all(|x| x.mouth != i) {
            write.plan.loops.push(NewLoop {
                face: l.on,
                first: false,
                uses: e
                    .against()
                    .into_iter()
                    .map(|(i, s)| (Ins::New(i), s))
                    .collect(),
            });
        }
        write.plan.touched.insert(l.on);
    }
    // The top's loops, the ring and the holes' mouths among them, must stand apart.
    if bite.is_some() || laid.iter().any(|l| l.on == crown.face) {
        write.plan.apart.insert(crown.face, None);
    }
    Ok(Some(write.done()))
}

/// Each face's growth against the reach (`PT39`; the pin extends each of them by it,
/// `ext_surface_rebuild`): the side and the top grow from their rails to the ring, each wall
/// from its runs to its new mouth's arcs, and each face over the added parts of the seams and
/// corners it holds.
#[expect(clippy::too_many_arguments, reason = "the heal's own parts, read once")]
fn grown_mouths(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    gap: &Gap,
    laid: &[Laid<'_>],
    ring: &Curve,
    whole: Extent1d,
    extended: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    type Growth = (Vec<(Curve, Extent1d)>, Vec<(Curve, f64, f64)>);
    let body = work.body;
    let mut each: BTreeMap<FaceId, Growth> = BTreeMap::new();
    for rail in [gap.side.bounds(), gap.top.bounds()] {
        let face = nth(&rail, 0)?.face;
        let at = each.entry(face).or_default();
        if at.0.is_empty() {
            at.0 = face_curves(body, face)?;
        }
        at.1.push((ring.clone(), whole.min(), whole.max()));
    }
    for l in laid {
        for w in &l.mouth.walls {
            let at = each.entry(w.face).or_default();
            if at.0.is_empty() {
                at.0 = face_curves(body, w.face)?;
            }
        }
        for a in &l.arcs {
            let w = nth(&l.mouth.walls, a.wall)?;
            if let (Some(s), Some(t)) = (a.stops.first(), a.stops.last()) {
                let piece = (a.curve.clone(), s.0.min(t.0), s.0.max(t.0));
                each.entry(w.face).or_default().1.push(piece);
            }
        }
    }
    for (e, (c, i)) in extended {
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { interval: old, .. } = edge.shape() else {
            return Err(absent((*e).into()));
        };
        for (lo, hi, _) in growth(work, c, *i, *old)? {
            for f in work.fins(*e)? {
                if let Some(at) = each.get_mut(&f) {
                    at.1.push((c.clone(), lo, hi));
                }
            }
        }
    }
    let each: Vec<_> = each.into_iter().map(|(f, (o, p))| (f, o, p)).collect();
    grown_reach(work, faces, &each, reach)
}

/// The side's own seam, a line; `None` when it has none, or several on different lines.
fn line_seam(work: &Work<'_, '_>, side: FaceId) -> Result<Option<EdgeId>, LocalError> {
    let body = work.body;
    let face = body.face(side).ok_or_else(|| absent(side.into()))?;
    let mut found: Option<(EdgeId, &Curve)> = None;
    for u in face.uses() {
        let e = u.record().edge;
        if work.fins(e).ok() != Some([side; 2]) {
            continue;
        }
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            ..
        } = edge.shape()
        else {
            return Ok(None);
        };
        match found {
            Some((_, c)) if c != curve => return Ok(None),
            Some(_) => {}
            None => found = Some((e, curve)),
        }
    }
    Ok(found.map(|(e, _)| e))
}

/// The bitten top's mouth: its own edges run on along their curve across the gap, between the
/// two junctions.
struct TopBite<'a> {
    /// The wall's run, then the top's.
    runs: [Run; 2],
    /// The mouth's edges at the top's junction and at the wall's.
    mouth: [EdgeId; 2],
    /// The edge the new arc runs into, where it is read on in the curve's next turn, and the
    /// turns.
    into: Option<(EdgeId, f64)>,
    new: NewEdge,
    ivl: Extent1d,
    curve: &'a Curve,
}

impl<'a> TopBite<'a> {
    fn of(
        work: &mut Work<'a, '_>,
        m: &Mouth,
        plane: &Surface,
        corners: &[Point3; 8],
        places: &mut Places,
    ) -> Result<Option<Self>, LocalError> {
        let body = work.body;
        let (Some((top, mouth)), [wall]) = (&m.bite, &m.walls[..]) else {
            return Ok(None);
        };
        // A plane meets a cylinder or a cone in a closed curve only by crossing it.
        let Some(OpenArc {
            curve,
            ivl,
            flip,
            turns,
        }) = open_arc(
            body,
            (mouth[0], top.junction),
            (mouth[1], wall.junction),
            work.tol,
        )?
        else {
            return Ok(None);
        };
        let mut lifted: Vec<(Point3, &Carry)> = Vec::with_capacity(m.inner.len());
        for c in &m.inner {
            let Some(q) = work.hit(&c.curve, plane, place(body, c.vertex)?, corners)? else {
                return Ok(None);
            };
            if curve.invert(q, None)?.foot().distance > work.tol {
                return Ok(None);
            }
            lifted.push((q, c));
            places.moved.insert(c.vertex, q);
        }
        // The wall's run goes from the plane's junction to its own, the plane's back.
        let (ends, runs) = if flip {
            ([wall.junction, top.junction], [1, 0])
        } else {
            ([top.junction, wall.junction], [0, 1])
        };
        let Some(mut cuts) = cut_at(work, curve, ivl, &lifted, ends, runs)? else {
            return Ok(None);
        };
        // Past a seam the pieces are taken back by the turns `open_arc` went on, to where the
        // mouth's edge they run into starts: the parameters then run on and the heal joins
        // them.
        for cut in cuts.iter_mut().skip(1) {
            cut.ivl = Extent1d::new(cut.ivl.min() - turns, cut.ivl.max() - turns)
                .ok_or(LocalDefect::Boundary)?;
        }
        let into = if flip { mouth[0] } else { mouth[1] };
        Ok(Some(Self {
            runs: [wall.clone(), top.clone()],
            mouth: *mouth,
            into: (m.inner.is_empty() && turns != 0.0 && mouth[0] != mouth[1])
                .then_some((into, turns)),
            new: NewEdge {
                curve: curve.clone(),
                cuts,
                runs,
            },
            ivl,
            curve,
        }))
    }

    /// Puts it into the plan. The mouth is one closed meeting again: its own edges join on to
    /// the new ones. Where no seam broke the arc and it went on into the curve's next turn, the
    /// edge it runs into is read there too, so that they run on.
    fn write(&self, body: &Brep, w: &mut Writer<'_>) -> Result<(), LocalError> {
        for r in &self.runs {
            w.take_out(&r.bounds);
        }
        w.plan.open.extend(self.mouth);
        if let Some((into, turns)) = self.into
            && !w.plan.spokes.contains_key(&into)
        {
            let edge = body.edge(into).ok_or_else(|| absent(into.into()))?;
            if let EdgeShape::Curve { interval, .. } = edge.shape() {
                let on = Extent1d::new(interval.min() + turns, interval.max() + turns)
                    .ok_or(LocalDefect::Boundary)?;
                w.plan.spokes.insert(into, (self.curve.clone(), on));
            }
        }
        w.patch = w.patch.union(self.new.write(w.held, &self.runs, w.plan)?);
        Ok(())
    }
}

/// The mouths that come out on the side, or whole on the top, each laid there; `None` when
/// one is not shown to.
fn lay<'m>(
    work: &mut Work<'_, '_>,
    gap: &'m Gap,
    faces: [FaceId; 2],
    corners: &[Point3; 8],
    places: &mut Places,
) -> Result<Option<Vec<Laid<'m>>>, LocalError> {
    let mut out = Vec::new();
    let pair = gap.top.mouth().filter(|m| !m.corners.is_empty());
    if gap.side.mouth().is_none() && gap.pierced.is_empty() && pair.is_none() {
        return Ok(Some(out));
    }
    let Some(shaft) = gap.shaft else {
        return Ok(None);
    };
    if let Some(m) = gap.side.mouth() {
        match bite_side(work, m, faces[0], &shaft, corners, places)? {
            Some(l) => out.push(l),
            None => return Ok(None),
        }
    }
    if let Some(m) = pair {
        match bite_top(work, m, faces[1], corners, places)? {
            Some(l) => out.push(l),
            None => return Ok(None),
        }
    }
    for m in &gap.pierced {
        match pierce(work, m, faces, corners, places)? {
            Some(l) => out.push(l),
            None => return Ok(None),
        }
    }
    Ok(Some(out))
}

/// The way an edge leaves the body at its end `v`.
fn way_out(body: &Brep, e: EdgeId, v: VertexId) -> Result<Vec3, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(LocalDefect::Boundary.into());
    };
    let at = |t: f64| curve.jet::<1>(t, Approach::Above).d[0];
    Ok(if edge.geometry().ends[1] == v {
        at(interval.max())
    } else {
        -at(interval.min())
    })
}

/// A hole through the round: its corners run on to the first of the side and the top they
/// meet, the same for all, and its mouth closes there.
fn pierce<'m>(
    work: &mut Work<'_, '_>,
    m: &'m Mouth,
    faces: [FaceId; 2],
    corners: &[Point3; 8],
    places: &mut Places,
) -> Result<Option<Laid<'m>>, LocalError> {
    let body = work.body;
    let mut on = None;
    for c in &m.corners {
        let from = place(body, c.vertex)?;
        let out = way_out(body, c.seam, c.vertex)?;
        let mut best: Option<(f64, FaceId, Point3)> = None;
        for f in faces {
            let s = work.surface_of(f)?.clone();
            let Some(q) = work.hit(&c.curve, &s, from, corners)? else {
                continue;
            };
            let d = q.distance(from);
            if (q - from).dot(out) <= 0.0 || best.is_some_and(|b| b.0 + work.tol < d) {
                continue;
            }
            if best.is_some_and(|b| d + work.tol >= b.0) {
                return Ok(None);
            }
            best = Some((d, f, q));
        }
        let Some((_, f, q)) = best else {
            return Ok(None);
        };
        if on.is_some_and(|o| o != f) {
            return Ok(None);
        }
        on = Some(f);
        places.moved.insert(c.vertex, q);
    }
    let Some(on) = on else {
        return Ok(None);
    };
    // Each wall from its own corner, the one its run starts at, to the next one's.
    let mut arcs = Vec::with_capacity(m.walls.len());
    for (i, wall) in m.walls.iter().enumerate() {
        let start = nth(&wall.bounds, 0)?.from;
        let (Some(c), Some(Surface::Cylinder(s))) = (
            m.corners.iter().find(|c| c.vertex == start),
            work.surface_of(wall.face).ok().cloned(),
        ) else {
            return Ok(None);
        };
        let [from, to] = [Node::Old(start), Node::Old(wall.junction)];
        let [p, q] = [places.at(body, from)?, places.at(body, to)?];
        let Some(curve) = mouth_curve(work, m, i, on, p)? else {
            return Ok(None);
        };
        // The wall's uses run anticlockwise about the way out of the hole.
        let axis = s.frame().z().as_vec();
        let (origin, out) = (s.frame().origin(), way_out(body, c.seam, c.vertex)?);
        let lean = out.normalized().map_or(0.0, |d| d.dot(axis));
        if lean.abs() < LEAN {
            return Ok(None);
        }
        let axis = if lean < 0.0 { -axis } else { axis };
        let curve = match once_round(&curve, p, origin, axis)? {
            Some(true) => curve,
            Some(false) => curve.reversed(),
            None => return Ok(None),
        };
        let Some([a, mut b]) = turn_from(&curve, p)? else {
            return Ok(None);
        };
        if to != from {
            let end = foot(work, &curve, q)?;
            b = within(&curve, a, end.at);
            if end.distance > work.tol || b <= a {
                return Ok(None);
            }
        }
        let mut arc = Arc1 {
            wall: i,
            curve,
            stops: vec![(a, from, 0), (b, to, 0)],
        };
        if !cut_at_seams(work, m, on, &mut arc, corners, places)? {
            return Ok(None);
        }
        arcs.push(arc);
    }
    let laid = Laid { mouth: m, on, arcs };
    Ok(only_corners(work, &laid, places)?.then_some(laid))
}

/// The least cosine between a hole's axis and the edge at its corner, for that to say which
/// way the hole goes out.
const LEAN: f64 = 0.5;

/// Cuts a wall's new arc on the face `on` at the wall's own seams inside its run, carried on
/// to it. `false` where one does not come to it in its place.
fn cut_at_seams(
    work: &mut Work<'_, '_>,
    m: &Mouth,
    on: FaceId,
    arc: &mut Arc1,
    corners: &[Point3; 8],
    places: &mut Places,
) -> Result<bool, LocalError> {
    let s = work.surface_of(on)?.clone();
    for c in m.inner.iter().filter(|c| c.run == arc.wall) {
        let from = place(work.body, c.vertex)?;
        let Some(q) = work.hit(&c.curve, &s, from, corners)? else {
            return Ok(false);
        };
        let foot = foot(work, &arc.curve, q)?;
        let last = arc.stops.len() - 1;
        let (a, b) = (nth(&arc.stops, 0)?.0, nth(&arc.stops, last)?.0);
        let before = nth(&arc.stops, last - 1)?.0;
        let t = within(&arc.curve, a, foot.at);
        if foot.distance > work.tol || t <= before || t >= b {
            return Ok(false);
        }
        arc.stops
            .insert(last, (t, Node::Old(c.vertex), c.after + 1));
        places.moved.insert(c.vertex, q);
    }
    Ok(true)
}

/// Whether the walls of a mouth of two holes meet on its face at its corners alone: each
/// wall's arc meets the other wall nowhere else.
fn only_corners(
    work: &mut Work<'_, '_>,
    laid: &Laid<'_>,
    places: &Places,
) -> Result<bool, LocalError> {
    let [x, y] = &laid.arcs[..] else {
        return Ok(laid.arcs.len() == 1);
    };
    let mut at = Vec::with_capacity(laid.mouth.corners.len());
    for c in &laid.mouth.corners {
        at.push(places.at(work.body, Node::Old(c.vertex))?);
    }
    for (arc, other) in [(x, y), (y, x)] {
        let wall = work
            .surface_of(nth(&laid.mouth.walls, other.wall)?.face)?
            .clone();
        let around = Extent3d::hull(arc.hull()?).ok_or(LocalDefect::NoBox)?;
        let Ok(corners) = <[Point3; 8]>::try_from(box_corners(&around)) else {
            return Err(LocalDefect::NoBox.into());
        };
        let over = work.extent(&wall, &corners)?;
        let (Some(a), Some(b)) = (arc.stops.first(), arc.stops.last()) else {
            return Err(LocalDefect::Boundary.into());
        };
        let span = Extent1d::new(a.0, b.0).ok_or(LocalDefect::Boundary)?;
        work.calls += 1;
        let hits = intersect_curve(
            &arc.curve,
            &span,
            &wall,
            &over,
            work.res,
            work.budget,
            work.stop,
        )?;
        let here = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Point { point, contact, .. } => {
                *contact == Crossing::Crossing && at.iter().any(|p| p.distance(*point) <= work.tol)
            }
            // A piece on the other wall whose two ends lie within the tolerance of one corner
            // is that corner: the arc ends there on the other wall. Two holes overlapping on
            // the side's seam meet at a corner solved on the seam, and the wall's arc then
            // reaches it at its own turn's start, where the piece is a few roundings long
            // (PF1528).
            CurveSurfaceHit::Overlap { t } => {
                let [p, q] = [arc.curve.point(t.min()), arc.curve.point(t.max())];
                at.iter()
                    .any(|c| c.distance(p) <= work.tol && c.distance(q) <= work.tol)
            }
        };
        if !hits.iter().all(here) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The mouth of two holes that overlap, across the top's old rail: the edges it has run on
/// along their curves to the corner, where the edge the walls meet in comes to the top.
fn bite_top<'m>(
    work: &mut Work<'_, '_>,
    m: &'m Mouth,
    top: FaceId,
    corners: &[Point3; 8],
    places: &mut Places,
) -> Result<Option<Laid<'m>>, LocalError> {
    let body = work.body;
    let (Some((run, mouth)), [_, last], [c]) = (&m.bite, &m.walls[..], &m.corners[..]) else {
        return Ok(None);
    };
    let plane = work.surface_of(top)?.clone();
    let Some(q) = work.hit(&c.curve, &plane, place(body, c.vertex)?, corners)? else {
        return Ok(None);
    };
    places.moved.insert(c.vertex, q);
    let corner = Node::Old(c.vertex);
    let mut arcs = Vec::with_capacity(2);
    for (wall, v) in [run.junction, last.junction].into_iter().enumerate() {
        let edge = *nth(mouth, wall)?;
        let edge = body.edge(edge).ok_or_else(|| absent(edge.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        // The walls run from the top's junction to the corner and on to the last one. The
        // edge at the first one ends there along that way, and the one at the last starts.
        let Some(per) = curve.domain().period() else {
            return Ok(None);
        };
        let stops = match edge.geometry().ends {
            [a, b] if a == b => return Ok(None),
            [a, _] if a == v => false,
            [_, b] if b == v => true,
            _ => return Ok(None),
        };
        let (curve, was) = if stops == (wall == 0) {
            (curve.clone(), *interval)
        } else {
            let back = curve.reversed();
            let Some(was) = span_of(
                work,
                &back,
                curve.point(interval.max()),
                curve.point(interval.min()),
            )?
            else {
                return Ok(None);
            };
            (back, was)
        };
        let foot = foot(work, &curve, q)?;
        if foot.distance > work.tol {
            return Ok(None);
        }
        let node = Node::Old(v);
        let stops = if wall == 0 {
            let t = within(&curve, was.max(), foot.at);
            if t <= was.max() || t >= was.min() + per {
                return Ok(None);
            }
            vec![(was.max(), node, 0), (t, corner, 0)]
        } else {
            let t = within(&curve, was.max(), foot.at) - per;
            if t <= was.max() - per || t >= was.min() {
                return Ok(None);
            }
            vec![(t, corner, 0), (was.min(), node, 0)]
        };
        let mut arc = Arc1 { wall, curve, stops };
        if !cut_at_seams(work, m, top, &mut arc, corners, places)? {
            return Ok(None);
        }
        arcs.push(arc);
    }
    let laid = Laid {
        mouth: m,
        on: top,
        arcs,
    };
    Ok(only_corners(work, &laid, places)?.then_some(laid))
}

/// The whole turn of a closed curve from its point `q` on.
fn turn_from(c: &Curve, q: Point3) -> Result<Option<[f64; 2]>, LocalError> {
    Ok(match c {
        Curve::Nurbs(n) => Some([n.domain().min(), n.domain().max()]),
        _ => match c.domain().period() {
            Some(per) => {
                let t = c.invert(q, None)?.foot().at;
                Some([t, t + per])
            }
            None => None,
        },
    })
}

/// Whether the closed curve `c`, on a cylinder about the axis through `origin`, goes once
/// round it: anticlockwise (`true`) or clockwise. A conic is a plane section, which does; a
/// spline is followed by its control points, each span's on one side of the axis (so that the
/// curve turns as they do).
fn once_round(
    c: &Curve,
    q: Point3,
    origin: Point3,
    axis: Vec3,
) -> Result<Option<bool>, LocalError> {
    let off = |p: Point3| {
        let d = p - origin;
        d - axis * d.dot(axis)
    };
    let Curve::Nurbs(n) = c else {
        let t = c.invert(q, None)?.foot().at;
        let d = c.jet::<1>(t, Approach::Above).d[0];
        return Ok(Some(axis.cross(off(q)).dot(d) > 0.0));
    };
    let spokes: Vec<Vec3> = n.points().iter().map(|p| off(Point3::from(*p))).collect();
    for w in spokes.windows(n.degree() + 1) {
        let mid = w.iter().fold(Vec3::new(0.0, 0.0, 0.0), |m, d| m + *d);
        if w.iter().any(|d| d.dot(mid) <= 0.0) {
            return Ok(None);
        }
    }
    let turned: f64 = spokes
        .iter()
        .zip(spokes.iter().skip(1))
        .map(|(a, b)| fmath::atan2(a.cross(*b).dot(axis), a.dot(*b)))
        .sum();
    let turns = turned / core::f64::consts::TAU;
    Ok(((turns.abs() - 1.0).abs() < 0.25).then_some(turns > 0.0))
}

/// A hole across the side's old rail: the closed curve its wall and the side meet in, from
/// one junction to the other above the rail.
fn bite_side<'m>(
    work: &mut Work<'_, '_>,
    m: &'m Mouth,
    side: FaceId,
    shaft: &Shaft,
    corners: &[Point3; 8],
    places: &mut Places,
) -> Result<Option<Laid<'m>>, LocalError> {
    let body = work.body;
    let [wall] = &m.walls[..] else {
        return Ok(None);
    };
    let ends = [nth(&wall.bounds, 0)?.from, wall.junction];
    let [p, q] = [place(body, ends[0])?, place(body, ends[1])?];
    let Some(there) = mouth_curve(work, m, 0, side, p)? else {
        return Ok(None);
    };
    let mut found = None;
    for curve in [there.reversed(), there] {
        let Some([a, _]) = turn_from(&curve, p)? else {
            return Ok(None);
        };
        let foot = foot(work, &curve, q)?;
        let b = within(&curve, a, foot.at);
        if foot.distance > work.tol || b <= a {
            return Ok(None);
        }
        if !shaft.holds(&hull(&curve, a, b)?, true, work.tol) {
            continue;
        }
        if found.replace((curve, a, b)).is_some() {
            return Ok(None);
        }
    }
    let Some((curve, a, b)) = found else {
        return Ok(None);
    };
    let mut arc = Arc1 {
        wall: 0,
        stops: vec![(a, Node::Old(ends[0]), 0), (b, Node::Old(ends[1]), 0)],
        curve,
    };
    if !cut_at_seams(work, m, side, &mut arc, corners, places)? {
        return Ok(None);
    }
    Ok(Some(Laid {
        mouth: m,
        on: side,
        arcs: vec![arc],
    }))
}

/// The closed curve through `at` that the mouth's wall number `i` and the face `on` meet in; a
/// traced one starts there.
fn mouth_curve(
    work: &mut Work<'_, '_>,
    m: &Mouth,
    i: usize,
    on: FaceId,
    at: Point3,
) -> Result<Option<Curve>, LocalError> {
    let body = work.body;
    let mut points = vec![at];
    for b in m.walls.iter().flat_map(|r| &r.bounds) {
        points.extend(bound_hull(body, b)?);
    }
    let r = nth(&m.walls, i)?;
    let around = Extent3d::hull(points).ok_or(LocalDefect::NoBox)?;
    let Ok(corners) = <[Point3; 8]>::try_from(box_corners(&around)) else {
        return Err(LocalDefect::NoBox.into());
    };
    let e = bound_use(body, nth(&r.bounds, 0)?)?.edge;
    let pieces = match work.section(e, on, r.face, &corners) {
        Ok(NewCurve::Pieces(p, _)) => p,
        Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(None),
        Err(e) => return Err(e),
    };
    if pieces.iter().any(|p| p.contact == Contact::Tangent) {
        return Ok(None);
    }
    if let Some(pc) = closed_near(&pieces, at)? {
        let near = pc.curve.invert(at, None)?.foot().distance <= work.tol;
        return Ok(near.then(|| pc.curve.clone()));
    }
    closed_from(work, &pieces, at)
}

/// The traced pieces joined end to end into the closed curve through `at`, run from there.
pub(super) fn closed_from(
    work: &mut Work<'_, '_>,
    pieces: &[IntersectionCurve],
    at: Point3,
) -> Result<Option<Curve>, LocalError> {
    Ok(closed_from_traced(work, pieces, at, false)?.map(|s| s.curve))
}

/// A closed curve [`closed_from`] joins, with the pieces' pcurves on the two surfaces their
/// section was traced on cut, turned and joined with it: a side's is `None` where a piece
/// had none, or two of them do not meet where their curves do (a seam's jump in uv).
pub(super) struct Closed {
    /// The closed curve.
    pub(super) curve: Curve,
    /// Its pcurve on each surface, over its own parameter.
    pub(super) pcurves: [Option<NurbsCurve<2>>; 2],
}

/// A traced piece and its pcurves, cut, turned and joined together.
struct Strand {
    curve: NurbsCurve<3>,
    pcurves: [Option<NurbsCurve<2>>; 2],
}

impl Strand {
    fn of(p: &IntersectionCurve, with: bool) -> Option<Self> {
        let Curve::Nurbs(n) = &p.curve else {
            return None;
        };
        let curve = NurbsCurve::clone(n);
        let domain = curve.domain();
        // A pcurve on the curve's own parameter only.
        let pcurves = p.pcurves.each_ref().map(|g| {
            g.as_ref()
                .filter(|g| with && g.curve.domain() == domain)
                .map(|g| g.curve.clone())
        });
        Some(Self { curve, pcurves })
    }

    fn ends(&self) -> Option<[Point3; 2]> {
        Some([
            Point3::from(*self.curve.points().first()?),
            Point3::from(*self.curve.points().last()?),
        ])
    }

    fn reversed(&self) -> Self {
        Self {
            curve: self.curve.reversed(),
            pcurves: self
                .pcurves
                .each_ref()
                .map(|p| p.as_ref().map(NurbsCurve::reversed)),
        }
    }

    fn split(&self, t: f64) -> Option<(Self, Self)> {
        let (h, t3) = self.curve.split(t).ok()?;
        let mut heads = [None, None];
        let mut tails = [None, None];
        for ((p, head), tail) in self.pcurves.iter().zip(&mut heads).zip(&mut tails) {
            if let Some((a, b)) = p.as_ref().and_then(|p| p.split(t).ok()) {
                *head = Some(a);
                *tail = Some(b);
            }
        }
        Some((
            Self {
                curve: h,
                pcurves: heads,
            },
            Self {
                curve: t3,
                pcurves: tails,
            },
        ))
    }

    /// This strand followed by `next`, their curves' ends within `gap`. A side's pcurves
    /// join where their own ends meet as closely, as a share of the pcurve's run against the
    /// curve's: else that side's is dropped.
    fn joined(&self, next: &Self, gap: f64) -> Option<Self> {
        let curve = self.curve.joined(&next.curve, gap).ok()?;
        // The control polygon's length: how far the curve runs, to the scale of its ends.
        let run = |c: &NurbsCurve<3>| -> f64 {
            c.points()
                .windows(2)
                .map(|w| match w {
                    [a, b] => Point3::from(*a).distance(Point3::from(*b)),
                    _ => 0.0,
                })
                .sum()
        };
        let run2 = |c: &NurbsCurve<2>| -> f64 {
            c.points()
                .windows(2)
                .map(|w| match w {
                    [[ax, ay], [bx, by]] => fmath::hypot(bx - ax, by - ay),
                    _ => 0.0,
                })
                .sum()
        };
        let mut pcurves = [None, None];
        for ((a, b), out) in self.pcurves.iter().zip(&next.pcurves).zip(&mut pcurves) {
            let (Some(a), Some(b)) = (a, b) else { continue };
            let scale = (run2(a) + run2(b)) / (run(&self.curve) + run(&next.curve));
            *out = a.joined(b, gap * scale).ok();
        }
        Some(Self { curve, pcurves })
    }
}

/// [`closed_from`], with the pcurves the pieces carry ([`Closed`]) where `with` is set (else
/// none).
pub(super) fn closed_from_traced(
    work: &mut Work<'_, '_>,
    pieces: &[IntersectionCurve],
    at: Point3,
    with: bool,
) -> Result<Option<Closed>, LocalError> {
    let gap = work.res.zone().mm();
    let mut left: Vec<Strand> = Vec::with_capacity(pieces.len());
    for p in pieces {
        let Some(s) = Strand::of(p, with) else {
            return Ok(None);
        };
        left.push(s);
    }
    let mut nearest: Option<(f64, usize, f64)> = None;
    for (i, p) in pieces.iter().enumerate() {
        let f = foot(work, &p.curve, at)?;
        if nearest.is_none_or(|(d, ..)| f.distance < d) {
            nearest = Some((f.distance, i, f.at));
        }
    }
    let Some((_, i, t)) = nearest.filter(|(d, ..)| *d <= work.tol) else {
        return Ok(None);
    };
    let first = left.swap_remove(i);
    let span = first.curve.domain();
    let near = NEAR * span.length();
    let t = first
        .curve
        .knots()
        .iter()
        .copied()
        .filter(|k| (k - t).abs() <= near)
        .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
        .unwrap_or(t);
    let (mut run, tail) = if t <= span.min() {
        (first, None)
    } else if t >= span.max() {
        (first.reversed(), None)
    } else {
        match first.split(t) {
            Some((head, tail)) => (tail, Some(head)),
            None => return Ok(None),
        }
    };
    let goal = tail
        .as_ref()
        .unwrap_or(&run)
        .ends()
        .ok_or(LocalDefect::Boundary)?[0];
    loop {
        let end = run.ends().ok_or(LocalDefect::Boundary)?[1];
        if end.distance(goal) <= gap {
            break;
        }
        let next = left.iter().enumerate().find_map(|(i, n)| {
            let [a, b] = n.ends()?;
            if a.distance(end) <= gap {
                Some((i, false))
            } else {
                (b.distance(end) <= gap).then_some((i, true))
            }
        });
        let Some((i, back)) = next else {
            return Ok(None);
        };
        let n = left.swap_remove(i);
        let n = if back { n.reversed() } else { n };
        match run.joined(&n, gap) {
            Some(j) => run = j,
            None => return Ok(None),
        }
    }
    if let Some(t) = tail {
        match run.joined(&t, gap) {
            Some(j) => run = j,
            None => return Ok(None),
        }
    }
    Ok(Some(Closed {
        curve: Curve::Nurbs(Arc::new(run.curve)),
        pcurves: run.pcurves,
    }))
}

/// Where the side's seam, carried on to `top`, crosses the mouths on the side, from below,
/// each mouth cut there. A pierced one is crossed twice, with no other between, or not at
/// all; a bitten one once, first of all, as the seam came to it from below already.
fn seam_crossings(
    work: &mut Work<'_, '_>,
    side: FaceId,
    seam: &Carry,
    top: Point3,
    laid: &mut [Laid<'_>],
    places: &mut Places,
) -> Result<Option<Vec<Crossed>>, LocalError> {
    let body = work.body;
    let from = seam
        .curve
        .invert(place(body, seam.vertex)?, None)?
        .foot()
        .at;
    let to = seam.curve.invert(top, None)?.foot().at;
    let Some(span) = Extent1d::new(from.min(to), from.max(to)) else {
        return Ok(None);
    };
    let mut all: Vec<Crossed> = Vec::new();
    for (i, l) in laid.iter_mut().enumerate().filter(|(_, l)| l.on == side) {
        let mut mine: Vec<Crossed> = Vec::new();
        for k in 0..l.arcs.len() {
            let arc = nth(&l.arcs, k)?;
            let wall = nth(&l.mouth.walls, arc.wall)?.face;
            let (wall, around) = (
                work.surface_of(wall)?.clone(),
                Extent3d::hull(arc.hull()?).ok_or(LocalDefect::NoBox)?,
            );
            let Ok(corners) = <[Point3; 8]>::try_from(box_corners(&around)) else {
                return Err(LocalDefect::NoBox.into());
            };
            let over = work.extent(&wall, &corners)?;
            work.calls += 1;
            let hits = intersect_curve(
                &seam.curve,
                &span,
                &wall,
                &over,
                work.res,
                work.budget,
                work.stop,
            )?;
            for h in hits {
                let CurveSurfaceHit::Point {
                    t, point, contact, ..
                } = h
                else {
                    return Ok(None);
                };
                let arc = nth(&l.arcs, k)?;
                let foot = foot(work, &arc.curve, point)?;
                let (Some(a), Some(b)) = (arc.stops.first(), arc.stops.last()) else {
                    return Err(LocalDefect::Boundary.into());
                };
                // A hit within the tolerance of the arc's end is at that end: where the end is
                // the curve's turn start (a corner solved on the side's seam, PF1528), the
                // foot can fall a rounding before it and be taken round a whole turn.
                let at_end = |s: &(f64, Node, usize)| -> Result<bool, LocalError> {
                    Ok(places.at(body, s.1)?.distance(point) <= work.tol)
                };
                let on = if at_end(a)? {
                    a.0
                } else if at_end(b)? {
                    b.0
                } else {
                    within(&arc.curve, a.0, foot.at)
                };
                if foot.distance > work.tol || on < a.0 || on > b.0 {
                    continue;
                }
                if contact != Crossing::Crossing {
                    return Ok(None);
                }
                let mut node = None;
                for s in l.arcs.iter().flat_map(|a| &a.stops) {
                    if places.at(body, s.1)?.distance(point) <= work.tol {
                        node = Some(s.1);
                    }
                }
                let node = if let Some(n) = node {
                    n
                } else {
                    let n = places.add(point);
                    l.arcs.get_mut(k).ok_or(LocalDefect::Boundary)?.cut(on, n);
                    n
                };
                if mine.iter().all(|x| x.node != node) {
                    mine.push(Crossed { t, mouth: i, node });
                }
            }
        }
        let bites = l.mouth.bite.is_some();
        if mine.len() != usize::from(bites) && (bites || mine.len() != 2) {
            return Ok(None);
        }
        all.extend(mine);
    }
    all.sort_by(|a, b| (a.t - from).abs().total_cmp(&(b.t - from).abs()));
    let mut rest = all.as_slice();
    let bites = |x: &Crossed| laid.get(x.mouth).is_some_and(|l| l.mouth.bite.is_some());
    if let [x, after @ ..] = rest
        && bites(x)
    {
        rest = after;
    }
    let paired = rest
        .chunks(2)
        .all(|c| matches!(c, [a, b] if a.mouth == b.mouth));
    Ok(paired.then_some(all))
}

/// Whether the mouths on the side lie between the old rail and the top, and each two holes'
/// walls, between their old mouths and the new, are apart.
fn stand_apart(
    work: &Work<'_, '_>,
    gap: &Gap,
    bite: Option<&TopBite<'_>>,
    laid: &[Laid<'_>],
) -> Result<bool, LocalError> {
    let (Some(shaft), [_, ..]) = (&gap.shaft, laid) else {
        return Ok(laid.is_empty());
    };
    let side = nth(&gap.side.bounds(), 0)?.face;
    let mut zones = Vec::with_capacity(laid.len() + 1);
    if let (Some(b), Some(m)) = (bite, gap.top.mouth()) {
        zones.push((m, hull(b.curve, b.ivl.min(), b.ivl.max())?));
    }
    for l in laid {
        let h = l.hull()?;
        if l.mouth.bite.is_none() && l.on == side && !shaft.holds(&h, false, work.tol) {
            return Ok(false);
        }
        zones.push((l.mouth, h));
    }
    for (m, h) in &mut zones {
        for b in m.walls.iter().flat_map(|r| &r.bounds) {
            h.extend(bound_hull(work.body, b)?);
        }
    }
    Ok(zones.iter().enumerate().all(|(i, (_, a))| {
        zones
            .iter()
            .skip(i + 1)
            .all(|(_, b)| parted(a, b, work.tol))
    }))
}

/// The side's seam above its old end.
struct Seam<'a> {
    curve: &'a Curve,
    /// Where it meets the top.
    top: f64,
}

/// A mouth's new edges in order, each with its ends.
struct Made(Vec<(usize, [Node; 2])>);

impl Made {
    /// The uses of the face it is on, all the way along.
    fn against(&self) -> Vec<(usize, Sense)> {
        self.0
            .iter()
            .rev()
            .map(|e| (e.0, Sense::Reversed))
            .collect()
    }

    /// The uses that run back from `to` to `from`, round past its start where they must.
    fn back(&self, from: Node, to: Node) -> Result<Vec<(usize, Sense)>, LocalError> {
        let n = self.0.len();
        let at = self.0.iter().position(|e| e.1[0] == from);
        let mut out = Vec::new();
        for e in self
            .0
            .iter()
            .cycle()
            .skip(at.ok_or(LocalDefect::Boundary)?)
            .take(n)
        {
            out.push((e.0, Sense::Reversed));
            if e.1[1] == to {
                out.reverse();
                return Ok(out);
            }
        }
        Err(LocalDefect::Boundary.into())
    }
}

/// Puts the closure into the plan.
struct Writer<'p> {
    plan: &'p mut Plan,
    /// The box of what is added, held in `held`.
    patch: Extent3d,
    held: Held,
    /// A vertex that stands for the new ones until they are made.
    holder: VertexId,
    /// The new vertices, and the edge ends at them.
    fresh: Vec<(Point3, Vec<(usize, usize)>)>,
}

impl Writer<'_> {
    fn edge(&mut self, c: &Curve, t: [f64; 2], ends: [Node; 2]) -> Result<usize, LocalError> {
        let idx = self.plan.edges.len();
        let mut at = [self.holder; 2];
        for (slot, (n, v)) in ends.iter().zip(&mut at).enumerate() {
            match n {
                Node::Old(o) => *v = *o,
                Node::New(i) => {
                    let f = self.fresh.get_mut(*i).ok_or(LocalDefect::Boundary)?;
                    f.1.push((idx, slot));
                }
            }
        }
        let ivl = Extent1d::new(t[0], t[1]).ok_or(LocalDefect::Boundary)?;
        self.patch = self.patch.union(self.held.curve(c, t[0], t[1])?);
        self.plan.edges.push((c.clone(), ivl, at));
        Ok(idx)
    }

    fn take_out(&mut self, bounds: &[Bound]) {
        for b in bounds {
            self.plan.touched.insert(b.face);
            let ed = self.plan.edits.entry((b.face, b.lp)).or_default();
            ed.out.insert(b.pos);
        }
    }

    /// Puts `uses` where `bounds`, all on one loop, were, at the position `pos`.
    fn replace(&mut self, bounds: &[Bound], pos: usize, uses: Vec<(usize, Sense)>) {
        self.take_out(bounds);
        let Some(b) = bounds.first() else { return };
        let ed = self.plan.edits.entry((b.face, b.lp)).or_default();
        let uses = uses.into_iter().map(|(e, s)| (Ins::New(e), s));
        ed.new.entry(pos).or_default().extend(uses);
    }

    /// The mouth's edges, put into the walls' loops.
    fn mouth(&mut self, l: &Laid<'_>) -> Result<Made, LocalError> {
        let mut made = Vec::new();
        for w in &l.mouth.walls {
            self.take_out(&w.bounds);
        }
        for p in l.arcs.iter().flat_map(Arc1::pieces) {
            let e = self.edge(p.curve, p.t, p.ends)?;
            let b = *nth(&nth(&l.mouth.walls, p.wall)?.bounds, p.after)?;
            self.replace(&[b], b.pos, vec![(e, Sense::Forward)]);
            made.push((e, p.ends));
        }
        Ok(Made(made))
    }

    /// The piece of the seam from the crossing `from` up to the next one, or to the ring's
    /// vertex: at the end of the way up, and at the start of the way down.
    fn seam(
        &mut self,
        s: &Seam<'_>,
        from: Crossed,
        to: Option<&Crossed>,
        ring: Node,
        [up, down]: [&mut Vec<(usize, Sense)>; 2],
    ) -> Result<(), LocalError> {
        let (t, node) = to.map_or((s.top, ring), |x| (x.t, x.node));
        let (e, sense) = if t > from.t {
            (
                self.edge(s.curve, [from.t, t], [from.node, node])?,
                Sense::Forward,
            )
        } else {
            (
                self.edge(s.curve, [t, from.t], [node, from.node])?,
                Sense::Reversed,
            )
        };
        up.push((e, sense));
        down.insert(0, (e, sense.reversed()));
        Ok(())
    }

    /// The box of what was added.
    fn done(self) -> Extent3d {
        // The side's seam vertex may have taken a new one's place.
        self.plan
            .fresh
            .extend(self.fresh.into_iter().filter(|f| !f.1.is_empty()));
        self.patch
    }
}
