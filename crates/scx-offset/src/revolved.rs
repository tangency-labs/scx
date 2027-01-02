// Written for solidcorex. Apache-2.0.
//! Smooth closed groups of revolutions offset whole (research 74 §104, `CO22`): a body's
//! faces of revolution about one axis that close on themselves (every edge of every face
//! runs between faces of the group) and are asked at one distance are carried: each face on
//! the revolution of its offset meridian ([`scx_surface::offset_revolved`]), on the same uv,
//! so every pcurve, loop and fin stands; each edge on the meridian (a seam) or the parallel
//! (a circle) of the new surfaces; a pole stays a pole.
//!
//! **Why it is the offset.** Where the group's faces meet with one tangent plane (the same
//! offset point from both sides, checked at the edge), the faces' normal offsets join with
//! no gap and no overlap: the offset of the smooth closed surface the group is. With no
//! edge where the offsets part, [`Join::Extend`](crate::Join::Extend) has nothing to extend
//! and [`Join::Round`](crate::Join::Round) nothing to round: both are this offset. The
//! meridian's regularity (no fold, no parallel through the axis) is certified by
//! [`scx_surface::offset_revolved`]; that two far parts of the offset do not meet is the
//! executive's gate.
//!
//! **Any other edge between nets** (issue #1252: a ring on one spline, whose parallels are splines
//! too, or one cut by a plane beside its axis) keeps its pcurves as well: it is the new net's iso
//! line, or its curve at the pcurve, fitted within the approximation tolerance, proved within the
//! resolution on both its faces and recorded so (`crate::spline_rim::kept_image`). This is asked where
//! the group stays clear of all that is loose beside it (`clear`), read before anything is built: what
//! it may run into is the join's, which unites what meets.
//!
//! **A ring in pieces.** Pieces of one ring that meet on its circles are the join's, which makes them tori
//! (`on_circles`). A body that is one ring and nothing else is written on its torus first, however it is cut
//! ([`on_tori`]): on splines it is offset as it is on tori.
//! On tori, cut on any other curve, its pieces are carried by `crate::smooth` at once ([`cut_aside`]).
//! A net counts as a ring on a certificate over its whole domain, never on its points alone.
//!
//! **What is not carried** falls through to the face-by-face join unchanged: an open group,
//! unequal distances, axes that differ, a face that is not a revolution, an edge that is
//! neither a meridian at the seam nor a parallel on a procedural revolution or in a group that is not
//! clear, an edge whose two
//! offsets part by more than the resolution. A fold or a parallel through the axis is the group's
//! refusal: no join builds it.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Face, FaceId, FaceSide, RegionId, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_local::LocalError;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{
    RecognizeKinds, RevolvedError, RevolvedOffset, Surface, SurfaceError, Torus, offset_revolved,
    recognize_kinds, revolution_axis,
};

use crate::between::read;
use crate::error::{OffsetError, OffsetFacesError, OffsetSurfaceError, Part};
use crate::faces::offsets_by;
use crate::regions::arc_revolution;
use crate::spline_rim::{CarriedEdge, kept_image};

/// Points read along each edge to check it on its faces' new surfaces.
const SAMPLES: usize = 9;

/// How far two axes may turn apart (the sine) and still be one.
const ONE_AXIS: f64 = 1e-12;

/// How far two axes may lie apart and still be one, of the resolution: the axis of a net on a short
/// arc is read off by some 1e-11 (a piece of a ring cut beside its axis). Each face is offset about its own,
/// and every edge is held to the resolution on both its faces.
const APART: f64 = 1e-3;

/// The faces carried, the body they are on, and the asks left for the join.
pub(crate) struct Carried {
    /// The body with the carried faces offset.
    pub body: Brep,
    /// What the carry changed.
    pub changes: Changes,
    /// The asks not carried, for the face-by-face join on `body` (the face ids stand).
    pub rest: Vec<(FaceId, Length)>,
}

/// What an edge between nets with no closed form on their offsets does to its group ([`offset_group`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Images {
    /// The group is left to the join.
    Closed,
    /// Its image is fitted ([`kept_image`]).
    Fitted,
}

/// The closed groups of revolutions in `asks` offset whole (module docs): `None` where none
/// is carried.
///
/// # Errors
///
/// [`OffsetError::Faces`] with a fold of a group's face ([`Part::Fold`]) or a face that
/// collapses whole ([`Part::Everywhere`]);
/// [`OffsetError::Stopped`].
pub(crate) fn carry(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let distance: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let axes = axes(body, asks, budget, cx.stop)?;
    let groups = groups(body, &axes, &distance, budget, cx.stop)?;
    if groups.is_empty() {
        return Ok(None);
    }
    let aim = body.resolution().approx().mm();
    let tol = body.resolution().zone().mm();
    let mut draft = Edits::default();
    let mut carried = BTreeSet::new();
    let grouped: BTreeMap<FaceId, usize> = (groups.iter().enumerate())
        .flat_map(|(i, g)| g.faces.iter().map(move |&f| (f, i)))
        .collect();
    let mut places = Vec::with_capacity(groups.len());
    for g in &groups {
        places.push(Place::of(body, &g.faces, budget, cx.stop)?);
    }
    let mut fitted = Vec::with_capacity(groups.len());
    for (i, g) in groups.iter().enumerate() {
        // The join makes a ring's pieces tori where they meet on circles: it isn't fitted then.
        let ring = places.get(i).and_then(|p| p.ring.as_ref());
        let circles = match ring {
            Some(ring) => on_circles(body, &g.faces, ring, budget, cx.stop)?,
            None => false,
        };
        fitted.push(!circles && clear(body, i, &places, (&grouped, &distance), budget, cx.stop)?);
    }
    for (group, fitted) in groups.into_iter().zip(fitted) {
        let images = match (fitted, group.one_axis) {
            (true, _) => Images::Fitted,
            (false, true) => Images::Closed,
            (false, false) => continue,
        };
        let group = group.faces;
        let group_asks: Vec<(FaceId, Length)> = group
            .iter()
            .filter_map(|&f| Some((f, *distance.get(&f)?)))
            .collect();
        let made = offset_group(body, &group_asks, images, (aim, tol), budget, cx)?;
        if let Some(edits) = made {
            draft.extend(edits);
            carried.extend(group);
        }
    }
    if carried.is_empty() {
        return Ok(None);
    }
    let mut edit = body.edit();
    for (f, s) in draft.faces {
        let Some(rec) = edit.face_mut(f) else {
            return Ok(None);
        };
        rec.surface = s;
    }
    for (e, carried) in draft.edges {
        let Some(rec) = edit.edge_mut(e) else {
            return Ok(None);
        };
        carried.put(rec);
    }
    for (v, p) in draft.vertices {
        let Some(rec) = edit.vertex_mut(v) else {
            return Ok(None);
        };
        rec.point = p;
    }
    let Ok((made, changes)) = edit.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(Carried {
        body: made,
        changes,
        rest: asks
            .iter()
            .copied()
            .filter(|(f, _)| !carried.contains(f))
            .collect(),
    }))
}

/// The records a group's offset writes.
#[derive(Default)]
struct Edits {
    faces: Vec<(FaceId, Surface)>,
    edges: Vec<(EdgeId, CarriedEdge)>,
    vertices: Vec<(VertexId, Point3)>,
}

impl Edits {
    fn extend(&mut self, o: Self) {
        self.faces.extend(o.faces);
        self.edges.extend(o.edges);
        self.vertices.extend(o.vertices);
    }
}

/// Revolutions that close on themselves, asked at one distance.
struct Group {
    /// In face id order.
    faces: Vec<FaceId>,
    /// Whether their axes are one within rounding. Else they are one within [`APART`].
    one_axis: bool,
}

/// A ring: a circle turned about an axis that it does not reach.
struct Ring {
    /// The middle of the ring, on its axis.
    middle: Point3,
    /// The axis's unit direction.
    axis: Vec3,
    /// The circle's distance from the axis.
    major: f64,
    /// The circle's radius.
    minor: f64,
    /// How far the face it was read from may stand off it.
    off: f64,
}

/// What a net is taken for a ring on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Evidence {
    /// Its points alone ([`arc_revolution`]): a guess, for what is proved after it.
    Points,
    /// A certificate over its whole domain, the one a net is written on its torus by
    /// ([`scx_boolean::with_rounds`]), also where geometry isn't promoted: no net is written here.
    Whole,
}

impl Ring {
    /// The ring `surface` is a piece of: a torus, or a net within the approximation tolerance of one.
    ///
    /// # Errors
    ///
    /// The budget's exhaustion and a stop: the net's points are paid for before they are read.
    fn of(
        surface: &Surface,
        res: Resolution,
        evidence: Evidence,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, OffsetError> {
        let on = |t: &Torus, off: f64| Self {
            middle: t.frame().origin(),
            axis: t.frame().z().as_vec(),
            major: t.major().mm(),
            minor: t.minor().mm(),
            off,
        };
        let ring = match surface {
            Surface::Torus(t) => {
                read(budget, 1, stop)?;
                on(t, 0.0)
            }
            s @ Surface::Nurbs(net) => {
                read(budget, 1 + net.points().points().len(), stop)?;
                let Some(arc) = arc_revolution(s, res.zone().mm(), true) else {
                    return Ok(None);
                };
                if evidence == Evidence::Whole {
                    let Some(acc) = Accuracy::new(res.approx()) else {
                        return Ok(None);
                    };
                    let kinds = RecognizeKinds::AllButCone;
                    let seen = recognize_kinds(s, &net.domain(), acc, kinds, budget, stop);
                    match seen {
                        Ok(Some(seen))
                            if seen.owed.is_empty() && seen.deviation <= acc.length() =>
                        {
                            let Surface::Torus(t) = &seen.surface else {
                                return Ok(None);
                            };
                            on(t, seen.deviation.mm())
                        }
                        Err(SurfaceError::Exhausted(_)) => return Err(OffsetError::Exhausted),
                        Err(SurfaceError::Stopped) => return Err(OffsetError::Stopped),
                        Ok(_) | Err(_) => return Ok(None),
                    }
                } else {
                    Self {
                        middle: arc.origin + arc.axis * (arc.centre - arc.origin).dot(arc.axis),
                        axis: arc.axis,
                        major: arc.rho,
                        minor: arc.radius,
                        off: res.zone().mm(),
                    }
                }
            }
            _ => return Ok(None),
        };
        Ok((ring.major > ring.minor).then_some(ring))
    }

    /// A box round the whole ring and the face read as it, `past` further out: the same wherever its seam is.
    /// Along a direction the circle in the middle reaches its radius times the part of that direction square
    /// to the axis, taken from the two other components: one less the square of a component near one is lost
    /// in rounding. Rounded outward.
    fn bounds(&self, past: f64) -> Option<Extent3d> {
        const UP: f64 = 1.0 + 16.0 * f64::EPSILON;
        let half = |a: f64, b: f64, at: f64| {
            let reach = self.major * hypot(a, b) + self.minor + self.off + past;
            (reach + at.abs() * (16.0 * f64::EPSILON)) * UP
        };
        let (n, m) = (self.axis, self.middle);
        let half = Vec3::new(
            half(n.y, n.z, m.x),
            half(n.z, n.x, m.y),
            half(n.x, n.y, m.z),
        );
        Extent3d::from_corners(m - half, m + half)
    }

    /// Whether `curve`, which lies on the ring, is a circle of it within `tol`: it keeps to a plane square to
    /// the axis, or to one through it. A spline is as near to a plane as its points are.
    fn holds_circle(&self, curve: &Curve, tol: f64) -> bool {
        let Curve::Nurbs(c) = curve else {
            return match curve {
                Curve::Circle(c) => {
                    let (middle, z) = (c.frame().origin(), c.frame().z().as_vec());
                    let square = z.cross(self.axis).length() * c.radius().mm() <= tol;
                    let through = z.dot(self.axis).abs() * (self.major + self.minor) <= tol
                        && (middle - self.middle).dot(z).abs() <= tol;
                    square || through
                }
                _ => false,
            };
        };
        let mut from = (c.points().iter()).map(|&p| Point3::from_array(p) - self.middle);
        let Some(first) = from.next() else {
            return false;
        };
        let high = first.dot(self.axis);
        if (from.clone()).all(|p| (p.dot(self.axis) - high).abs() <= tol) {
            return true;
        }
        let Some(side) = self.axis.cross(first).normalized() else {
            return false;
        };
        from.all(|p| p.dot(side.as_vec()).abs() <= tol)
    }
}

/// Where a closed group of revolutions is.
struct Place {
    /// The ring its faces are, all of it: a part of one has edges that are its alone.
    ring: Option<Ring>,
    /// A box round its faces.
    bounds: Option<Extent3d>,
    /// The solids its faces bound; none for a sheet.
    solids: BTreeSet<RegionId>,
}

/// The solids `face` bounds.
fn solids(face: Face<'_>) -> impl Iterator<Item = RegionId> {
    [FaceSide::Back, FaceSide::Front]
        .into_iter()
        .map(move |side| face.shell(side).region())
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// How far a face moved by `by` out of its solid reaches towards another: into the open, its own way; into its
/// solid, only towards what bounds that solid too (`shared`), as a hollow does that grows.
fn towards(by: f64, shared: bool) -> f64 {
    if by > 0.0 || shared { by.abs() } else { 0.0 }
}

impl Place {
    /// The place of the group `faces`.
    ///
    /// # Errors
    ///
    /// The budget's exhaustion and a stop.
    // perf: one reading of each net and its certificate, or one box of each face.
    fn of(
        body: &Brep,
        faces: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetError> {
        let mut own = BTreeSet::new();
        for &f in faces {
            read(budget, 1, stop)?;
            own.extend(body.face(f).into_iter().flat_map(solids));
        }
        let ring = one_ring(body, faces.iter().copied(), Evidence::Whole, budget, stop)?;
        if let Some((ring, bounds)) = ring {
            return Ok(Self {
                ring: Some(ring),
                bounds,
                solids: own,
            });
        }
        let mut bounds: Option<Extent3d> = None;
        for &f in faces {
            read(budget, 1, stop)?;
            let Some(b) = body.face(f).and_then(Face::bounding_box) else {
                bounds = None;
                break;
            };
            bounds = Some(bounds.map_or(b, |o| o.union(b)));
        }
        Ok(Self {
            ring: None,
            bounds,
            solids: own,
        })
    }
}

/// Whether `faces`, a closed group on `ring`, are two or more pieces that meet on circles of it.
/// Read before anything is built. The join offsets each to its torus ([`RevolvedOffset::torus`]) and has the
/// circles in closed form; where they meet on any other curve it doesn't build them.
// perf: one look at the points of each edge.
fn on_circles(
    body: &Brep,
    faces: &[FaceId],
    ring: &Ring,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    if faces.len() < 2 {
        return Ok(false);
    }
    let tol = body.resolution().zone().mm();
    let mut seen = BTreeSet::new();
    for u in (faces.iter()).flat_map(|&f| body.face(f).into_iter().flat_map(Face::uses)) {
        read(budget, 1, stop)?;
        let edge = u.edge();
        if !seen.insert(edge.id()) {
            continue;
        }
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Ok(false);
        };
        if let Curve::Nurbs(c) = curve {
            read(budget, c.points().len(), stop)?;
        }
        if !ring.holds_circle(curve, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The ring all of `faces` are pieces of, and a box round every one of them; `None` where one is no such
/// piece, or of another ring. They are one where all their middles, axes and radii lie within the resolution,
/// and the ring is the middle of those: whichever face comes first.
fn one_ring(
    body: &Brep,
    faces: impl Iterator<Item = FaceId>,
    evidence: Evidence,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Ring, Option<Extent3d>)>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let mut all: Option<([f64; 8], [f64; 8])> = None;
    let mut bounds: Option<Extent3d> = None;
    let mut off = 0.0_f64;
    for f in faces {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        let Some(ring) = Ring::of(face.surface(), body.resolution(), evidence, budget, stop)?
        else {
            return Ok(None);
        };
        let Some(its) = ring.bounds(tol) else {
            return Ok(None);
        };
        bounds = Some(bounds.map_or(its, |b| b.union(its)));
        off = off.max(ring.off);
        let (m, mut n) = (ring.middle, ring.axis);
        if let Some(([_, _, _, x, y, z, ..], _)) = &all
            && n.dot(Vec3::new(*x, *y, *z)) < 0.0
        {
            n = -n;
        }
        let now = [m.x, m.y, m.z, n.x, n.y, n.z, ring.major, ring.minor];
        let (low, high) = all.get_or_insert((now, now));
        for ((l, h), x) in low.iter_mut().zip(high.iter_mut()).zip(now) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    let Some((low, high)) = all else {
        return Ok(None);
    };
    let [x, y, z, a, b, c, major, minor] = core::array::from_fn(|i| {
        let (l, h) = (low.get(i).copied(), high.get(i).copied());
        l.zip(h)
            .map_or((f64::NAN, f64::NAN), |(l, h)| (0.5 * (l + h), h - l))
    });
    let long = major.0 + minor.0;
    let one = Vec3::new(x.1, y.1, z.1).length() <= tol
        && Vec3::new(a.1, b.1, c.1).length() * long <= tol
        && major.1 <= tol
        && minor.1 <= tol;
    let Some(axis) = Vec3::new(a.0, b.0, c.0).normalized().filter(|_| one) else {
        return Ok(None);
    };
    let ring = Ring {
        middle: Point3::new(x.0, y.0, z.0),
        axis: axis.as_vec(),
        major: major.0,
        minor: minor.0,
        off,
    };
    Ok(Some((ring, bounds)))
}

/// Whether every face of `body` is a piece of one ring, on a torus or a net.
///
/// # Errors
///
/// The budget's exhaustion and a stop, no other.
pub(crate) fn is_one_ring(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let faces = body.faces().map(Face::id);
    Ok(one_ring(body, faces, Evidence::Whole, budget, stop)?.is_some())
}

/// Whether `body` is one ring on tori, cut in pieces on curves that are not all circles of it, and asked whole
/// at one distance: the join doesn't build those cuts, and each piece keeps its own (`crate::smooth`).
///
/// # Errors
///
/// The budget's exhaustion and a stop.
// perf: a look at each ask, each face and the points of each edge.
pub(crate) fn cut_aside(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let torus = |f: Face<'_>| matches!(f.surface(), Surface::Torus(_));
    let count = body.faces().len();
    if count < 2 || asks.len() != count || !body.faces().next().is_some_and(torus) {
        return Ok(false);
    }
    let d = asks.first().map(|a| a.1);
    let mut asked = BTreeSet::new();
    for &(f, by) in asks {
        read(budget, 1, stop)?;
        if Some(by) != d || !body.face(f).is_some_and(torus) || !asked.insert(f) {
            return Ok(false);
        }
    }
    let faces: Vec<FaceId> = asked.into_iter().collect();
    let ring = one_ring(body, faces.iter().copied(), Evidence::Whole, budget, stop)?;
    match ring {
        Some((ring, _)) => Ok(!on_circles(body, &faces, &ring, budget, stop)?),
        None => Ok(false),
    }
}

/// `body` with its nets written as the torus they are, every id kept, where all of it is one ring, in one piece
/// or cut in several, asked at one distance: it is offset as the ring on tori is, however it is cut. `None` for
/// any other body, where a net isn't written so, and where geometry isn't promoted.
///
/// # Errors
///
/// The budget's exhaustion and a stop.
// perf: one reading of each net more, and each face's loops written again on its torus.
pub(crate) fn on_tori(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let net = |f: Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    let round = |f: Face<'_>| net(f) || matches!(f.surface(), Surface::Torus(_));
    if !cx.promotes() || asks.len() != body.faces().len() || !body.faces().next().is_some_and(round)
    {
        return Ok(None);
    }
    let d = asks.first().map(|a| a.1);
    let mut nets = BTreeSet::new();
    let mut asked = BTreeSet::new();
    for &(f, by) in asks {
        read(budget, 1, cx.stop)?;
        let Some(face) = body.face(f).filter(|&face| round(face)) else {
            return Ok(None);
        };
        if Some(by) != d || !asked.insert(f) {
            return Ok(None);
        }
        if net(face) {
            nets.insert(f);
        }
    }
    // a guess by the points: the certificate of each net is `with_rounds`'s own
    let guess =
        |budget: &mut Budget| one_ring(body, asked.into_iter(), Evidence::Points, budget, cx.stop);
    if nets.is_empty() || guess(budget)?.is_none() {
        return Ok(None);
    }
    let proofs = cx.settings.proofs;
    let made = scx_boolean::with_rounds(body, &nets, cx.doc, proofs, budget, cx.stop);
    let made = made.map_err(|e| match e.kind() {
        ErrorKind::Cancelled => OffsetError::Stopped,
        ErrorKind::Exhausted => OffsetError::Exhausted,
        _ => OffsetError::of_read(LocalError::Boolean(e)),
    })?;
    let Some(made) = made else {
        return Ok(None);
    };
    for f in made.faces() {
        read(budget, 1, cx.stop)?;
        if !matches!(f.surface(), Surface::Torus(_)) {
            return Ok(None);
        }
    }
    Ok(Some(made))
}

/// Whether nothing beside the group `i` of `places` can touch it once all has moved. A group's own offset
/// reaches its distance past it, the other groups' as well ([`towards`]). How far any other face asked to move
/// reaches, its corners with it, isn't known here: beside one that may come nearer the group isn't clear.
///
/// The boxes hold the faces as they stand, each the resolution further out. Beside the distances the gap asked
/// for is once the resolution more: twice the approximation tolerance the two new surfaces are fitted within.
// perf: a look at each group and each face of the body, for each group that has something beside it.
fn clear(
    body: &Brep,
    i: usize,
    places: &[Place],
    (grouped, distance): (&BTreeMap<FaceId, usize>, &BTreeMap<FaceId, Length>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    if places.len() == 1 && grouped.len() == body.faces().len() {
        return Ok(true);
    }
    let moves = |f: FaceId| distance.get(&f).map_or(0.0, |d| d.mm());
    // a group is asked at one distance
    let mut by = vec![0.0; places.len()];
    for (&f, &g) in grouped {
        read(budget, 1, stop)?;
        if let Some(r) = by.get_mut(g) {
            *r = moves(f);
        }
    }
    let (Some(place), Some(&own)) = (places.get(i), by.get(i)) else {
        return Ok(false);
    };
    let Some(bounds) = place.bounds else {
        return Ok(false);
    };
    let zone = body.resolution().zone().mm();
    // a sheet stands in the open on both its sides: it may be met either way
    let shares = |other: &BTreeSet<RegionId>| {
        place.solids.is_empty() || other.is_empty() || !place.solids.is_disjoint(other)
    };
    let apart = |b: Option<Extent3d>, its: f64, shared: bool| {
        let gap = towards(own, shared) + towards(its, shared) + zone;
        b.is_some_and(|b| b.min_distance_squared(&bounds) > gap * gap)
    };
    for (j, (other, &its)) in places.iter().zip(&by).enumerate() {
        read(budget, 1, stop)?;
        if j != i && !apart(other.bounds, its, shares(&other.solids)) {
            return Ok(false);
        }
    }
    for f in body.faces() {
        read(budget, 1, stop)?;
        let id = f.id();
        if grouped.contains_key(&id) {
            continue;
        }
        let shared = shares(&solids(f).collect());
        if towards(moves(id), shared) > 0.0 || !apart(f.bounding_box(), 0.0, shared) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The axis of each face of `asks` that is a revolution.
// perf: one look at the points of each net asked.
fn axes(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, (Point3, Vec3)>, OffsetError> {
    let mut out = BTreeMap::new();
    for &(id, _) in asks {
        let Some(face) = body.face(id) else {
            continue;
        };
        // only a net and a procedural face are read for an axis: any other has none by its kind
        let reads = match face.surface() {
            Surface::Nurbs(net) => 1 + net.points().points().len(),
            Surface::Procedural(_) => 1,
            _ => 0,
        };
        read(budget, reads, stop)?;
        if let Some(axis) = revolution_axis(face.surface()) {
            out.insert(id, axis);
        }
    }
    Ok(out)
}

/// The asked revolutions grouped across their edges, each group closed, at one distance and
/// about one axis; in face id order.
// perf: a unit for each face with an axis, and one for each use of an edge beside each of its uses.
fn groups(
    body: &Brep,
    axes: &BTreeMap<FaceId, (Point3, Vec3)>,
    distance: &BTreeMap<FaceId, Length>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Group>, OffsetError> {
    let apart = APART * body.resolution().zone().mm();
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for &start in axes.keys() {
        if !seen.insert(start) {
            continue;
        }
        let mut group = vec![start];
        let mut closed = true;
        let mut i = 0;
        while let Some(&f) = group.get(i) {
            read(budget, 1, stop)?;
            let Some(face) = body.face(f) else {
                closed = false;
                break;
            };
            for u in face.uses() {
                for fin in u.edge().fins() {
                    read(budget, 1, stop)?;
                    if !axes.contains_key(&fin.face) {
                        closed = false;
                    } else if seen.insert(fin.face) {
                        group.push(fin.face);
                    }
                }
            }
            i += 1;
        }
        let (Some(d0), Some(&(o0, e0))) = (distance.get(&start), axes.get(&start)) else {
            continue;
        };
        let one = |apart: f64| {
            group.iter().all(|f| {
                let (Some(d), Some(&axis)) = (distance.get(f), axes.get(f)) else {
                    return false;
                };
                d == d0 && one_axis((o0, e0), axis, apart)
            })
        };
        if closed && one(apart) {
            let one_axis = one(0.0);
            group.sort_unstable();
            out.push(Group {
                faces: group,
                one_axis,
            });
        }
    }
    Ok(out)
}

/// Whether the axes `a` and `b`, a point and a direction each, are one line, `apart` at the most or within
/// rounding.
fn one_axis((o0, e0): (Point3, Vec3), (o, e): (Point3, Vec3), apart: f64) -> bool {
    let off = o - o0;
    let near = apart.max(ONE_AXIS * (1.0 + o0.to_vec().length()));
    e.cross(e0).length() <= ONE_AXIS && (off - e0 * off.dot(e0)).length() <= near
}

/// Whether every face of `body` is a revolution about one axis.
pub(crate) fn about_one_axis(body: &Brep) -> bool {
    let apart = APART * body.resolution().zone().mm();
    let mut axes = body.faces().map(|f| revolution_axis(f.surface()));
    let Some(Some(first)) = axes.next() else {
        return false;
    };
    axes.all(|a| a.is_some_and(|a| one_axis(first, a, apart)))
}

/// One closed group's records, or `None` where it is not carried (module docs).
fn offset_group(
    body: &Brep,
    asks: &[(FaceId, Length)],
    images: Images,
    (aim, tol): (f64, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Edits>, OffsetError> {
    let stop = cx.stop;
    let made = offsets_by(body, asks, stop, |face, along| {
        Ok(offset_revolved(
            face.surface(),
            along.mm(),
            aim,
            Proofs::Prove,
            budget,
            stop,
        ))
    })
    .map_err(OffsetError::Faces)?;
    let mut new: BTreeMap<FaceId, (RevolvedOffset, f64)> = BTreeMap::new();
    for (face, _, along, made) in made {
        match made {
            Ok(Some(o)) => {
                new.insert(face, (o, along.mm()));
            }
            Err(RevolvedError::Fold { at, radius }) => {
                let d = along.mm();
                return Err(OffsetError::Faces(OffsetFacesError::Face {
                    face,
                    cause: OffsetSurfaceError::Collapses {
                        part: Part::Fold {
                            at: Point2::new(0.0, at),
                        },
                        radius: radius - d.abs(),
                        at: radius.copysign(d),
                    },
                }));
            }
            Err(RevolvedError::Collapses { radius }) => {
                let d = along.mm();
                return Err(OffsetError::Faces(OffsetFacesError::Face {
                    face,
                    cause: OffsetSurfaceError::Collapses {
                        part: Part::Everywhere,
                        radius: radius - d.abs(),
                        at: radius.copysign(d),
                    },
                }));
            }
            Err(RevolvedError::Stopped) => return Err(OffsetError::Stopped),
            Ok(None) | Err(_) => return Ok(None),
        }
    }
    // Each face's offset moves its points along its normal, the way asked.
    for (&f, (o, along)) in &new {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if !moved_along(face, &o.surface, *along, tol) {
            return Ok(None);
        }
    }
    let mut edits = Edits::default();
    let mut ends: BTreeMap<VertexId, Point3> = BTreeMap::new();
    let mut edges = BTreeSet::new();
    for &f in new.keys() {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            edges.insert(u.edge().id());
        }
    }
    for e in edges {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let uses: Vec<_> = edge.uses().collect();
        let surface_of = |f: FaceId| new.get(&f).map(|(o, _)| &o.surface);
        match edge.shape() {
            EdgeShape::Collapsed => {
                let mut at = None;
                for u in &uses {
                    let Some(s) = surface_of(u.face().id()) else {
                        return Ok(None);
                    };
                    // A pole's use is its point, or a line across the turn at the pole.
                    let uvs: Vec<Point2> = match u.geom() {
                        UseGeom::Point(uv) => vec![*uv],
                        UseGeom::Pcurve {
                            curve: pc,
                            interval: i,
                        } => {
                            vec![pc.point(i.min()), pc.point(i.max())]
                        }
                    };
                    for uv in uvs {
                        let p = s.point(uv);
                        if at.is_some_and(|q: Point3| (q - p).length() > tol) {
                            return Ok(None);
                        }
                        at.get_or_insert(p);
                    }
                }
                let Some(p) = at else { return Ok(None) };
                if !put(&mut ends, edge.start().id(), p, tol) {
                    return Ok(None);
                }
            }
            EdgeShape::Curve { curve, interval } => {
                let mut pcurves = Vec::with_capacity(uses.len());
                for u in &uses {
                    let (UseGeom::Pcurve { curve: pc, .. }, Some(s)) =
                        (u.geom(), surface_of(u.face().id()))
                    else {
                        return Ok(None);
                    };
                    pcurves.push((pc, s, u.face().id()));
                }
                let Some(&(pc, _, f)) = pcurves.first() else {
                    return Ok(None);
                };
                let exact = new
                    .get(&f)
                    .and_then(|(o, _)| new_curve(curve, *interval, pc, o));
                let (made, held) = if let Some(made) = exact {
                    (made, edge.geometry().accuracy.clone())
                } else if images == Images::Closed {
                    return Ok(None);
                } else {
                    let kept: Vec<_> = pcurves.iter().map(|&(pc, s, _)| (s, pc.clone())).collect();
                    let Some(made) =
                        kept_image(&kept, *interval, (aim, tol), (&mut *budget, stop))?
                    else {
                        return Ok(None);
                    };
                    (made.curve, made.bound)
                };
                for k in 0..SAMPLES {
                    #[allow(clippy::cast_precision_loss)]
                    let s = k as f64 / (SAMPLES - 1) as f64;
                    let t = interval.min() + s * (interval.max() - interval.min());
                    let p = made.point(t);
                    if pcurves
                        .iter()
                        .any(|(pc, surface, _)| (surface.point(pc.point(t)) - p).length() > tol)
                    {
                        return Ok(None);
                    }
                }
                if !put(
                    &mut ends,
                    edge.start().id(),
                    made.point(interval.min()),
                    tol,
                ) || !put(&mut ends, edge.end().id(), made.point(interval.max()), tol)
                {
                    return Ok(None);
                }
                let shape = EdgeShape::Curve {
                    curve: made,
                    interval: *interval,
                };
                edits.edges.push((e, CarriedEdge { shape, held }));
            }
        }
    }
    edits.vertices = ends.into_iter().collect();
    edits.faces = new.into_iter().map(|(f, (o, _))| (f, o.surface)).collect();
    Ok(Some(edits))
}

/// Records `p` as vertex `v`'s new point, or checks it against the one recorded.
fn put(ends: &mut BTreeMap<VertexId, Point3>, v: VertexId, p: Point3, tol: f64) -> bool {
    if let Some(q) = ends.get(&v) {
        return (*q - p).length() <= tol;
    }
    ends.insert(v, p);
    true
}

/// Whether the new surface's point in the middle of the face's box is the old one moved by
/// `along` along the old normal.
fn moved_along(face: Face<'_>, new: &Surface, along: f64, tol: f64) -> bool {
    let Some(b) = face.uv_box() else {
        return false;
    };
    let uv = Point2::new(0.5 * (b.x_min() + b.x_max()), 0.5 * (b.y_min() + b.y_max()));
    let old = face.surface();
    let Some(n) = old.normal(uv, [Approach::Above; 2]) else {
        return false;
    };
    (new.point(uv) - (old.point(uv) + n.as_vec() * along)).length() <= tol
}

/// The edge `curve` over `interval` on the new surface, read from its pcurve `pc` on one
/// face: a meridian at the seam (a line of constant `u` at the start or end of the turn) is
/// the offset meridian at the same `v`; a circle about the axis (a parallel) is the offset
/// parallel. `None` for any other.
fn new_curve(curve: &Curve, interval: Extent1d, pc: &Curve2, o: &RevolvedOffset) -> Option<Curve> {
    let z = o.axis.normalized()?.as_vec();
    match (curve, pc) {
        (_, Curve2::Line(l)) if l.direction().x == 0.0 && l.direction().y != 0.0 => {
            let u0 = l.origin().x;
            let turn = o.surface.domain().u;
            let at_seam = match turn {
                scx_num::domain::ParamDomain::Bounded(k) => u0 == k.min() || u0 == k.max(),
                scx_num::domain::ParamDomain::Periodic { period, base, .. } => {
                    u0 == base || u0 == base + period
                }
                _ => false,
            };
            if !at_seam {
                return None;
            }
            remapped(&o.meridian, l.origin().y, l.direction().y, interval).map(Curve::Nurbs)
        }
        (Curve::Circle(c), _) => {
            let f = c.frame();
            let cz = f.z().as_vec();
            if cz.cross(z).length() > ONE_AXIS {
                return None;
            }
            let p = o.surface.point(pc.point(interval.min()));
            let centre = o.origin + z * (p - o.origin).dot(z);
            let radius = (p - centre).length();
            let frame = Frame::from_axes(centre, f.x().as_vec(), cz).ok()?;
            scx_curve::Circle::new(frame, Length::from_mm(radius), c.sense())
                .ok()
                .map(Curve::Circle)
        }
        _ => None,
    }
}

/// The curve `t -> m(o + k t)`, its domain's ends put on `interval`'s where they round
/// apart.
fn remapped(m: &NurbsCurve<3>, o: f64, k: f64, interval: Extent1d) -> Option<Arc<NurbsCurve<3>>> {
    let mut knots: Vec<f64> = m.knots().iter().map(|&x| (x - o) / k).collect();
    let mut pts = m.points().to_vec();
    let mut ws = m.weights().map(<[f64]>::to_vec);
    if k < 0.0 {
        knots.reverse();
        pts.reverse();
        if let Some(w) = ws.as_mut() {
            w.reverse();
        }
    }
    let p = m.degree();
    let snap =
        |a: Option<&f64>, b: f64| a.is_some_and(|&a| (a - b).abs() <= 1e-12 * (1.0 + b.abs()));
    if !snap(knots.first(), interval.min()) || !snap(knots.last(), interval.max()) {
        return None;
    }
    // A clamped vector: its first and last `p + 1` knots are its ends.
    for x in knots.iter_mut().take(p + 1) {
        *x = interval.min();
    }
    for x in knots.iter_mut().rev().take(p + 1) {
        *x = interval.max();
    }
    NurbsCurve::new(KnotVector::new(p, knots).ok()?, pts, ws)
        .ok()
        .map(Arc::new)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]
mod tests {
    use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_nurbs_surface::{NurbsSurface, ParamAxis};
    use scx_surface::Plane;

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let d = Document::default();
        let mut p = PlainCx::new();
        f(&mut p.cx(&d))
    }

    fn all(b: &Brep) -> Vec<FaceId> {
        b.faces().map(Face::id).collect()
    }

    /// The ring 10 by 3, its seam 0.6131 round, cut by the plane through `at` square to `n`.
    fn cut(at: Point3, n: Vec3) -> Brep {
        let (sin, cos) = (scx_num::fmath::sin(0.6131), scx_num::fmath::cos(0.6131));
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(cos, sin, 0.)).unwrap();
        let ring = run(|cx| scx_make::torus(&frame, mm(10.), mm(3.), cx));
        let ring = ring.unwrap().body;
        let x = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        let s = Surface::Plane(Plane::new(Frame::new(at, n, x).unwrap()));
        run(|cx| split_faces(&ring, &all(&ring), &[Tool::Surface(&s)], cx))
            .unwrap()
            .body
    }

    fn on_splines(b: &Brep) -> Brep {
        scx_bodyq::nurbs_twin(b, &[]).unwrap().body
    }

    /// `f` ends as it does unbounded on just what it charges, is spent on every smaller grant, and stops.
    fn bounded<T: PartialEq + core::fmt::Debug>(
        f: impl Fn(&mut Budget, &Stop) -> Result<T, OffsetError>,
    ) -> (T, u64) {
        let mut budget = Budget::unlimited();
        let made = f(&mut budget, &Stop::new()).unwrap();
        let used = budget.used();
        assert!(used > 0);
        assert_eq!(f(&mut Budget::new(used), &Stop::new()).unwrap(), made);
        for short in 0..used.min(400) {
            let e = f(&mut Budget::new(used - 1 - short), &Stop::new());
            assert!(matches!(e, Err(OffsetError::Exhausted)), "{short}: {e:?}");
        }
        let stop = Stop::new();
        stop.set();
        let e = f(&mut Budget::unlimited(), &stop);
        assert!(matches!(e, Err(OffsetError::Stopped)), "{e:?}");
        (made, used)
    }

    /// Cuts through the axis and square to it are on circles of the ring. Beside the axis, aslant, and by the
    /// plane that touches the tube twice, whose cuts are circles as well but none of these, they are not.
    #[test]
    fn a_ring_is_on_circles_where_the_cut_holds_the_axis_or_is_square_to_it() {
        let slope = 3. / 91_f64.sqrt();
        for (at, n, want) in [
            (Point3::ORIGIN, Vec3::X, true),
            (Point3::ORIGIN, Vec3::Z, true),
            (Point3::new(0., 0., 1.), Vec3::Z, true),
            (Point3::new(0.001, 0., 0.), Vec3::X, false),
            (Point3::new(2., 0., 0.), Vec3::X, false),
            (Point3::ORIGIN, Vec3::new(0.1, 0., 1.), false),
            (Point3::ORIGIN, Vec3::new(slope, 0., 1.), false),
        ] {
            let own = cut(at, n);
            for b in [on_splines(&own), own] {
                let mut faces = all(&b);
                assert!(faces.len() > 1);
                for _ in 0..2 {
                    let (made, _) = bounded(|budget, stop| {
                        let place = Place::of(&b, &faces, budget, stop)?;
                        let ring = place.ring.ok_or(OffsetError::NoFaces)?;
                        on_circles(&b, &faces, &ring, budget, stop)
                    });
                    assert_eq!(made, want, "{at:?} {n:?}");
                    faces.reverse();
                }
            }
        }
    }

    /// The whole ring is written on its torus, for what the reading costs; not where a face is asked for
    /// another distance, or geometry isn't promoted.
    #[test]
    fn a_ring_on_splines_goes_on_its_torus() {
        let b = on_splines(&cut(Point3::new(2., 0., 0.), Vec3::X));
        let mut asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(0.5))).collect();
        let tori = |asks: &[(FaceId, Length)], budget: &mut Budget, stop: &Stop| {
            let (doc, mut scratch) = (Document::default(), scx_brep::op::Scratch::new());
            let settings = scx_brep::op::Settings::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &scx_brep::op::NoTrace);
            Ok(on_tori(&b, asks, budget, &cx)?.map(|made| all(&made)))
        };
        let (made, _) = bounded(|budget, stop| tori(&asks, budget, stop));
        assert_eq!(made, Some(all(&b)));
        let last = asks.last_mut().unwrap();
        last.1 = mm(0.25);
        assert_eq!(
            tori(&asks, &mut Budget::unlimited(), &Stop::new()).unwrap(),
            None
        );
    }

    /// Two loose cubes, one 1 past the ring and one far away: grown by 0.5 the ring stays clear of them, by 1.5
    /// it doesn't, wherever its seam is. Beside a second ring 1.5 away both can grow by 0.5 and not by 1. Each
    /// face is paid for before its box is read.
    #[test]
    fn a_ring_is_clear_up_to_what_stands_beside_it() {
        let beside = |b: &Brep, other: &Brep| {
            run(|cx| boolean(b, other, BooleanOp::Union, cx))
                .unwrap()
                .body
        };
        let one = cut(Point3::new(2., 0., 0.), Vec3::X);
        let mut cubes = one.clone();
        for x in [14., 40.] {
            let at = Frame::new(Point3::new(x, -0.5, -0.5), Vec3::Z, Vec3::X).unwrap();
            let cube = run(|cx| scx_make::block(&at, [mm(1.); 3], cx));
            cubes = beside(&cubes, &cube.unwrap().body);
        }
        let far = Frame::new(Point3::new(27.5, 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let far = run(|cx| scx_make::torus(&far, mm(10.), mm(3.), cx));
        let two = beside(&one, &far.unwrap().body);
        for (b, groups, by, want) in [
            (&cubes, 1, 0.5, true),
            (&cubes, 1, 1.5, false),
            (&two, 2, 0.5, true),
            (&two, 2, 1., false),
        ] {
            let mut group = vec![Vec::new(); groups];
            for f in b.faces() {
                if let Surface::Torus(t) = f.surface() {
                    group[usize::from(t.frame().origin().x > 1.)].push(f.id());
                }
            }
            let tori: usize = group.iter().map(Vec::len).sum();
            assert_eq!(group[0].len(), one.faces().len());
            let grouped: BTreeMap<FaceId, usize> = (group.iter().enumerate())
                .flat_map(|(i, g)| g.iter().map(move |&f| (f, i)))
                .collect();
            let distance = grouped.keys().map(|&f| (f, mm(by))).collect();
            for i in 0..groups {
                let (made, used) = bounded(|budget, stop| {
                    let mut places = Vec::new();
                    for g in &group {
                        places.push(Place::of(b, g, budget, stop)?);
                    }
                    clear(b, i, &places, (&grouped, &distance), budget, stop)
                });
                assert_eq!(made, want, "{by}");
                if want {
                    // each ring's faces, once for their solids and once for the ring, their distances, the
                    // groups and all faces
                    assert_eq!(used, (3 * tori + groups + b.faces().len()) as u64);
                }
            }
        }
    }

    /// Whether the group of all faces of `b` that `on` takes, moved by `by`, is clear of the rest.
    fn alone(b: &Brep, on: impl Fn(&Surface) -> bool, by: f64) -> bool {
        let faces: Vec<FaceId> = (b.faces().filter(|f| on(f.surface())))
            .map(Face::id)
            .collect();
        assert!(!faces.is_empty() && faces.len() < b.faces().len());
        let grouped = faces.iter().map(|&f| (f, 0)).collect();
        let distance = faces.iter().map(|&f| (f, mm(by))).collect();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let places = [Place::of(b, &faces, budget, stop).unwrap()];
        clear(b, 0, &places, (&grouped, &distance), budget, stop).unwrap()
    }

    /// A ring whose axis leans by 1e-8, on 10000 by 100: it reaches 0.0001 higher on one side and lower on the
    /// other, which one less the square of the axis's long component rounds away. A small block over the high
    /// place and one under the low one, along each axis: grown by 0.1 the ring ends in a block that stands
    /// 100.10006 off, and is clear of one at 100.101.
    #[test]
    fn a_leaning_ring_is_boxed_as_high_as_it_reaches() {
        for turn in 0..3 {
            let v = |x: f64, y: f64, z: f64| match turn {
                0 => Vec3::new(x, y, z),
                1 => Vec3::new(z, x, y),
                _ => Vec3::new(y, z, x),
            };
            let at = Frame::new(Point3::ORIGIN, v(1e-8, 0., 1.), v(-1., 0., 1e-8)).unwrap();
            let ring = run(|cx| scx_make::torus(&at, mm(10000.), mm(100.), cx));
            let ring = ring.unwrap().body;
            for side in [1., -1.] {
                for (off, want) in [(100.10006, false), (100.101, true)] {
                    let up = v(0., 0., side);
                    let foot = Point3::ORIGIN + v(-10000. * side, 0., off * side);
                    let across = v(1., 0., 0.);
                    let foot = foot - (across + up.cross(across)) * 0.5;
                    let at = Frame::new(foot, up, across).unwrap();
                    let block = run(|cx| scx_make::block(&at, [mm(1.); 3], cx)).unwrap();
                    let b = run(|cx| boolean(&ring, &block.body, BooleanOp::Union, cx)).unwrap();
                    let torus = |s: &Surface| matches!(s, Surface::Torus(_));
                    assert_eq!(alone(&b.body, torus, 0.1), want, "{turn} {side} {off}");
                }
            }
        }
    }

    /// A hollow in the shape of a ring grows where its faces move into the solid: towards another hollow of the
    /// same block, 0.3 away. A ring that shrinks reaches nothing beside it.
    #[test]
    fn a_hollow_ring_that_grows_reaches_the_next_hollow() {
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0., z), Vec3::Z, Vec3::X).unwrap();
        let at0 = Frame::new(Point3::new(-20., -20., -5.), Vec3::Z, Vec3::X).unwrap();
        let block = run(|cx| scx_make::block(&at0, [mm(60.), mm(40.), mm(10.)], cx)).unwrap();
        let ring = run(|cx| scx_make::torus(&at(0., 0.), mm(10.), mm(3.), cx)).unwrap();
        let ball = run(|cx| scx_make::sphere(&at(15.3, 0.), mm(2.), cx)).unwrap();
        let less = |a: &Brep, b: &Brep| {
            let made = run(|cx| boolean(a, b, BooleanOp::Subtract, cx));
            made.unwrap().body
        };
        let b = less(&less(&block.body, &ring.body), &ball.body);
        let torus = |s: &Surface| matches!(s, Surface::Torus(_));
        assert!(alone(&b, torus, -0.2));
        assert!(!alone(&b, torus, -0.4));
        let loose = run(|cx| boolean(&ring.body, &ball.body, BooleanOp::Union, cx)).unwrap();
        assert!(alone(&loose.body, torus, 0.2));
        assert!(!alone(&loose.body, torus, 0.4));
        assert!(alone(&loose.body, torus, -0.4));
    }

    /// A net counts as a ring only as far as it is proved to be one: with one of its points moved out, by less
    /// than the points are read to and by more, no point of it stands further off the ring than that says.
    #[test]
    fn a_swollen_patch_is_a_ring_only_as_far_as_that_is_proved() {
        let b = on_splines(&cut(Point3::new(2., 0., 0.), Vec3::X));
        let res = b.resolution();
        let read = |s: &Surface| {
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            Ring::of(s, res, Evidence::Whole, budget, stop).unwrap()
        };
        for f in all(&b) {
            for swell in [0., 1e-6, 4e-6, 9e-6, 5e-5, 1e-3] {
                let Surface::Nurbs(net) = b.face(f).unwrap().surface() else {
                    panic!("a net")
                };
                let mut points = net.points().clone();
                let (i, j) = (points.nrows() / 2, points.ncols() / 2);
                let p = Point3::from_array(points.row_mut(i).unwrap()[j]);
                let round = Vec3::new(p.x, p.y, 0.).normalized().unwrap().as_vec();
                let out = (p - (Point3::ORIGIN + round * 10.)).normalized().unwrap();
                points.row_mut(i).unwrap()[j] = (p + out.as_vec() * swell).to_array();
                let knots = [ParamAxis::U, ParamAxis::V].map(|a| net.knot_vector(a).clone());
                let [u, v] = knots;
                let swollen = NurbsSurface::new(u, v, points, net.weights().cloned()).unwrap();
                let swollen = Surface::Nurbs(Arc::new(swollen));
                let Some(ring) = read(&swollen) else {
                    assert!(swell > 0.);
                    continue;
                };
                assert!(swell < 1e-4, "{swell}");
                assert!(ring.off <= res.approx().mm());
                let over = net.domain();
                for k in 0..=400 {
                    let at = |k: usize, d: Extent1d| d.min() + d.length() * k as f64 / 20.;
                    let uv = Point2::new(
                        at(k % 21, over.x_interval()),
                        at((k / 21).min(20), over.y_interval()),
                    );
                    let p = swollen.point(uv) - ring.middle;
                    let high = p.dot(ring.axis);
                    let wide = (p - ring.axis * high).length() - ring.major;
                    let off = (hypot(wide, high) - ring.minor).abs();
                    assert!(off <= ring.off + 1e-12, "{swell}: {off} past {}", ring.off);
                }
            }
        }
    }

    /// The way of a divided ring is told on what it charges, up to the groups and the cuts, whichever face is
    /// first, and on less it is spent.
    #[test]
    fn the_way_of_a_ring_is_paid_for() {
        let own = cut(Point3::new(2., 0., 0.), Vec3::X);
        for b in [on_splines(&own), own] {
            let mut asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(0.5))).collect();
            let distance = asks.iter().copied().collect();
            let grouped = |asks: &[(FaceId, Length)], budget: &mut Budget, stop: &Stop| {
                let axes = axes(&b, asks, budget, stop)?;
                let made = groups(&b, &axes, &distance, budget, stop)?;
                Ok(made.iter().map(|g| g.faces.len()).collect::<Vec<_>>())
            };
            for _ in 0..2 {
                if matches!(b.faces().next().unwrap().surface(), Surface::Torus(_)) {
                    // a torus is no net: nothing of it is read for an axis
                    let mut none = Budget::new(0);
                    assert_eq!(grouped(&asks, &mut none, &Stop::new()), Ok(vec![]));
                } else {
                    let (sizes, _) = bounded(|budget, stop| grouped(&asks, budget, stop));
                    assert_eq!(sizes, [asks.len()]);
                }
                asks.reverse();
            }
            if matches!(b.faces().next().unwrap().surface(), Surface::Torus(_)) {
                let (aside, _) = bounded(|budget, stop| cut_aside(&b, &asks, budget, stop));
                assert!(aside);
            }
        }
        let across = cut(Point3::ORIGIN, Vec3::X);
        let asks: Vec<_> = all(&across).into_iter().map(|f| (f, mm(0.5))).collect();
        let (aside, _) = bounded(|budget, stop| cut_aside(&across, &asks, budget, stop));
        assert!(!aside);
    }
}
