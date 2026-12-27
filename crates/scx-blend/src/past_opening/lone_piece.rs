// Written for solidcorex. Apache-2.0.
//! One picked piece of an edge an opening splits, the piece past the opening not picked (row
//! `PF7443`, Brett D161): the blend ends on the opening's wall, and the part of it that passes
//! beside the opening ends in a flat face.
//!
//! The blend is the undrilled edge's, coming from the pick's far end. Along each line parallel
//! to the edge it stops where it meets the wall; a line that passes beside the opening stops at
//! one plane, the plane that halves the wall's gap on every such line. With `e` the edge's
//! direction and `a` the wall's axis, both unit:
//!
//! - a cylinder: through the axis, normal `e - (a.e) a`;
//! - a cone of half angle `h` and apex `O`: through `O`, normal `cos^2(h) e - (a.e) a`, where
//!   `cos^2(h) > (a.e)^2` (else a line along the edge meets the cone once, or runs along it).
//!
//! So the end grows without a jump from the size at which the blend first passes the opening,
//! and does not depend on where the wall's seam lies.
//!
//! **Where it applies** is decided from the geometry before any blend ([`lone_ends`]): the lines
//! of the blend that miss the wall are those beyond one of the two planes along the edge that
//! touch it, so the section passes beside the opening exactly where a corner of a polygon about
//! the section does. Where every line meets the wall the ordinary blend ends on it, as before.
//!
//! **How it is built** ([`beside_openings`]): the opening is filled, a notch is cut whose near
//! side is the plane, the pick (which now ends on that side) is blended, the notch's material is
//! put back and the opening is cut again. The unpicked piece lies past the notch, so nothing
//! reaches it.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{OpeningWall, PastEnd};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, Face, FaceId, Origin, Origins, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{
    Columns, FIND, MARGIN, Made, Meter, Opened, PastOpening, Quadric, Support, alike, built,
    columns, constant, end_onward, faces_at, faces_of, free_ends, opened_at, plan_over_at,
    slot::Slot, support,
};
use crate::carry_on::{stopped, stops};
use crate::insert::{Blended, InsertError};
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, BlendOptions, Size};

/// Why the end beside an opening is not built ([`InsertError::BesideOpening`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BesideWhy {
    /// The opening's two ends on the edge lie on different walls.
    TwoWalls,
    /// The wall's axis is so near the edge's direction that a line along the edge does not
    /// cross the wall twice.
    AlongTheEdge,
    /// The flat end would lie past the piece beyond the opening, or before the picked one.
    PastThePart,
    /// The blend reaches past the wall's own end: a floor there, or another wall that the same
    /// plane does not halve. The largest size (a radius, a chord or a chamfer's distance) that
    /// stays on the wall.
    WallEnds {
        /// That size.
        fits: Length,
    },
    /// Something of the part stands in the opening.
    NotClear,
    /// Something of the part other than the edge's two faces lies where the flat end would.
    Crowded,
    /// Picked edges of one opening bend both ways, or one's bend is not read.
    MixedBends,
    /// A face about the opening, or the edge, is free-form, and the operation may not read it as
    /// the plane, cylinder, cone or line it could be
    /// ([`scx_brep::op::Settings::disable_geometry_promotion`]).
    FreeForm,
    /// A step gave nothing: a fill, the blend that ends in the flat face, or the cut.
    NotBuilt,
}

impl std::fmt::Display for BesideWhy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TwoWalls => "the opening's two ends lie on different walls",
            Self::AlongTheEdge => "the opening's axis runs too near the edge's direction",
            Self::PastThePart => "the flat end would lie past the pieces of the edge",
            Self::WallEnds { fits } => {
                return write!(
                    f,
                    "the blend reaches past the end of the opening's wall; up to {} mm it does not",
                    fits.mm()
                );
            }
            Self::NotClear => "something stands in the opening",
            Self::Crowded => "something else of the part lies where the flat end would",
            Self::MixedBends => "the picked edges the opening parts do not bend one way",
            Self::FreeForm => {
                "the faces about it are free-form, and reading them as simpler ones is turned off"
            }
            Self::NotBuilt => "a step of it was not built",
        })
    }
}

/// An end of a picked edge at an opening whose far piece is not picked, where the blend passes
/// beside the opening.
#[derive(Debug, Clone)]
pub(crate) struct LoneEnd {
    /// The piece of the edge past the opening.
    next: EdgeId,
    /// The picked edge.
    pub(crate) edge: EdgeId,
    /// Its end at the opening.
    v: VertexId,
    /// The opening's wall there.
    pub(crate) wall: FaceId,
    /// The gap's length along the edge.
    gap: f64,
    /// The end, and the direction on past it.
    at: Point3,
    onward: Vec3,
    /// The flat end's plane: a point and its normal, not unit, `normal . onward > 0`.
    plane: (Point3, Vec3),
    /// The corners of a polygon about the blend's section, from the edge.
    about: Vec<Vec3>,
    /// The far end of the piece past the opening, along `onward` from `at`.
    far: f64,
    /// The edge's two faces cut square to it, and its bend.
    sides: [Side; 2],
    bend: Bend,
    /// Whether the opening is filled first: a flat wall carried on needs none.
    fill: bool,
    /// How near two places about this opening are one ([`allowance`]).
    near: f64,
    /// What of a distance is seen there ([`resolved`]).
    fine: f64,
}

/// How near two places about one opening are taken for one: the document's and the body's
/// resolution, a millionth of the `span` the places lie over (a direction read off a short piece
/// of an edge is no better), and the rounding of coordinates as far out as `at`. Not a share of
/// the whole body's size, which a solid far off would raise past the opening itself.
pub(super) fn allowance(body: &Brep, at: Point3, span: f64, cx: &Cx<'_>) -> f64 {
    let zone = cx.doc.resolution().zone().max(body.resolution().zone());
    zone.mm().max(FIND * span) + super::ROUNDING * at.to_vec().length()
}

/// What of a depth is seen there: the resolution, and the rounding of coordinates over the `span`
/// and as far out as `at`. Unlike [`allowance`] it does not grow with a share of the span: whether
/// a blend passes under a floor is not decided by how long the floor is.
pub(super) fn resolved(body: &Brep, at: Point3, span: f64, cx: &Cx<'_>) -> f64 {
    let zone = cx.doc.resolution().zone().max(body.resolution().zone());
    zone.mm() + super::ROUNDING * (at.to_vec().length() + span)
}

/// The notch that ends the pick at its plane: a prism on `frame` over `sides` and `span`.
#[derive(Debug, Clone)]
pub(super) struct Notch {
    frame: Frame,
    sides: Vec<Segment>,
    span: [f64; 2],
    /// Where the edge's line meets the end's plane, and the plane's normal.
    end: (Point3, Vec3),
    /// A circle on the plane that holds the blend's section: its centre and radius.
    about: (Point3, f64),
    /// The opening's wall, and the pick.
    pub(super) wall: FaceId,
    pub(super) edge: EdgeId,
    /// How near is near about the opening ([`allowance`]), and what is seen there ([`resolved`]).
    pub(super) near: f64,
    fine: f64,
}

impl Notch {
    /// The new faces of `cut`, the filled part less the notch, off the end's plane: a blend
    /// that comes to one is not the undrilled edge's.
    pub(super) fn others(&self, new: &[FaceId], cut: &Brep) -> Vec<FaceId> {
        let on = |f: &FaceId| self.holds(cut, *f);
        new.iter().copied().filter(|f| !on(f)).collect()
    }

    /// Whether the face lies on the end's plane.
    fn holds(&self, body: &Brep, f: FaceId) -> bool {
        let (p, n) = self.end;
        matches!(Quadric::of(body, f), Some(Quadric::Plane { origin, normal })
            if normal.cross(n).length() <= FIND * n.length()
                && ((origin - p).dot(normal)).abs() <= self.near)
    }

    /// Whether nothing of the filled part `cut`, less the notch, but the opening's own rim and the
    /// picked edge's two faces lies on the end's plane as far as the blend's section reaches: no
    /// other opening, boss, rib or thin wall. `flat` are the faces to look at, those of the
    /// notch and, for a flat wall, the wall; `sides` the edge's two faces and `rim` the wall's own
    /// edges, as they are on `cut`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn stands_free(
        &self,
        flat: &[FaceId],
        (sides, rim): (&[FaceId], &[EdgeId]),
        cut: &Brep,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<bool, InsertError> {
        let before = m.budget.used();
        let mut free = false;
        'faces: for &f in flat.iter().filter(|f| self.holds(cut, **f)) {
            let Some(face) = cut.face(f) else { continue };
            free = true;
            for e in face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(scx_brep::Use::edge)
            {
                if rim.contains(&e.id()) || e.fins().any(|x| x.face != f && sides.contains(&x.face))
                {
                    continue;
                }
                let on = [e.id()];
                free = match scx_bodyq::closest_to_point(
                    cut,
                    &[],
                    &on,
                    self.about.0,
                    &mut m.budget,
                    cx.stop,
                ) {
                    Ok(Some(c)) => c.distance.mm() > self.about.1 + self.fine,
                    Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                    Ok(None) | Err(_) => false,
                };
                if !free {
                    break 'faces;
                }
            }
        }
        cx.scratch
            .note_charged(m.budget.used().saturating_sub(before));
        Ok(free)
    }

    /// Its solid.
    pub(super) fn solid(&self, m: &mut Meter, cx: &mut Cx<'_>) -> super::Step<Brep> {
        m.prism(&self.frame, self.sides.clone(), Vec::new(), self.span, cx)
    }
}

/// One of an edge's two faces cut square to it.
#[derive(Debug, Clone, Copy)]
pub(super) enum Side {
    /// A line from the edge: its outward normal.
    Flat(Vec3),
    /// A circle: its centre from the edge, its radius, and 1 where the outward normal points
    /// away from the centre, else -1.
    Arc(Vec3, f64, f64),
}

impl Side {
    /// `q` as this side's cut; `None` for one that is no line or circle all along `e`.
    pub(super) fn of(q: &Quadric, e: Vec3, at: Point3, out: Vec3) -> Option<Self> {
        match *q {
            Quadric::Plane { .. } => Some(Self::Flat(out)),
            Quadric::Cone {
                origin,
                axis,
                radius,
                tan: 0.0,
            } if axis.cross(e).length() <= FIND => {
                let c = origin - at;
                let c = c - e * c.dot(e);
                Some(Self::Arc(
                    c,
                    radius,
                    if c.dot(out) < 0.0 { 1.0 } else { -1.0 },
                ))
            }
            Quadric::Cone { .. } => None,
        }
    }

    /// The point of the side nearest `q`.
    fn foot(&self, q: Vec3) -> Option<Vec3> {
        match *self {
            Self::Flat(n) => Some(q - n * q.dot(n)),
            Self::Arc(c, r, _) => Some(c + Vec3::from((q - c).normalized()?) * r),
        }
    }

    /// The outward normal at the point `p` of the side.
    fn out(&self, p: Vec3) -> Option<Vec3> {
        match *self {
            Self::Flat(n) => Some(n),
            Self::Arc(c, _, s) => Some(Vec3::from((p - c).normalized()?) * s),
        }
    }
}

/// The centre of the ball of radius `r` that touches both sides near the edge, on the material's
/// side of them (`bend` convex) or off it: Newton's steps from the flat sides' answer.
fn ball(sides: &[Side; 2], e: Vec3, r: f64, bend: Bend) -> Option<Vec3> {
    let at = if bend == Bend::Convex { -r } else { r };
    let [s0, s1] = sides;
    let (n0, n1) = (s0.out(Vec3::ZERO)?, s1.out(Vec3::ZERO)?);
    // the point at distances `a`, `b` along the normals `n`, `m`
    let meet = |n: Vec3, a: f64, m: Vec3, b: f64| -> Option<Vec3> {
        let det = e.dot(n.cross(m));
        let q = (m.cross(e) * a + e.cross(n) * b) * (1.0 / det);
        (q.x.is_finite() && q.y.is_finite() && q.z.is_finite()).then_some(q)
    };
    let mut q = meet(n0, at, n1, at)?;
    for _ in 0..50 {
        let (f0, f1) = (s0.foot(q)?, s1.foot(q)?);
        let (m0, m1) = (s0.out(f0)?, s1.out(f1)?);
        let (d0, d1) = (at - (q - f0).dot(m0), at - (q - f1).dot(m1));
        q += meet(m0, d0, m1, d1)?;
        if d0.abs().max(d1.abs()) <= 1e-13 * r {
            return Some(q);
        }
    }
    None
}

/// The corners of a polygon that holds the section of the blend of `size` (its `reach`) along
/// `e`: the edge, the rails, and on a curved side the point where its tangents at the edge and at
/// the rail meet. `None` where the section is not read.
pub(super) fn about(
    sides: &[Side; 2],
    e: Vec3,
    (size, reach): (&Size, f64),
    bend: Bend,
) -> Option<Vec<Vec3>> {
    let rails: [Vec3; 2] = if matches!(size, Size::Radius(_)) {
        let q = ball(sides, e, reach, bend)?;
        [sides[0].foot(q)?, sides[1].foot(q)?]
    } else {
        // from the edge into each side
        let (n0, n1) = (sides[0].out(Vec3::ZERO)?, sides[1].out(Vec3::ZERO)?);
        let away = if bend == Bend::Convex { -1.0 } else { 1.0 };
        let into = |n: Vec3, m: Vec3| -> Option<Vec3> {
            Some(Vec3::from((m - n * m.dot(n)).normalized()?) * away)
        };
        let (d0, d1) = (into(n0, n1)?, into(n1, n0)?);
        let back = if matches!(size, Size::ChordWidth(_)) {
            0.5 * reach / fmath::sin(0.5 * fmath::atan2(d0.cross(d1).length(), d0.dot(d1)))
        } else {
            reach
        };
        // a curved side's rail lies the same way along it: its chord is the distance
        let on = |s: &Side, d: Vec3| match *s {
            Side::Flat(_) => Some(d * back),
            Side::Arc(c, r, _) => {
                let turn = 2.0 * fmath::asin((0.5 * back / r).min(1.0));
                let out: Vec3 = (-c).normalized()?.into();
                Some(c + (out * fmath::cos(turn) + d * fmath::sin(turn)) * r)
            }
        };
        [on(&sides[0], d0)?, on(&sides[1], d1)?]
    };
    let mut out = vec![Vec3::ZERO];
    for (s, rail) in sides.iter().zip(rails) {
        if let Side::Arc(c, r, _) = *s {
            // the tangents at the edge and the rail meet over the chord's middle
            let mid = rail * 0.5 - c;
            let over = mid.length();
            if over.is_nan() || over <= 0.5 * r {
                return None;
            }
            out.push(c + mid * (r * r / (over * over)));
        }
        out.push(rail);
    }
    Some(out)
}

/// The plane that halves the wall `q`'s gap on every line along `e` (the module docs), and the
/// two planes along `e` that touch the wall, each a point and the unit normal away from the lines
/// that meet it. `None` where a line along `e` does not cross the wall twice.
#[allow(clippy::type_complexity)]
fn halved(q: &Quadric, e: Vec3) -> Option<((Point3, Vec3), [(Point3, Vec3); 2])> {
    let Quadric::Cone {
        origin,
        axis,
        radius,
        tan,
    } = *q
    else {
        return None;
    };
    let along = axis.dot(e);
    let across = axis - e * along;
    let square = 1.0 - along * along;
    if tan == 0.0 {
        let off: Vec3 = e.cross(axis).normalized()?.into();
        return (square > FIND).then_some((
            (origin, e - axis * along),
            [(origin + off * radius, off), (origin - off * radius, -off)],
        ));
    }
    let cos2 = 1.0 / (1.0 + tan * tan);
    if cos2 - along * along <= FIND {
        return None;
    }
    let apex = origin - axis * (radius / tan);
    // toward the half of the cone the wall is on, square to the edge
    let u: Vec3 = (across * tan.signum()).normalized()?.into();
    let v = e.cross(u);
    let lean = ((1.0 - cos2) / square).sqrt();
    let side = (1.0 - lean * lean).sqrt();
    Some((
        (apex, e * cos2 - axis * along),
        [(apex, v * side - u * lean), (apex, -(v * side) - u * lean)],
    ))
}

/// The surfaces the faces about an opening are read as: a spline face as the analytic surface it
/// is proved to be.
#[derive(Default)]
pub(crate) struct Forms {
    read: BTreeMap<FaceId, Option<Surface>>,
}

impl Forms {
    /// Whether the face is a spline one.
    pub(super) fn is_net(body: &Brep, f: FaceId) -> bool {
        matches!(body.face(f).map(Face::surface), Some(Surface::Nurbs(_)))
    }

    /// The spline face `f` as the plane, cylinder or cone it is proved to be within the body's
    /// resolution; `None` for any other face, for one that is none of them, and for all where the
    /// operation may not promote geometry ([`Cx::promotes`]).
    fn net(&mut self, body: &Brep, f: FaceId, b: &mut Budget, cx: &Cx<'_>) -> super::Step<Surface> {
        if !cx.promotes() || !Self::is_net(body, f) {
            return Ok(None);
        }
        if let Some(known) = self.read.get(&f) {
            return Ok(known.clone());
        }
        let acc = body.resolution().zone_accuracy();
        let known =
            match scx_bodyq::face_surface(body, f).and_then(|s| s.recognized(acc, b, cx.stop)) {
                Ok(r) => r.filter(|r| r.owed.is_empty()).map(|r| r.surface),
                Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
                Err(_) => None,
            };
        let known = known.filter(|s| Quadric::from_surface(s).is_some());
        self.read.insert(f, known.clone());
        Ok(known)
    }

    /// The face as a plane, cylinder or cone.
    pub(super) fn quadric(
        &mut self,
        body: &Brep,
        f: FaceId,
        b: &mut Budget,
        cx: &Cx<'_>,
    ) -> super::Step<Quadric> {
        Ok(match self.net(body, f, b, cx)? {
            Some(s) => Quadric::from_surface(&s),
            None => Quadric::of(body, f),
        })
    }
}

/// The ends of the picked edges of `asks` at openings the blend passes beside, where the piece
/// past the opening is not picked ([module docs](self)); none where no such end
/// is, or its edge is not asked one constant size. The rest of the call, and its sizes, do not matter.
///
/// Only a straight edge between flat faces, or cylinders along it, is read, and a flat wall
/// leaves nothing to do: the ordinary blend ends on its plane carried on. An end at which another
/// picked edge ends is a corner, a wall the edge's line runs into the material of is a hump, and
/// a round wall that bulges is the part's outline: none is an opening's.
///
/// # Errors
///
/// [`InsertError::BesideOpening`] where the blend passes beside an opening whose wall has no
/// such plane, a spent budget and a stop.
pub(crate) fn lone_ends(
    body: &Brep,
    asks: &[BlendAsk],
    forms: &mut Forms,
    cx: &mut Cx<'_>,
) -> Result<Vec<LoneEnd>, InsertError> {
    let mut budget = cx.budget();
    let found = read_ends(body, asks, forms, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    found
}

/// [`lone_ends`] on `budget`.
fn read_ends(
    body: &Brep,
    asks: &[BlendAsk],
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<LoneEnd>, InsertError> {
    let mut out = Vec::new();
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // each edge's own size: what else the call asks does not matter to its end
    let sizes: BTreeMap<EdgeId, (&Size, f64)> = asks
        .iter()
        .filter_map(|a| Some((a, constant(&a.size)?)))
        .flat_map(|(a, reach)| a.edges.iter().map(move |e| (*e, (&a.size, reach))))
        .collect();
    // an end on one wall besides the edge's two faces, round it or not: read off the topology, so
    // that a blend with no such end pays nothing more
    let mut ends: Vec<(EdgeId, VertexId, [FaceId; 2], FaceId)> = Vec::new();
    ends.extend(
        free_ends(body, &picked)
            .into_iter()
            .filter(|(e, _, _, wall)| sizes.contains_key(e) && may_end_beside(body, *e, *wall)),
    );
    if ends.is_empty() {
        return Ok(out);
    }
    let asked: Vec<EdgeId> = ends
        .iter()
        .map(|x| x.0)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let across = if cx.promotes() {
        scx_bodyq::edges_across_openings
    } else {
        scx_bodyq::edges_across_openings_as_stored
    };
    let past = match across(body, &asked, super::TURN_OVER_ANGLE, budget, cx.stop) {
        Ok(p) => p,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Err(_) => return Ok(out),
    };
    for (e, v, faces, wall) in ends {
        let Some(&(size, reach)) = sizes.get(&e) else {
            continue;
        };
        let Some(past) = past
            .iter()
            .find(|p| p.edge == e)
            .and_then(|p| p.ends.as_ref().ok())
            .and_then(|p| p.iter().find(|x| x.at == v))
        else {
            continue;
        };
        let (PastEnd::Next { length, .. } | PastEnd::NotCrossed { length, .. }) = past.past else {
            continue;
        };
        let Some((at, chord, _)) = end_onward(body, e, v) else {
            continue;
        };
        let near = allowance(body, at, length.mm() + reach, cx);
        let fine = resolved(body, at, length.mm() + reach, cx);
        let bulged = matches!(
            past.past,
            PastEnd::Next {
                wall: OpeningWall::Bulged,
                ..
            }
        );
        let next = match past.past {
            PastEnd::Next {
                edge,
                enters,
                leaves,
                length,
                ..
            } if !picked.contains(&edge) => Some((edge, [enters, leaves], length.mm(), false)),
            // a slot's or a notch's far wall may be another: its piece is found by the gap's length
            PastEnd::NotCrossed { length, .. } => match piece_past(body, e, v, length.mm(), near) {
                Some((far, [enters, leaves])) if !picked.contains(&far) => {
                    let apart = !faces_at(body, enters).contains(&wall);
                    Some((far, [enters, leaves], length.mm(), apart))
                }
                Some(_) => continue,
                None => None,
            },
            _ => continue,
        };
        let Some((next, [enters, leaves], gap, apart)) = next else {
            continue;
        };
        // a straight edge
        let Some(edge) = body.edge(e) else { continue };
        let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let refuse = |why| InsertError::BesideOpening { edge: e, wall, why };
        // (the switch on promotion) what is not stored as a plane, cylinder, cone or line is not
        // read as one
        let unread = !cx.promotes()
            && (!matches!(curve, Curve::Line(_))
                || faces.iter().chain([&wall]).any(|f| Forms::is_net(body, *f)));
        let line = if unread {
            // no more is known of it than its chord; an arc has another where it ends
            let middle = curve.point(interval.evaluate(0.5)) - at;
            (middle.cross(chord).length() <= near + FIND * middle.length()).then_some(chord)
        } else {
            let tol = cx.doc.resolution().approx().mm();
            crate::flat::line_of(curve, *interval, tol).map(|(_, line)| line)
        };
        let Some(line) = line else {
            continue;
        };
        let onward = if line.dot(chord) < 0.0 { -line } else { line };
        // the line runs out of the material through the wall: one it runs into there is no
        // opening's but a hump of the part's own, which the ordinary blend meets
        let outward = match scx_bodyq::outward_normal_near(body, wall, at, budget, cx.stop) {
            Ok(Some(n)) if n.dot(onward) > FIND => n,
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Ok(_) | Err(_) => continue,
        };
        // its two faces, and the section
        let mut sides = Vec::with_capacity(2);
        // a spline face has no foot of its own there: its normal at the edge's middle, the same all
        // along a straight edge of a plane or of a cylinder along it
        let mut nets = Vec::new();
        if faces.iter().any(|f| Forms::is_net(body, *f)) {
            nets = match crate::query::outward(body, e, budget, cx.stop) {
                Ok(n) => n.to_vec(),
                Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                Err(_) => continue,
            };
        }
        for f in faces {
            let out = crate::cliff::outward_at(body, f, at)
                .or_else(|| nets.iter().find(|n| n.0 == f).map(|n| n.1));
            if unread && Forms::is_net(body, f) {
                // its tangent plane at the edge stands for it: the answer is a refusal at most
                sides.extend(out.map(Side::Flat));
                continue;
            }
            let (Some(q), Some(out)) = (forms.quadric(body, f, budget, cx)?, out) else {
                break;
            };
            sides.extend(Side::of(&q, onward, at, out));
        }
        let Ok(sides) = <[Side; 2]>::try_from(sides) else {
            continue;
        };
        let bend = match character(body, e, reach, budget, cx.stop) {
            Ok(Character::Sharp(b)) => b,
            Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
            Ok(_) | Err(_) => continue,
        };
        let Some(about) = about(&sides, onward, (size, reach), bend) else {
            continue;
        };
        if unread {
            if !bulged
                && !square_flat(body, wall, (at, onward), (near, outward))
                && !seen_flat(body, (faces, wall), (at, outward), fine)
                && beside_unread(body, wall, (at, onward), (&about, fine), budget, cx)?
            {
                return Err(refuse(BesideWhy::FreeForm));
            }
            continue;
        }
        let Some(far) = body.vertex(leaves) else {
            continue;
        };
        let far = (far.point() - at).dot(onward);
        let Some(q) = forms.quadric(body, wall, budget, cx)? else {
            // no form to tell from whether the blend passes beside it
            continue;
        };
        if let Quadric::Plane { origin, normal } = q {
            // the plane of a flat wall itself: lines pass beside it under a slot's floor
            let across = normal.dot(onward);
            let mut passes = false;
            for c in &about {
                let on = at + *c + onward * ((origin - at - *c).dot(normal) / across);
                match scx_bodyq::face_contains(body, wall, on, budget, cx.stop) {
                    Ok(on) => passes |= !on,
                    Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
                    // a point beside the face with no foot on it
                    Err(_) => passes = true,
                }
            }
            if passes {
                out.push(LoneEnd {
                    edge: e,
                    next,
                    v,
                    wall,
                    gap,
                    at,
                    onward,
                    plane: (at, normal * across.signum()),
                    about,
                    far,
                    sides,
                    bend,
                    fill: false,
                    near,
                    fine,
                });
            }
            continue;
        }
        // a wall that bulges, as in the valley between two bars, is the part's own outline
        if let Quadric::Cone { origin, axis, .. } = q
            && (at - origin).cross(axis).cross(axis).dot(outward) <= 0.0
        {
            continue;
        }
        let Some((plane, touching)) = halved(&q, onward) else {
            return Err(refuse(BesideWhy::AlongTheEdge));
        };
        // a line that only touches the wall ends on it, and leaves no flat
        let beside = about
            .iter()
            .any(|c| touching.iter().any(|(p, n)| (at + *c - *p).dot(*n) > near));
        if !beside {
            continue;
        }
        // something stands in the opening: the ordinary blend stops by it or runs up to the wall
        let past = [at, at + onward * gap];
        let Quadric::Cone {
            origin,
            axis,
            radius,
            tan,
        } = q
        else {
            continue;
        };
        if !super::looks_clear(
            body,
            (origin, axis, radius, tan),
            past,
            (reach, near),
            true,
            cx,
        )? {
            continue;
        }
        if apart {
            // a stored wall may go on in a spline one, which is not read as it
            let nets = !cx.promotes()
                && faces_at(body, enters)
                    .iter()
                    .any(|f| !faces.contains(f) && Forms::is_net(body, *f));
            return Err(refuse(if nets {
                BesideWhy::FreeForm
            } else {
                BesideWhy::TwoWalls
            }));
        }
        out.push(LoneEnd {
            edge: e,
            next,
            v,
            wall,
            gap,
            at,
            onward,
            plane,
            about,
            far,
            sides,
            bend,
            fill: true,
            near,
            fine,
        });
    }
    Ok(out)
}

/// Whether the free-form `wall` is seen flat and square to the edge that ends at `at` along
/// `onward`: its outward normal `outward` there is the edge's direction, and the ends and middles
/// of its edges lie on the plane. The ordinary blend's own flat end is right at such a wall.
fn square_flat(
    body: &Brep,
    wall: FaceId,
    (at, onward): (Point3, Vec3),
    (near, outward): (f64, Vec3),
) -> bool {
    let level = |p: Point3| (p - at).dot(onward).abs() <= near + FIND * p.distance(at);
    outward.cross(onward).length() <= FIND
        && body.face(wall).is_some_and(|f| {
            f.loops().flat_map(scx_brep::Loop::uses).all(|u| {
                let e = u.edge();
                super::edge_middle(body, e.id()).is_none_or(level)
                    && e.ends()
                        .into_iter()
                        .filter_map(|v| body.vertex(v))
                        .all(|v| level(v.point()))
            })
        })
}

/// Whether the free-form `wall` is seen to lie to the resolution (`fine`: not to a share of the
/// opening's width) on its tangent plane at `at`, of outward normal `outward`, over its whole net and where the face runs on past it, however it leans: the ordinary
/// blend carries such a net on along itself, and ends right on it. A question of what is stored:
/// no plane is made of the net, and none is handed on.
/// Only with one of the edge's `faces` a spline too: between two stored planes the ordinary blend ends
/// square at the foot of such a wall, not on it.
fn seen_flat(
    body: &Brep,
    (faces, wall): ([FaceId; 2], FaceId),
    (at, outward): (Point3, Vec3),
    fine: f64,
) -> bool {
    faces.iter().any(|f| Forms::is_net(body, *f))
        && body.face(wall).is_some_and(|f| {
            f.net_reach().is_some_and(|over| {
                let over =
                    [over.x_interval(), over.y_interval()].map(|i| Ivl::new(i.min(), i.max()));
                scx_surface::net_on_plane(f.surface(), over, (at, outward), fine)
            })
        })
}

/// Whether a line of the blend, along `onward` through a corner `about` its section, is not seen
/// to meet the free-form `wall`. Met on the wall as it is stored, no form read for it.
///
/// # Errors
///
/// A spent budget or a stop.
fn beside_unread(
    body: &Brep,
    wall: FaceId,
    (at, onward): (Point3, Vec3),
    (about, fine): (&[Vec3], f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    // a rail lies on one of the edge's faces, whose border the wall ends at: read just inside, by the
    // resolution there (a share of a wide opening is more than a small blend)
    let n = f64::from(u32::try_from(about.len().max(1)).unwrap_or(u32::MAX));
    let middle = about.iter().fold(Vec3::ZERO, |s, c| s + *c) * (1.0 / n);
    for c in about.iter().filter(|c| c.length() > 0.0) {
        let Some(inward) = (middle - *c).normalized() else {
            return Ok(true);
        };
        let on = at + *c + Vec3::from(inward) * (2.0 * fine);
        match scx_bodyq::face_line_hits(body, wall, on, onward, budget, cx.stop) {
            Ok(hits) if !hits.is_empty() => {}
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Ok(_) | Err(_) => return Ok(true),
        }
    }
    Ok(false)
}

/// Whether a blend of the picked edge `e` could pass beside its end face `wall` and end wrong: any
/// curved one, and a flat one that is not square to the edge (a square one carries on as the
/// ordinary blend's own flat end).
fn may_end_beside(body: &Brep, e: EdgeId, wall: FaceId) -> bool {
    let Some(face) = body.face(wall) else {
        return false;
    };
    let Surface::Plane(p) = face.surface() else {
        return true;
    };
    let ends = body.edge(e).map(|e| e.ends().map(|v| body.vertex(v)));
    let Some([Some(a), Some(b)]) = ends else {
        return false;
    };
    (b.point() - a.point())
        .normalized()
        .is_some_and(|d| Vec3::from(d).cross(p.frame().z().into()).length() > FIND)
}

/// The straight edge that starts `gap` past the end `v` of `e` on its line and leads on, and its
/// two ends, the nearer first.
fn piece_past(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    gap: f64,
    near: f64,
) -> Option<(EdgeId, [VertexId; 2])> {
    let (at, onward, _) = end_onward(body, e, v)?;
    let on = at + onward * gap;
    body.edges().filter(|x| x.id() != e).find_map(|x| {
        let [a, b] = x.ends();
        [(a, b), (b, a)].into_iter().find_map(|(a, b)| {
            let (p, q) = (body.vertex(a)?.point(), body.vertex(b)?.point());
            let run = q - p;
            (p.distance(on) <= near
                && run.dot(onward) > near
                && run.cross(onward).length() <= near + FIND * run.length())
            .then_some((x.id(), [a, b]))
        })
    })
}

/// The plan that fills one wall of an opening ([`LoneEnd::plan`]).
struct Filling {
    plan: PastOpening,
    /// The heights along it past which the wall gives way to `inner`.
    kept: [f64; 2],
    /// The floors, and the walls about the same axis, it gives way to.
    inner: Vec<FaceId>,
}

impl LoneEnd {
    /// The least and greatest height along the axis `(origin, axis)` at which the blend of size
    /// `reach` meets the wall or the end's plane: every line of it at the plane (linear over the
    /// section, so read at the corners about it), and where the axis leans along the edge, up to
    /// `slack` to either side along the line. `None` where the section is not read.
    fn heights(
        &self,
        (size, reach): (&Size, f64),
        (origin, axis): (Point3, Vec3),
        slack: f64,
    ) -> Option<[f64; 2]> {
        let (on, m) = self.plane;
        let half = axis.dot(self.onward).abs() * slack;
        let corners = about(&self.sides, self.onward, (size, reach), self.bend)?;
        Some(
            corners
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], c| {
                    let to = -(self.at + *c - on).dot(m) / m.dot(self.onward);
                    let h = (self.at + *c + self.onward * to - origin).dot(axis);
                    [lo.min(h - half), hi.max(h + half)]
                }),
        )
    }

    /// The fillings of the opening at this end: its wall's, and where the blend reaches past that
    /// wall's end, those of the walls about the same axis farther in. One plane halves the gap of
    /// all of them only where the axis is square to the edge.
    fn fillings(
        &self,
        body: &Brep,
        (size, reach): (&Size, f64),
        cx: &Cx<'_>,
    ) -> Result<Vec<PastOpening>, BesideWhy> {
        // a wall's gap widens away from a cone's apex; the edge's own is the widest a line of the
        // blend meets on a wall that narrows from it, and twice that is past any other here
        let slack = self.gap;
        let Some(Quadric::Cone { origin, axis, .. }) = Quadric::of(body, self.wall) else {
            return Err(BesideWhy::NotBuilt);
        };
        let at = |reach: f64| self.heights((size, reach), (origin, axis), slack);
        let need = at(reach).ok_or(BesideWhy::NotBuilt)?;
        let deep = |f: FaceId| match Quadric::of(body, f) {
            // the heights about another wall of the same axis, from its own origin and way
            Some(Quadric::Cone {
                origin: o, axis: a, ..
            }) => {
                let (way, by) = (a.dot(axis).signum(), (origin - o).dot(a));
                let [x, y] = need.map(|h| by + way * h);
                Some([x.min(y), x.max(y)])
            }
            _ => None,
        };
        let first = self
            .plan(body, self.wall, need, reach, cx)
            .ok_or(BesideWhy::NotBuilt)?;
        let stays =
            |reach: f64| at(reach).is_some_and(|[lo, hi]| lo > first.kept[0] && hi < first.kept[1]);
        if stays(reach) {
            return Ok(vec![first.plan]);
        }
        let square = axis.dot(self.onward).abs() <= FIND;
        let mut out = Vec::new();
        let mut seen = vec![self.wall];
        let mut next = first.inner.clone();
        while let Some(f) = next.pop() {
            if seen.contains(&f) {
                continue;
            }
            seen.push(f);
            let deeper = deep(f)
                .filter(|_| square)
                .and_then(|need| self.plan(body, f, need, reach, cx));
            let Some(deeper) = deeper else {
                // a floor, or a wall the plane does not halve
                let (mut lo, mut hi) = (0.0, reach);
                for _ in 0..40 {
                    let mid = 0.5 * (lo + hi);
                    if stays(mid) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                return Err(BesideWhy::WallEnds {
                    fits: Length::from_mm(lo),
                });
            };
            next.extend(deeper.inner.iter().copied());
            out.push(deeper.plan);
        }
        out.insert(0, first.plan);
        Ok(out)
    }

    /// The notch whose near side is the end's plane ([`Notch`]); `None` where the plane leaves
    /// the edge's pieces within the section.
    fn notch(&self, back: f64) -> Option<Notch> {
        let (e, (on, m)) = (self.onward, self.plane);
        let across = m.dot(e);
        // how far along the edge from its end the plane lies, `c` from the edge
        let to = |c: Vec3| -(self.at + c - on).dot(m) / across;
        let reach = self.about.iter().map(|c| c.length()).fold(0.0, f64::max);
        let half = 2.0 * reach;
        // thin, so that it stays short of whatever the gap's other side holds
        let thick = 0.25 * self.gap;
        let (lo, hi) = self
            .about
            .iter()
            .map(|c| to(*c))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x), h.max(x))
            });
        if !(lo > -back && hi + thick < self.far) {
            return None;
        }
        // the plane runs along one direction square to the edge; the notch is a prism along it
        let lean = m - e * across;
        let y: Vec3 = match lean.normalized().filter(|_| lean.length() > FIND * across) {
            Some(y) => y.into(),
            // square to the edge: any direction, off the edge's own faces
            None => self
                .about
                .iter()
                .fold(Vec3::ZERO, |s, c| s + *c)
                .normalized()?
                .into(),
        };
        let frame = Frame::new(self.at, e.cross(y), e)?;
        let y = Vec3::from(frame.y());
        let (a, b) = (to(y * -half), to(y * half));
        let corners = [[a, -half], [a + thick, -half], [b + thick, half], [b, half]]
            .map(|[x, y]| Point2::new(x, y));
        let sides = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(a, b)| Segment::line(*a, *b))
            .collect();
        let end = self.at + e * to(Vec3::ZERO);
        // about the middle of the section's two farthest corners
        let corners: Vec<Point3> = self
            .about
            .iter()
            .map(|c| self.at + *c + e * to(*c))
            .collect();
        let middle = corners
            .iter()
            .flat_map(|p| corners.iter().map(move |q| (p, q)))
            .max_by(|(a, b), (c, d)| a.distance(**b).total_cmp(&c.distance(**d)))
            .map(|(p, q)| *p + (*q - *p) * 0.5)?;
        let within = corners
            .iter()
            .map(|c| c.distance(middle))
            .fold(0.0, f64::max);
        Some(Notch {
            frame,
            sides,
            span: [-half, half],
            end: (end, m),
            about: (middle, within),
            wall: self.wall,
            edge: self.edge,
            near: self.near,
            fine: self.fine,
        })
    }

    /// The plan that fills the opening at this end: the wall's own solid, along its axis from
    /// where the wall gives way to a floor or to another wall about the same axis, else past the
    /// part, within the edge's faces' material (`both`, a convex edge) or either's, under the
    /// faces the opening comes out through. Where the wall goes on past the heights `need` the blend
    /// lies between, the filling stops short of the rest: the wall there, and its far rim, are not
    /// touched. `None` where a face about the wall is not read.
    fn plan(
        &self,
        body: &Brep,
        on: FaceId,
        need: [f64; 2],
        radius: f64,
        cx: &Cx<'_>,
    ) -> Option<Filling> {
        let (near, both) = (self.near, self.bend == Bend::Convex);
        let [s0, s1] = faces_of(body, self.edge)[..] else {
            return None;
        };
        let Quadric::Cone {
            origin,
            axis,
            radius: rw,
            tan,
        } = Quadric::of(body, on)?
        else {
            return None;
        };
        let height = |p: Point3| (p - origin).dot(axis);
        // past the wall and the blend, however far off the rest of the part lies
        let wall = body.face(on)?;
        let ext = wall.bounding_box()?;
        let (a, b) = (ext.min(), ext.max());
        let margin = MARGIN * radius;
        let (mut lo, mut hi) = (need[0] - margin, need[1] + margin);
        for i in 0..8 {
            let c = Point3::new(
                if i & 1 == 0 { a.x } else { b.x },
                if i & 2 == 0 { a.y } else { b.y },
                if i & 4 == 0 { a.z } else { b.z },
            );
            lo = lo.min(height(c) - margin);
            hi = hi.max(height(c) + margin);
        }
        // the wall's own stretch along the axis
        let (mut from, mut to) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in wall.loops().flat_map(scx_brep::Loop::uses) {
            for v in u.edge().ends() {
                let h = height(body.vertex(v)?.point());
                from = from.min(h);
                to = to.max(h);
            }
        }
        // where it meets a floor or a wall about its own axis: the opening's inside
        let mut inner: Vec<FaceId> = Vec::new();
        let mut kept = [f64::NEG_INFINITY, f64::INFINITY];
        let mut lid_edges: Vec<(FaceId, EdgeId)> = Vec::new();
        for u in wall.loops().flat_map(scx_brep::Loop::uses) {
            let e = u.edge();
            for f in faces_of(body, e.id()) {
                if f == on || f == s0 || f == s1 {
                    continue;
                }
                match rim_height(body, e.id(), f, (origin, axis), near) {
                    Some(h) if (h - from).abs() <= near || (h - to).abs() <= near => {
                        let low = (h - from).abs() <= (h - to).abs();
                        // the outward normal of a floor looks along the wall, an outer face's
                        // away from it
                        let floor = match Quadric::of(body, f)? {
                            Quadric::Plane { .. } => {
                                let on = super::edge_middle(body, e.id())?;
                                let n = crate::cliff::outward_at(body, f, on)?.dot(axis);
                                if low { n > 0.0 } else { n < 0.0 }
                            }
                            Quadric::Cone { .. } => true,
                        };
                        if floor {
                            inner.push(f);
                            if low {
                                lo = h;
                                kept[0] = h;
                            } else {
                                hi = h;
                                kept[1] = h;
                            }
                            continue;
                        }
                        lid_edges.push((f, e.id()));
                    }
                    _ => lid_edges.push((f, e.id())),
                }
            }
        }
        // half the blend's size past what it needs
        let past = 0.5 * radius;
        let mut caps = Vec::new();
        if need[0] - past > from.max(lo) + near {
            lo = need[0] - past;
            caps.push(lo);
        }
        if need[1] + past < to.min(hi) - near {
            hi = need[1] + past;
            caps.push(hi);
        }
        if tan != 0.0 {
            // short of the apex, past the part's own end of the wall
            let apex = -rw / tan;
            if tan > 0.0 {
                lo = lo.max(0.5 * (apex + from));
            } else {
                hi = hi.min(0.5 * (apex + to));
            }
        }
        let at = |h: f64| origin + axis * h;
        let wide = |h: f64| rw + tan * h;
        let most = wide(lo).max(wide(hi));
        // the wall's own seam: another would cut the filled wall where the part's is whole, and
        // the Booleans join the two only by their second walk (`Owed::ScxRetry`, PF1251). A wall
        // whose seam lies off its face, along its rim, say, has the filling's in the opening
        let seamed = wall.loops().flat_map(scx_brep::Loop::uses).any(|u| {
            let e = u.edge().id();
            wall.loops()
                .flat_map(scx_brep::Loop::uses)
                .filter(|w| w.edge().id() == e)
                .count()
                > 1
        });
        let x = match wall.surface() {
            Surface::Cylinder(c) if seamed => c.frame().x().into(),
            Surface::Cone(c) if seamed => c.frame().x().into(),
            _ => {
                let about = self.about.iter().fold(Vec3::ZERO, |s, c| s + *c);
                if both { -about } else { about }
            }
        };
        let frame = Frame::new(at(0.0), axis, x)?;
        let turned = tan != 0.0;
        // a cone is its own solid turned, within a wider disc
        let (disc, levels) = if turned {
            (2.0 * most, [lo - margin, hi + margin])
        } else {
            (rw, [lo, hi])
        };
        let circle = Segment::circle_seamed_at(
            Point2::new(0.0, 0.0),
            disc,
            Point2::new(disc, 0.0),
            Sense::Forward,
        )?;
        let profile = Region::new(vec![circle], Vec::new(), cx.doc.resolution()).ok()?;
        let x = Vec3::from(frame.x());
        let stands = turned.then(|| Support::Turned {
            axis_from: at(lo),
            rim_from: at(lo) + x * wide(lo),
            rim_to: at(hi) + x * wide(hi),
            axis_to: at(hi),
            axis,
            inside: true,
        });
        let y = Vec3::from(frame.y());
        let corners: Vec<Point3> = (0..8)
            .map(|i| {
                let px = if i & 1 == 0 { -disc } else { disc };
                let py = if i & 2 == 0 { -disc } else { disc };
                let h = if i & 4 == 0 { levels[0] } else { levels[1] };
                at(h) + x * px + y * py
            })
            .collect();
        let reach = corners.first()?.distance(*corners.last()?) + margin;
        let supports = [
            support(body, s0, self.at, &corners, reach)?,
            support(body, s1, self.at, &corners, reach)?,
        ];
        let size = a.distance(b).max(self.far);
        let own: Vec<Quadric> = [s0, s1]
            .into_iter()
            .filter_map(|f| Quadric::of(body, f))
            .collect();
        let mut lids = Vec::new();
        let mut seen: Vec<FaceId> = Vec::new();
        for (f, e) in lid_edges {
            if seen.contains(&f) || inner.contains(&f) {
                continue;
            }
            // one the wall meets only past a cap
            let beyond = body.edge(e).is_some_and(|x| match x.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => [lo, hi].iter().any(|cap| {
                    let way = if *cap == lo { -1.0 } else { 1.0 };
                    (0..=8).all(|i| {
                        let h = height(curve.point(interval.evaluate(f64::from(i) / 8.0)));
                        (h - cap) * way > 0.0
                    })
                }),
                scx_brep::EdgeShape::Collapsed => false,
            });
            if beyond {
                continue;
            }
            seen.push(f);
            if Quadric::of(body, f).is_some_and(|q| own.iter().any(|o| o.same(&q, near, size))) {
                continue;
            }
            let on = super::edge_middle(body, e)?;
            lids.push(support(body, f, on, &corners, reach)?);
        }
        // a point of the opening on the filling: past the edge's end, or for a wall farther in on
        // the axis
        let beyond = if on == self.wall {
            self.at + self.onward * (0.5 * self.gap).min(0.25 * radius)
        } else {
            at(0.5 * (from.max(lo) + to.min(hi)))
        };
        let plan = PastOpening {
            frame,
            profile,
            levels,
            stands,
            supports,
            lids,
            beyond,
            tolerance: near,
            walls: vec![on],
            both,
            caps: caps.into_iter().map(|h| (at(h), axis)).collect(),
            rest: inner.clone(),
            gives: kept
                .into_iter()
                .filter(|h| h.is_finite())
                .map(|h| (at(h), axis))
                .collect(),
        };
        Some(Filling { plan, kept, inner })
    }
}

/// The height along `axis` of the edge `e` between a wall about it and the face `f`, where the
/// edge is a circle about the axis and `f` is square to it or about it too; `None` else.
fn rim_height(
    body: &Brep,
    e: EdgeId,
    f: FaceId,
    (origin, axis): (Point3, Vec3),
    near: f64,
) -> Option<f64> {
    let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let about = match Quadric::of(body, f)? {
        Quadric::Plane { normal, .. } => normal.cross(axis).length() <= FIND,
        Quadric::Cone {
            origin: o, axis: a, ..
        } => {
            let off = o - origin;
            a.cross(axis).length() <= FIND && (off - axis * off.dot(axis)).length() <= near
        }
    };
    let h = |t: f64| (curve.point(interval.evaluate(t)) - origin).dot(axis);
    let h0 = h(0.0);
    (about
        && [0.31, 0.5, 0.77, 1.0]
            .iter()
            .all(|t| (h(*t) - h0).abs() <= near))
    .then_some(h0)
}

/// The blend of `asks` that ends at `ends` ([`lone_ends`]) as the module says, and runs across
/// `slots` ([`super::slot::slots`]). `None` where there is no such end and something stands in every
/// slot: the ordinary blend is the answer, chosen before any was made.
///
/// # Errors
///
/// [`InsertError::BesideOpening`] where it is not built, a spent budget, a stop, a step's defect.
pub(crate) fn beside_openings(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (ends, slots, mut forms): (Vec<LoneEnd>, Vec<Slot>, Forms),
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let first = ends.first().map(|l| (l.edge, l.wall, l.v));
    let Some((edge, wall, vertex)) = first.or_else(|| slots.first().map(|s| (s.edge, s.wall, s.v)))
    else {
        return Ok(None);
    };
    let refuse = |why| InsertError::BesideOpening { edge, wall, why };
    // spline faces about the openings on the surfaces they are proved to be: the edges' own, the
    // walls and what the walls meet
    let mut about: BTreeSet<FaceId> = ends
        .iter()
        .flat_map(|l| faces_of(body, l.edge).into_iter().chain([l.wall]))
        .collect();
    let of_slots = slots.iter().flat_map(|s| s.faces().iter().copied());
    about.extend(slots.iter().flat_map(|s| faces_of(body, s.edge)));
    about.extend(of_slots.clone());
    for wall in ends.iter().map(|l| l.wall).chain(of_slots) {
        let rim = body.face(wall).into_iter().flat_map(Face::loops);
        let rim = rim.flat_map(scx_brep::Loop::uses).map(|u| u.edge().id());
        about.extend(rim.flat_map(|e| faces_of(body, e)));
    }
    // one balance from the reading that chose this route on
    let mut meter = Meter::new(cx, spent, true, Some(wall))?;
    let before = meter.used();
    let read: Result<(), InsertError> = about.iter().try_for_each(|f| {
        forms.net(body, *f, &mut meter.budget, cx)?;
        Ok(())
    });
    cx.scratch.note_charged(meter.used().saturating_sub(before));
    read?;
    let with: Vec<(FaceId, Surface)> = forms
        .read
        .iter()
        .filter(|(f, _)| about.contains(f))
        .filter_map(|(f, s)| Some((*f, s.clone()?)))
        .collect();
    if with.is_empty() {
        return on_quadrics(body, asks, opts, (&ends, &slots), &mut meter, cx)?
            .map_err(|(edge, wall, why)| InsertError::BesideOpening { edge, wall, why });
    }
    let tol = cx.doc.resolution().approx().mm();
    let flat = meter.run(
        cx,
        |cx| crate::flat::flatten(body, &with, tol, cx),
        // it charges the scratch itself
        |_| 0,
    )?;
    let (flat, first) = match flat {
        Ok(flat) => flat,
        Err(cause) if matches!(cause.kind(), ErrorKind::Unsupported | ErrorKind::Refused) => {
            return Err(refuse(BesideWhy::NotBuilt));
        }
        Err(cause) => {
            return Err(InsertError::Flatten { vertex, cause });
        }
    };
    let made = on_quadrics(&flat, asks, opts, (&ends, &slots), &mut meter, cx)?
        .map_err(|(edge, wall, why)| InsertError::BesideOpening { edge, wall, why })?;
    let Some(made) = made else { return Ok(None) };
    let Blended {
        done,
        made,
        corners,
    } = made;
    let corners = crate::made_corner::traced(corners, &first);
    let changes = first.then(done.changes, &done.body, |o| o);
    Ok(Some(Blended::new(
        Done::new(done.body, changes, done.report),
        made,
        corners,
    )))
}

/// Sets that the opening of `wall` is filled by edges of this `bend`; `false`, and nothing set,
/// where one of the other is set for it: one filling cannot serve both.
fn bends_one_way(bends: &mut Vec<(FaceId, Bend)>, wall: FaceId, bend: Bend) -> bool {
    let one = bends.iter().all(|(w, b)| *w != wall || *b == bend);
    if one {
        bends.push((wall, bend));
    }
    one
}

/// Whether one of the `plans` fills an opening of one of the `walls`.
fn planned(plans: &[PastOpening], walls: &[FaceId]) -> bool {
    plans
        .iter()
        .any(|p| p.walls.iter().any(|w| walls.contains(w)))
}

/// Takes the pieces past the openings out of the origins of edges that do not lie on them. The
/// filling makes one edge of the pick and the piece past the opening, so each edge of the blend
/// would come from both: a saved pick of the unpicked piece would find the blend's rails.
fn own_pieces(changes: &mut Changes, out: &Brep, body: &Brep, ends: &[LoneEnd]) {
    for (next, near) in ends.iter().map(|l| (l.next, l.near)) {
        let Some(e) = body.edge(next) else { continue };
        let [Some(a), Some(b)] = e
            .ends()
            .map(|v| body.vertex(v).map(scx_brep::Vertex::point))
        else {
            continue;
        };
        // near the piece itself: a length on the way round by `p` would grow with its square
        let run = b - a;
        let on = |p: Point3| {
            let along = ((p - a).dot(run) / run.dot(run)).clamp(0.0, 1.0);
            p.distance(a + run * along) <= near
        };
        let own = |id: EdgeId| {
            super::edge_middle(out, id).is_some_and(on)
                && out.edge(id).is_some_and(|e| {
                    let ends = e.ends().into_iter();
                    ends.filter_map(|v| out.vertex(v)).all(|v| on(v.point()))
                })
        };
        let from = Origin::Edge(next);
        for (id, os) in &mut changes.edges.created {
            if os.contains(from) && !own(*id) {
                *os = Origins::new(os.iter().copied().filter(|o| *o != from).collect());
            }
        }
        for split in changes.edges.split.iter_mut().filter(|s| s.from == next) {
            split.pieces.retain(|p| own(*p));
        }
        // one piece left is that edge with a new name, which its origin says
        changes
            .edges
            .split
            .retain(|s| s.from != next || s.pieces.len() > 1);
        for m in &mut changes.edges.merged {
            if m.taken.contains(&from) && !own(m.survivor) {
                m.taken.retain(|o| *o != from);
            }
        }
    }
}

/// [`beside_openings`] on a body whose faces about the openings are planes, cylinders and cones;
/// `None` as there; the inner error, the end that is not built and why.
#[allow(clippy::type_complexity)]
fn on_quadrics(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (ends, slots): (&[LoneEnd], &[Slot]),
    meter: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Result<Option<Blended>, (EdgeId, FaceId, BesideWhy)>, InsertError> {
    let mark = cx.scratch.owed_mark();
    // the slots both of whose pieces are picked, but one in which something stands: there each
    // piece ends on its wall
    // perf: PF7443: per such slot, a prism, its cuts and two Booleans before the blend
    let mut run_on: Vec<(PastOpening, super::Column)> = Vec::with_capacity(slots.len());
    for s in slots {
        let Some(plan) = s.plan(body) else {
            return Ok(Err((s.edge, s.wall, BesideWhy::NotBuilt)));
        };
        match columns(body, core::slice::from_ref(&plan), true, meter, cx)? {
            Columns::Made(c) => run_on.extend(c.into_iter().map(|c| (plan.clone(), c))),
            Columns::Inapplicable => {}
            Columns::Failed => return Ok(Err((s.edge, s.wall, BesideWhy::NotBuilt))),
        }
    }
    let lone = ends.first().map(|l| (l.edge, l.wall));
    let slot = slots.first().filter(|_| !run_on.is_empty());
    let Some((edge, wall)) = lone.or_else(|| slot.map(|s| (s.edge, s.wall))) else {
        return Ok(Ok(None));
    };
    let ask_of = |e: EdgeId| asks.iter().find(|a| a.edges.contains(&e));
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut near = ends.iter().map(|l| l.near).fold(0.0, f64::max);
    let mut plans: Vec<PastOpening> = Vec::new();
    let mut notches = Vec::with_capacity(ends.len());
    // one filling serves every end on its opening: they bend one way
    let mut bends: Vec<(FaceId, Bend)> = Vec::new();
    for l in ends {
        let length = body
            .edge(l.edge)
            .map(scx_brep::Edge::ends)
            .and_then(|[a, b]| Some(body.vertex(a)?.point().distance(body.vertex(b)?.point())))
            .unwrap_or(0.0);
        let Some(notch) = l.notch(length) else {
            return Ok(Err((l.edge, l.wall, BesideWhy::PastThePart)));
        };
        notches.push(notch);
        if l.fill && !bends_one_way(&mut bends, l.wall, l.bend) {
            return Ok(Err((l.edge, l.wall, BesideWhy::MixedBends)));
        }
        if !l.fill || plans.iter().any(|p| p.walls.contains(&l.wall)) {
            continue;
        }
        let Some((ask, reach)) = ask_of(l.edge).and_then(|a| Some((a, constant(&a.size)?))) else {
            return Ok(Err((l.edge, l.wall, BesideWhy::NotBuilt)));
        };
        match l.fillings(body, (&ask.size, reach), cx) {
            Ok(fillings) => {
                for p in fillings {
                    if !planned(&plans, &p.walls) {
                        plans.push(p);
                    }
                }
            }
            Err(why) => return Ok(Err((l.edge, l.wall, why))),
        }
    }
    // an opening with both its pieces picked alike beside these ends is filled too: one blend
    // across it
    let mut across: Vec<Opened> = Vec::new();
    let mut reaches: Vec<f64> = Vec::new();
    for &e in &picked {
        let Some((ask, reach)) = ask_of(e).and_then(|a| Some((a, constant(&a.size)?))) else {
            continue;
        };
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if ends.iter().any(|l| l.edge == e && l.v == v) {
                continue;
            }
            let shared = |w: FaceId| {
                picked.iter().any(|&o| {
                    o != e
                        && ask_of(o).is_some_and(|a| alike(a, ask))
                        && body.edge(o).is_some_and(|x| {
                            x.ends().into_iter().any(|v| faces_at(body, v).contains(&w))
                        })
                })
            };
            if let Some(o) = opened_at(body, e, v).filter(|o| shared(o.wall)) {
                across.push(o);
                reaches.push(reach);
            }
        }
    }
    for (at, &reach) in across.iter().zip(&reaches) {
        // the filling lies within both faces' material or beside either, by the edge it parts
        let before = meter.used();
        let bend = character(body, at.edge, reach, &mut meter.budget, cx.stop);
        cx.scratch.note_charged(meter.used().saturating_sub(before));
        let bend = match bend {
            Ok(Character::Sharp(b)) => Some(b),
            Ok(_) => None,
            Err(e) => meter.failed(e.kind(), || crate::insert::OverOpeningWhy::Plan(e), cx)?,
        };
        let Some(bend) = bend.filter(|b| bends_one_way(&mut bends, at.wall, *b)) else {
            return Ok(Err((edge, at.wall, BesideWhy::MixedBends)));
        };
        if planned(&plans, &[at.wall]) {
            continue;
        }
        let walls = [at.wall];
        let span = 2.0 * at.radius + reach;
        let by = allowance(body, at.end.0, span, cx);
        near = near.max(by);
        let both = bend == Bend::Convex;
        plans.extend(plan_over_at(
            body, at, &walls, &across, reach, by, span, both, cx,
        ));
    }
    let mut columns = match columns(body, &plans, true, meter, cx)? {
        Columns::Made(c) => c,
        Columns::Inapplicable => {
            return Ok(Err((edge, wall, BesideWhy::NotClear)));
        }
        Columns::Failed => return Ok(Err((edge, wall, BesideWhy::NotBuilt))),
    };
    for (plan, column) in run_on {
        near = near.max(plan.tolerance);
        plans.push(plan);
        columns.push(column);
    }
    let made = Made {
        picked: &picked,
        plans: &plans,
        columns,
        notches: &notches,
        near,
        retry: false,
        parted: true,
        clear: true,
        mark,
    };
    match built(body, asks, opts, made, meter, cx) {
        Ok(done) => Ok(done
            .map(|mut d| {
                own_pieces(&mut d.done.changes, &d.done.body, body, ends);
                Some(d)
            })
            .ok_or((edge, wall, BesideWhy::NotBuilt))),
        Err(InsertError::BesideOpening { edge, wall, why }) => Ok(Err((edge, wall, why))),
        Err(e) => Err(e),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::past_opening::tests::bitten_disc;

    /// No body is known whose one opening parts edges of both bends; the reading refuses one all
    /// the same, whichever comes first.
    #[test]
    fn one_opening_is_not_filled_by_both_bends() {
        let (_, _, wall, other) = bitten_disc(false);
        for [a, b] in [[Bend::Convex, Bend::Concave], [Bend::Concave, Bend::Convex]] {
            let mut bends = Vec::new();
            assert!(bends_one_way(&mut bends, wall, a));
            assert!(bends_one_way(&mut bends, wall, a));
            assert!(!bends_one_way(&mut bends, wall, b));
            assert!(bends_one_way(&mut bends, other, b));
        }
    }
}
