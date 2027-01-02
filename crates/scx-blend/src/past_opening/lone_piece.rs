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
//!   `cos^2(h) > (a.e)^2`.
//!
//! Where `cos^2(h) < (a.e)^2` every line along the edge meets the cone once: none passes beside it,
//! and the ordinary blend ends on it, as far as the wall reaches ([`Beyond::ends_on_cone`]).
//!
//! So the end grows without a jump from the size at which the blend first passes the opening,
//! and does not depend on where the wall's seam lies.
//!
//! **Where it applies** is decided from the geometry before any blend ([`lone_ends`]): the lines
//! of the blend that miss the wall are those beyond one of the two planes along the edge that
//! touch it, so the section passes beside the opening exactly where a corner of a polygon about
//! the section does. Where every line meets the wall the ordinary blend ends on it, as before.
//! It does so too where each line that misses the wall leaves the part through a face that carries
//! the wall on (row `PF10564`, [`Beyond`]): smoothly, as a slot's flat side and its round end, or past
//! a fold where the ordinary blend is known to end on both flats. Past any other fold of a flat
//! wall the blend is refused ([`BesideWhy::Folds`]).
//!
//! **How it is built** ([`beside_openings`]): the opening is filled, a notch is cut whose near
//! side is the plane, the pick (which now ends on that side) is blended, the notch's material is
//! put back and the opening is cut again. The unpicked piece lies past the notch, so nothing
//! reaches it.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::ControlFlow;
use std::sync::Arc;

use scx_bodyq::{OpeningWall, PastEnd};
use scx_brep::op::{Cx, Done, Warning, WarningKind};
use scx_brep::{
    Brep, Changes, EdgeId, Entity, EntityChanges, Face, FaceId, Origin, Origins, Tracked, VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    Column, Columns, FIND, MARGIN, Made, Meter, Opened, PastOpening, Quadric, Support, built,
    columns, constant, end_onward, faces_at, faces_of, free_ends, one_surface, opened_at, pay,
    plan_over_at, slot::Slot, support,
};
use crate::carry_on::{failed, stopped, stops};
use crate::insert::{Blended, InsertError, NoItems};
use crate::narrow_end::BeyondWhy;
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, BlendOptions, Chamfer, CornerKind, EndKind, Size};

pub(crate) mod ledge;

pub(crate) mod level;

/// Why the end beside an opening is not built ([`InsertError::BesideOpening`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BesideWhy {
    /// The opening's two ends on the edge lie on different walls.
    TwoWalls,
    /// The wall runs along the edge: a line along the edge neither crosses it twice nor meets it
    /// once for sure, or an edge of the end leaves so nearly along the picked one that the blend
    /// would take it for the same edge going on, and stop square before it.
    AlongTheEdge,
    /// The flat end would lie past the piece beyond the opening, or before the picked one.
    PastThePart,
    /// The blend reaches past the wall's own end: a floor there, or another wall that the same
    /// plane does not halve. A blend that reaches just to that end stays on the wall.
    WallEnds {
        /// The largest size whose section stays on the first wall, measured as the request's own: a
        /// radius, a chord or a chamfer's distance; for two distances or two offsets the larger one
        /// given, both scaled together; for a distance and an angle the distance on the named face, the
        /// angle kept. It is that wall's limit, no promise that every later step builds; named where one is
        /// shown to build ([`crate::NamedFit`]), else 0.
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
    /// The opening's side goes on in other faces within the blend, past a fold or over more than one
    /// smooth joint, and the ordinary blend is not known to end on all of them.
    Folds,
    /// The opening's floor has a hole or a step down that the blend reaches, or so nearly that it is not
    /// told.
    HoleInFloor,
    /// A step gave nothing: a fill, the blend that ends in the flat face, or the cut.
    NotBuilt,
}

impl std::fmt::Display for BesideWhy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TwoWalls => "the opening's two ends lie on different walls",
            Self::AlongTheEdge => "the opening's axis runs too near the edge's direction",
            Self::PastThePart => "the flat end would lie past the pieces of the edge",
            Self::WallEnds { fits } if fits.mm() <= 0.0 => {
                "the blend reaches past the end of the opening's wall"
            }
            Self::WallEnds { fits } => {
                return write!(
                    f,
                    "the blend reaches past the end of the opening's wall; up to {} mm it does not",
                    fits.mm()
                );
            }
            Self::NotClear => "something stands in the opening",
            Self::Folds => "the opening's side folds or turns too often within the blend",
            Self::Crowded => "something else of the part lies where the flat end would",
            Self::MixedBends => "the picked edges the opening parts do not bend one way",
            Self::FreeForm => {
                "the faces about it are free-form, and reading them as simpler ones is turned off"
            }
            Self::HoleInFloor => {
                "the blend reaches a hole or a step down in the opening's floor, or comes too close to \
                 one to tell"
            }
            Self::NotBuilt => "a step of it was not built",
        })
    }
}

/// An end of a picked edge at an opening whose far piece is not picked, where the blend passes
/// beside the opening.
#[derive(Debug, Clone)]
pub(crate) struct LoneEnd {
    /// The piece of the edge past the opening; `None` at an end past a ledge ([`ledge`]) and at one on a
    /// step ([`level`]).
    next: Option<EdgeId>,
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
    /// The centre and radius of the arc the blend's own section is, where it is one; its chord, or a
    /// curve between the chord and the edge, else.
    ball: Option<(Vec3, f64)>,
    /// The far end of the piece past the opening, along `onward` from `at`.
    far: f64,
    /// The edge's two faces cut square to it, and its bend.
    sides: [Side; 2],
    bend: Bend,
    /// What sets the section's feet, and the size's reach.
    size: (Feet, f64),
    /// Whether the opening is filled first: a flat wall carried on needs none.
    fill: bool,
    /// Whether the end is on a step's face that is made whole first ([`level`]).
    level: bool,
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
    /// The blend's section on the plane.
    section: Outline,
    /// The opening's wall, and the pick.
    pub(super) wall: FaceId,
    pub(super) edge: EdgeId,
    /// How near is near about the opening ([`allowance`]), and what is seen there ([`resolved`]).
    pub(super) near: f64,
    fine: f64,
}

impl Notch {
    /// The plane the pick ends at: a point, the unit normal on past the pick, and how near is near.
    pub(super) fn until(&self) -> Option<(Point3, Vec3, f64)> {
        let (on, normal) = self.end;
        Some((on, normal.normalized()?.into(), self.near))
    }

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
    /// picked edge's two faces comes to the blend's section on the end's plane, or nearer to it than
    /// the resolution: no other opening, boss, rib or thin wall. `flat` are the faces to look at,
    /// those of the notch and, for a flat wall, the wall; `sides` the edge's two faces and `rim` the
    /// wall's own edges, as they are on `cut`.
    ///
    /// The section is the blend's own outline ([`Outline`]), and each edge there is proved apart
    /// from it over its whole length (row `PF11160`). What carries one of the two faces on where a
    /// rail lies at that face's very end starts on the outline: the first stretch of it, proved
    /// within twice the resolution of the rail, is left out, the next is proved apart, and all
    /// that is not proved within [`BY_A_RAIL`] times as far proved as far off as any other edge
    /// ([`parts`]).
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
        let zone = cx.doc.resolution().zone().max(cut.resolution().zone());
        let free = self.nothing_near(flat, (sides, rim), (cut, zone), &mut m.budget, cx.stop);
        // what was spent, on every way out
        cx.scratch
            .note_charged(m.budget.used().saturating_sub(before));
        free.map_err(|kind| stopped(kind, cx))
    }

    /// [`Self::stands_free`], each use, edge about a vertex and enclosure paid from `budget` and
    /// `stop` heard before it is read.
    ///
    /// # Errors
    ///
    /// [`ErrorKind::Exhausted`] and [`ErrorKind::Cancelled`].
    fn nothing_near(
        &self,
        flat: &[FaceId],
        (sides, rim): (&[FaceId], &[EdgeId]),
        (cut, zone): (&Brep, Length),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, ErrorKind> {
        // a wall exactly as thin as the resolution stays, whatever its coordinates round to
        let gap = (2.0 * zone.mm() - self.fine).max(0.0);
        heard(budget, stop, (sides.len() + rim.len()) as u64)?;
        let sides: BTreeSet<FaceId> = sides.iter().copied().collect();
        let rim: BTreeSet<EdgeId> = rim.iter().copied().collect();
        let mut free = false;
        for &f in flat {
            heard(budget, stop, 1)?;
            let Some(face) = cut.face(f).filter(|_| self.holds(cut, f)) else {
                continue;
            };
            free = true;
            for e in face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(scx_brep::Use::edge)
            {
                heard(budget, stop, 1)?;
                if rim.contains(&e.id()) || e.fins().any(|x| x.face != f && sides.contains(&x.face))
                {
                    continue;
                }
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return Ok(false);
                };
                // its ends at a rail, where one of the edge's faces ends
                let mut carries = [false; 2];
                for (carries, v) in carries.iter_mut().zip(e.ends()) {
                    let Some(v) = cut.vertex(v) else { continue };
                    if !self.section.at_a_rail(v.point(), self.fine) {
                        continue;
                    }
                    for x in v.edges() {
                        heard(budget, stop, 1)?;
                        *carries |= x.fins().any(|x| sides.contains(&x.face));
                    }
                }
                let paid = &mut |n| heard(budget, stop, n);
                for (over, near) in parts(curve, *interval, carries, self.fine, paid)? {
                    let gap = Length::from_mm(if near { 0.0 } else { gap });
                    let clear = match self.section.clear_of(curve, over, gap, budget, stop) {
                        Ok(clear) => clear,
                        Err(x) if stops(x.kind()) => return Err(x.kind()),
                        Err(_) => false,
                    };
                    if !clear {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(free)
    }

    /// Its solid.
    pub(super) fn solid(&self, m: &mut Meter, cx: &mut Cx<'_>) -> super::Step<Brep> {
        m.prism(&self.frame, self.sides.clone(), Vec::new(), self.span, cx)
    }
}

/// How many times as far from a rail as what is left out of an edge that carries a face on from there
/// ([`parts`]) the edge may still be nearer to the section than the resolution: it leaves the rail at an
/// angle of a sine of 1/8 or more.
const BY_A_RAIL: f64 = 8.0;

/// `n` units of a walk, `stop` heard before.
fn heard(budget: &mut Budget, stop: &Stop, n: u64) -> Result<(), ErrorKind> {
    stop.check().map_err(|_| ErrorKind::Cancelled)?;
    budget.charge(n).map_err(|_| ErrorKind::Exhausted)
}

/// `interval` of `curve` less what is proved to stay within twice `fine` of its ends that `carry` a
/// face on ([`crate::chain::proved_by`]): the parts that must stand clear of the section, and whether each is still
/// proved within [`BY_A_RAIL`] times that of such an end. An edge that is all left out gives itself
/// whole as one that is not: it is not told from what comes after it.
fn parts(
    curve: &Curve,
    interval: Extent1d,
    carry: [bool; 2],
    fine: f64,
    pay: &mut impl FnMut(u64) -> Result<(), ErrorKind>,
) -> Result<Vec<(Extent1d, bool)>, ErrorKind> {
    let reach = 2.0 * fine;
    let mut left = [[0.0; 2]; 2];
    for (k, left) in left.iter_mut().enumerate() {
        if carry.get(k) == Some(&true) {
            let end = curve.point(interval.evaluate(if k == 1 { 1.0 } else { 0.0 }));
            for (left, reach) in left.iter_mut().zip([reach, BY_A_RAIL * reach]) {
                *left = crate::chain::proved_by(curve, interval, k == 1, (end, reach), pay)?;
            }
        }
    }
    let [[a, near_a], [b, near_b]] = left;
    let over = |from: f64, to: f64| {
        Extent1d::new(interval.evaluate(from), interval.evaluate(to)).filter(|_| from < to)
    };
    let (b, near_b) = (1.0 - b, 1.0 - near_b);
    // no longer than what is left out
    if over(a, b).is_none() {
        return Ok(vec![(interval, false)]);
    }
    if near_a >= near_b {
        return Ok(over(a, b).map(|o| (o, true)).into_iter().collect());
    }
    let of = [
        (a, near_a, true),
        (near_a, near_b, false),
        (near_b, b, true),
    ];
    Ok(of
        .into_iter()
        .filter_map(|(from, to, near)| Some((over(from, to)?, near)))
        .collect())
}

/// The outline of a blend's section on a plane across the edge: along one face from the edge to its
/// rail, along the blend to the other rail, and back.
#[derive(Debug, Clone)]
struct Outline {
    /// The edge and the two rails.
    corners: [Point3; 3],
    /// The three parts, in that order.
    parts: [Part; 3],
}

/// One part of an [`Outline`]: a segment, or a conic arc less than half round.
#[derive(Debug, Clone, Copy)]
struct Part {
    ends: [Point3; 2],
    /// Where an arc's tangents at its ends meet, and the cosine of half its turn.
    bow: Option<(Point3, f64)>,
}

impl Part {
    /// The part and the range of it.
    fn curve(&self) -> Option<(Curve, Extent1d)> {
        let [a, b] = self.ends;
        let Some((top, weight)) = self.bow else {
            let line = scx_curve::Line::through(a, b).ok()?;
            return Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?));
        };
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
        let points = [a, top, b].map(|p| [p.x, p.y, p.z]).to_vec();
        let weights = vec![1.0, weight, 1.0];
        let arc = scx_nurbs::NurbsCurve::new(knots, points, Some(weights)).ok()?;
        Some((Curve::Nurbs(Arc::new(arc)), Extent1d::new(0.0, 1.0)?))
    }

    /// Whether `p`, on the plane, lies between the arc and its chord.
    fn bows_over(&self, p: Point3) -> bool {
        let ([a, b], Some((top, w))) = (self.ends, self.bow) else {
            return false;
        };
        // on the arc `top_share^2 = 4 w^2 a_share b_share`, and more past it
        shares([a, top, b], p).is_some_and(|[x, y, z]| {
            x >= 0.0 && y >= 0.0 && z >= 0.0 && y * y <= 4.0 * w * w * x * z
        })
    }
}

/// `p` as shares of the corners of a triangle on its plane; `None` for one with no area.
fn shares([a, b, c]: [Point3; 3], p: Point3) -> Option<[f64; 3]> {
    let n = (b - a).cross(c - a);
    let area = n.dot(n);
    (area > 0.0).then(|| [(b, c), (c, a), (a, b)].map(|(q, r)| (q - p).cross(r - p).dot(n) / area))
}

impl Outline {
    /// Whether `p` is within `near` of a rail.
    fn at_a_rail(&self, p: Point3, near: f64) -> bool {
        let [_, r0, r1] = self.corners;
        r0.distance(p).min(r1.distance(p)) <= near
    }

    /// Whether `p`, on the plane and not on the outline, lies inside: the triangle of the corners,
    /// changed by each arc's bow.
    fn holds(&self, p: Point3) -> bool {
        let within = shares(self.corners, p).is_some_and(|s| s.iter().all(|x| *x >= 0.0));
        self.parts
            .iter()
            .fold(within, |within, part| within != part.bows_over(p))
    }

    /// Whether `curve` over `interval`, on the plane, is proved to stay outside and `gap` away.
    fn clear_of(
        &self,
        curve: &Curve,
        interval: Extent1d,
        gap: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, scx_curve::CurveError> {
        for part in &self.parts {
            let Some((own, over)) = part.curve() else {
                return Ok(false);
            };
            if !own.proved_apart_within(over, curve, interval, gap, budget, stop)? {
                return Ok(false);
            }
        }
        // apart from the outline it is all inside or all outside
        Ok(!self.holds(curve.point(interval.evaluate(0.5))))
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
    pub(super) fn out(&self, p: Vec3) -> Option<Vec3> {
        match *self {
            Self::Flat(n) => Some(n),
            Self::Arc(c, _, s) => Some(Vec3::from((p - c).normalized()?) * s),
        }
    }
}

/// The point near the edge that stands `off` each side, on the material's side of them (`bend`
/// convex) or off it: the centre of a ball that touches both, where the two are one length. Newton's
/// steps from the flat sides' answer.
fn stands_off(sides: &[Side; 2], e: Vec3, off: [f64; 2], bend: Bend) -> Option<Vec3> {
    let [a0, a1] = off.map(|r| if bend == Bend::Convex { -r } else { r });
    let r = off[0].abs().max(off[1].abs());
    let [s0, s1] = sides;
    let (n0, n1) = (s0.out(Vec3::ZERO)?, s1.out(Vec3::ZERO)?);
    // the point at distances `a`, `b` along the normals `n`, `m`
    let meet = |n: Vec3, a: f64, m: Vec3, b: f64| -> Option<Vec3> {
        let det = e.dot(n.cross(m));
        let q = (m.cross(e) * a + e.cross(n) * b) * (1.0 / det);
        (q.x.is_finite() && q.y.is_finite() && q.z.is_finite()).then_some(q)
    };
    let mut q = meet(n0, a0, n1, a1)?;
    for _ in 0..50 {
        let (f0, f1) = (s0.foot(q)?, s1.foot(q)?);
        let (m0, m1) = (s0.out(f0)?, s1.out(f1)?);
        let (d0, d1) = (a0 - (q - f0).dot(m0), a1 - (q - f1).dot(m1));
        q += meet(m0, d0, m1, d1)?;
        if d0.abs().max(d1.abs()) <= 1e-13 * r {
            return Some(q);
        }
    }
    None
}

/// What sets the two feet of a blend's section on the sides of its edge, the same all along it: the
/// lengths of its size as shares of the size's reach, in the order of the sides.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Feet {
    /// The feet of the point that stands these off the sides: a ball's centre, or the point a
    /// chamfer by its offsets, or a conic between two distances, is held by.
    Off([f64; 2]),
    /// Each foot the chord of this length from the edge, along its side.
    Along([f64; 2]),
    /// Equally far from the edge, the reach between them.
    Apart,
    /// The foot on side `on` the reach from the edge, along that side; the other where the line that
    /// leaves it at `angle` to that side, seen from the edge, meets the other side.
    Angled { angle: f64, on: usize },
}

impl Feet {
    /// The feet of `ask` at its edge `edge` along `e`, whose faces `faces` have the sides `sides`, and
    /// the reach: a radius, a chord, a chamfer's distance or the larger of its two. `None` for a size
    /// that varies, and one that gives no section there: the blend itself says why.
    pub(super) fn of(
        ask: &BlendAsk,
        edge: EdgeId,
        faces: [FaceId; 2],
        sides: &[Side; 2],
    ) -> Option<(Self, f64)> {
        if let Some(reach) = constant(&ask.size) {
            let feet = match ask.size {
                Size::Radius(_) => Self::Off([1.0; 2]),
                Size::ChordWidth(_) => Self::Apart,
                _ => Self::Along([1.0; 2]),
            };
            return Some((feet, reach));
        }
        let Size::Chamfer(chamfer) = ask.size else {
            return None;
        };
        let reach = match chamfer {
            Chamfer::Equal(d) | Chamfer::DistanceAngle { distance: d, .. } => d.mm(),
            Chamfer::Distances { first, second, .. } | Chamfer::Offsets { first, second, .. } => {
                first.mm().max(second.mm())
            }
        };
        let [d0, d1] = into(sides, Bend::Concave)?;
        let wedge = fmath::atan2(d0.cross(d1).length(), d0.dot(d1));
        // read for its errors too: a size that gives none is the blend's to refuse
        let at = ask.size.at_wedge(edge, faces, wedge, ask.section).ok()?;
        let share = |lengths: [f64; 2]| lengths.map(|l| l / reach);
        let feet = match chamfer {
            _ if !ask.size.held_law(ask.section) => Self::Off(share(at.offsets)),
            Chamfer::DistanceAngle { angle, along, .. } => Self::Angled {
                angle,
                on: usize::from(faces[0] != along),
            },
            _ => Self::Along(share(at.setbacks)),
        };
        Some((feet, reach))
    }
}

/// How far the blend of `size` reaches, about whose section `about` stands: at an angle its other foot
/// may lie many times its distance off.
pub(super) fn widest((feet, reach): (Feet, f64), about: &[Vec3]) -> f64 {
    match feet {
        Feet::Angled { .. } => about.iter().map(|c| c.length()).fold(reach, f64::max),
        _ => reach,
    }
}

/// The directions from the edge into each side, square to the edge.
fn into(sides: &[Side; 2], bend: Bend) -> Option<[Vec3; 2]> {
    let (n0, n1) = (sides[0].out(Vec3::ZERO)?, sides[1].out(Vec3::ZERO)?);
    let away = if bend == Bend::Convex { -1.0 } else { 1.0 };
    let into = |n: Vec3, m: Vec3| -> Option<Vec3> {
        Some(Vec3::from((m - n * m.dot(n)).normalized()?) * away)
    };
    Some([into(n0, n1)?, into(n1, n0)?])
}

/// The point of `side` the chord `back` from the edge, `d` the way into the side there: a curved side's
/// rail lies the same way along it.
fn along(side: &Side, d: Vec3, back: f64) -> Option<Vec3> {
    match *side {
        Side::Flat(_) => Some(d * back),
        Side::Arc(c, r, _) => {
            let turn = 2.0 * fmath::asin((0.5 * back / r).min(1.0));
            let out: Vec3 = (-c).normalized()?.into();
            Some(c + (out * fmath::cos(turn) + d * fmath::sin(turn)) * r)
        }
    }
}

/// Where the line from the foot `from` on the side `near` first meets the side `far`, leaving `near` at
/// `angle` to its tangent there toward the edge, into the blend.
fn across_at([near, far]: [&Side; 2], from: Vec3, angle: f64, bend: Bend) -> Option<Vec3> {
    let n = near.out(from)?;
    let back: Vec3 = (n * from.dot(n) - from).normalized()?.into();
    let within = if bend == Bend::Convex { -n } else { n };
    let way = back * fmath::cos(angle) + within * fmath::sin(angle);
    let run = match *far {
        Side::Flat(m) => -from.dot(m) / way.dot(m),
        Side::Arc(c, r, _) => {
            let (half, over) = ((from - c).dot(way), (from - c).length_squared() - r * r);
            let root = (half * half - over).sqrt();
            [-half - root, -half + root]
                .into_iter()
                .filter(|t| *t > 0.0)
                .fold(f64::NAN, f64::min)
        }
    };
    (run.is_finite() && run > 0.0).then(|| from + way * run)
}

/// The corners of a polygon that holds the section of the blend whose `feet` lie so (at its `reach`)
/// along `e`: the edge, the rails, and on a curved side the point where its tangents at the edge and at
/// the rail meet. `None` where the section is not read.
pub(super) fn about(
    sides: &[Side; 2],
    e: Vec3,
    (feet, reach): (Feet, f64),
    bend: Bend,
) -> Option<Vec<Vec3>> {
    let [s0, s1] = sides;
    let rails: [Vec3; 2] = if let Feet::Off(off) = feet {
        let q = stands_off(sides, e, off.map(|r| r * reach), bend)?;
        [s0.foot(q)?, s1.foot(q)?]
    } else {
        let [d0, d1] = into(sides, bend)?;
        match feet {
            Feet::Angled { angle, on: 0 } => {
                let from = along(s0, d0, reach)?;
                [from, across_at([s0, s1], from, angle, bend)?]
            }
            Feet::Angled { angle, .. } => {
                let from = along(s1, d1, reach)?;
                [across_at([s1, s0], from, angle, bend)?, from]
            }
            Feet::Apart => {
                let half = 0.5 * fmath::atan2(d0.cross(d1).length(), d0.dot(d1));
                let back = 0.5 * reach / fmath::sin(half);
                [along(s0, d0, back)?, along(s1, d1, back)?]
            }
            Feet::Along([b0, b1]) => [along(s0, d0, b0 * reach)?, along(s1, d1, b1 * reach)?],
            Feet::Off(_) => return None,
        }
    };
    let mut out = vec![Vec3::ZERO];
    for (s, rail) in sides.iter().zip(rails) {
        if let Side::Arc(c, r, _) = *s {
            out.push(bow([Vec3::ZERO, rail], c, r)?.0);
        }
        out.push(rail);
    }
    Some(out)
}

/// Where the tangents at the `ends` of an arc of radius `r` about `c` meet, over the chord's middle,
/// and the cosine of half its turn. `None` for an arc of near half a turn or more.
fn bow([a, b]: [Vec3; 2], c: Vec3, r: f64) -> Option<(Vec3, f64)> {
    let mid = (a + b) * 0.5 - c;
    let over = mid.length();
    (over > 0.5 * r).then(|| (c + mid * (r * r / (over * over)), over / r))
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
    pub(super) fn net(
        &mut self,
        body: &Brep,
        f: FaceId,
        b: &mut Budget,
        cx: &Cx<'_>,
    ) -> super::Step<Surface> {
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
    let mut unread = Vec::new();
    let found = read_ends(body, asks, forms, &mut unread, &mut budget, cx);
    cx.scratch.note_charged(budget.uncounted());
    if found.is_ok() {
        for (edge, wall) in unread {
            cx.scratch.note_warning(Warning {
                entity: Entity::Edge(edge),
                kind: WarningKind::BlendEndUnread { wall },
            });
        }
    }
    found
}

/// [`lone_ends`] on `budget`.
fn read_ends(
    body: &Brep,
    asks: &[BlendAsk],
    forms: &mut Forms,
    unsure: &mut Vec<(EdgeId, FaceId)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<LoneEnd>, InsertError> {
    let mut out = Vec::new();
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // each edge's own size: what else the call asks does not matter to its end
    let asked_of: BTreeMap<EdgeId, &BlendAsk> = asks
        .iter()
        .filter(|a| !matches!(a.size, Size::Law(_)))
        .flat_map(|a| a.edges.iter().map(move |e| (*e, a)))
        .collect();
    // an end on one wall besides the edge's two faces, round it or not: read off the topology, so
    // that a blend with no such end pays nothing more
    let mut ends: Vec<(EdgeId, VertexId, [FaceId; 2], FaceId)> = Vec::new();
    ends.extend(
        free_ends(body, &picked)
            .into_iter()
            .filter(|(e, _, _, wall)| asked_of.contains_key(e) && may_end_beside(body, *e, *wall)),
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
    // what lies past each end, and what is picked, looked up rather than searched for at every end
    let mut past_of: BTreeMap<(EdgeId, VertexId), PastEnd> = BTreeMap::new();
    for p in &past {
        pay(1, budget, cx)?;
        for x in p.ends.iter().flatten() {
            past_of.entry((p.edge, x.at)).or_insert(x.past);
        }
    }
    let mut taken: BTreeSet<EdgeId> = BTreeSet::new();
    for e in &picked {
        pay(1, budget, cx)?;
        taken.insert(*e);
    }
    for (e, v, faces, wall) in ends {
        pay(1, budget, cx)?;
        let Some(&ask) = asked_of.get(&e) else {
            continue;
        };
        let reach = ask.size.scale().mm();
        let Some(&past) = past_of.get(&(e, v)) else {
            continue;
        };
        let (PastEnd::Next { length, .. } | PastEnd::NotCrossed { length, .. }) = past else {
            continue;
        };
        let Some((at, chord, _)) = end_onward(body, e, v) else {
            continue;
        };
        let near = allowance(body, at, length.mm() + reach, cx);
        let fine = resolved(body, at, length.mm() + reach, cx);
        let bulged = matches!(
            past,
            PastEnd::Next {
                wall: OpeningWall::Bulged,
                ..
            }
        );
        let next = match past {
            PastEnd::Next {
                edge,
                enters,
                leaves,
                length,
                ..
            } if !taken.contains(&edge) => Some((edge, [enters, leaves], length.mm(), false)),
            // a slot's or a notch's far wall may be another: its piece is found by the gap's length
            PastEnd::NotCrossed { length, .. } => {
                let gap = length.mm();
                match piece_past(body, (e, v), (gap, near), budget, cx)? {
                    Some((far, [enters, leaves])) if !taken.contains(&far) => {
                        let apart = !any_face_at(body, enters, |f| f == wall, budget, cx)?;
                        Some((far, [enters, leaves], gap, apart))
                    }
                    Some(_) => continue,
                    None => None,
                }
            }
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
        let Some(size) = Feet::of(ask, e, faces, &sides) else {
            continue;
        };
        let Some(about) = about(&sides, onward, size, bend) else {
            continue;
        };
        let ball = match ask.size {
            Size::Radius(_) if ask.section == Section::Circle => {
                stands_off(&sides, onward, [reach; 2], bend).map(|c| (c, reach))
            }
            _ => None,
        };
        let far = body.vertex(leaves).map(|v| (v.point() - at).dot(onward));
        let back = edge.ends().map(|v| body.vertex(v)).into_iter().flatten();
        let back = back.map(|v| (v.point() - at).dot(onward));
        let opening = Beyond {
            edge: e,
            wall,
            sides: faces,
            section: sides,
            round: matches!(ask.size, Size::Radius(_)),
            at,
            onward,
            run: [back.fold(0.0, f64::min), far.unwrap_or(gap) - near],
            near,
            fine,
        };
        if unread {
            if !bulged && !square_flat(body, wall, (at, onward), (near, outward)) {
                // one reading of the lines decides, each on the faces as they are stored: which leave
                // the part through the wall, and which of the others through a face that carries it on
                let off = opening.off_the_wall(body, &about, &about, budget, cx)?;
                // the edge's own line ends on the wall whatever is read there
                let missed = off.iter().any(|l| !l.unread && l.corner.length() > 0.0);
                let carry = if off.is_empty() {
                    Carry::Faces
                } else {
                    opening.carry(body, &about, off, true, budget, cx)?
                };
                if carry != Carry::Faces {
                    // the ordinary blend ends on the wall itself, and carried on along itself
                    let flat = seen_flat(body, (faces, wall), (at, outward), fine, budget, cx)?;
                    if missed && !flat {
                        return Err(refuse(BesideWhy::FreeForm));
                    }
                    if carry == Carry::Folds {
                        return Err(refuse(BesideWhy::Folds));
                    }
                    if carry == Carry::Unread || !flat {
                        // not each line shown to leave the part, nor to pass beside the opening
                        unsure.push((e, wall));
                    }
                }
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
            let mut off = Vec::new();
            for c in &about {
                let on = at + *c + onward * ((origin - at - *c).dot(normal) / across);
                match scx_bodyq::face_contains(body, wall, on, budget, cx.stop) {
                    Ok(true) => {}
                    Ok(false) => off.push(*c),
                    // beside the face, with no foot on it
                    Err(x) => {
                        failed(x, e, cx)?;
                        off.push(*c);
                    }
                }
            }
            let carry = if off.is_empty() {
                Carry::Faces
            } else {
                let off = opening.off_the_wall(body, &about, &off, budget, cx)?;
                opening.carry(body, &about, off, true, budget, cx)?
            };
            match carry {
                Carry::Faces | Carry::Passes => {}
                Carry::Folds => return Err(refuse(BesideWhy::Folds)),
                Carry::Unread => unsure.push((e, wall)),
            }
            if carry != Carry::Faces {
                out.push(LoneEnd {
                    edge: e,
                    next: Some(next),
                    v,
                    wall,
                    gap,
                    at,
                    onward,
                    plane: (at, normal * across.signum()),
                    about,
                    ball,
                    far,
                    sides,
                    bend,
                    size,
                    fill: false,
                    level: false,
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
            // a cone every line of the blend meets once: the ordinary blend ends on it
            if !crate::plan::runs_on_beside(body, e, v) {
                match opening.ends_on_cone(body, &q, (size, bend), budget, cx)? {
                    Some(fits) if fits >= reach => continue,
                    Some(fits) if fits > 0.0 => {
                        let fits = Length::from_mm(fits);
                        return Err(refuse(BesideWhy::WallEnds { fits }));
                    }
                    _ => {}
                }
            }
            return Err(refuse(BesideWhy::AlongTheEdge));
        };
        // a line that only touches the wall ends on it, and leaves no flat
        let off: Vec<Vec3> = about
            .iter()
            .filter(|c| touching.iter().any(|(p, n)| (at + **c - *p).dot(*n) > near))
            .copied()
            .collect();
        if off.is_empty() {
            continue;
        }
        // past a fold, as a countersink's barrel, the flat end stands with the walls farther in
        let off = opening.off_the_wall(body, &about, &off, budget, cx)?;
        match opening.carry(body, &about, off, false, budget, cx)? {
            Carry::Faces => continue,
            Carry::Folds => return Err(refuse(BesideWhy::Folds)),
            Carry::Unread => unsure.push((e, wall)),
            Carry::Passes => {}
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
            (widest(size, &about), near),
            true,
            budget,
            cx,
        )? {
            continue;
        }
        if apart {
            // a stored wall may go on in a spline one, which is not read as it
            let other_net = |f| !faces.contains(&f) && Forms::is_net(body, f);
            let nets = !cx.promotes() && any_face_at(body, enters, other_net, budget, cx)?;
            return Err(refuse(if nets {
                BesideWhy::FreeForm
            } else {
                BesideWhy::TwoWalls
            }));
        }
        out.push(LoneEnd {
            edge: e,
            next: Some(next),
            v,
            wall,
            gap,
            at,
            onward,
            plane,
            about,
            ball,
            far,
            sides,
            bend,
            size,
            fill: true,
            level: false,
            near,
            fine,
        });
    }
    Ok(out)
}

/// The opening at the end `at` of a picked edge, as the blend's lines meet it past the edge's own
/// `wall` (row `PF10564`). A slot's wall may end where its round end or another flat takes over: a
/// line that leaves the part there ends there, as one on the wall does.
///
/// **Its faces** are reached from the wall over shared edges, the edge's own two left out. One that
/// runs the whole length of the edge, as the part's back, is not walked past, nor is a level floor:
/// what a line under it comes to behind it is another end than the wall's.
///
/// **A line leaves the part** through a face where it crosses it outward, between the pick's own
/// start and the far end of the edge's next piece. Touching a face, running along it or a face with
/// no box to read tells nothing.
///
/// **The ordinary blend ends on both faces** where they meet at the pin's fillet tangency (10
/// degrees) or less, but for a chamfer that comes to a third face so: it can end short there. At a
/// sharper fold of two flats ([`Self::ends_on_both`]):
/// - ahead of the pick's end, where the blend's cap past a narrow end face lies on the face beyond
///   ([`crate::narrow_end`], rule 1), or past a fold that turns away from it no cap is set, or one
///   that lies past every line's end;
/// - behind it, where the fold turns away from the blend and the wall's plane carried on, where the
///   blend's solid ends, still lies in the opening, not in the material past it.
struct Beyond {
    edge: EdgeId,
    wall: FaceId,
    /// The edge's two faces: no wall of the opening.
    sides: [FaceId; 2],
    /// Those faces' cuts square to the edge.
    section: [Side; 2],
    round: bool,
    at: Point3,
    onward: Vec3,
    /// Where along `onward` from `at` a line may leave the part through the opening.
    run: [f64; 2],
    near: f64,
    fine: f64,
}

/// What carries the lines of a blend that miss an opening's wall ([`Beyond::carry`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Carry {
    /// Faces the ordinary blend ends on.
    Faces,
    /// Faces of the opening, one of them past a fold or a second joint it is not known to follow.
    Folds,
    /// Nothing: a line passes beside the opening, or under it.
    Passes,
    /// Not told.
    Unread,
}

/// A line of the blend not shown to leave the part so far.
#[derive(Debug, Clone, Copy)]
struct Pending {
    /// Its corner of the section, from the edge.
    corner: Vec3,
    /// A point on it.
    on: Point3,
    /// Whether a face, the wall or one that carries it on, did not tell: it may leave there.
    unread: bool,
}

/// How a line along the edge meets one face.
enum Meets {
    /// It leaves the part there.
    Leaves(Point3),
    /// It does not.
    Not,
    /// It touches the face, or may run along it.
    Unread,
}

/// A face of the opening come to over the edge `over` from the face `from`, `folds` sharp edges from
/// the wall.
#[derive(Clone, Copy)]
struct Reached {
    face: FaceId,
    from: FaceId,
    over: EdgeId,
    folds: u8,
}

impl Beyond {
    /// What carries the `lines` that are not shown to leave the part through the wall
    /// ([`Self::off_the_wall`]), of the section `about`; past a sharp edge only where `folds` are asked.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop and a defect of a query.
    // perf: only where a line misses the wall: a unit an edge of each face walked, a box and two
    // normals a face beside one, a line search a corner and a face near the blend's lines, and with
    // promotion off at a fold, the control points of four nets
    fn carry(
        &self,
        body: &Brep,
        about: &[Vec3],
        mut lines: Vec<Pending>,
        folds: bool,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Carry, InsertError> {
        // each is on the wall's own border, and ends on the wall as soon as it is read inside
        if lines.is_empty() {
            return Ok(Carry::Passes);
        }
        let stretch = about
            .iter()
            .flat_map(|c| self.run.map(|t| self.at + *c + self.onward * t));
        let Some(stretch) = Extent3d::hull(stretch).and_then(|b| b.expanded(self.near)) else {
            return Ok(Carry::Unread);
        };
        let mut unread = false;
        let mut seen: BTreeSet<FaceId> = self.sides.into_iter().chain([self.wall]).collect();
        // the faces carried on smoothly are walked first: a face come to both ways is one of them
        let mut next = vec![(self.wall, 0, 0_u32)];
        let mut third = false;
        let mut sharp: std::collections::VecDeque<Reached> = std::collections::VecDeque::new();
        let mut past: Vec<(Reached, Point3, Point3)> = Vec::new();
        while !lines.is_empty() {
            let (f, folded, joints) = if let Some(at) = next.pop() {
                at
            } else if let Some(r) = sharp.pop_front() {
                if !seen.insert(r.face) {
                    continue;
                }
                let mut left = Vec::with_capacity(lines.len());
                for mut l in lines {
                    match self.meets(body, r.face, l.on, budget, cx)? {
                        Meets::Leaves(p) => {
                            past.push((r, l.on, p));
                            continue;
                        }
                        Meets::Not => {}
                        Meets::Unread => l.unread = true,
                    }
                    left.push(l);
                }
                lines = left;
                if !self.local(body, r.face) {
                    continue;
                }
                (r.face, r.folds, 0)
            } else {
                break;
            };
            let Some(face) = body.face(f) else { continue };
            for u in face.uses() {
                Self::charge(budget, cx)?;
                let over = u.edge();
                for fin in over.fins() {
                    Self::charge(budget, cx)?;
                    let g = fin.face;
                    if seen.contains(&g) {
                        continue;
                    }
                    let Some(b) = body.face(g).and_then(Face::bounding_box) else {
                        unread = true;
                        seen.insert(g);
                        continue;
                    };
                    if b.are_disjoint(&stretch, 0.0) {
                        seen.insert(g);
                        continue;
                    }
                    // a face carries on the one before it where that one still faces along the edge,
                    // not past a level floor the lines pass under
                    let Some((p, n)) = self.over(body, over, f, budget, cx)? else {
                        unread = true;
                        continue;
                    };
                    if n.dot(self.onward) <= FIND {
                        continue;
                    }
                    if !self.smooth(body, (p, n), g, budget, cx)? {
                        if folds {
                            sharp.push_back(Reached {
                                face: g,
                                from: f,
                                over: over.id(),
                                folds: folded + 1,
                            });
                        }
                        continue;
                    }
                    seen.insert(g);
                    let mut left = Vec::with_capacity(lines.len());
                    for mut l in lines {
                        match self.meets(body, g, l.on, budget, cx)? {
                            Meets::Leaves(p) => {
                                if folded > 0 {
                                    let r = Reached {
                                        face: g,
                                        from: f,
                                        over: over.id(),
                                        folds: folded + 1,
                                    };
                                    past.push((r, l.on, p));
                                }
                                third |= joints > 0;
                                continue;
                            }
                            Meets::Not => {}
                            Meets::Unread => l.unread = true,
                        }
                        left.push(l);
                    }
                    lines = left;
                    next.push((g, folded, joints + 1));
                }
            }
        }
        if !lines.is_empty() {
            unread |= lines.iter().any(|l| l.unread);
            return Ok(if unread { Carry::Unread } else { Carry::Passes });
        }
        for (r, on, p) in past {
            if !(r.folds == 1
                && r.from == self.wall
                && self.ends_on_both(body, r, (on, p), about, budget, cx)?)
            {
                return Ok(Carry::Folds);
            }
        }
        if third && !self.round {
            return Ok(Carry::Folds);
        }
        Ok(Carry::Faces)
    }

    /// A unit of work, and the caller's stop.
    fn charge(budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
        budget.charge(1).map_err(InsertError::Exhausted)?;
        cx.stop
            .check()
            .map_err(|_| stopped(ErrorKind::Cancelled, cx))
    }

    /// Whether `face` ends short of both ends of the edge's line: one of the opening's own, not the
    /// part's back.
    fn local(&self, body: &Brep, face: FaceId) -> bool {
        let Some(b) = body.face(face).and_then(Face::bounding_box) else {
            return false;
        };
        let along = |p: Point3| (p - self.at).dot(self.onward);
        let ts = b.corners().map(along);
        let lo = ts.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        self.run[0] + self.near < lo && hi < self.run[1]
    }

    /// The outward normal of `face` at its point nearest `p`; `None` where it is not told.
    fn outward(
        &self,
        body: &Brep,
        face: FaceId,
        p: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec3>, InsertError> {
        match scx_bodyq::outward_normal_near(body, face, p, budget, cx.stop) {
            Ok(n) => Ok(n),
            Err(x) => failed(x, self.edge, cx).map(|()| None),
        }
    }

    /// The middle of the edge `over`, and the outward normal of its face `f` there.
    fn over(
        &self,
        body: &Brep,
        over: scx_brep::Edge<'_>,
        f: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Point3, Vec3)>, InsertError> {
        let scx_brep::EdgeShape::Curve { curve, interval } = over.shape() else {
            return Ok(None);
        };
        let p = curve.point(interval.evaluate(0.5));
        Ok(self.outward(body, f, p, budget, cx)?.map(|n| (p, n)))
    }

    /// Whether the face `g` carries on the face beside it whose outward normal at `p`, on their edge,
    /// is `n`, to the pin's fillet tangency.
    fn smooth(
        &self,
        body: &Brep,
        (p, n): (Point3, Vec3),
        g: FaceId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        Ok(self.outward(body, g, p, budget, cx)?.is_some_and(|m| {
            n.dot(m) > 0.0 && n.cross(m).length() <= crate::corner::PIN_TANGENCY_SIN
        }))
    }

    /// Whether the ordinary blend ends on the wall and on the flat `r` past its fold, where the line
    /// through `on` leaves the part at `p`.
    fn ends_on_both(
        &self,
        body: &Brep,
        r: Reached,
        (on, p): (Point3, Point3),
        about: &[Vec3],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some(v) = self.end(body) else {
            return Ok(false);
        };
        let ends = body.edge(r.over).map(|x| x.ends().map(|w| body.vertex(w)));
        // the fold's end nearer the edge
        let Some(q) = ends
            .into_iter()
            .flatten()
            .flatten()
            .map(scx_brep::Vertex::point)
            .min_by(|a, b| a.distance(self.at).total_cmp(&b.distance(self.at)))
        else {
            return Ok(false);
        };
        // with promotion off a net stands for its plane only in this question, where it lies on it to
        // the resolution all over; no plane of it is handed on
        let mut nets = Vec::new();
        if !cx.promotes() {
            let [f, g] = self.sides;
            for (x, q) in [
                (self.wall, self.at),
                (r.face, p),
                (f, self.at),
                (g, self.at),
            ] {
                if Forms::is_net(body, x)
                    && let Some(n) = self.outward(body, x, q, budget, cx)?
                    && on_tangent_plane(body, x, (q, n), self.fine, budget, cx)?
                {
                    nets.push((x, q, n));
                }
            }
        }
        let mut flats = crate::flat::Flats::seen(&nets);
        let (Some(wall), Some(_)) = (
            flats.outward(body, self.wall, budget, cx)?,
            flats.outward(body, r.face, budget, cx)?,
        ) else {
            return Ok(false);
        };
        let turns_away = (p - q).dot(wall) < 0.0;
        if (q - self.at).dot(self.onward) > self.near {
            let Some([a, b]) = self.feet(about) else {
                return Ok(false);
            };
            let [f, g] = self.sides;
            let sec = crate::narrow_end::EndSection {
                vertex: (v, self.at),
                out: self.onward,
                feet: [(a, f), (b, g)],
                edge: self.edge,
                round: self.round,
            };
            // (each net is asked for once, and read then)
            let cap = loop {
                match crate::narrow_end::run_out(
                    body,
                    &sec,
                    self.wall,
                    (&flats, cx.promotes()),
                    self.near,
                    (&mut *budget, cx.stop),
                ) {
                    Ok(cap) => break cap,
                    Err(BeyondWhy::Halt(h)) => return Err(h.into()),
                    Err(BeyondWhy::Read(f)) => {
                        flats.plane(body, f, 0, budget, cx)?;
                        if !flats.tried(f) {
                            return Ok(false);
                        }
                    }
                }
            };
            return Ok(match cap {
                Some(cap) if cap.on == Some(r.face) => true,
                // the cap square to the edge at the fold cuts nothing off where the side leans back
                // from it, and is the blend's only past a wall it reads as a flat
                Some(_) => {
                    turns_away
                        && ((p - q).dot(self.onward) <= self.near
                            || !cx.promotes() && Forms::is_net(body, self.wall))
                }
                None => turns_away,
            });
        }
        if !turns_away {
            return Ok(false);
        }
        // the blend's solid ends on the wall's plane carried on: there the line is in the opening, or
        // in the material beyond it, which the solid would take
        let to = wall.dot(self.onward);
        if to <= FIND {
            return Ok(false);
        }
        let under = on + self.onward * ((self.at - on).dot(wall) / to);
        let proofs = cx.settings.proofs;
        match scx_bodyq::classify_point_under(body, under, proofs, budget, cx.stop) {
            Ok(scx_bodyq::PointClass::In(x)) => Ok(body.region(x).is_some_and(|x| !x.is_solid())),
            Ok(_) => Ok(false),
            Err(x) => failed(x, self.edge, cx).map(|()| false),
        }
    }

    /// The pick's end at `at`.
    fn end(&self, body: &Brep) -> Option<VertexId> {
        let ends = body.edge(self.edge)?.ends();
        let from = |v: &VertexId| {
            body.vertex(*v)
                .map_or(f64::INFINITY, |v| v.point().distance(self.at))
        };
        ends.into_iter().min_by(|a, b| from(a).total_cmp(&from(b)))
    }

    /// The rails among the corners `about` gave, in the order of the edge's faces.
    fn feet(&self, corners: &[Vec3]) -> Option<[Vec3; 2]> {
        let step = |s: &Side| if matches!(s, Side::Arc(..)) { 2 } else { 1 };
        let first = step(&self.section[0]);
        let second = first + step(&self.section[1]);
        Some([*corners.get(first)?, *corners.get(second)?])
    }

    /// The line through the corner `c` of `about`. A rail lies on one of the edge's faces, whose
    /// border an opening's face ends at: read just inside, by the resolution there (a share of a
    /// wide opening is more than a small blend).
    fn inside(&self, about: &[Vec3], c: Vec3) -> Point3 {
        let n = f64::from(u32::try_from(about.len().max(1)).unwrap_or(u32::MAX));
        let middle = about.iter().fold(Vec3::ZERO, |s, c| s + *c) * (1.0 / n);
        let inward = (middle - c).normalized().map_or(Vec3::ZERO, Vec3::from);
        self.at + c + inward * (2.0 * self.fine)
    }

    /// The lines through `corners` of the section `about` that are not shown to leave the part through
    /// the wall, each with whether the wall did not tell.
    fn off_the_wall(
        &self,
        body: &Brep,
        about: &[Vec3],
        corners: &[Vec3],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Pending>, InsertError> {
        let mut off = Vec::new();
        for &corner in corners {
            let on = self.inside(about, corner);
            let unread = match self.meets(body, self.wall, on, budget, cx)? {
                Meets::Leaves(_) => continue,
                Meets::Not => false,
                Meets::Unread => true,
            };
            off.push(Pending { corner, on, unread });
        }
        Ok(off)
    }

    /// The largest size, up to `reach`, of a blend every line of which ends on the wall, a cone `q`
    /// about a direction within its half angle of the edge's: `reach` itself where the blend asked
    /// does. `None` where a line may meet the cone twice or never, or the wall's border is not told.
    ///
    /// Each line meets the half of the cone the wall is on once. Those that meet it short of a circle
    /// about its axis, or short of a plane that lies ahead or along the edge, fill a convex part of the
    /// section's plane: they are all the blend's lines where the section's corners are such lines.
    /// Past the wall's narrow end, its tip or a bore it goes over into, the lines fill a round spot
    /// about the axis: the section stays on the edge's side of it.
    fn ends_on_cone(
        &self,
        body: &Brep,
        q: &Quadric,
        ((feet, reach), bend): ((Feet, f64), Bend),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<f64>, InsertError> {
        let Quadric::Cone {
            origin,
            axis,
            radius,
            tan,
        } = *q
        else {
            return Ok(None);
        };
        // from the apex to the wall
        let (apex, way) = (origin - axis * (radius / tan), axis * tan.signum());
        let along = way.dot(self.onward);
        let cos2 = 1.0 / (1.0 + tan * tan);
        let once = along * along - cos2;
        if tan == 0.0 || along <= 0.0 || once <= FIND {
            return Ok(None);
        }
        // where the line `c` from the edge meets the cone, from the apex
        let meet = |c: Vec3| {
            let from = self.at + c - apex;
            let h = from.dot(way);
            let half = along * h - cos2 * from.dot(self.onward);
            let rest = h * h - cos2 * from.dot(from);
            let root = (half * half - once * rest).max(0.0).sqrt();
            let to = if half > 0.0 {
                -rest / (half + root)
            } else {
                (root - half) / once
            };
            from + self.onward * to
        };
        // where the wall gives way to another face: the heights over the apex on either side of the
        // edge's end, and the planes ahead, each with its normal away from that end
        let end = self.at - apex;
        let here = end.dot(way);
        let (mut narrow, mut wide) = (0.0_f64, f64::INFINITY);
        let mut ahead: Vec<(Vec3, f64)> = Vec::new();
        let Some(wall) = body.face(self.wall) else {
            return Ok(None);
        };
        // perf: at a cone along the edge only: each edge of the wall once, its poles for its box
        for u in wall.uses() {
            let rim = u.edge();
            pay(1, budget, cx)?;
            for f in faces_of(body, rim.id()) {
                let side = |s: &FaceId| *s == f || one_surface(body, *s, f);
                if f == self.wall || self.sides.iter().any(side) {
                    continue;
                }
                let height = rim_height(body, rim.id(), f, (apex, way), self.near);
                let [low, high] = if let Some(h) = height {
                    [h; 2]
                } else {
                    if let Some(Quadric::Plane { origin, normal }) = Quadric::of(body, f) {
                        let over = (origin - apex).dot(normal) - end.dot(normal);
                        let n = normal * over.signum();
                        if over.abs() > self.near && n.dot(self.onward) >= -FIND {
                            ahead.push((n, end.dot(n) + over.abs()));
                            continue;
                        }
                    }
                    if let scx_brep::EdgeShape::Curve {
                        curve: Curve::Nurbs(n),
                        ..
                    } = rim.shape()
                    {
                        pay(n.points().len() as u64, budget, cx)?;
                    }
                    let Some(ext) = rim.bounding_box() else {
                        return Ok(None);
                    };
                    let hs = ext.corners().map(|p| (p - apex).dot(way));
                    [
                        hs.iter().copied().fold(f64::INFINITY, f64::min),
                        hs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                    ]
                };
                if low > here {
                    wide = wide.min(low);
                } else if high < here {
                    narrow = narrow.max(high);
                } else {
                    return Ok(None);
                }
            }
        }
        // the narrow end's middle, square to the edge
        let inner = way * narrow - end;
        let inner = inner - self.onward * inner.dot(self.onward);
        let Some(toward) = inner.normalized().map(Vec3::from) else {
            return Ok(None);
        };
        let clear = inner.length() - narrow * tan.abs() - self.near;
        // each corner against the planes ahead, at the size asked for and at every halving
        pay((HALVINGS + 1) * (1 + ahead.len() as u64), budget, cx)?;
        let size = largest(reach, |reach| {
            about(&self.section, self.onward, (feet, reach), bend).is_some_and(|corners| {
                corners.iter().all(|c| {
                    let p = meet(*c);
                    // a stop ends a long list; it is the answer below
                    let mut planes = ahead.chunks(256);
                    p.dot(way) < wide - self.near
                        && planes.all(|some| {
                            !cx.stop.is_set() && some.iter().all(|(n, d)| p.dot(*n) < d - self.near)
                        })
                        && c.dot(toward) < clear
                })
            })
        });
        pay(0, budget, cx)?;
        Ok(Some(size))
    }

    /// How the line along the edge through `on` meets `face` within the run.
    fn meets(
        &self,
        body: &Brep,
        face: FaceId,
        on: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Meets, InsertError> {
        let found = match scx_bodyq::face_line_meets(body, face, on, self.onward, budget, cx.stop) {
            Ok(found) => found,
            Err(x) => return failed(x, self.edge, cx).map(|()| Meets::Unread),
        };
        let from = (self.at - on).dot(self.onward);
        let [lo, hi] = self.run.map(|t| t + from);
        let mut met = Meets::Not;
        // a place the face's trim does not tell of may lie in a hole of it: no exit is shown there, nor
        // that there is none
        let told = found.hits.iter().map(|h| (h, true));
        let all = told.chain(found.undecided.iter().map(|h| (h, false)));
        for (h, told) in all.filter(|(h, _)| lo <= h.t && h.t <= hi) {
            let out = self.outward(body, face, h.point, budget, cx)?;
            let across = out.map(|n| n.dot(self.onward));
            match across {
                Some(c) if h.contact == scx_surface::Contact::Crossing && c > FIND && told => {
                    return Ok(Meets::Leaves(h.point));
                }
                Some(c) if h.contact == scx_surface::Contact::Crossing && c < -FIND => {}
                _ => met = Meets::Unread,
            }
        }
        // on the face's surface over a stretch of the box of its (u, v): whether on the face there is not
        // asked, and no sample could rule it out
        let along = |t: &Extent1d| t.min().max(lo) < t.max().min(hi);
        if found.along.iter().any(along) {
            met = Meets::Unread;
        }
        Ok(met)
    }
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
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    if !faces.iter().any(|f| Forms::is_net(body, *f)) {
        return Ok(false);
    }
    on_tangent_plane(body, wall, (at, outward), fine, budget, cx)
}

/// Whether the free-form `face` lies within `fine` of its tangent plane `at` over its whole net.
///
/// # Errors
///
/// A spent budget and a stop, asked before each block of the net is read.
fn on_tangent_plane(
    body: &Brep,
    face: FaceId,
    (at, outward): (Point3, Vec3),
    fine: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(f) = body.face(face).filter(|_| Forms::is_net(body, face)) else {
        return Ok(false);
    };
    let mut charge = |n: u64| {
        budget.charge(n).map_err(InsertError::Exhausted)?;
        cx.stop
            .check()
            .map_err(|_| stopped(ErrorKind::Cancelled, cx))
    };
    let Some(over) = f.uv_reach_by(&mut charge)? else {
        return Ok(false);
    };
    let over = [over.x_interval(), over.y_interval()].map(|i| Ivl::new(i.min(), i.max()));
    scx_surface::net_on_plane_by(f.surface(), over, (at, outward), fine, charge)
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
/// two ends, the nearer first. Every edge looked at is paid for before it is read.
fn piece_past(
    body: &Brep,
    (e, v): (EdgeId, VertexId),
    (gap, near): (f64, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> super::Step<(EdgeId, [VertexId; 2])> {
    let Some((at, onward, _)) = end_onward(body, e, v) else {
        return Ok(None);
    };
    let on = at + onward * gap;
    for x in body.edges() {
        pay(1, budget, cx)?;
        if x.id() == e {
            continue;
        }
        let [a, b] = x.ends();
        let found = [(a, b), (b, a)].into_iter().find_map(|(a, b)| {
            let (p, q) = (body.vertex(a)?.point(), body.vertex(b)?.point());
            let run = q - p;
            (p.distance(on) <= near
                && run.dot(onward) > near
                && run.cross(onward).length() <= near + FIND * run.length())
            .then_some((x.id(), [a, b]))
        });
        if found.is_some() {
            return Ok(found);
        }
    }
    Ok(None)
}

/// Whether one of the faces around the vertex `v` is one `is` tells; each edge there is paid for
/// before its faces are read.
fn any_face_at(
    body: &Brep,
    v: VertexId,
    is: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        pay(1, budget, cx)?;
        if e.fins().any(|f| is(f.face)) {
            return Ok(true);
        }
    }
    Ok(false)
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
    /// The least and greatest height along the axis `(origin, axis)` at which the blend, at the size
    /// `reach`, meets the wall or the end's plane: every line of it at the plane (linear over the
    /// section, so read at the corners about it), and where the axis leans along the edge, up to
    /// `slack` to either side along the line. `None` where the section is not read.
    fn heights(&self, reach: f64, (origin, axis): (Point3, Vec3), slack: f64) -> Option<[f64; 2]> {
        let (on, m) = self.plane;
        let half = axis.dot(self.onward).abs() * slack;
        let corners = about(&self.sides, self.onward, (self.size.0, reach), self.bend)?;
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
    /// all of them only where the axis is square to the edge. The inner error is why there is none.
    /// The body's boxes are paid for and read first, unless `boxed` tells they are; then it does.
    fn fillings(
        &self,
        body: &Brep,
        boxed: &mut bool,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Vec<PastOpening>, BesideWhy>, InsertError> {
        if !*boxed {
            body.read_boxes_by(|units| pay(units as u64, budget, cx))?;
            *boxed = true;
        }
        let (reach, wide) = (self.size.1, widest(self.size, &self.about));
        // a wall's gap widens away from a cone's apex; the edge's own is the widest a line of the
        // blend meets on a wall that narrows from it, and twice that is past any other here
        let slack = self.gap;
        let Some(Quadric::Cone { origin, axis, .. }) = Quadric::of(body, self.wall) else {
            return Ok(Err(BesideWhy::NotBuilt));
        };
        let at = |reach: f64| self.heights(reach, (origin, axis), slack);
        let Some(need) = at(reach) else {
            return Ok(Err(BesideWhy::NotBuilt));
        };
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
        let Some(first) = self.plan(body, self.wall, (need, wide), budget, cx)? else {
            return Ok(Err(BesideWhy::NotBuilt));
        };
        // to the wall's end and no farther, `over` it at most
        let [least, most] = first.kept;
        let stays = |reach: f64, over: f64| {
            at(reach).is_some_and(|[lo, hi]| lo >= least - over && hi <= most + over)
        };
        if stays(reach, self.fine) {
            return Ok(Ok(vec![first.plan]));
        }
        let square = axis.dot(self.onward).abs() <= FIND;
        let mut out = Vec::new();
        let mut seen = BTreeSet::from([self.wall]);
        let mut next = first.inner.clone();
        while let Some(f) = next.pop() {
            pay(1, budget, cx)?;
            if !seen.insert(f) {
                continue;
            }
            let deeper = match deep(f).filter(|_| square) {
                Some(need) => self.plan(body, f, (need, wide), budget, cx)?,
                None => None,
            };
            let Some(deeper) = deeper else {
                // a floor, or a wall the plane does not halve
                let lo = largest(reach, |reach| stays(reach, 0.0));
                // down to what is typed, past what the halving leaves
                let typed = ((lo + 1e-9) * 1e6).floor() / 1e6;
                return Ok(Err(BesideWhy::WallEnds {
                    fits: Length::from_mm(if typed > 0.0 { typed } else { lo }),
                }));
            };
            next.extend(deeper.inner.iter().copied());
            out.push(deeper.plan);
        }
        out.insert(0, first.plan);
        Ok(Ok(out))
    }

    /// The blend's section carried along the edge onto a plane by `on`; an arc's tangents go with it,
    /// and the share its bow has of them.
    fn outline(&self, on: impl Fn(Vec3) -> Point3) -> Option<Outline> {
        let rails: Vec<Vec3> = {
            let mut at = self.about.iter().skip(1);
            let mut rail = |s: &Side| match s {
                Side::Flat(_) => at.next(),
                // after the tangents' meeting
                Side::Arc(..) => at.nth(1),
            };
            self.sides.iter().filter_map(|s| rail(s).copied()).collect()
        };
        let [r0, r1] = <[Vec3; 2]>::try_from(rails).ok()?;
        let part = |ends: [Vec3; 2], about: Option<(Vec3, f64)>| {
            let bow = match about {
                Some((c, r)) => Some(bow(ends, c, r)?),
                None => None,
            };
            Some(Part {
                ends: ends.map(&on),
                bow: bow.map(|(top, w)| (on(top), w)),
            })
        };
        let side = |s: &Side| match *s {
            Side::Flat(_) => None,
            Side::Arc(c, r, _) => Some((c, r)),
        };
        let [s0, s1] = &self.sides;
        Some(Outline {
            corners: [Vec3::ZERO, r0, r1].map(&on),
            parts: [
                part([Vec3::ZERO, r0], side(s0))?,
                // near half a turn the chord stands for the arc: it lies past it from the edge
                part([r0, r1], self.ball).or_else(|| part([r0, r1], None))?,
                part([r1, Vec3::ZERO], side(s1))?,
            ],
        })
    }

    /// The notch whose near side is the end's plane ([`Notch`]); `None` where the plane leaves
    /// the edge's pieces within the section.
    fn notch(&self, back: f64) -> Option<Notch> {
        let (e, (on, m)) = (self.onward, self.plane);
        let across = m.dot(e);
        // how far along the edge from its end the plane lies, `c` from the edge
        let to = |c: Vec3| -(self.at + c - on).dot(m) / across;
        let reach = self
            .about
            .iter()
            .copied()
            .map(Vec3::length)
            .fold(0.0, f64::max);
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
        let on = |c: Vec3| self.at + c + e * to(c);
        let section = self.outline(on)?;
        Some(Notch {
            frame,
            sides,
            span: [-half, half],
            end: (end, m),
            section,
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
    /// touched. `None` where a face about the wall is not read. The body's boxes are read
    /// already; every use of the wall's rim is paid from `budget` before it is read.
    fn plan(
        &self,
        body: &Brep,
        on: FaceId,
        (need, radius): ([f64; 2], f64),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> super::Step<Filling> {
        let (near, both) = (self.near, self.bend == Bend::Convex);
        let [s0, s1] = faces_of(body, self.edge)[..] else {
            return Ok(None);
        };
        let Some(Quadric::Cone {
            origin,
            axis,
            radius: rw,
            tan,
        }) = Quadric::of(body, on)
        else {
            return Ok(None);
        };
        let height = |p: Point3| (p - origin).dot(axis);
        // past the wall and the blend, however far off the rest of the part lies
        let Some((wall, ext)) = body.face(on).and_then(|w| Some((w, w.bounding_box()?))) else {
            return Ok(None);
        };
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
        // the wall's own stretch along the axis, and whether an edge of it has the wall on both
        // sides: a seam
        let (mut from, mut to) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut rim, mut seamed) = (BTreeSet::new(), false);
        for u in wall.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, cx)?;
            seamed |= !rim.insert(u.edge().id());
            for v in u.edge().ends() {
                let Some(v) = body.vertex(v) else {
                    return Ok(None);
                };
                let h = height(v.point());
                from = from.min(h);
                to = to.max(h);
            }
        }
        // where it meets a floor or a wall about its own axis: the opening's inside
        let mut inner: Vec<FaceId> = Vec::new();
        let mut kept = [f64::NEG_INFINITY, f64::INFINITY];
        let mut lid_edges: Vec<(FaceId, EdgeId)> = Vec::new();
        for u in wall.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, cx)?;
            let e = u.edge();
            for f in faces_of(body, e.id()) {
                if f == on || f == s0 || f == s1 {
                    continue;
                }
                // the points its height is read at, and its middle
                pay(6, budget, cx)?;
                match rim_height(body, e.id(), f, (origin, axis), near) {
                    Some(h) if (h - from).abs() <= near || (h - to).abs() <= near => {
                        let low = (h - from).abs() <= (h - to).abs();
                        // the outward normal of a floor looks along the wall, an outer face's
                        // away from it
                        let floor = match Quadric::of(body, f) {
                            Some(Quadric::Plane { .. }) => {
                                let n = super::edge_middle(body, e.id())
                                    .and_then(|on| crate::cliff::outward_at(body, f, on));
                                let Some(n) = n.map(|n| n.dot(axis)) else {
                                    return Ok(None);
                                };
                                if low { n > 0.0 } else { n < 0.0 }
                            }
                            Some(Quadric::Cone { .. }) => true,
                            None => return Ok(None),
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
        let x = match wall.surface() {
            Surface::Cylinder(c) if seamed => c.frame().x().into(),
            Surface::Cone(c) if seamed => c.frame().x().into(),
            _ => {
                let about = self.about.iter().fold(Vec3::ZERO, |s, c| s + *c);
                if both { -about } else { about }
            }
        };
        let Some(frame) = Frame::new(at(0.0), axis, x) else {
            return Ok(None);
        };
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
        );
        let profile =
            circle.and_then(|c| Region::new(vec![c], Vec::new(), cx.doc.resolution()).ok());
        let Some(profile) = profile else {
            return Ok(None);
        };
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
        let [first, .., last] = &corners[..] else {
            return Ok(None);
        };
        let reach = first.distance(*last) + margin;
        let sides = [s0, s1].map(|s| support(body, s, self.at, &corners, reach));
        let [Some(a0), Some(a1)] = sides else {
            return Ok(None);
        };
        let supports = [a0, a1];
        let size = a.distance(b).max(self.far);
        let own: Vec<Quadric> = [s0, s1]
            .into_iter()
            .filter_map(|f| Quadric::of(body, f))
            .collect();
        let mut lids = Vec::new();
        let mut seen: BTreeSet<FaceId> = inner.iter().copied().collect();
        for (f, e) in lid_edges {
            pay(1, budget, cx)?;
            if seen.contains(&f) {
                continue;
            }
            // the points it is read at, and its middle
            pay(10, budget, cx)?;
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
            seen.insert(f);
            if Quadric::of(body, f).is_some_and(|q| own.iter().any(|o| o.same(&q, near, size))) {
                continue;
            }
            let lid =
                super::edge_middle(body, e).and_then(|on| support(body, f, on, &corners, reach));
            let Some(lid) = lid else {
                return Ok(None);
            };
            lids.push(lid);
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
            cut_levels: [None; 2],
            exits: BTreeSet::new(),
            stands: stands.into_iter().collect(),
            supports,
            lids,
            either: Vec::new(),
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
        Ok(Some(Filling { plan, kept, inner }))
    }
}

/// The halvings of [`largest`].
const HALVINGS: u64 = 40;

/// The largest size up to `reach` for which `fits` holds, as it does below each size it holds for:
/// `reach` itself where it does there, zero where it holds for none.
fn largest(reach: f64, fits: impl Fn(f64) -> bool) -> f64 {
    if fits(reach) {
        return reach;
    }
    let (mut lo, mut hi) = (0.0, reach);
    for _ in 0..HALVINGS {
        let mid = 0.5 * (lo + hi);
        if fits(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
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
///
/// A flat end is made by a blend of the part with a notch cut, which reads its own ends. One that is
/// to end flat again, as where the opening's side folds back behind the notch, is refused
/// ([`BesideWhy::Folds`], row `PF10564`), on whatever plane: every notch could lead to another.
pub(crate) fn beside_openings(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    at: (Vec<LoneEnd>, Vec<Slot>, Forms),
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some((edge, wall)) = at.0.first().map(|l| (l.edge, l.wall)) else {
        return made_beside(body, asks, opts, at, spent, cx);
    };
    let why = BesideWhy::Folds;
    // an end past a ledge is at no opening: it is refused as the corner it is
    let ledges: Vec<(EdgeId, FaceId, VertexId)> =
        at.0.iter()
            .filter(|l| l.next.is_none() && !l.level)
            .map(|l| (l.edge, l.wall, l.v))
            .collect();
    let level: BTreeSet<(EdgeId, FaceId)> =
        at.0.iter()
            .filter(|l| l.level)
            .map(|l| (l.edge, l.wall))
            .collect();
    cx.once(|cx| made_beside(body, asks, opts, at, spent, cx))
        .unwrap_or(Err(InsertError::BesideOpening { edge, wall, why }))
        .map_err(|e| match e {
            InsertError::BesideOpening { edge, wall, .. }
                if let Some(l) = ledges.iter().find(|l| (l.0, l.1) == (edge, wall)) =>
            {
                InsertError::Corner {
                    vertex: l.2,
                    kind: CornerKind::End(EndKind::RunsOut),
                }
            }
            // an end on a step is at no opening
            InsertError::BesideOpening { edge, wall, .. } if level.contains(&(edge, wall)) => {
                InsertError::EndFaceCrossed { edge, wall }
            }
            e => e,
        })
}

/// [`beside_openings`], not inside another flat end.
fn made_beside(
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
    // one balance from the reading that chose this route on
    let mut meter = Meter::new(cx, spent, true, Some(wall))?;
    let before = meter.used();
    let rims = || {
        for wall in ends.iter().map(|l| l.wall).chain(of_slots) {
            let rim = body.face(wall).into_iter().flat_map(Face::loops);
            for u in rim.flat_map(scx_brep::Loop::uses) {
                pay(1, &mut meter.budget, cx)?;
                about.extend(faces_of(body, u.edge().id()));
            }
        }
        about.iter().try_for_each(|f| {
            forms.net(body, *f, &mut meter.budget, cx)?;
            Ok(())
        })
    };
    let read: Result<(), InsertError> = rims();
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
        |cx| crate::flat::flatten_holding(body, &with, tol, cx),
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
        ends: _,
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
fn bends_one_way(bends: &mut BTreeMap<FaceId, Bend>, wall: FaceId, bend: Bend) -> bool {
    *bends.entry(wall).or_insert(bend) == bend
}

/// The piece past an opening that nobody picked, as it lay in the part.
struct Unpicked {
    a: Point3,
    run: Vec3,
    near: f64,
}

impl Unpicked {
    /// Whether the edge `id` of `out` lies on the piece.
    fn holds(&self, out: &Brep, id: EdgeId) -> bool {
        // near the piece itself: a length on the way round by `p` would grow with its square
        let on = |p: Point3| {
            let (at, _) = scx_num::line::nearest_on_run(p, self.a, self.run);
            p.distance(at) <= self.near
        };
        super::edge_middle(out, id).is_some_and(on)
            && out.edge(id).is_some_and(|e| {
                let ends = e.ends().into_iter();
                ends.filter_map(|v| out.vertex(v)).all(|v| on(v.point()))
            })
    }
}

/// The edges at the openings, and where each may be found in the blended part: a piece nobody picked on
/// itself, a picked one off each such piece it ends beside.
struct Places {
    pieces: Vec<Unpicked>,
    /// By edge, each piece that tells of it and whether it is that piece.
    of: BTreeMap<EdgeId, Vec<(usize, bool)>>,
}

impl Places {
    fn read(
        body: &Brep,
        ends: &[LoneEnd],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, InsertError> {
        let mut places = Self {
            pieces: Vec::with_capacity(ends.len()),
            of: BTreeMap::new(),
        };
        for l in ends {
            // an end past a ledge or on a step has no piece past an opening
            let Some(next) = l.next else { continue };
            pay(1, budget, cx)?;
            let Some(e) = body.edge(next) else { continue };
            let [Some(a), Some(b)] = e
                .ends()
                .map(|v| body.vertex(v).map(scx_brep::Vertex::point))
            else {
                continue;
            };
            let i = places.pieces.len();
            places.pieces.push(Unpicked {
                a,
                run: b - a,
                near: l.near,
            });
            places.of.entry(next).or_default().push((i, true));
            places.of.entry(l.edge).or_default().push((i, false));
        }
        Ok(places)
    }

    /// Whether the edge `id` of `out` may have come from `from`: yes of an edge not at an opening. A unit
    /// is paid for each piece `id` is held against.
    fn allow(
        &self,
        from: EdgeId,
        (out, id): (&Brep, EdgeId),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        for &(i, own) in self.of.get(&from).into_iter().flatten() {
            pay(1, budget, cx)?;
            if (self.pieces.get(i)).is_some_and(|p| p.holds(out, id) != own) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Those of `from` that `id` may have come from. A unit is paid for each, whether it is told of or not.
    fn origins(
        &self,
        from: &[Origin],
        at: (&Brep, EdgeId),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Origin>, InsertError> {
        let mut left = Vec::with_capacity(from.len());
        for &o in from {
            pay(1, budget, cx)?;
            let allowed = match o {
                Origin::Edge(e) => self.allow(e, at, budget, cx)?,
                _ => true,
            };
            if allowed {
                left.push(o);
            }
        }
        Ok(left)
    }
}

/// Gives each edge its own history back, once the openings are cut again. The filling makes one edge of the
/// pick and the pieces past the openings, so each edge of the blend would come from all of them, and the
/// one edge's name stays on whichever piece the cut leaves it: a saved pick of one would find another (row
/// `PF12132`). So a piece that has another's name gets a new one first, and then each edge at an opening
/// keeps only the places it may be found at ([`Places`]). `false` where the part with the new names does
/// not finish.
///
/// # Errors
///
/// A spent budget or a stop: every entry of the edges' changes is paid for before it is read, each origin,
/// absorbed edge and split piece in it too, and each look at where an edge lies.
fn own_pieces(
    done: &mut Done<NoItems>,
    body: &Brep,
    ends: &[LoneEnd],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let places = Places::read(body, ends, budget, cx)?;
    let mut misnamed = Vec::new();
    for &e in places.of.keys() {
        pay(1, budget, cx)?;
        if done.body.edge(e).is_some() && !places.allow(e, (&done.body, e), budget, cx)? {
            misnamed.push(e);
        }
    }
    // perf: PF12132: one more edit of the part and its changes composed again, only where the one edge's
    // name stayed on another piece
    if !misnamed.is_empty() && !rename(done, &misnamed, budget, cx)? {
        return Ok(false);
    }
    let (out, changes) = (&done.body, &mut done.changes.edges);
    for (id, from) in &mut changes.created {
        pay(1, budget, cx)?;
        let left = places.origins(from.as_slice(), (out, *id), budget, cx)?;
        if left.len() < from.as_slice().len() {
            *from = Origins::new(left);
        }
    }
    let mut splits = Vec::with_capacity(changes.split.len());
    for mut split in core::mem::take(&mut changes.split) {
        pay(1, budget, cx)?;
        let mut left = Vec::with_capacity(split.pieces.len());
        for p in split.pieces {
            pay(1, budget, cx)?;
            if places.allow(split.from, (out, p), budget, cx)? {
                left.push(p);
            }
        }
        // one piece left is that edge with a new name, which its origin says
        if left.len() > 1 {
            split.pieces = left;
            splits.push(split);
        }
    }
    changes.split = splits;
    // an edge that did not merge into one elsewhere: its name is gone, and what stands in its place, if
    // anything does, names it as an origin
    let mut gone = BTreeSet::new();
    let mut merges = Vec::with_capacity(changes.merged.len());
    for mut m in core::mem::take(&mut changes.merged) {
        pay(1, budget, cx)?;
        let at = (out, m.survivor);
        m.taken = places.origins(&m.taken, at, budget, cx)?;
        let mut absorbed = Vec::with_capacity(m.absorbed.len());
        for a in m.absorbed {
            pay(1, budget, cx)?;
            if places.allow(a, at, budget, cx)? {
                absorbed.push(a);
            } else {
                gone.insert(a);
            }
        }
        m.absorbed = absorbed;
        if !(m.absorbed.is_empty() && m.taken.is_empty()) {
            merges.push(m);
        }
    }
    changes.merged = merges;
    if !gone.is_empty() {
        for &e in &changes.removed {
            pay(1, budget, cx)?;
            gone.insert(e);
        }
        changes.removed = gone.into_iter().collect();
    }
    Ok(true)
}
/// Gives each of `edges`, which are in order, a new name in the part and in its changes; `false` where the
/// part does not hold with them. All of it is paid for before the part is written.
///
/// # Errors
///
/// A spent budget, a stop, and edge ids that have run out.
pub(super) fn rename(
    done: &mut Done<NoItems>,
    edges: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    pay_to_compose((&done.body, &done.changes), (edges, &[]), budget, cx)?;
    let Some((named, changes)) = named_anew(&done.body, edges, budget, cx)? else {
        return Ok(false);
    };
    pay(0, budget, cx)?;
    seen(cx, "compose");
    done.changes = super::then(Some(core::mem::take(&mut done.changes)), changes, &named);
    done.body = named;
    Ok(true)
}

/// `body` with a new edge in place of each of `edges`, in the same place, which names the old one as its
/// origin. `None` where the part does not hold with them. All it reads is paid for, and every loop looked at,
/// before the part is written.
///
/// # Errors
///
/// A spent budget, a stop, and edge ids that have run out.
fn named_anew(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    // the first write copies the tables, an empty slot too; the end reads what lies beside what was written,
    // no more than the part once
    let slots = [
        body.edge_slots(),
        body.edge_slots(),
        body.face_slots(),
        body.vertex_slots(),
        body.shell_slots(),
        body.region_slots(),
    ];
    pay(slots.map(|n| n as u64).iter().sum(), budget, cx)?;
    for f in body.faces() {
        rim(f, None, budget, cx)?;
    }
    let mut beside: Vec<(EdgeId, BTreeSet<FaceId>)> = Vec::with_capacity(edges.len());
    for &old in edges {
        pay(1, budget, cx)?;
        let Some(e) = body.edge(old) else { continue };
        let mut faces = BTreeSet::new();
        for fin in e.fins() {
            pay(1, budget, cx)?;
            faces.insert(fin.face);
        }
        // each face written reads its whole rim, for each edge again
        for f in faces.iter().filter_map(|&f| body.face(f)) {
            rim(f, None, budget, cx)?;
        }
        beside.push((old, faces));
    }
    seen(cx, "edit");
    let mut draft = body.edit();
    for (old, faces) in beside {
        // paid for above: the stop alone
        pay(0, budget, cx)?;
        let Some((geom, adjacent)) = draft.remove_edge(old) else {
            continue;
        };
        let new = draft.add_edge(geom)?;
        for f in faces {
            draft.edit_face(f, |r| {
                for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == old {
                        u.edge = new;
                    }
                }
            });
        }
        if let Some(a) = draft.adjacency_mut(new) {
            a.fins = adjacent.fins;
        }
        draft.derive(new, Origin::Edge(old))?;
    }
    pay(0, budget, cx)?;
    // no face moves, so the shells keep their sides
    Ok(draft.finish_sides_carried(cx.doc, &[body]).ok())
}

/// Pays for the rim of `f`, a unit for each loop before it is looked at and one for each of its uses before
/// they are read, and gives what a reading of it takes: with `changes`, that of the origins of its edges too.
fn rim(
    f: Face<'_>,
    changes: Option<&Changes>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<u64, InsertError> {
    let mut all = 1;
    for l in f.loops() {
        pay(1, budget, cx)?;
        seen(cx, "loop");
        let uses = l.uses().len() as u64;
        pay(uses, budget, cx)?;
        all += 1 + uses;
        if let Some(c) = changes {
            all += l
                .uses()
                .map(|u| held(&c.edges, u.record().edge))
                .sum::<u64>();
        }
    }
    Ok(all)
}

/// How many entities `id` stands for in the changes `k`, itself where it came from no other.
fn held<I: Tracked>(k: &EntityChanges<I>, id: I) -> u64 {
    let merged = || {
        let at = k.merged.binary_search_by(|m| m.survivor.cmp(&id)).ok()?;
        k.merged
            .get(at)
            .map(|m| 1 + m.absorbed.len() + m.taken.len())
    };
    let made = k.origins(id).map(|o| o.as_slice().len());
    made.or_else(merged).unwrap_or(1) as u64
}

/// Pays for composing `changes`, which left `body`, with an edit of it that gives `edges` and `faces` new
/// names ([`Changes::then`]), before it begins: each entry of every kind and what it holds, and for each piece told
/// of the edge or face it was cut from what sets its place among the pieces.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn pay_to_compose(
    (body, changes): (&Brep, &Changes),
    (edges, faces): (&[EdgeId], &[FaceId]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let point = |_, _: &mut Budget| -> Result<u64, InsertError> { Ok(3) };
    pay_for_kind(&changes.vertices, &[], point, budget, cx)?;
    let edge = |e, budget: &mut Budget| -> Result<u64, InsertError> {
        let Some(e) = body.edge(e) else { return Ok(1) };
        let ends = e.ends().map(|v| held(&changes.vertices, v));
        let mut all = 1 + ends.iter().sum::<u64>();
        for fin in e.fins() {
            pay(1, budget, cx)?;
            all += 1 + held(&changes.faces, fin.face);
        }
        Ok(all)
    };
    pay_for_kind(&changes.edges, edges, edge, budget, cx)?;
    let face = |f, budget: &mut Budget| -> Result<u64, InsertError> {
        body.face(f)
            .map_or(Ok(1), |f| rim(f, Some(changes), budget, cx))
    };
    pay_for_kind(&changes.faces, faces, face, budget, cx)
}

/// [`pay_to_compose`] for one kind, whose `place` pays for finding what the place of one costs and gives it;
/// each of `named`, which are in order, gets a new name. The new name comes from all the old one stood for,
/// what it absorbed too, and has its place found once among the pieces of each.
fn pay_for_kind<I: Tracked>(
    k: &EntityChanges<I>,
    named: &[I],
    place: impl Fn(I, &mut Budget) -> Result<u64, InsertError>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let none: &[I] = &[];
    let made = k.created.iter().map(|(id, o)| (*id, none, o.as_slice()));
    let merged = k
        .merged
        .iter()
        .map(|m| (m.survivor, m.absorbed.as_slice(), m.taken.as_slice()));
    // by what was cut, how many pieces tell of it and what their places cost
    let mut cut: BTreeMap<I, (u64, u64)> = BTreeMap::new();
    let mut tell = |from: I, one: u64| {
        let (pieces, cost) = cut.entry(from).or_default();
        *pieces += 1;
        *cost = cost.saturating_add(one);
    };
    for (id, absorbed, from) in made.chain(merged) {
        pay(1, budget, cx)?;
        seen(cx, "change");
        // what a merge took in is held against what it absorbed, one against one
        let (took, lost) = (from.len() as u64, absorbed.len() as u64);
        pay(
            (took + 1).saturating_mul(lost).saturating_add(took),
            budget,
            cx,
        )?;
        let heir = named.binary_search(&id).is_ok();
        let told: Vec<I> = from
            .iter()
            .filter_map(|o| I::of(o.part_of()?))
            .filter(|f| *f != id)
            .chain(absorbed.iter().copied().filter(|_| heir))
            .collect();
        if !told.is_empty() {
            let one = place(id, budget)?;
            pay(one.saturating_mul(told.len() as u64), budget, cx)?;
            for f in told {
                tell(f, one);
            }
        }
    }
    for &id in named {
        pay(1, budget, cx)?;
        let one = place(id, budget)?;
        pay(one, budget, cx)?;
        tell(id, one);
    }
    for (from, (pieces, cost)) in cut {
        pay(1, budget, cx)?;
        let one = place(from, budget)?;
        pay(one, budget, cx)?;
        // the pieces and what is left of the one cut are put in order by their places: priced by the
        // places' sizes for each halving, a unit of work and no count of comparisons
        let halvings = u64::from((pieces + 1).next_power_of_two().ilog2());
        pay(
            cost.saturating_add(one).saturating_mul(halvings),
            budget,
            cx,
        )?;
    }
    let rest = [
        k.replaced.len(),
        k.coincident.len(),
        k.removed.len(),
        k.split.len(),
    ];
    pay(rest.map(|n| n as u64).iter().sum(), budget, cx)
}

/// Tells a test that counts them of one more `what` reached in this call.
#[cfg(test)]
fn seen(cx: &Cx<'_>, what: &'static str) {
    super::tests::fails_here(cx.stop, what);
}

#[cfg(not(test))]
const fn seen(_: &Cx<'_>, _: &'static str) {}

/// The column of a slot's `plan`, what stands in it at a convex edge filled round.
fn filled_round(
    body: &Brep,
    plan: &PastOpening,
    meter: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Columns, InsertError> {
    super::columns_as(
        body,
        core::slice::from_ref(plan),
        super::Apart::Round,
        meter,
        cx,
    )
}

/// What one start of [`on_quadrics`] comes to: its answer, or the places of the slots in which the blend
/// takes something of what stands there, to go on without.
type Start = ControlFlow<Result<Option<Blended>, (EdgeId, FaceId, BesideWhy)>, BTreeSet<usize>>;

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
    meter.pay(slots.len() as u64, cx)?;
    let mut crossed: Vec<usize> = (0..slots.len()).collect();
    // perf: #3597: a slot is found cut only once the blend is built; then all found so are left to their
    // walls, and the rest is built again. So there is one start more than slots at most
    loop {
        match with_slots(body, asks, opts, (ends, slots, &crossed), meter, cx)? {
            Start::Break(answer) => return Ok(answer),
            Start::Continue(cut) => {
                drop(cx.scratch.take_owed(mark));
                meter.pay(crossed.len() as u64, cx)?;
                crossed.retain(|i| !cut.contains(i));
            }
        }
    }
}

/// [`on_quadrics`] with the blend going on across the slots at the places `crossed`; the pieces at any
/// other each end on their wall.
fn with_slots(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (ends, slots, crossed): (&[LoneEnd], &[Slot], &[usize]),
    meter: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Start, InsertError> {
    let mark = cx.scratch.owed_mark();
    // the slots both of whose pieces are picked, but one in which something stands at a foot, or in the
    // way of the blend of a convex edge: there each piece ends on its wall
    // perf: PF7443: per such slot, a prism, its cuts and two Booleans before the blend
    let mut standing: Vec<(usize, Brep)> = Vec::new();
    let mut run_on: Vec<(PastOpening, Column)> = Vec::with_capacity(slots.len());
    let mut left = None;
    for (i, s) in crossed.iter().filter_map(|i| Some((*i, slots.get(*i)?))) {
        let (mut read, mut made, mut failed, mut in_the_way) = (Some(s), false, false, false);
        while let Some(r) = read {
            let tried = cx.scratch.owed_mark();
            let got = match r.plan(body) {
                Some(plan) => match filled_round(body, &plan, meter, cx)? {
                    Columns::Made(columns) => {
                        // what stands in the blend's way leaves each piece to its wall
                        let mut columns = columns;
                        let mut posts = Vec::new();
                        for b in columns.iter_mut().filter_map(|c| c.stands.take()) {
                            let Some(b) = r.posts(b, meter, cx)? else {
                                return Ok(Start::Break(Err((
                                    s.edge,
                                    s.wall,
                                    BesideWhy::NotBuilt,
                                ))));
                            };
                            posts.extend(b);
                        }
                        for b in &posts {
                            in_the_way |= r.cuts(b, meter, cx)?;
                        }
                        if in_the_way {
                            drop(cx.scratch.take_owed(tried));
                            break;
                        }
                        standing.extend(posts.into_iter().map(|b| (i, b)));
                        run_on.extend(columns.into_iter().map(|c| (plan.clone(), c)));
                        made = true;
                        break;
                    }
                    got => got,
                },
                None => Columns::Failed,
            };
            // what the first reading gives holds, unless one along another edge is made: that one may
            // hold nothing of the part
            failed |= matches!(got, Columns::Failed) && core::ptr::eq(r, s);
            read = r.other();
        }
        // the walls leave what the blend reaches of a floor that begins farther in
        if !made && (failed || s.has_step() && !in_the_way) {
            return Ok(Start::Break(Err((s.edge, s.wall, BesideWhy::NotBuilt))));
        }
        if !made && s.over {
            // over a window's ceiling the ordinary blend would leave out what it cuts off there
            if !s.round {
                return Ok(Start::Break(Err((s.edge, s.wall, BesideWhy::NotClear))));
            }
            left = left.or(Some((s.edge, s.wall)));
        }
    }
    let lone = ends.first().map(|l| (l.edge, l.wall));
    let first = crossed.first().and_then(|i| slots.get(*i));
    let slot = first.filter(|_| !run_on.is_empty());
    let Some((edge, wall)) = lone.or_else(|| slot.map(|s| (s.edge, s.wall))) else {
        return Ok(Start::Break(Ok(None)));
    };
    // round a circle the ordinary blend is asked first, but it is not asked here
    if let Some((edge, wall)) = left {
        return Ok(Start::Break(Err((edge, wall, BesideWhy::NotClear))));
    }
    let mut asked: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    for a in asks {
        for e in &a.edges {
            asked.entry(*e).or_insert(a);
        }
    }
    let ask_of = |e: EdgeId| asked.get(&e).copied();
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut near = ends.iter().map(|l| l.near).fold(0.0, f64::max);
    let mut plans: Vec<PastOpening> = Vec::new();
    // the walls whose openings they fill
    let mut filled: BTreeSet<FaceId> = BTreeSet::new();
    let mut notches = Vec::with_capacity(ends.len());
    // the blocks joined to the part for a while, over an end on a step
    let mut blocks = Vec::new();
    // one filling serves every end on its opening: they bend one way
    let mut bends: BTreeMap<FaceId, Bend> = BTreeMap::new();
    let mut boxed = false;
    for l in ends {
        let length = body
            .edge(l.edge)
            .map(scx_brep::Edge::ends)
            .and_then(|[a, b]| Some(body.vertex(a)?.point().distance(body.vertex(b)?.point())))
            .unwrap_or(0.0);
        let Some(notch) = l.notch(length) else {
            return Ok(Start::Break(Err((l.edge, l.wall, BesideWhy::PastThePart))));
        };
        if l.level {
            blocks.push(notch);
            continue;
        }
        notches.push(notch);
        if l.fill && !bends_one_way(&mut bends, l.wall, l.bend) {
            return Ok(Start::Break(Err((l.edge, l.wall, BesideWhy::MixedBends))));
        }
        if !l.fill || filled.contains(&l.wall) {
            continue;
        }
        let before = meter.used();
        let fillings = l.fillings(body, &mut boxed, &mut meter.budget, cx);
        cx.scratch.note_charged(meter.used().saturating_sub(before));
        match fillings? {
            Ok(fillings) => {
                for p in fillings {
                    if !p.walls.iter().any(|w| filled.contains(w)) {
                        filled.extend(&p.walls);
                        plans.push(p);
                    }
                }
            }
            Err(why) => return Ok(Start::Break(Err((l.edge, l.wall, why)))),
        }
    }
    // an opening with both its pieces picked alike beside these ends is filled too: one blend
    // across it
    let mut across: Vec<Opened> = Vec::new();
    let mut reaches: Vec<f64> = Vec::new();
    for &e in &picked {
        let Some((ask, reach)) = ask_of(e).and_then(|a| Some((a, super::reach_of(&a.size)?)))
        else {
            continue;
        };
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if ends.iter().any(|l| l.edge == e && l.v == v) {
                continue;
            }
            let one = |o: EdgeId, a: &BlendAsk| {
                let (Ok(x), Ok(y)) = (faces_of(body, e).try_into(), faces_of(body, o).try_into())
                else {
                    return false;
                };
                [false, true]
                    .into_iter()
                    .any(|turned| super::alike_across((ask, x), (a, y), turned))
            };
            let shared = |w: FaceId| {
                picked.iter().any(|&o| {
                    o != e
                        && ask_of(o).is_some_and(|a| one(o, a))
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
            return Ok(Start::Break(Err((edge, at.wall, BesideWhy::MixedBends))));
        };
        if filled.contains(&at.wall) {
            continue;
        }
        let walls = [at.wall];
        let span = 2.0 * at.radius + reach;
        let by = allowance(body, at.end.0, span, cx);
        near = near.max(by);
        let both = bend == Bend::Convex;
        let plan = plan_over_at(body, at, &walls, &across, reach, by, span, both, meter, cx)?;
        filled.extend(plan.iter().flat_map(|p| &p.walls));
        plans.extend(plan);
    }
    let mut columns = match columns(body, &plans, true, meter, cx)? {
        Columns::Made(c) => c,
        Columns::Inapplicable => {
            return Ok(Start::Break(Err((edge, wall, BesideWhy::NotClear))));
        }
        Columns::Failed => return Ok(Start::Break(Err((edge, wall, BesideWhy::NotBuilt)))),
    };
    // perf: PF12383: per end on a step, a prism, a cut and the two Booleans of a filling
    for block in &blocks {
        let not_built = Ok(Start::Break(Err((
            block.edge,
            block.wall,
            BesideWhy::NotBuilt,
        ))));
        let Some(col) = block.solid(meter, cx)? else {
            return not_built;
        };
        let Some(tool) = meter.op(&col, body, scx_boolean::BooleanOp::Subtract, cx)? else {
            return not_built;
        };
        columns.push(Column {
            fills: vec![col.clone()],
            col,
            tool: tool.body,
            stands: None,
        });
    }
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
        Ok(Some(mut d)) => {
            let before = meter.used();
            // what stands in a slot has to be whole in the blended part: what of it the blend takes
            // between the points read of it is told here
            // perf: #3597: one Boolean per slot in which something stands beside the blend
            let mut cut = BTreeSet::new();
            for (i, stood) in &standing {
                let lost = meter.op(stood, &d.done.body, scx_boolean::BooleanOp::Subtract, cx)?;
                let Some(lost) = lost else {
                    return Ok(Start::Break(Err((edge, wall, BesideWhy::NotBuilt))));
                };
                if lost.body.faces().len() > 0 {
                    cut.insert(*i);
                }
            }
            if !cut.is_empty() {
                return Ok(Start::Continue(cut));
            }
            d.done.report.work = d.done.report.work.saturating_add(meter.used() - before);
            let before = meter.used();
            let named = own_pieces(&mut d.done, body, ends, &mut meter.budget, cx);
            let spent = meter.used().saturating_sub(before);
            cx.scratch.note_charged(spent);
            d.done.report.work = d.done.report.work.saturating_add(spent);
            Ok(Start::Break(if named? {
                Ok(Some(d))
            } else {
                Err((edge, wall, BesideWhy::NotBuilt))
            }))
        }
        Ok(None) => Ok(Start::Break(Err((edge, wall, BesideWhy::NotBuilt)))),
        Err(InsertError::BesideOpening { edge, wall, why }) => {
            Ok(Start::Break(Err((edge, wall, why))))
        }
        Err(e) => Err(e),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;

    use super::super::edge_middle;
    use super::*;
    use crate::past_opening::tests::{bitten_disc, fail_after, in_cx, steps};

    /// What a section on the end's plane is clear of: the section is a triangle under a chamfer, less
    /// its bow under a round, on a plane square to the edge or leaning along it. A hole behind the
    /// chamfer, one between the round and its chord, one inside, one across and one that touches.
    #[test]
    fn a_section_is_clear_of_what_stands_off_its_own_outline() {
        let (d, corner) = (10.0, Point3::new(3.0, 6.0, 20.0));
        let hole = |y: f64, z: f64, r: f64| (y, z, r);
        for lean in [0.0, 0.7] {
            let on = |y: f64, z: f64| corner + Vec3::new(lean * z, y, z);
            let [e, r0, r1] = [on(0.0, 0.0), on(0.0, -d), on(-d, 0.0)];
            let side = |ends| Part { ends, bow: None };
            let outline = |bow| Outline {
                corners: [e, r0, r1],
                parts: [
                    side([e, r0]),
                    Part {
                        ends: [r0, r1],
                        bow,
                    },
                    side([r1, e]),
                ],
            };
            let chamfer = outline(None);
            let round = outline(Some((e, 0.5_f64.sqrt())));
            // the plane's own circles, as conics of four arcs
            let clear = |o: &Outline, (y, z, r): (f64, f64, f64)| {
                let mut budget = Budget::unlimited();
                let at = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
                let by = |k: usize| on(y + r * at[k].0, z + r * at[k].1);
                (0..4).all(|k| {
                    let top = on(
                        y + r * (at[k].0 + at[k + 1].0),
                        z + r * (at[k].1 + at[k + 1].1),
                    );
                    let arc = Part {
                        ends: [by(k), by(k + 1)],
                        bow: Some((top, 0.5_f64.sqrt())),
                    };
                    let (c, over) = arc.curve().unwrap();
                    let gap = Length::from_mm(1e-5);
                    o.clear_of(&c, over, gap, &mut budget, &Stop::new())
                        .unwrap()
                })
            };
            // the chord's middle is 7.07 from the edge, the round's 4.14
            for (what, h, of_chamfer, of_round) in [
                ("behind both", hole(-6.0, -6.0, 1.0), true, true),
                (
                    "under the round, over the chamfer",
                    hole(-4.0, -4.0, 1.0),
                    false,
                    true,
                ),
                ("within both", hole(-1.0, -1.0, 0.3), false, false),
                ("across the round", hole(-3.0, -3.0, 1.0), false, false),
                ("about both", hole(-4.0, -4.0, 40.0), true, true),
                ("a side's end", hole(-11.0, -1.0, 1.0), true, true),
                (
                    "nearer than the resolution",
                    hole(
                        -5.0 - 0.5_f64.sqrt() - 5e-6,
                        -5.0 - 0.5_f64.sqrt() - 5e-6,
                        1.0,
                    ),
                    false,
                    true,
                ),
                (
                    "just past the resolution",
                    hole(
                        -5.0 - 0.5_f64.sqrt() - 8e-6,
                        -5.0 - 0.5_f64.sqrt() - 8e-6,
                        1.0,
                    ),
                    true,
                    true,
                ),
            ] {
                assert_eq!(
                    clear(&chamfer, h),
                    of_chamfer,
                    "{what}, chamfer, lean {lean}"
                );
                assert_eq!(clear(&round, h), of_round, "{what}, round, lean {lean}");
            }
        }
    }

    /// A curve of straight pieces through `at`, one to a unit of its parameter.
    fn through(at: &[[f64; 3]]) -> (Curve, Extent1d) {
        let last = (at.len() - 1) as f64;
        let mut knots = vec![0.0];
        knots.extend((0..at.len()).map(|k| k as f64));
        knots.push(last);
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let curve = scx_nurbs::NurbsCurve::new(knots, at.to_vec(), None).unwrap();
        (
            Curve::Nurbs(Arc::new(curve)),
            Extent1d::new(0.0, last).unwrap(),
        )
    }

    /// The section of a chamfer of 10 along x, its corner at the origin and its rails at -10 on y
    /// and on z.
    fn chamfer_of_ten() -> Outline {
        let on = |y: f64, z: f64| Point3::new(0.0, y, z);
        let [e, r0, r1] = [on(0.0, 0.0), on(0.0, -10.0), on(-10.0, 0.0)];
        let side = |ends| Part { ends, bow: None };
        Outline {
            corners: [e, r0, r1],
            parts: [side([e, r0]), side([r0, r1]), side([r1, e])],
        }
    }

    /// An edge that carries a face on from a rail is cut short by what is proved to stay at the rail, not
    /// by where it first leaves it: one that leaves and comes back within what is left out keeps all of
    /// that, one farther on that comes back to the section is not clear of it, and one that only comes
    /// nearer than the resolution is not either. A straight one of the same length is clear.
    #[test]
    fn an_edge_that_carries_a_face_on_is_cut_where_it_is_proved_to_stay() {
        let fine = 1e-5;
        let free = |at: &[[f64; 3]]| {
            let (curve, all) = through(at);
            let mut budget = Budget::unlimited();
            let parts = parts(&curve, all, [true, false], fine, &mut |_| Ok(())).unwrap();
            // what is left out is within twice the resolution, all of it
            let first = parts
                .iter()
                .map(|p| p.0.min())
                .fold(f64::INFINITY, f64::min);
            for k in 0..=1000 {
                let p = curve.point(first * f64::from(k) / 1000.0);
                assert!(p.distance(curve.point(0.0)) <= 2.0 * fine, "{at:?}: {k}");
            }
            parts.iter().all(|&(over, near)| {
                let gap = Length::from_mm(if near { 0.0 } else { fine });
                chamfer_of_ten()
                    .clear_of(&curve, over, gap, &mut budget, &Stop::new())
                    .unwrap()
            })
        };
        let rail = [0.0, 0.0, -10.0];
        let on = |y: f64, z: f64| [0.0, y, -10.0 - z];
        // straight on down the wall, and leaning
        assert!(free(&[rail, on(0.0, 4.0)]));
        assert!(free(&[rail, on(-1.0, 4.0)]));
        // out by three times the resolution and back to the rail, all in the first thousandth of what
        // a box of its ends would hold, then on
        assert!(!free(&[
            rail,
            on(0.0, 3.0 * fine),
            on(0.0, 0.0),
            on(0.0, 4.0)
        ]));
        // back into the section, and back to a third of the resolution from it
        assert!(!free(&[rail, on(0.0, 2.0), on(-1.0, -3.0)]));
        let hair = fine / 3.0;
        assert!(!free(&[
            rail,
            on(0.0, 2.0),
            on(-1.0, hair - 1.0),
            on(-3.0, 2.0)
        ]));
        // the same, ten times the resolution off
        assert!(free(&[
            rail,
            on(0.0, 2.0),
            on(-1.0, 10.0 * fine - 1.0),
            on(-3.0, 2.0)
        ]));
        // no longer than what is left out: kept whole, and not clear
        assert!(!free(&[rail, on(0.0, fine)]));
    }

    /// The reading of what stands by the section is paid as it goes, on every way out: an outline of
    /// many edges none of which is near, one with the near edge last, and one that carries the wall
    /// on by a curve of many points. On any less than it takes it is out of budget, by no more than one read
    /// past the grant, and a stop is heard at any step.
    #[test]
    fn what_stands_by_the_section_is_paid_as_it_is_read() {
        let corner = Point3::new(0.0, 0.0, 0.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        // a plate across the edge, its outline of many sides round (30, 30), and a peak at the last
        let plate = |peak: bool| {
            let n = 40_usize;
            let mut at: Vec<Point2> = (0..n)
                .map(|k| {
                    // round from beside the peak's place to its other side
                    let turn = core::f64::consts::TAU * (0.625 + (k as f64 + 0.5) / n as f64);
                    Point2::new(30.0 + 5.0 * fmath::cos(turn), 30.0 + 5.0 * fmath::sin(turn))
                })
                .collect();
            if peak {
                at.push(Point2::new(-2.0, -2.0));
            }
            let sides = (0..at.len())
                .map(|k| Segment::line(at[k], at[(k + 1) % at.len()]))
                .collect();
            in_cx(|cx| {
                let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
                let f = Frame::new(corner, x, Vec3::new(0.0, 1.0, 0.0)).unwrap();
                let span = scx_make::Span::new(Length::ZERO, Length::from_mm(1.0));
                scx_make::extrude(&region, &f, span, cx).unwrap().body
            })
        };
        let notch = Notch {
            frame: Frame::WORLD,
            sides: Vec::new(),
            span: [0.0; 2],
            end: (corner, x),
            section: chamfer_of_ten(),
            wall: plate(false).faces().next().unwrap().id(),
            edge: plate(false).edges().next().unwrap().id(),
            near: 1e-5,
            fine: 1e-5,
        };
        for (peak, clear) in [(false, true), (true, false)] {
            let body = plate(peak);
            let flat: Vec<FaceId> = body.faces().map(Face::id).collect();
            let zone = Length::from_mm(1e-5);
            let read = |budget: &mut Budget, stop: &Stop| {
                notch.nothing_near(&flat, (&[], &[]), (&body, zone), budget, stop)
            };
            let mut all = Budget::unlimited();
            assert_eq!(read(&mut all, &Stop::new()), Ok(clear));
            // a unit a use at least, a miss or a hit
            assert!(all.used() > 40, "{}", all.used());
            for grant in 0..all.used() {
                let mut short = Budget::new(grant);
                assert_eq!(
                    read(&mut short, &Stop::new()),
                    Err(ErrorKind::Exhausted),
                    "{grant}"
                );
                assert!(short.used() <= grant + 8, "{} on {grant}", short.used());
            }
            assert_eq!(read(&mut Budget::new(all.used()), &Stop::new()), Ok(clear));
            let set = Stop::new();
            set.set();
            let mut none = Budget::unlimited();
            assert_eq!(read(&mut none, &set), Err(ErrorKind::Cancelled));
            assert_eq!(none.used(), 0);
            // through the operation the work is settled whether it is read out, cut short or stopped
            for (grant, stop) in [(u64::MAX, false), (all.used() / 2, false), (u64::MAX, true)] {
                let doc = Document::default();
                let settings = Settings::new().with_budget(grant);
                let (mut scratch, halt) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &halt, &NoTrace);
                let mut m = Meter::new(&cx, 0, false, None).unwrap();
                if stop {
                    halt.set();
                }
                let got = notch.stands_free(&flat, (&[], &[]), &body, &mut m, &mut cx);
                assert_eq!(got.is_ok(), grant == u64::MAX && !stop, "{got:?}");
                assert_eq!(cx.scratch.charged(), m.used());
            }
        }
        // a curve of many points that carries the wall on: each read pays for them all
        let dense: Vec<[f64; 3]> = (0..=1600)
            .map(|k| [0.0, 0.0, -10.0 - f64::from(k) * 1e-2])
            .collect();
        let (curve, whole) = through(&dense);
        let cut = |pay: &mut dyn FnMut(u64) -> Result<(), ErrorKind>| {
            parts(&curve, whole, [true, false], 1e-5, &mut |n| pay(n))
        };
        let mut steps = Vec::new();
        assert_eq!(
            cut(&mut |n| {
                steps.push(n);
                Ok(())
            })
            .unwrap()
            .len(),
            2
        );
        assert!(
            steps.len() > 20 && steps.iter().all(|n| *n >= 100),
            "{steps:?}"
        );
        for k in 0..steps.len() {
            let mut at = 0;
            let got = cut(&mut |_| {
                at += 1;
                if at > k {
                    Err(ErrorKind::Cancelled)
                } else {
                    Ok(())
                }
            });
            assert_eq!(got, Err(ErrorKind::Cancelled));
            assert_eq!(at, k + 1);
        }
    }

    /// No body is known whose one opening parts edges of both bends; the reading refuses one all
    /// the same, whichever comes first.
    #[test]
    fn one_opening_is_not_filled_by_both_bends() {
        let (_, _, wall, other) = bitten_disc(false);
        for [a, b] in [[Bend::Convex, Bend::Concave], [Bend::Concave, Bend::Convex]] {
            let mut bends = BTreeMap::new();
            assert!(bends_one_way(&mut bends, wall, a));
            assert!(bends_one_way(&mut bends, wall, a));
            assert!(!bends_one_way(&mut bends, wall, b));
            assert!(bends_one_way(&mut bends, other, b));
        }
    }

    /// A groove of radius 2 along y in a block's top, its axis in that plane: of the lines along x one
    /// through the groove leaves the part there, one under it does not, one that touches its bottom
    /// and one along the top face tell nothing; the same for the faces as nets, which are not read as
    /// planes or cylinders here.
    #[test]
    fn a_line_that_touches_a_face_or_runs_along_it_tells_nothing() {
        let mm = Length::from_mm;
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let drawn = in_cx(|cx| {
            let at = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
            let block = scx_make::block(&at, [60.0, 30.0, 10.0].map(mm), cx).unwrap();
            let at = Frame::new(Point3::new(30.0, -5.0, 10.0), y, x).unwrap();
            let bore = scx_make::cylinder(&at, mm(2.0), mm(40.0), cx).unwrap();
            boolean(&block.body, &bore.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let all: Vec<FaceId> = drawn.faces().map(Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
        for body in [&drawn, &nets] {
            let holds = |p: Point3| {
                body.faces()
                    .map(Face::id)
                    .find(|f| {
                        scx_bodyq::face_contains(
                            body,
                            *f,
                            p,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .is_ok_and(|on| on)
                    })
                    .unwrap()
            };
            let (groove, top) = (
                holds(Point3::new(30.0, 15.0, 8.0)),
                holds(Point3::new(10.0, 15.0, 10.0)),
            );
            let edge = body
                .edges()
                .map(scx_brep::Edge::id)
                .find(|e| {
                    edge_middle(body, *e)
                        .is_some_and(|m| m.distance(Point3::new(14.0, 0.0, 10.0)) < 1e-6)
                })
                .unwrap();
            let opening = Beyond {
                edge,
                wall: groove,
                sides: [top; 2],
                section: [Side::Flat(z), Side::Flat(-y)],
                round: false,
                at: Point3::new(28.0, 0.0, 10.0),
                onward: x,
                run: [-28.0, 32.0],
                near: 1e-5,
                fine: 1e-9,
            };
            let meets = |face: FaceId, high: f64| {
                in_cx(|cx| {
                    let on = Point3::new(28.0, 15.0, high);
                    opening.meets(body, face, on, &mut Budget::unlimited(), cx)
                })
                .unwrap()
            };
            let Meets::Leaves(p) = meets(groove, 9.0) else {
                panic!("a line through the groove")
            };
            assert!((p.x - (30.0 - 3.0_f64.sqrt())).abs() < 1e-9, "{p:?}");
            assert!(matches!(meets(groove, 7.0), Meets::Not));
            assert!(matches!(meets(groove, 8.0), Meets::Unread));
            assert!(matches!(meets(top, 10.0), Meets::Unread));
            // what the wall did not tell stays not told where no neighbour settles it; a line seen to
            // pass under it passes, and beside the other one does not hide it
            let carried = |lows: &[f64]| {
                let corner = |z: &f64| Vec3::new(0.0, 15.0, *z);
                let about: Vec<Vec3> = lows.iter().chain(&[-1.0]).map(corner).collect();
                in_cx(|cx| {
                    let budget = &mut Budget::unlimited();
                    let off = opening.off_the_wall(body, &about, &about, budget, cx)?;
                    let unread: Vec<bool> = off.iter().map(|l| l.unread).collect();
                    let carry = opening.carry(body, &about, off, true, budget, cx)?;
                    Ok::<_, InsertError>((unread, carry))
                })
                .unwrap()
            };
            assert_eq!(carried(&[-2.0]), (vec![true], Carry::Unread));
            assert_eq!(carried(&[-3.0]), (vec![false], Carry::Passes));
            assert_eq!(carried(&[-3.0, -2.0]), (vec![false, true], Carry::Unread));
        }
    }

    /// A line in the plane of a prism's three-cornered top that is on it over the last tenth of its box
    /// alone: it may run along the face, and is no line that misses it. One past the box misses it.
    #[test]
    fn a_line_on_the_last_tenth_of_a_face_does_not_miss_it() {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let drawn = in_cx(|cx| {
            let up = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
            prism(&[[0.0, 0.0], [60.0, 0.0], [60.0, 30.0]], up, 10.0, cx)
        });
        let all: Vec<FaceId> = drawn.faces().map(Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
        for body in [&drawn, &nets] {
            let face = body.faces().map(Face::id).find(|f| {
                let p = Point3::new(59.0, 27.0, 10.0);
                let on =
                    scx_bodyq::face_contains(body, *f, p, &mut Budget::unlimited(), &Stop::new());
                on.is_ok_and(|on| on)
            });
            let opening = Beyond {
                edge: body.edges().map(scx_brep::Edge::id).next().unwrap(),
                wall: face.unwrap(),
                sides: [face.unwrap(); 2],
                section: [Side::Flat(z), Side::Flat(z)],
                round: false,
                at: Point3::new(0.0, 0.0, 10.0),
                onward: x,
                run: [0.0, 60.0],
                near: 1e-5,
                fine: 1e-5,
            };
            let meets = |y: f64| {
                in_cx(|cx| {
                    let on = Point3::new(0.0, y, 10.0);
                    opening.meets(body, opening.wall, on, &mut Budget::unlimited(), cx)
                })
                .unwrap()
            };
            assert!(matches!(meets(27.0), Meets::Unread));
            assert!(matches!(meets(31.0), Meets::Not));
        }
    }

    /// A square plate with a hole of 16 sides, its corners level with one another in pairs, so that the
    /// trim of the top does not place the hole's middle where the loop starts at some corners: a line
    /// up through the hole is not told there, and is no exit. Where it is placed, the line misses the
    /// face; one through the material leaves there, wherever the loop starts.
    #[test]
    fn a_line_through_a_hole_the_trim_does_not_place_is_no_exit() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let lines = |points: &[[f64; 2]]| -> Vec<Segment> {
            let next = points.iter().cycle().skip(1);
            let ends = points.iter().zip(next);
            ends.map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
                .collect()
        };
        let k = 0.618_033_988_749_894_9;
        let mut inner = Vec::new();
        for turns in 0..4 {
            for [mut x, mut y] in [[1.0, 0.0], [0.9, 0.2], [1.0, k], [0.5, 0.8]] {
                for _ in 0..turns {
                    (x, y) = (-y, x);
                }
                inner.push([x, y]);
            }
        }
        inner.reverse();
        for (first, told) in [(0, true), (3, false), (7, false), (11, false), (15, false)] {
            let mut hole = inner.clone();
            hole.rotate_left(first);
            let body = in_cx(|cx| {
                let outer = lines(&[[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]]);
                let region = Region::new(outer, vec![lines(&hole)], cx.doc.resolution()).unwrap();
                let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
                scx_make::extrude(&region, &Frame::WORLD, span, cx)
                    .unwrap()
                    .body
            });
            let top = Point3::new(3.0, 0.0, 10.0);
            let top = body.faces().map(Face::id).find(|f| {
                scx_bodyq::face_contains(&body, *f, top, &mut Budget::unlimited(), &Stop::new())
                    .is_ok_and(|on| on)
            });
            let top = top.unwrap();
            let opening = Beyond {
                edge: body.edges().map(scx_brep::Edge::id).next().unwrap(),
                wall: top,
                sides: [top; 2],
                section: [Side::Flat(up), Side::Flat(up)],
                round: false,
                at: Point3::new(0.0, 0.0, 5.0),
                onward: up,
                run: [-10.0, 10.0],
                near: 1e-5,
                fine: 1e-5,
            };
            let meets = |x: f64| {
                let on = Point3::new(x, 0.0, 5.0);
                in_cx(|cx| opening.meets(&body, top, on, &mut Budget::unlimited(), cx)).unwrap()
            };
            // the case is what it says: a proved region, a place it does not tell of
            let face = body.face(top).unwrap();
            assert!(face.is_region_proved());
            assert_eq!(
                face.contains_uv(Point2::new(0.0, 0.0)).is_some(),
                told,
                "{first}"
            );
            let middle = meets(0.0);
            let right = if told {
                matches!(middle, Meets::Not)
            } else {
                matches!(middle, Meets::Unread)
            };
            assert!(right, "{first}");
            let Meets::Leaves(p) = meets(3.0) else {
                panic!("{first}: a line through the material")
            };
            assert!(p.distance(Point3::new(3.0, 0.0, 10.0)) < 1e-9);
            // the plain question keeps such a place
            let hits = scx_bodyq::face_line_hits(
                &body,
                top,
                opening.at,
                up,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(hits.unwrap().len(), usize::from(!told));
        }
    }

    /// A flat net pays for the read that shows it flat: a unit short, or stopped, it is no answer.
    #[test]
    fn a_net_is_paid_for_before_it_is_called_flat() {
        let mm = Length::from_mm;
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let drawn = in_cx(|cx| {
            let at = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
            scx_make::block(&at, [60.0, 30.0, 10.0].map(mm), cx)
                .unwrap()
                .body
        });
        let all: Vec<FaceId> = drawn.faces().map(Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&drawn, &all).unwrap().body;
        let p = Point3::new(9.0, 9.0, 10.0);
        let top = nets.faces().map(Face::id).find(|f| {
            scx_bodyq::face_contains(&nets, *f, p, &mut Budget::unlimited(), &Stop::new())
                .is_ok_and(|on| on)
        });
        let read = |limit: u64, stop: &Stop| {
            let (doc, settings) = (Document::default(), Settings::new());
            let mut scratch = Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let flat = on_tangent_plane(&nets, top.unwrap(), (p, z), 1e-6, &mut budget, &cx);
            (flat, budget.used())
        };
        let (flat, work) = read(u64::MAX / 2, &Stop::new());
        assert!(flat.unwrap() && work >= 4);
        assert!(read(work, &Stop::new()).0.unwrap());
        let short = read(work - 1, &Stop::new()).0;
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = read(u64::MAX / 2, &stop).0.unwrap_err();
        assert_eq!(stopped.kind(), ErrorKind::Cancelled);
    }

    /// A block 40 long for each of `bores`, 30 deep and 20 high, `teeth` steps in its back, each bore of
    /// radius 6 down through it 2 inside its front; and `notches` cut across the first bore's foot.
    fn bored(bores: u32, teeth: u32, notches: u32) -> Brep {
        let mm = Length::from_mm;
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let long = 40.0 * f64::from(bores);
        let mut plan = vec![[0.0, 0.0], [long, 0.0]];
        let wide = long / f64::from(teeth);
        for i in 0..teeth {
            let x = long - wide * f64::from(i);
            let half = x - 0.5 * wide;
            plan.extend([[x, 29.0], [half, 29.0], [half, 30.0], [x - wide, 30.0]]);
        }
        in_cx(|cx| {
            let on = |p: [f64; 3]| Frame::new(Point3::new(p[0], p[1], p[2]), z, x).unwrap();
            let cut = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
                boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
            };
            let mut body = prism(&plan, on([0.0; 3]), 20.0, cx);
            for i in 0..bores {
                let at = on([20.0 + 40.0 * f64::from(i), 2.0, -1.0]);
                let bore = scx_make::cylinder(&at, mm(6.0), mm(30.0), cx).unwrap().body;
                body = cut(&body, &bore, cx);
            }
            for i in 0..notches {
                let at = on([10.0, 3.0 + 0.5 * f64::from(i), -1.0]);
                let notch = scx_make::block(&at, [20.0, 0.2, 2.0].map(mm), cx);
                body = cut(&body, &notch.unwrap().body, cx);
            }
            body
        })
    }

    /// Every other piece of the front's top edge of [`bored`], chamfered 10 by 12: past each bore.
    fn every_other(body: &Brep, bores: u32) -> [BlendAsk; 1] {
        let edges: Vec<EdgeId> = (0..=bores)
            .step_by(2)
            .map(|i| {
                let x = 40.0 * f64::from(i);
                let x = x.clamp(5.0, 40.0 * f64::from(bores) - 5.0);
                let on = Point3::new(x, 0.0, 20.0);
                let along = |e: &scx_brep::Edge<'_>| {
                    let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                    (a.distance(on) + b.distance(on) - a.distance(b)).abs() < 1e-9
                };
                body.edges().find(along).unwrap().id()
            })
            .collect();
        let along = faces_of(body, edges[0])[0];
        [BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(10.0),
                second: Length::from_mm(12.0),
                along,
            }),
            section: Section::Chord,
        }]
    }

    /// `holes` holes down through [`bored`] a millimetre apart, in its top and foot and away
    /// from its front: loops that have nothing to do with the edges at the openings.
    fn pierced(holes: u32) -> Brep {
        let mm = Length::from_mm;
        let mut body = bored(2, 1, 0);
        in_cx(|cx| {
            for i in 0..holes {
                let at = Point3::new(3.0 + f64::from(i), 20.0, -1.0);
                let on =
                    Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
                let hole = scx_make::cylinder(&on, mm(0.25), mm(30.0), cx)
                    .unwrap()
                    .body;
                body = boolean(&body, &hole, BooleanOp::Subtract, cx).unwrap().body;
            }
        });
        body
    }

    /// Where a wrong name is still on an edge, naming it anew and composing the changes again are paid for
    /// before either starts: on a short balance or a stop, at whichever payment, no more loops and entries are
    /// read than were paid for, however many the part and its history hold, and nothing is written (t2's
    /// review 1398A).
    #[test]
    fn a_new_name_is_paid_for_before_the_part_is_written() {
        use scx_brep::Merge;
        use scx_brep::op::Report;

        const FAR: u32 = 10_000;
        let far = |others: u32| {
            let mut c = Changes::default();
            c.edges.merged = (0..others)
                .map(|k| Merge {
                    survivor: EdgeId::from_raw(FAR + 3 * k),
                    absorbed: vec![EdgeId::from_raw(FAR + 3 * k + 1)],
                    taken: vec![Origin::Edge(EdgeId::from_raw(FAR + 3 * k + 2))],
                })
                .collect();
            c.faces.merged = (0..others)
                .map(|k| Merge {
                    survivor: FaceId::from_raw(FAR + 2 * k),
                    absorbed: vec![FaceId::from_raw(FAR + 2 * k + 1)],
                    taken: Vec::new(),
                })
                .collect();
            c
        };
        // what a call reached and paid with `limit`, stopped at its payment `at`
        let run = |holes: u32| {
            let body = pierced(holes);
            let asks = every_other(&body, 2);
            let ends = in_cx(|cx| {
                let budget = &mut Budget::unlimited();
                read_ends(
                    &body,
                    &asks,
                    &mut Forms::default(),
                    &mut Vec::new(),
                    budget,
                    cx,
                )
            })
            .unwrap();
            let [left, right] = [asks[0].edges[0], asks[0].edges[1]];
            let middle = ends[0].next.unwrap();
            // the part 40 on: the first pick's name lies on the middle, and the middle's on the last
            let moved = in_cx(|cx| {
                let mut draft = body.edit();
                let on = scx_num::math::Affine::translation(Vec3::new(40.0, 0.0, 0.0));
                draft.transform(&on, cx.doc).unwrap();
                draft.finish(cx.doc).unwrap().0
            });
            let call = move |others: u32, limit: u64, at: usize| {
                let (doc, settings) = (Document::default(), Settings::new());
                let (stop, mut scratch) = (Stop::new(), Scratch::new());
                let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut budget = Budget::new(limit);
                let mut done = Done::new(moved.clone(), far(others), Report::empty(0));
                let mut found = None;
                let _late = (at < usize::MAX).then(|| fail_after(&stop, ("pay", at)));
                let mut reached = [0; 4];
                let [loops, entries, edits, composed] = &mut reached;
                *loops = steps(&stop, "loop", || {
                    *entries = steps(&stop, "change", || {
                        *edits = steps(&stop, "edit", || {
                            *composed = steps(&stop, "compose", || {
                                found = Some(own_pieces(&mut done, &body, &ends, &mut budget, &cx));
                            });
                        });
                    });
                });
                (found.unwrap(), done, reached, budget.used())
            };
            (call, [left, middle, right])
        };
        let open = u64::MAX / 2;
        let mut early = Vec::new();
        for holes in [0, 12] {
            let (call, [left, middle, right]) = run(holes);
            let (ok, done, [loops, entries, edits, composed], work) = call(0, open, usize::MAX);
            assert!(ok.unwrap());
            assert_eq!([entries, edits, composed], [0, 1, 1]);
            let out = &done.body;
            assert!(out.edge(left).is_none() && out.edge(middle).is_none());
            assert!(out.edge(right).is_some());
            // every loop of the part once, and those beside each of the two edges again
            let whole: usize = out.faces().map(|f| f.loops().len()).sum();
            let beside = done.changes.edges.created.iter().map(|(e, _)| {
                let faces = out.edge(*e).unwrap().fins().map(|x| x.face);
                faces
                    .map(|f| out.face(f).unwrap().loops().len())
                    .sum::<usize>()
            });
            assert_eq!(loops, whole + beside.sum::<usize>());
            assert!(loops > 6 * holes as usize);

            // nine for each merge of edges as it is priced, three as it is read after; two for faces
            let more = call(50, open, usize::MAX);
            assert_eq!((more.2[1], more.3), (100, work + 50 * (9 + 3 + 2)));

            // short: refused, with as little read whatever the part and its history hold
            for others in [0, 50] {
                let slots = 2 * out.edge_slots() + out.face_slots();
                for limit in [0, 3, 20, slots as u64 / 2, work / 2, work - 1] {
                    let (ok, _, [loops, entries, edits, composed], _) =
                        call(others, limit, usize::MAX);
                    assert!(matches!(ok, Err(InsertError::Exhausted(_))), "{limit}");
                    let read = (loops + entries) as u64;
                    assert!(read <= limit, "{read} read on {limit}, {holes} {others}");
                    assert!(composed <= edits, "{limit}");
                    if limit <= 20 {
                        assert_eq!([loops, edits, composed], [0; 3], "{limit}");
                        early.push((others, limit, entries));
                    }
                }
                // and stopped at each payment in turn
                let mut at = 0;
                loop {
                    let (ok, _, [loops, entries, edits, composed], _) = call(others, open, at);
                    if ok.is_ok() {
                        break;
                    }
                    assert_eq!(ok.unwrap_err().kind(), ErrorKind::Cancelled, "{at}");
                    assert!(loops + entries <= at, "{loops} {entries} read at {at}");
                    assert!(composed <= edits, "{at}");
                    at += 1;
                }
                assert!(at > loops_and(others, holes), "{at}");
            }
        }
        // the same with no holes and with many
        let (few, many) = early.split_at(early.len() / 2);
        assert_eq!(few, many);
    }

    /// The least payments a call of the test above makes: one for each hole's two loops and each change.
    fn loops_and(others: u32, holes: u32) -> usize {
        (2 * others + 2 * holes) as usize
    }

    /// An edge that absorbed others and is named anew: the new edge comes from each of them, so where each has
    /// another piece too its place, with all its faces came from, is found once for each. That is paid for,
    /// and refused before the changes are composed (t2's review 1399H).
    #[test]
    fn a_new_name_is_paid_for_once_for_each_edge_the_old_one_absorbed() {
        use scx_brep::Merge;
        use scx_brep::op::Report;

        let body = bored(2, 1, 0);
        let e = every_other(&body, 2)[0].edges[0];
        let faces = faces_of(&body, e);
        let far = EdgeId::from_raw(90_000);
        // `n` edges that are gone, of all of which another edge and a face beside `e` came
        let history = |n: u32, into: Option<EdgeId>| {
            let gone: Vec<EdgeId> = (0..n).map(|k| EdgeId::from_raw(10_000 + k)).collect();
            let all = || Origins::new(gone.iter().map(|g| Origin::Edge(*g)).collect());
            let mut c = Changes::default();
            c.edges.created = vec![(EdgeId::from_raw(80_000), all())];
            c.faces.created = vec![(faces[0], all())];
            match into {
                Some(survivor) => {
                    c.edges.merged = vec![Merge {
                        survivor,
                        absorbed: gone,
                        taken: Vec::new(),
                    }];
                }
                None => c.edges.removed = gone,
            }
            c
        };
        for n in [8, 64, 256] {
            let price = |c: &Changes| {
                paid(|budget, cx| pay_to_compose((&body, c), (&[e], &[]), budget, cx)).1
            };
            let plain = price(&history(n, None));
            // a merge that keeps its name has no place to find
            assert_eq!(price(&history(n, Some(far))), plain + 1, "{n}");
            let linked = history(n, Some(e));
            let work = price(&linked);
            let count = u64::from(n);
            // `e`, its two ends, and its two faces with what each came from
            let place = 3 + (1 + count) + (1 + 1);
            // the merge and its two fins; the place, once for each edge absorbed; and three pieces put in
            // order for each where there were two
            let more = 3 + count * place + count * (2 * (2 + place) - 2);
            assert_eq!(work, plain + more, "{n}");

            // how often the changes are composed on `limit`, and the changes
            let run = |limit: u64| {
                let (doc, settings) = (Document::default(), Settings::new());
                let (stop, mut scratch) = (Stop::new(), Scratch::new());
                let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut budget = Budget::new(limit);
                let mut done = Done::new(body.clone(), linked.clone(), Report::empty(0));
                let mut found = None;
                let mut edits = 0;
                let composed = steps(&stop, "compose", || {
                    edits = steps(&stop, "edit", || {
                        found = Some(rename(&mut done, &[e], &mut budget, &cx));
                    });
                });
                (found.unwrap(), done, [edits, composed], budget.used())
            };
            let (ok, done, reached, whole) = run(u64::MAX / 2);
            assert!(ok.unwrap() && whole > work);
            assert_eq!(reached, [1, 1]);
            // each edge absorbed is told as cut, the new edge among its pieces, by a place that names all the
            // face came from: that many origins were copied
            let new = |s: &scx_brep::Split<EdgeId>| {
                s.pieces
                    .iter()
                    .filter(|p| done.body.edge(**p).is_some())
                    .count()
            };
            let keys: usize = done.changes.edges.split.iter().map(new).sum();
            let from = done
                .changes
                .faces
                .origins(faces[0])
                .unwrap()
                .as_slice()
                .len();
            assert_eq!([keys, from], [n as usize; 2]);
            assert!(work - plain >= (keys * from) as u64);
            assert!(matches!(run(whole).0, Ok(true)));
            for limit in [plain, work - 1, work, whole - 1] {
                let (short, _, reached, _) = run(limit);
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{n} {limit}"
                );
                assert_eq!(reached, [0, 0], "{n} {limit}");
            }
        }
    }

    /// The work of `walk` on an open balance; one unit short it is exhausted, and stopped at any of its
    /// payments, the last too, it is cancelled.
    pub(super) fn paid<T>(
        walk: impl Fn(&mut Budget, &mut Cx<'_>) -> Result<T, InsertError>,
    ) -> (T, u64) {
        let on = |limit: u64, stop: &Stop| {
            let (doc, settings) = (Document::default(), Settings::new());
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let found = walk(&mut budget, &mut cx);
            (found, budget.used())
        };
        let open = u64::MAX / 2;
        let (found, work) = on(open, &Stop::new());
        let found = found.map_err(|e| format!("{e:?}")).unwrap();
        assert!(on(work, &Stop::new()).0.is_ok());
        if work > 0 {
            let short = on(work - 1, &Stop::new()).0.map(|_| ());
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
        }
        let stop = Stop::new();
        let pays = steps(&stop, "pay", || drop(on(open, &stop)));
        for after in [0, pays / 2, pays.saturating_sub(1)] {
            if after < pays {
                let stop = Stop::new();
                let _step = fail_after(&stop, ("pay", after));
                let stopped = on(open, &stop).0.map(|_| ()).unwrap_err();
                assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{after} of {pays}");
            }
        }
        (found, work)
    }

    /// An end past a ledge pays for every edge of the side its blend's foot stands on.
    #[test]
    fn a_ledge_pays_for_the_side_that_goes_on_under_it() {
        let read = |teeth: u32| {
            let block = |at: [[f64; 2]; 2], low: f64, high: f64, cx: &mut Cx<'_>| {
                let [[x0, y0], [x1, y1]] = at;
                let outline = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
                let frame = Frame::new(
                    Point3::new(0.0, 0.0, low),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                );
                prism(&outline, frame.unwrap(), high - low, cx)
            };
            let body = in_cx(|cx| {
                let mut body = block([[3.0, 0.0], [90.0, 20.0]], -20.0, 0.0, cx);
                for i in 0..teeth {
                    let x = 12.0 + 6.0 * f64::from(i);
                    let slot = block([[x, -1.0], [x + 3.0, 21.0]], -21.0, -12.0, cx);
                    body = boolean(&body, &slot, BooleanOp::Subtract, cx).unwrap().body;
                }
                let over = block([[0.0, 0.0], [90.0, 20.0]], 0.0, 9.0, cx);
                boolean(&body, &over, BooleanOp::Union, cx).unwrap().body
            });
            let middle = Point3::new(0.0, 0.0, 4.5);
            let mut edges = body.edges().map(scx_brep::Edge::id);
            let edge = edges
                .find(|e| edge_middle(&body, *e).is_some_and(|p| p.distance(middle) < 1e-9))
                .unwrap();
            let asks = [BlendAsk {
                edges: vec![edge],
                size: Size::Radius(Length::from_mm(5.0)),
                section: Section::Circle,
            }];
            let (ends, work) = paid(|budget, cx| {
                ledge::read(&body, &asks, (&[], &[]), &mut Forms::default(), budget, cx)
            });
            assert_eq!(ends.0.len(), 1);
            (work, body.edges().count() as u64)
        };
        let ((few, edges), (many, more)) = (read(2), read(9));
        // each slot leaves half its edges in the two sides, of which one is walked
        assert!(many >= few + (more - edges) / 4, "{few} {many}");
    }

    /// Two lengths on every other piece of an edge many bores part, past them all: what lies past each
    /// end and every edge asked for something in the opening is paid, the level ones far from any bore
    /// too, which are left out.
    #[test]
    fn a_wide_pick_of_two_lengths_pays_for_every_edge_it_passes() {
        let read = |bores: u32, teeth: u32| {
            let body = bored(bores, teeth, 0);
            let asks = every_other(&body, bores);
            let (ends, work) = paid(|budget, cx| {
                let mut unsure = Vec::new();
                read_ends(&body, &asks, &mut Forms::default(), &mut unsure, budget, cx)
            });
            assert_eq!(ends.len() as u32, bores);
            assert!(ends.iter().all(|l| l.fill));
            (work, body.edges().count() as u64)
        };
        let (few, edges) = read(4, 4);
        let (long, more) = read(4, 40);
        // four ends, each past every new edge
        assert!(long >= few + 4 * 3 * (more - edges), "{few} {long}");
        let (wide, _) = read(8, 4);
        assert!(wide >= 2 * few, "{few} {wide}");
    }

    /// Three pieces, the first and the last picked, the others under new names that each say they come from
    /// all three, with changes that tell mostly of other edges. Each end, name, entry, origin, absorbed edge and split piece is paid for,
    /// whether it is of an edge at an opening or not; one unit short nothing is given, nor at a late stop.
    #[test]
    fn each_entry_is_paid_for_as_the_pieces_get_their_names_back() {
        use scx_brep::op::Report;
        use scx_brep::{Merge, Split};

        let body = bored(2, 1, 0);
        let asks = every_other(&body, 2);
        let mut unsure = Vec::new();
        let ends = in_cx(|cx| {
            let budget = &mut Budget::unlimited();
            read_ends(&body, &asks, &mut Forms::default(), &mut unsure, budget, cx)
        })
        .unwrap();
        assert_eq!(ends.len(), 2);
        let (left, middle, right) = (asks[0].edges[0], ends[0].next.unwrap(), asks[0].edges[1]);
        let (out, moved) = in_cx(|cx| {
            let free = &mut Budget::unlimited();
            let (out, _) = named_anew(&body, &[middle, right], free, cx)
                .unwrap()
                .unwrap();
            let at = |x: f64| {
                let on = Point3::new(x, 0.0, 20.0);
                let near = |e: &scx_brep::Edge<'_>| {
                    edge_middle(&out, e.id()).is_some_and(|m| m.distance(on) < 1.0)
                };
                out.edges().find(near).unwrap().id()
            };
            let (m, r) = (at(40.0), at(73.0));
            (out, [m, r])
        });
        let far = |k: u32| EdgeId::from_raw(10_000 + k);
        let changes = |others: u32| {
            let mut c = Changes::default();
            // all three were one edge once, and so say both new ones
            let all = [left, middle, right].map(Origin::Edge).to_vec();
            c.edges.created = moved.map(|e| (e, Origins::new(all.clone()))).to_vec();
            c.edges.removed = vec![middle, right];
            c.edges.removed.sort_unstable();
            c.edges.split = vec![Split {
                from: right,
                pieces: moved.to_vec(),
            }];
            c.edges.merged = (0..others)
                .map(|k| Merge {
                    survivor: far(3 * k),
                    absorbed: vec![far(3 * k + 1)],
                    taken: vec![Origin::Edge(far(3 * k + 2))],
                })
                .collect();
            c
        };
        let run = |others: u32| {
            paid(|budget, cx| {
                let made = changes(others);
                let mut done = Done::new(out.clone(), made, Report::empty(0));
                assert!(own_pieces(&mut done, &body, &ends, budget, cx)?);
                Ok(done)
            })
        };
        let (done, few) = run(0);
        let edges = &done.changes.edges;
        assert_eq!(edges.kept(middle), [moved[0]]);
        assert_eq!(edges.kept(right), [moved[1]]);
        // an entry, what it absorbed and what it took in, for each merge of other edges
        assert_eq!(run(50).1, few + 3 * 50);

        // a new name takes the edge as it stands
        let placed = body.edge(right).unwrap().ends();
        let (done, _) = paid(|budget, cx| named_anew(&body, &[right], budget, cx));
        let (named, changes) = done.unwrap();
        let kept = changes.edges.kept(right);
        assert!(named.edge(right).is_none() && kept.len() == 1 && kept[0] != right);
        assert_eq!(named.edge(kept[0]).unwrap().ends(), placed);
    }

    /// No piece lies past the edge at the length asked: each edge is paid before it is looked at.
    #[test]
    fn a_search_for_a_piece_that_finds_none_pays_for_every_edge() {
        let search = |teeth: u32| {
            let body = bored(1, teeth, 0);
            let e = every_other(&body, 1)[0].edges[0];
            let v = body.edge(e).unwrap().ends();
            let v = v
                .into_iter()
                .find(|v| body.vertex(*v).unwrap().point().x > 1.0);
            let v = v.unwrap();
            let gap = 2.0 * 32.0_f64.sqrt();
            let past =
                |gap: f64| paid(|budget, cx| piece_past(&body, (e, v), (gap, 1e-5), budget, cx));
            assert!(past(gap).0.is_some());
            let (found, work) = past(gap + 1.0);
            assert_eq!(found, None);
            assert_eq!(work, body.edges().count() as u64);
            work
        };
        assert!(search(40) > 5 * search(4));
    }

    /// An end on a flat wall square to the edge is the ordinary blend's: nothing is read, nothing paid.
    #[test]
    fn a_square_end_asks_for_no_search() {
        let body = bored(1, 4, 0);
        let edges = body.edges().filter(|e| {
            let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
            [a, b].iter().all(|p| p.x == 0.0 && p.z == 20.0)
        });
        let [ref mut ask] = every_other(&body, 1);
        ask.edges = edges.map(scx_brep::Edge::id).collect();
        assert_eq!(ask.edges.len(), 1);
        ask.size = Size::Chamfer(Chamfer::Distances {
            first: Length::from_mm(3.0),
            second: Length::from_mm(4.0),
            along: faces_of(&body, ask.edges[0])[0],
        });
        let asks = [ask.clone()];
        let (ends, work) = paid(|budget, cx| {
            let mut unsure = Vec::new();
            read_ends(&body, &asks, &mut Forms::default(), &mut unsure, budget, cx)
        });
        assert!(ends.is_empty());
        assert_eq!(work, 0);
    }

    /// A bore whose foot notches split into many arcs: its filling pays for each use of the rim, and
    /// for the body's boxes, whether or not they were read before.
    #[test]
    fn a_filling_pays_for_a_rim_in_many_pieces() {
        let fill = |notches: u32| {
            let body = bored(1, 1, notches);
            let asks = every_other(&body, 1);
            let ends = in_cx(|cx| lone_ends(&body, &asks, &mut Forms::default(), cx).unwrap());
            let wall = body.face(ends[0].wall).unwrap();
            let uses = wall.loops().flat_map(scx_brep::Loop::uses).count() as u64;
            let boxed = paid(|budget, cx| {
                let made = ends[0].fillings(&body, &mut true, budget, cx)?;
                Ok(made.unwrap().len())
            });
            assert_eq!(boxed.0, 1);
            let cold = paid(|budget, cx| {
                let mut body = body.clone();
                body.shed_cells();
                let made = ends[0].fillings(&body, &mut false, budget, cx)?;
                Ok(made.unwrap().len())
            });
            let warm = paid(|budget, cx| {
                let made = ends[0].fillings(&body, &mut false, budget, cx)?;
                Ok(made.unwrap().len())
            });
            assert_eq!(cold, warm);
            assert!(cold.1 > boxed.1);
            (boxed.1, uses)
        };
        let (few, some) = fill(3);
        let (many, more) = fill(6);
        assert!(more >= some + 6, "{some} {more}");
        // each walked twice
        assert!(many >= few + 2 * (more - some), "{few} {many}");
    }

    /// The prism of `outline` on `frame`, `long` up.
    pub(super) fn prism(outline: &[[f64; 2]], frame: Frame, long: f64, cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        let segments = (0..outline.len()).map(|i| {
            let [a, b] = [i, (i + 1) % outline.len()].map(|i| outline[i]);
            let [start, end] = [a, b].map(|[x, y]| Point2::new(x, y));
            Segment::line(start, end)
        });
        let region = Region::new(segments.collect(), Vec::new(), cx.doc.resolution());
        let span = scx_make::Span::new(mm(0.0), mm(long));
        scx_make::extrude(&region.unwrap(), &frame, span, cx)
            .unwrap()
            .body
    }

    /// The two pieces beside a slot 0.4 deep, its sides leaning in, each chamfered 1: either ends flat,
    /// on its own side's plane. While one flat end is being made neither is, whatever its plane: that
    /// is refused, and could never go on without end. After it, and after one that failed, both are.
    #[test]
    fn a_flat_end_is_not_made_inside_another_on_any_plane() {
        let mm = Length::from_mm;
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let body = in_cx(|cx| {
            let at = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
            let block = scx_make::block(&at, [60.0, 30.0, 10.0].map(mm), cx)
                .unwrap()
                .body;
            let back = Frame::new(Point3::new(0.0, 40.0, 0.0), -y, x).unwrap();
            let side = [[27.2, 9.6], [32.8, 9.6], [34.0, 12.0], [26.0, 12.0]];
            let slot = prism(&side, back, 50.0, cx);
            boolean(&block, &slot, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let ask = |x: f64| {
            let near = |e: &EdgeId| {
                let m = edge_middle(&body, *e).unwrap();
                m.y.abs() < 1e-9 && (m.z - 10.0).abs() < 1e-9 && (m.x - x).abs() < 10.0
            };
            let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).filter(near).collect();
            assert_eq!(edges.len(), 1);
            [BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
                section: Section::Chord,
            }]
        };
        let blend = |x: f64, cx: &mut Cx<'_>| {
            crate::blend_with(&body, &ask(x), &BlendOptions::default(), cx)
        };
        let folds = |made: Result<Blended, InsertError>| {
            matches!(
                made,
                Err(InsertError::BesideOpening {
                    why: BesideWhy::Folds,
                    ..
                })
            )
        };
        in_cx(|cx| {
            for x in [13.0, 47.0] {
                blend(x, cx).unwrap();
                assert!(
                    cx.once(|cx| folds(blend(13.0, cx)) && folds(blend(47.0, cx)))
                        .unwrap()
                );
                blend(x, cx).unwrap();
            }
            let short = cx.metered(&mut Budget::new(50), |cx| blend(13.0, cx));
            assert!(matches!(short, Err(InsertError::Exhausted(_))));
            blend(47.0, cx).unwrap();
        });
    }

    /// A slot 9 deep whose side leans at 45 degrees, in a block 10 high; the side's far border runs
    /// in `teeth` steps, a face each way, none near the picked edge. A chamfer of 9.5 passes under the
    /// slot. Every neighbour is paid for and the stop is asked at each, one left out as far off too.
    #[test]
    fn the_walk_about_an_opening_pays_for_the_faces_it_leaves_out() {
        let read = |teeth: u32| {
            let mut plan = vec![[0.0, 0.0], [60.0, 0.0], [60.0, 30.0], [36.0, 30.0]];
            let wide = 9.0 / f64::from(teeth);
            for i in 0..teeth {
                let x = 36.0 - wide * f64::from(i);
                plan.extend([[x, 25.0], [x - 0.5 * wide, 25.0], [x - 0.5 * wide, 30.0]]);
                plan.extend((i + 1 < teeth).then_some([x - wide, 30.0]));
            }
            plan.push([0.0, 30.0]);
            let (x, y, z) = (
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            );
            let body = in_cx(|cx| {
                let up = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
                let whole = prism(&plan, up, 10.0, cx);
                let back = Frame::new(Point3::new(0.0, 40.0, 0.0), -y, x).unwrap();
                let side = [[25.0, 12.0], [36.0, 1.0], [45.0, 1.0], [45.0, 12.0]];
                let slot = prism(&side, back, 50.0, cx);
                boolean(&whole, &slot, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let edge = body
                .edges()
                .map(scx_brep::Edge::id)
                .find(|e| {
                    edge_middle(&body, *e)
                        .is_some_and(|m| m.distance(Point3::new(13.5, 0.0, 10.0)) < 1e-6)
                })
                .unwrap();
            let (v, at) = body
                .edge(edge)
                .unwrap()
                .ends()
                .map(|v| (v, body.vertex(v).unwrap().point()))
                .into_iter()
                .find(|(_, p)| p.x > 1.0)
                .unwrap();
            let sides: Vec<FaceId> = body.edge(edge).unwrap().fins().map(|f| f.face).collect();
            let sides = <[FaceId; 2]>::try_from(sides).unwrap();
            let wall = faces_at(&body, v)
                .into_iter()
                .find(|f| !sides.contains(f))
                .unwrap();
            let opening = Beyond {
                edge,
                wall,
                sides,
                section: [Side::Flat(z), Side::Flat(-y)],
                round: false,
                at,
                onward: x,
                run: [-27.0, 33.0],
                near: 1e-5,
                fine: 1e-5,
            };
            let about = [Vec3::ZERO, z * -9.5, y * 9.5];
            let walk = |limit: u64, stop: &Stop| {
                let (doc, settings) = (Document::default(), Settings::new());
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let mut budget = Budget::new(limit);
                let found = opening
                    .off_the_wall(&body, &about, &about[1..2], &mut budget, &cx)
                    .and_then(|off| opening.carry(&body, &about, off, true, &mut budget, &cx));
                (found, budget.used())
            };
            let (found, work) = walk(u64::MAX / 2, &Stop::new());
            assert_eq!(found.unwrap(), Carry::Passes);
            assert_eq!(walk(work, &Stop::new()).0.unwrap(), Carry::Passes);
            let short = walk(work - 1, &Stop::new()).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = walk(u64::MAX / 2, &stop).0.unwrap_err();
            assert_eq!(stopped.kind(), ErrorKind::Cancelled);
            work
        };
        // two faces a tooth, each beside the wall over an edge with two sides
        let (few, many) = (read(4), read(36));
        assert!(many >= few + 2 * 32 * 3, "{few} {many}");
    }
}
