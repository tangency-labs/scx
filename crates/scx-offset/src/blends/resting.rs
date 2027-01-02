// Written for solidcorex. Apache-2.0.
//! Rounds that rest on a sharp edge (row `PF11200`, the pin's #42682).
//!
//! At the foot of a wall, on a ledge narrower than the ball, the ball touches the wall and rests on
//! the ledge's far edge. The round covers the whole ledge: it is tangent to the wall alone and ends on
//! the edge in a crease, so it is no round between two faces and nothing reads it as one. Left out,
//! it stayed where it was while the wall beside it moved.
//!
//! **What is made.** The ledge is put back in the round's place, the edit is made on that body, and
//! the wall's new foot is rounded at the old radius: the body whose round was made after the edit. The
//! ball rests on the edge again, or lies on the ledge where that has become wide enough.
//!
//! **The ledge** is read, never guessed: a plane face of the body that the edge lies in, the part of
//! the floor on the other side of a slot say, over which the ball rests ([`ledge`]). A round that lay on
//! a floor and was cut off beside it later has the same faces, and then the floor is another. Where no
//! plane tells, or two do, a move of the wall is refused by name ([`BlendWhy::Unread`]), and the face
//! past the edge moves as any other face. The pin refuses all of these moves.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, SurfaceExtension, Voids, blend_step};
use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, KeptIndex, Use};
use scx_curve::{AxialRange, Curve};
use scx_local::{Offsetting, Replaced, TANGENT_ANGLE};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::feet::pay;
use super::{
    AskSize, BlendWhy, Carried, OffsetError, Relied, Route, charged, restore, rules, unsupported,
};
use crate::between::read as units;
use crate::extinct::plane_of;
use crate::join::{counted, gate_as};
use crate::margin::outward_sign;

/// A round that rests on an edge.
#[derive(Debug, Clone)]
pub(super) struct Rest {
    pub(super) round: FaceId,
    /// The one face it is tangent to.
    pub(super) wall: FaceId,
    /// The faces past the edge it rests on, each with the pieces of that edge which bound it.
    pub(super) past: BTreeMap<FaceId, Vec<EdgeId>>,
    radius: Length,
    /// The plane of the ledge it covers, and its outward normal; `None` where the body does not tell.
    pub(super) ledge: Option<(Surface, Vec3)>,
    /// Whether it ends on flats alone, which close on the ledge as they did on the round.
    ends_flat: bool,
}

impl Rest {
    /// The edges of `done`, the edit made with the ledge in the round's place, where the wall stands on
    /// the ledge. Empty where the ledge has closed under the wall, which meets the face past it in the
    /// ledge's plane: there is no foot left to round. `None` where the wall went past the ledge, and
    /// hangs over.
    fn feet(
        &self,
        went: &Went<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<BTreeSet<EdgeId>>, OffsetError> {
        let Some((Surface::Plane(plane), up)) = &self.ledge else {
            return Ok(None);
        };
        let body = went.body;
        let walls = went.to([self.wall], budget, stop)?;
        let ledges = went.to([self.round], budget, stop)?;
        let past = went.to(self.past.keys().copied(), budget, stop)?;
        if walls.is_empty() {
            return Ok(None);
        }
        let rises = |&f: &FaceId| plane_of(body, f).is_some_and(|p| p.outward.dot(*up) > 0.0);
        if !ledges.iter().all(rises) {
            return Ok(None);
        }
        let mut feet = BTreeSet::new();
        let mut closed = !walls.is_disjoint(&past);
        for u in walls
            .iter()
            .filter_map(|&w| body.face(w))
            .flat_map(scx_brep::Face::uses)
        {
            pay((&mut *budget, stop))?;
            let e = u.edge();
            let (mut on, mut beyond) = (false, false);
            each_side(e, budget, stop, |f| {
                on |= ledges.contains(&f);
                beyond |= past.contains(&f);
            })?;
            if on {
                feet.insert(e.id());
            }
            // (asked only where there may be no foot at all)
            if beyond && !closed && ledges.is_empty() {
                let level = (plane.frame().origin(), plane.frame().z());
                closed = lie_on(body, [e.id()], level, budget, stop)?;
            }
        }
        Ok((!feet.is_empty() || (ledges.is_empty() && closed)).then_some(feet))
    }
}

/// Where the faces of the body an edit was given went in it, as [`went_to`](super::went_to) has it: the
/// edit's records read once, for all the faces asked after.
struct Went<'a> {
    body: &'a Brep,
    changes: &'a Changes,
    kept: KeptIndex<FaceId>,
}

impl<'a> Went<'a> {
    fn read(
        body: &'a Brep,
        changes: &'a Changes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetError> {
        Ok(Self {
            body,
            changes,
            kept: changes.faces.kept_index(|n| units(budget, n, stop))?,
        })
    }

    /// The faces that `from` went to: a unit for each asked after, gone or not, and for each past the
    /// first that one went to.
    fn to(
        &self,
        from: impl IntoIterator<Item = FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<FaceId>, OffsetError> {
        let mut out = BTreeSet::new();
        for f in from {
            pay((&mut *budget, stop))?;
            let mut first = true;
            let mut take = |g: FaceId| {
                if !core::mem::take(&mut first) {
                    pay((&mut *budget, stop))?;
                }
                if self.body.face(g).is_some() {
                    out.insert(g);
                }
                Ok::<_, OffsetError>(())
            };
            if self.body.face(f).is_none() {
                self.kept.of(f).try_for_each(&mut take)?;
            } else if let Some(cut) = self.changes.faces.split_of(f) {
                cut.pieces.iter().copied().try_for_each(&mut take)?;
            } else {
                take(f)?;
            }
        }
        Ok(out)
    }
}

/// `f` of the face at each fin of `e`, in a walk that paid a unit for `e` with its two sides: a unit
/// for each fin past them, which an edge that several regions share has.
pub(crate) fn each_side(
    e: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
    mut f: impl FnMut(FaceId),
) -> Result<(), OffsetError> {
    for (i, n) in e.fins().enumerate() {
        if i >= 2 {
            pay((&mut *budget, stop))?;
        }
        f(n.face);
    }
    Ok(())
}

/// Whether `edges` lie in the plane through `origin` square to `normal`: all of each curve over its
/// trim, a circle's highest and lowest points with its ends, and the vertices stored at its ends,
/// within the resolution's zone. An edge that cannot be read lies in none, nor does one on a curve
/// other than a line, a circle or an ellipse: a round rests on no such edge, and to read one takes all
/// of its spans.
///
/// **Cost.** A unit an edge.
///
/// # Errors
///
/// Stopped or exhausted.
pub(crate) fn lie_on(
    body: &Brep,
    edges: impl IntoIterator<Item = EdgeId>,
    (origin, normal): (Point3, UnitVec3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    /// How far the range is read and widened, as a part of the zone.
    const READ: f64 = 1.0 / 1024.0;
    let zone = body.resolution().zone().mm();
    let Some(mut heights) = AxialRange::new(origin, normal, zone * READ) else {
        return Ok(false);
    };
    for e in edges {
        pay((&mut *budget, stop))?;
        let Some(e) = body.edge(e) else {
            return Ok(false);
        };
        let curve = match e.shape() {
            EdgeShape::Curve {
                curve: curve @ (Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)),
                interval,
            } => heights.add(curve, *interval),
            EdgeShape::Curve { .. } => None,
            EdgeShape::Collapsed => Some(()),
        };
        let read = curve
            .and_then(|()| heights.add_point(e.start().point()))
            .and_then(|()| heights.add_point(e.end().point()));
        if read.is_none() {
            return Ok(false);
        }
    }
    let read = heights
        .outward(budget, stop)
        .map_err(super::turn::unread_range)?;
    Ok(read.is_some_and(|[lo, hi]| lo >= -zone && hi <= zone))
}

/// The section of a round: a circle about the origin.
struct Across<'s>(&'s Surface);

impl Across<'_> {
    /// Where `p` lies in the section through it, from the ball's centre.
    fn place(&self, p: Point3) -> Option<Vec2> {
        match self.0 {
            Surface::Cylinder(c) => {
                let v = p - c.frame().origin();
                let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                Some(Vec2::new(v.dot(x), v.dot(y)))
            }
            Surface::Torus(t) => {
                let v = p - t.frame().origin();
                let up = v.dot(t.frame().z().as_vec());
                let out = (v - t.frame().z().as_vec() * up).length();
                Some(Vec2::new(out - t.major().mm(), up))
            }
            _ => None,
        }
    }

    /// The normal `n` of a plane in every section alike, `None` for a plane that lies otherwise: at a
    /// slope which over the reach of the round's section, a torus's from its axis, comes to more than
    /// `zone`. (Along a cylinder the edge itself is held to the plane, [`lie_on`].)
    fn normal(&self, n: Vec3, zone: f64) -> Option<Vec2> {
        match self.0 {
            Surface::Cylinder(c) => {
                let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                let slope = n.dot(c.frame().z().as_vec()).abs();
                (slope <= TANGENT_ANGLE && slope * c.radius().mm() <= zone)
                    .then(|| Vec2::new(n.dot(x), n.dot(y)))
            }
            Surface::Torus(t) => {
                let z = t.frame().z().as_vec();
                let slope = n.cross(z).length();
                let reach = t.major().mm() + t.minor().mm();
                (slope <= TANGENT_ANGLE && slope * reach <= zone)
                    .then(|| Vec2::new(0.0, n.dot(z).signum()))
            }
            _ => None,
        }
    }

    fn radius(&self) -> Option<Length> {
        match self.0 {
            Surface::Cylinder(c) => Some(c.radius()),
            Surface::Torus(t) => Some(t.minor()),
            _ => None,
        }
    }
}

/// How `round` rests on an edge by its shape: a hollow cylinder or torus, tangent along itself to
/// one face, that ends along itself in one sharp convex edge. `None` for any other face.
///
/// **Cost.** A unit an edge of the round and the proofs of those along it. For a round that has both
/// contacts, a unit a face of the body, and for each plane the round can stand over the reading of the
/// edge against it ([`lie_on`]).
///
/// # Errors
///
/// Stopped or exhausted.
pub(super) fn read(
    body: &Brep,
    round: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rest>, OffsetError> {
    let Some(face) = body.face(round) else {
        return Ok(None);
    };
    let across = Across(face.surface());
    let Some(radius) = across.radius() else {
        return Ok(None);
    };
    // hollow: its material lies outside the ball
    let sense = match face.surface() {
        Surface::Cylinder(c) => c.sense().sign(),
        Surface::Torus(t) => t.sense().sign(),
        _ => return Ok(None),
    };
    if sense * outward_sign(face) > 0.0 {
        return Ok(None);
    }
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    let mut past: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    let mut ends_flat = true;
    let mut rail = None;
    for u in face.uses() {
        pay((&mut *budget, stop))?;
        let e = u.edge();
        let (mut other, mut more) = (None, false);
        each_side(e, budget, stop, |g| {
            if g != round {
                more |= other.is_some();
                other = Some(g);
            }
        })?;
        if more {
            return Ok(None);
        }
        // (none beside its own seam, where it goes all round)
        let Some(g) = other else {
            continue;
        };
        if !rules(face.surface(), e.shape()) {
            ends_flat &= plane_of(body, g).is_some();
        } else if crate::standing::tangent_within(body, e.id(), budget, stop)? {
            walls.insert(g);
            rail = across.place(e.start().point());
        } else {
            past.entry(g).or_default().push(e.id());
        }
    }
    let mut walls = walls.into_iter();
    let (Some(wall), None, Some(rail)) = (walls.next(), walls.next(), rail) else {
        return Ok(None);
    };
    if past.contains_key(&wall) {
        return Ok(None);
    }
    // one line or circle, all of it convex
    let zone = body.resolution().zone().mm();
    let mut rest: Option<(Point3, Vec2)> = None;
    for &e in past.values().flatten() {
        match convex_along(body, e, TANGENT_ANGLE, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => return Ok(None),
        }
        for v in body.edge(e).into_iter().flat_map(|e| [e.start(), e.end()]) {
            let Some(q) = across.place(v.point()) else {
                return Ok(None);
            };
            let (_, first) = *rest.get_or_insert_with(|| (v.point(), q));
            if (q - first).length() > zone {
                return Ok(None);
            }
        }
    }
    let Some((at, rest)) = rest else {
        return Ok(None);
    };
    // a circle may leave its place between its ends, where it is no parallel of the torus
    if let Surface::Torus(t) = face.surface() {
        let level = (at, t.frame().z());
        if !lie_on(body, past.values().flatten().copied(), level, budget, stop)? {
            return Ok(None);
        }
    }
    let ledge = ledge(body, (&across, rail, rest), &past, budget, stop)?;
    Ok(Some(Rest {
        round,
        wall,
        past,
        radius,
        ledge,
        ends_flat,
    }))
}

/// The plane of the ledge under a round whose section `across` touches its wall in `rail` and rests in
/// `rest`: that of a plane face of the body which all of the edge lies in, and over which the ball
/// rests on the edge:
///
/// - its centre is on the open side of the plane, and past the edge as seen from the wall, so that it
///   clears the ledge;
/// - the wall rises from the ledge: the contact on it is over the plane, and the edge before the wall.
///
/// The faces `past` the edge lie in it too, and a face in the plane of one of them is none. `None`
/// where no face or faces of two planes answer.
fn ledge(
    body: &Brep,
    (across, rail, rest): (&Across<'_>, Vec2, Vec2),
    past: &BTreeMap<FaceId, Vec<EdgeId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Vec3)>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let one = |a: Vec3, b: Vec3| a.dot(b) > 0.0 && a.cross(b).length() <= TANGENT_ANGLE;
    // one plane as far as the ledge can reach from the edge, no farther than the ball does
    let reach = across.radius().map_or(f64::INFINITY, Length::mm);
    let same = |a: Vec3, b: Vec3| one(a, b) && a.cross(b).length() * reach <= zone;
    let mut beyond = Vec::new();
    for &g in past.keys() {
        pay((&mut *budget, stop))?;
        beyond.extend(plane_of(body, g).map(|p| p.outward));
    }
    // out of the wall, towards the ball
    let out = -rail;
    let mut found: Option<(Surface, Vec3)> = None;
    for face in body.faces() {
        pay((&mut *budget, stop))?;
        let Some(plane) = plane_of(body, face.id()) else {
            continue;
        };
        let Some(up) = across.normal(plane.outward, zone) else {
            continue;
        };
        // along the plane, away from the wall
        let side = Vec2::new(up.y, -up.x);
        let side = side * out.dot(side).signum();
        let rests = -rest.dot(up) > 0.0
            && -rest.dot(side) >= -zone
            && (rail - rest).dot(up) > 0.0
            && (rest - rail).dot(out) > 0.0;
        if !rests {
            continue;
        }
        let Surface::Plane(level) = face.surface() else {
            continue;
        };
        let level = (level.frame().origin(), level.frame().z());
        let edges = past.values().flatten().copied();
        if !lie_on(body, edges, level, budget, stop)? {
            continue;
        }
        let mut of_past = false;
        for &n in &beyond {
            pay((&mut *budget, stop))?;
            of_past |= one(n, plane.outward);
        }
        if of_past {
            continue;
        }
        match &found {
            Some((_, n)) if !same(*n, plane.outward) => return Ok(None),
            Some(_) => {}
            None => found = Some((face.surface().clone(), plane.outward)),
        }
    }
    Ok(found)
}

/// The cylinders and tori across `uses`, the uses of the faces that move, which are not `named`: a unit
/// a use, whatever is found there.
fn near<'a>(
    body: &Brep,
    uses: impl Iterator<Item = Use<'a>>,
    named: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let round = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Torus(_)))
    };
    let mut out = BTreeSet::new();
    for u in uses {
        pay((&mut *budget, stop))?;
        each_side(u.edge(), budget, stop, |f| {
            if round(f) && !named.contains(&f) {
                out.insert(f);
            }
        })?;
    }
    Ok(out)
}

/// The rounds that rest on an edge beside an offset, off it, each with its ledge in its place.
pub(super) struct Resting {
    rests: Vec<Rest>,
    laid: Done<Replaced>,
}

impl Resting {
    /// Those of `body` whose wall, or a face past whose edge, `asks` moves; `None` where there are
    /// none. One on a ledge the body does not tell is left for
    /// [`uncarried`](super::turn::uncarried) to refuse where its wall moves.
    ///
    /// **Cost**, on `budget` with the caller's other steps: a unit a face asked and a use of those that
    /// move, whether or not such a round is there, and what [`read`] takes of each cylinder and torus
    /// beside them.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Unread`] naming the round where its ledge does not close in its place.
    pub(super) fn off(
        body: &Brep,
        asks: &[(FaceId, Length)],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        let rests = charged(cx, budget, |budget, stop| {
            let (mut named, mut moved) = (BTreeSet::new(), BTreeSet::new());
            for &(f, d) in asks {
                pay((&mut *budget, stop))?;
                named.insert(f);
                if d.mm() != 0.0 {
                    moved.insert(f);
                }
            }
            let uses = moved
                .iter()
                .filter_map(|&f| body.face(f))
                .flat_map(scx_brep::Face::uses);
            let mut rests = Vec::new();
            for round in near(body, uses, &named, budget, stop)? {
                if let Some(rest) = read(body, round, budget, stop)?
                    && rest.ledge.is_some()
                    && (moved.contains(&rest.wall) || rest.past.keys().any(|f| moved.contains(f)))
                {
                    rests.push(rest);
                }
            }
            Ok(rests)
        })?;
        let Some(first) = rests.first().map(|r| r.round) else {
            return Ok(None);
        };
        if let Some(r) = rests.iter().find(|r| !r.ends_flat) {
            return Err(unsupported(r.round, BlendWhy::Unread));
        }
        let with: Vec<(FaceId, Surface)> = rests
            .iter()
            .filter_map(|r| Some((r.round, r.ledge.as_ref()?.0.clone())))
            .collect();
        let laid = counted(
            budget,
            cx,
            |cx| scx_local::replace_faces(body, &with, cx).map_err(OffsetError::Local),
            |d| Some(&d.report),
        )?
        .map_err(|e| named_after(first, e))?;
        Ok(Some(Self { rests, laid }))
    }

    /// The body with the ledges.
    pub(super) const fn body(&self) -> &Brep {
        &self.laid.body
    }

    /// [`Relied::hold_whole`] of `done`, the finished edit of [`Self::back`], for what was relied on in
    /// the body with the ledges.
    ///
    /// # Errors
    ///
    /// As [`Relied::hold`].
    pub(super) fn hold<K>(
        &self,
        relied: Vec<Relied>,
        noted: &mut Vec<Relied>,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        Relied::hold_whole(relied, &self.laid.changes.faces, noted, done, cx)
    }

    /// `done`, the offset of [`Self::body`], with the rounds made again on the walls' feet: the
    /// whole edit of `body`.
    ///
    /// perf: a surface replaced and a blend made for each such round; nothing without one.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::NoEdge`] where a wall has no foot on its ledge any more, [`BlendWhy::Unread`] where
    /// the foot is not rounded.
    pub(super) fn back<K>(
        &self,
        body: &Brep,
        done: Done<K>,
        offsetting: Offsetting<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        let (mut asks, mut whose) = (Vec::new(), Vec::new());
        let mut budget = cx.budget();
        let stood = charged(cx, &mut budget, |budget, stop| {
            let went = Went::read(&done.body, &done.changes, budget, stop)?;
            let feet = |r: &Rest| r.feet(&went, budget, stop);
            self.rests.iter().map(feet).collect::<Result<Vec<_>, _>>()
        })?;
        for (r, feet) in self.rests.iter().zip(stood) {
            match feet {
                Some(feet) if feet.is_empty() => {}
                Some(feet) => {
                    whose.push(r.round);
                    asks.push(BlendAsk {
                        edges: feet.into_iter().collect(),
                        size: AskSize::Radius(r.radius),
                        section: Section::Circle,
                    });
                }
                None => return Err(unsupported(r.round, BlendWhy::NoEdge)),
            }
        }
        if asks.is_empty() {
            return Ok(self.laid.clone().kind().then(done));
        }
        // as any round an offset puts back
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::RollPast,
            voids: Voids::Keep,
            surface_extension: SurfaceExtension::Follow,
            ..BlendOptions::default()
        };
        let first = self.rests.first().map(|r| r.round);
        let made = crate::direct::stage(
            cx,
            &mut budget,
            |cx| blend_step(&done.body, &asks, &opts, cx).map_err(OffsetError::Reblend),
            |m| Some(&m.done.report),
        )
        .map_err(|e| first.map_or_else(|| e.clone(), |f| named_after(f, e.clone())))?;
        let mut new: Vec<(FaceId, Vec<FaceId>)> = Vec::new();
        let mut blends: BTreeSet<FaceId> = BTreeSet::new();
        charged(cx, &mut budget, |budget, stop| {
            for m in &made.made {
                pay((&mut *budget, stop))?;
                new.push((m.face(), whose.get(m.ask()).copied().into_iter().collect()));
                blends.insert(m.face());
            }
            Ok(())
        })?;
        let mut last = made.done;
        let spent = budget.used();
        cx.metered(&mut budget, |cx| gate_as(&mut last.body, offsetting, cx))?;
        last.report.extend(Report::empty(budget.used() - spent));
        let mut out = self.laid.clone().kind().then(done).then(last.kind());
        let carried: Vec<Carried> = charged(cx, &mut budget, |budget, stop| {
            let went = Went::read(&out.body, &out.changes, budget, stop)?;
            let mut carried = Vec::new();
            for r in &self.rests {
                // on the ledge where it shows again, else on the edge
                let shows = !went.to([r.round], budget, stop)?.is_subset(&blends);
                let on = r.past.keys().next().filter(|_| !shows).copied();
                carried.push(Carried {
                    face: r.round,
                    supports: [r.wall, on.unwrap_or(r.round)],
                    size: AskSize::Radius(r.radius),
                    section: Section::Circle,
                    route: Route::Reblend,
                    linked: false,
                    picked: false,
                    stretches: None,
                });
            }
            Ok(carried)
        })?;
        restore(body, &carried, (&new, &BTreeSet::new()), &mut out);
        Ok(out)
    }
}

/// The refusal `e` of a step on a body the caller never sees, named after the round it is made for. A
/// defect, a stop and a spent budget stand.
fn named_after(round: FaceId, e: OffsetError) -> OffsetError {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => unsupported(round, BlendWhy::Unread),
        _ => e,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Torus;

    fn post(outline: Vec<Segment>) -> Brep {
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(-20.0), Length::ZERO);
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The post's rim at height 0, with its seam (or both of its joints) on the x axis.
    fn rims(r: f64) -> [(Brep, Vec<EdgeId>); 2] {
        let p = |x: f64| Point2::new(x, 0.0);
        let whole = vec![Segment::circle(p(0.0), r, Sense::Forward)];
        let halves = [[r, -r], [-r, r]];
        let halves = halves.map(|[a, b]| Segment::arc(p(0.0), p(a), p(b), Sense::Forward));
        [whole, halves.to_vec()].map(|outline| {
            let pieces = outline.len();
            let body = post(outline);
            let high = |v: scx_brep::Vertex<'_>| v.point().z.abs() < 1e-9;
            let rim: Vec<_> = body
                .edges()
                .filter(|e| high(e.start()) && high(e.end()))
                .map(Edge::id)
                .collect();
            assert_eq!(rim.len(), pieces);
            (body, rim)
        })
    }

    /// A rim that a plane meets at its seam, its joints and its middle, and leaves in between.
    #[test]
    fn a_rim_lies_on_a_plane_with_all_of_it() {
        for (r, slope, on) in [
            (7.0, 0.0, true),
            (7.0, 1e-7, true),
            (7.0, 2e-6, false),
            (7.0, 1e-3, false),
            (5000.0, 0.0, true),
            (5000.0, 5e-9, false),
        ] {
            for (body, rim) in rims(r) {
                let n = Vec3::new(0.0, -slope, 1.0).normalized().unwrap();
                let budget = &mut Budget::unlimited();
                let edges = rim.iter().copied();
                let got = lie_on(&body, edges, (Point3::ORIGIN, n), budget, &Stop::new());
                assert_eq!(got, Ok(on), "{r} {slope}");
                assert_eq!(budget.used(), rim.len() as u64);
                let budget = &mut Budget::new(rim.len() as u64 - 1);
                let edges = rim.iter().copied();
                let got = lie_on(&body, edges, (Point3::ORIGIN, n), budget, &Stop::new());
                assert_eq!(got, Err(OffsetError::Exhausted));
            }
        }
    }

    /// An edge stated as a spline of many spans, straight and in the plane all along: it lies in none,
    /// for the one unit, and its spans are not read.
    #[test]
    fn an_edge_on_a_spline_is_turned_down_unread() {
        const SPANS: u32 = 5000;
        let p = |x: f64, y: f64| Point2::new(x, y);
        let ring = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)];
        let sides = (0..4).map(|i| Segment::line(ring[i], ring[(i + 1) % 4]));
        let body = post(sides.collect());
        let high = |e: &Edge<'_>| {
            e.middle()
                .is_some_and(|p| p.z.abs() < 1e-9 && p.y.abs() < 1e-9)
        };
        let rim = body.edges().find(high).unwrap().id();
        let mut draft = body.edit();
        let EdgeShape::Curve { curve, interval } = &mut draft.edge_mut(rim).unwrap().shape else {
            panic!("a rim has a curve");
        };
        let (lo, hi) = (interval.min(), interval.max());
        let along: Vec<f64> = (0..=SPANS)
            .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(SPANS))
            .collect();
        let points = along.iter().map(|&t| curve.point(t).to_array()).collect();
        let knots = [&[lo][..], &along, &[hi]].concat();
        let spline = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        *curve = Curve::from(spline);
        let dense = draft.finish(&Document::default()).unwrap().0;
        let look = |body: &Brep, grant: u64, stopped: bool| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            if stopped {
                stop.set();
            }
            let level = (Point3::ORIGIN, UnitVec3::Z);
            let told = lie_on(body, [rim], level, &mut budget, &stop);
            (told, budget.used())
        };
        assert_eq!(look(&body, 1, false), (Ok(true), 1));
        assert_eq!(look(&dense, 1, false), (Ok(false), 1));
        assert_eq!(look(&dense, 0, false), (Err(OffsetError::Exhausted), 1));
        assert_eq!(look(&dense, 1, true), (Err(OffsetError::Stopped), 0));
    }

    /// Faces of which nothing is left cost a unit each to ask after, and an end comes at any of them.
    #[test]
    fn a_face_that_is_gone_is_paid_for() {
        let doc = Document::default();
        let whole = &rims(7.0)[1].0;
        let ids: Vec<FaceId> = whole.faces().map(scx_brep::Face::id).collect();
        let nothing = scx_brep::Draft::new().finish(&doc).unwrap().0;
        let changes = Changes::default();
        let ask = |grant: u64, stopped: Option<usize>| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let went = Went::read(&nothing, &changes, &mut budget, &stop).unwrap();
            let many = ids.iter().cycle().take(300).enumerate().map(|(i, &f)| {
                if Some(i) == stopped {
                    stop.set();
                }
                f
            });
            let told = went.to(many, &mut budget, &stop);
            (told, budget.used())
        };
        assert_eq!(ask(300, None), (Ok(BTreeSet::new()), 300));
        for grant in [0, 1, 150, 299] {
            assert_eq!(ask(grant, None), (Err(OffsetError::Exhausted), grant + 1));
        }
        for i in [0, 1, 299] {
            assert_eq!(ask(300, Some(i)), (Err(OffsetError::Stopped), i as u64));
        }
    }

    /// A plane is level under a round that goes round an axis as far as it can be told from one that
    /// is, over the whole of the round.
    #[test]
    fn a_ledge_is_level_over_all_of_its_round() {
        let mm = Length::from_mm;
        for (major, slope, level) in [
            (7.0, 0.0, true),
            (7.0, 5e-9, true),
            (7.0, 1e-3, false),
            (5000.0, 0.0, true),
            (5000.0, 5e-9, false),
        ] {
            let torus = Torus::new(Frame::WORLD, mm(major), mm(3.0), Sense::Forward).unwrap();
            let round = Surface::Torus(torus);
            let n = Vec3::new(0.0, slope, 1.0).normalized().unwrap().as_vec();
            let told = Across(&round).normal(n, 1e-5);
            assert_eq!(told.is_some(), level, "{major} {slope}");
        }
    }

    /// One face with many edges and no round beside it: a unit an edge, and an end wherever in the
    /// face the grant or the caller stops it.
    #[test]
    fn a_face_without_a_round_is_looked_over_for_a_unit_an_edge() {
        const SIDES: u32 = 300;
        let at = |i: u32| {
            let turn = core::f64::consts::TAU * f64::from(i % SIDES) / f64::from(SIDES);
            let (y, x) = scx_num::fmath::sin_cos(turn);
            Point2::new(200.0 * x, 200.0 * y)
        };
        let body = post(
            (0..SIDES)
                .map(|i| Segment::line(at(i), at(i + 1)))
                .collect(),
        );
        let lid = body
            .faces()
            .find(|f| f.uses().count() == SIDES as usize)
            .unwrap();
        let named = BTreeSet::from([lid.id()]);
        let look = |grant: u64, stopped: Option<usize>| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let uses = lid.uses().enumerate().map(|(i, u)| {
                if Some(i) == stopped {
                    stop.set();
                }
                u
            });
            let found = near(&body, uses, &named, &mut budget, &stop);
            (found, budget.used())
        };
        let all = u64::from(SIDES);
        assert_eq!(look(all, None), (Ok(BTreeSet::new()), all));
        for grant in [0, 1, all / 2, all - 1] {
            assert_eq!(look(grant, None), (Err(OffsetError::Exhausted), grant + 1));
        }
        for i in [0, 1, 150, 299] {
            assert_eq!(look(all, Some(i)), (Err(OffsetError::Stopped), i as u64));
        }
    }
}
