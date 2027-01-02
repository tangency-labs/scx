// Written for solidcorex. Apache-2.0.
//! The chamfers beside moved faces, and where they go to keep their size (row `PF13486`, Brett's D214 and
//! D216, [`MovedChamfers::KeepSize`](super::MovedChamfers::KeepSize)).
//!
//! Every face across an edge from a moved one is asked for its shape ([`ChamferShapes`]), before anything is
//! built. A chamfer between the faces `A` and `B` is known by its setback on each of the two from the virtual edge
//! they meet in. Once they have moved it stands at the same setbacks from the new one:
//!
//! - **Slid.** Where one vector carries both faces onto their new surfaces, it carries the strip too. It is the least
//!   one that does: off the plane of a top between upright walls it is the move itself, beside a leaning wall it
//!   runs along that wall. Where one vector does for every face and every strip, the move is that
//!   translation of them all ([`KeptStrips::way`]), as if the strips had been picked too.
//! - **Offset.** Where the two faces go along their own normals and share an axis with the strip, a cone, it goes
//!   along that axis.
//! - **Turned.** Between planes one of which turns, the strip is the plane through the two lines at its setbacks.
//!
//! A strip of any other kind is refused by name ([`MoveRefusal::ChamferSize`]).
//!
//! **Left as they are:** a strip between two faces that stay, or that stay in their own surfaces; one that
//! was picked itself; and a chain of strips one of which is stored as a blend (round a leaning corner). Such a blend
//! is the business of the move that carries blends on, or refuses them. What that move comes to is asked afterwards: each strip of
//! such a chain must stand at its setbacks ([`stored_kept_their_size`]), or the move is refused by its name.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, ChamferShape, ChamferShapes, SAME_SIZE, StripShape, Unclear, outward_normal_near,
};
use scx_brep::op::{Cx, Done, NoChamfer, Warning, WarningKind};
use scx_brep::{Brep, Changes, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface, SurfaceError};

use super::unread::pay;
use super::{Motion, MoveRefusal};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::nets_back::NetsRead;
use crate::replace::{GapCause, ReplaceRefusal};
use crate::runs_on::Meter;

/// Two directions are the same where the sine between them is at most this, and a direction holds nothing new
/// beside others where less of it is left.
const SAME_WAY: f64 = 1e-9;

/// What the product of two unit normals at a right angle may come to by rounding. Two turns short of it by that much would put the
/// virtual edge more than 1e14 strip widths away, off any body.
const ROUNDED: f64 = 4.0 * f64::EPSILON;

/// Both sides of a knot are read from above.
const ABOVE: [Approach; 2] = [Approach::Above; 2];

/// A strip that goes along with a moved face.
#[derive(Debug, Clone)]
pub struct KeptStrip {
    /// The strip.
    pub face: FaceId,
    /// Its surface after the move.
    pub to: Surface,
    /// How far out of the material it goes along its own normal; `None` where it turns.
    pub out: Option<Length>,
    /// The two faces it runs between.
    between: [FaceId; 2],
    /// The translation that carries it there, if one does.
    by: Option<Vec3>,
    /// Where its two edges run after the move.
    rails: [Rail; 2],
    /// Less of one of its faces is left beside it than its setback there.
    no_room: bool,
    /// Whether its shape was read at places and not proved ([`ChamferShape::sampled`]).
    sampled: bool,
}

/// Where an edge of a strip runs.
#[derive(Debug, Clone, Copy)]
enum Rail {
    /// Along the line through the point in the unit direction.
    Line(Point3, Vec3),
    /// Round the axis, a line too, through the third point.
    Round(Point3, Vec3, Point3),
    /// Along a curve: its place isn't read.
    Curved,
}

impl Rail {
    /// How far `p` is from it.
    fn off(&self, p: Point3) -> f64 {
        match *self {
            Self::Line(o, along) => (p - o).cross(along).length(),
            Self::Curved => 0.0,
            Self::Round(o, along, at) => {
                let split = |p: Point3| {
                    let d = p - o;
                    (d.cross(along).length(), d.dot(along))
                };
                let ((r, h), (s, k)) = (split(p), split(at));
                fmath::hypot(r - s, h - k)
            }
        }
    }
}

/// A strip of a chain that is stored as blends beside a moved face, which another step carries on.
#[derive(Debug, Clone)]
pub struct StoredStrip {
    face: FaceId,
    between: [FaceId; 2],
    /// Where its two edges run after the move, if it keeps its size.
    rails: [Rail; 2],
    /// How far off them they may be: what a constant setback may change by.
    loose: f64,
}

/// What becomes of the strips beside moved faces ([`kept_strips`]).
#[derive(Debug, Default)]
pub struct KeptStrips {
    /// The chamfers that go along, in id order.
    pub strips: Vec<KeptStrip>,
    /// The one translation that moves the picked faces as asked and every strip to its place, if there is one.
    pub way: Option<Vec3>,
    /// How far each picked face goes out of the material, where each goes one distance all over.
    pub outs: Option<Vec<(FaceId, Length)>>,
    /// The strips of chains stored as blends, which are in no other list here. Those whose place after the move can't be told are
    /// left out: where one turns, and where its two faces are neither planes nor turn about one axis.
    pub stored: Vec<StoredStrip>,
    /// A warning for each strip that stays in its plane because its shape is unclear.
    pub unclear: Vec<Warning>,
    /// The body with its flat nets read as planes, and the strips on it: what the move is made on where no one
    /// translation does and the body has such nets.
    pub(super) flat: Option<Flat>,
}

/// A body whose flat nets are read as planes, and its strips.
#[derive(Debug)]
pub(super) struct Flat {
    pub nets: NetsRead,
    pub strips: Vec<KeptStrip>,
}

/// A demand on a translation: how far it goes along a unit direction.
type Demand = (Vec3, f64);

/// A strip in its new place, and what a translation that carries it and both its faces there must do.
type Remade = (KeptStrip, Option<Vec<Demand>>);

/// How a face beside a strip moves, read at one section.
struct Side {
    surface: Surface,
    normal: Vec3,
    /// What a translation must do to carry it onto its new surface; `None` where none does.
    slides: Option<Vec<Demand>>,
    /// How far it goes along `normal`, where that is the same all over.
    along: Option<f64>,
    /// Its new surface.
    to: Option<Surface>,
}

/// The chamfers beside the faces of `asks`, each of which is moved by its motion, and where they go to keep their size
/// (module docs). Nothing is built.
///
/// # Errors
///
/// [`MoveRefusal::ChamferSize`] for a chamfer that can't be made again there; the budget's end and a stop.
pub fn kept_strips(
    body: &Brep,
    asks: &[(FaceId, Motion)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<KeptStrips, LocalError> {
    let first = kept_on(body, asks, budget, cx.stop);
    match &first {
        Ok(kept) if kept.strips.is_empty() || kept.way.is_some() => return first,
        Ok(_) | Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::ChamferSize { .. }))) => {}
        Err(_) => return first,
    }
    // On a net a plane is a plane and a cone a cone.
    let Some(nets) = NetsRead::of(body, budget, cx)? else {
        return first;
    };
    let mut kept = kept_on(&nets.body, asks, budget, cx.stop)?;
    let flat = kept.strips.clone();
    for s in &mut kept.strips {
        pay(budget, cx.stop)?;
        if let Some(by) = s.by
            && let Some(own) = body.face(s.face).map(scx_brep::Face::surface)
        {
            s.to = own.transformed(&Affine::translation(by))?.0;
            // a curved net is moved as the cone it is
            let flat = nets.body.face(s.face).map(scx_brep::Face::surface);
            if matches!(own, Surface::Nurbs(_)) && !matches!(flat, Some(Surface::Plane(_))) {
                kept.way = None;
            }
        }
    }
    kept.flat = Some(Flat { nets, strips: flat });
    Ok(kept)
}

/// Refuses `made`, the move of a body with `strips`, where one of them isn't at its size on both faces: no edge of it
/// runs where the setback on that face puts it. So it is where less of the face is left than the setback.
///
/// # Errors
///
/// [`MoveRefusal::ChamferSize`]; the budget's end and a stop.
pub fn kept_their_size(
    made: (&Brep, &Changes),
    strips: &[KeptStrip],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let zone = made.0.resolution().zone().mm();
    let all = strips.iter().map(|s| (s.face, s.between, &s.rails, zone));
    at_their_places(made, all, &mut Meter::new(budget, stop))
}

/// Refuses `made`, the move of a body with the `stored` strips, where one of them isn't at its size on both faces. A step that
/// carries blends on may make them again at their size, or carry each on at its slope, which gives it another one.
///
/// # Errors
///
/// [`MoveRefusal::ChamferSize`]; the budget's end and a stop.
pub fn stored_kept_their_size(
    made: (&Brep, &Changes),
    stored: &[StoredStrip],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let all = stored
        .iter()
        .map(|s| (s.face, s.between, &s.rails, s.loose));
    at_their_places(made, all, &mut Meter::new(budget, stop))
}

/// Refuses `made` where no edge of one of `strips`, each between two faces, runs along one of its rails, as near as is given.
/// A strip that is gone with both its faces is not asked.
fn at_their_places<'a>(
    (body, changes): (&Brep, &Changes),
    strips: impl Iterator<Item = (FaceId, [FaceId; 2], &'a [Rail; 2], f64)>,
    meter: &mut Meter<'_>,
) -> Result<(), LocalError> {
    let goes = changes.faces.kept_index(|n| meter.spend(n))?;
    for (strip, between, rails, near) in strips {
        // a hole that closes takes its walls and the strip between them: there is no size to keep
        meter.spend(3)?;
        if [strip, between[0], between[1]]
            .iter()
            .all(|f| goes.of(*f).next().is_none())
        {
            continue;
        }
        let mut on = [false; 2];
        for g in goes.of(strip) {
            for u in body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
                meter.spend(2)?;
                let Some(at) = scx_bodyq::edge_middle(body, u.edge().id()) else {
                    continue;
                };
                for (on, rail) in on.iter_mut().zip(rails) {
                    *on |= rail.off(at) <= near;
                }
            }
        }
        if on != [true; 2] {
            return Err(MoveRefusal::ChamferSize { strip, between }.into());
        }
    }
    Ok(())
}

/// Notes on `done`, a move with `strips`, that the shape of one of them was read at places alone: that reading decided that it
/// goes along. Only where a proof is asked for (`Proofs::Prove`).
pub fn owe_reading<K>(done: &mut Done<K>, strips: &[KeptStrip], cx: &mut Cx<'_>) {
    if cx.proves() && strips.iter().any(|s| s.sampled) {
        let mark = cx.scratch.owed_mark();
        cx.scratch.owe(Owed::StripShapeRead, None);
        done.settle(cx.scratch, mark);
    }
}

/// The refusal of a move with `strips` that came to `e`: where one of them has no room left on a face, that it can't keep
/// its size is the reason.
#[must_use]
pub fn no_room_for(strips: &[KeptStrip], e: &LocalError) -> Option<LocalError> {
    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
        .then(|| strips.iter().find(|s| s.no_room))
        .flatten()
        .map(KeptStrip::refused)
}

/// [`no_room_for`], and the same where the move of `body` uses up an edge that ends on one of the `strips`: in its plane
/// the strip may still be left.
///
/// # Errors
///
/// The budget's end and a stop.
pub(super) fn named(
    body: &Brep,
    strips: &[KeptStrip],
    e: LocalError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LocalError, LocalError> {
    if let Some(e) = no_room_for(strips, &e) {
        return Ok(e);
    }
    let LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
        cause: GapCause::EdgeVanishes { edge },
        ..
    })) = &e
    else {
        return Ok(e);
    };
    let Some(ends) = body.edge(*edge).map(scx_brep::Edge::ends) else {
        return Ok(e);
    };
    for s in strips {
        for u in body.face(s.face).into_iter().flat_map(scx_brep::Face::uses) {
            pay(budget, stop)?;
            if u.edge().ends().iter().any(|v| ends.contains(v)) {
                return Ok(s.refused());
            }
        }
    }
    Ok(e)
}

impl KeptStrip {
    /// Whether a face beside it has less left than its setback there.
    #[must_use]
    pub const fn has_no_room(&self) -> bool {
        self.no_room
    }

    /// The refusal of a move that leaves it no room.
    #[must_use]
    pub fn refused(&self) -> LocalError {
        let (strip, between) = (self.face, self.between);
        MoveRefusal::ChamferSize { strip, between }.into()
    }
}

/// [`kept_strips`] on `body` as it stands.
fn kept_on(
    body: &Brep,
    asks: &[(FaceId, Motion)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<KeptStrips, LocalError> {
    let mut moved: BTreeMap<FaceId, Motion> = BTreeMap::new();
    for &(f, by) in asks {
        pay(budget, stop)?;
        moved.insert(f, by);
    }
    let mut kept = KeptStrips::default();
    if moved.len() >= body.faces().len() {
        return Ok(kept);
    }
    // Each strip, and the moved and the still faces across its edges.
    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
    for &f in moved.keys() {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            pay(budget, stop)?;
            for n in u.edge().fins() {
                pay(budget, stop)?;
                if !moved.contains_key(&n.face) {
                    beside.insert(n.face);
                }
            }
        }
    }
    let mut shapes = ChamferShapes::new(body);
    let mut flats: BTreeMap<FaceId, Option<Vec3>> = BTreeMap::new();
    let mut found: Vec<(FaceId, ChamferShape)> = Vec::new();
    let mut stored: BTreeSet<FaceId> = BTreeSet::new();
    for &f in &beside {
        pay(budget, stop)?;
        let Some(face) = body.face(f) else { continue };
        // no section of these is straight
        if matches!(face.surface(), Surface::Sphere(_) | Surface::Torus(_)) {
            continue;
        }
        if square_to_all(body, f, &mut flats, &mut Meter::new(budget, stop))? {
            continue;
        }
        match shapes.shape(f, budget, stop).map_err(of_look)? {
            StripShape::Other => {}
            StripShape::Unclear { why, between } => {
                let pair = between.iter().find_map(|[a, b]| {
                    let first = |side: &[FaceId]| {
                        let on = |g: &&FaceId| moved.contains_key(*g);
                        side.iter().find(on).or_else(|| side.first()).copied()
                    };
                    let any = a.iter().chain(b).any(|g| moved.contains_key(g));
                    any.then(|| Some([first(a)?, first(b)?])).flatten()
                });
                if let Some(between) = pair {
                    kept.unclear.push(warning(f, between, reason(&why)));
                }
            }
            StripShape::Chamfer(shape) => {
                if matches!(face.surface(), Surface::Procedural(_)) {
                    stored.insert(f);
                }
                found.push((f, *shape));
            }
        }
    }
    let by_blends = stored_chains(body, &found, stored, (&mut *budget, stop))?;
    let mut demands: Option<Vec<Demand>> = Some(Vec::new());
    for (f, shape) in found {
        pay(budget, stop)?;
        let across = across(body, f, budget, stop)?;
        let mut sides = Vec::new();
        let mut names = Vec::new();
        let mut parted = false;
        for (k, side) in shape.sides.iter().enumerate() {
            // the pieces of this face that the strip itself stands on
            let mut on: Vec<FaceId> = Vec::new();
            for g in &side.faces {
                pay(budget, stop)?;
                if across.contains(g) {
                    on.push(*g);
                }
            }
            let motions: Vec<Option<Motion>> = on.iter().map(|g| moved.get(g).copied()).collect();
            let first = motions.first().copied().flatten();
            parted |= motions.iter().any(|m| *m != first);
            let Some(&name) = on.first().or_else(|| side.faces.first()) else {
                continue;
            };
            names.push(name);
            let at = shape
                .section
                .rails
                .get(k)
                .copied()
                .unwrap_or(Point3::ORIGIN);
            sides.push(goes(
                body,
                (name, &side.surface),
                at,
                first,
                (&mut *budget, stop),
            )?);
        }
        let (Ok([a, b]), Ok(between)) = (
            <[Option<Side>; 2]>::try_from(sides),
            <[FaceId; 2]>::try_from(names),
        ) else {
            continue;
        };
        if by_blends.contains(&f) {
            if let (false, Some(a), Some(b)) = (parted, a, b)
                && (a.along != Some(0.0) || b.along != Some(0.0))
            {
                let strip = stored_strip(body, (f, &shape, between), [&a, &b]);
                kept.stored.extend(strip);
            }
            continue;
        }
        if parted {
            kept.unclear.push(warning(f, between, NoChamfer::PartMoved));
            continue;
        }
        let refused = || LocalError::from(MoveRefusal::ChamferSize { strip: f, between });
        let (Some(a), Some(b)) = (a, b) else {
            return Err(refused());
        };
        if a.along == Some(0.0) && b.along == Some(0.0) {
            continue;
        }
        let (strip, asked) =
            remade(body, (f, &shape, between), [&a, &b], (budget, stop))?.ok_or_else(refused)?;
        match (&mut demands, asked) {
            (Some(all), Some(asked)) => all.extend(asked),
            (all, _) => *all = None,
        }
        kept.strips.push(strip);
    }
    if !kept.strips.is_empty() {
        let mut whole = true;
        let mut outs = Some(Vec::with_capacity(moved.len()));
        let mut all = demands.unwrap_or_else(|| {
            whole = false;
            Vec::new()
        });
        for (&f, &by) in &moved {
            pay(budget, stop)?;
            let on = body.face(f).map(|f| f.surface().clone());
            let (asked, out) = match on {
                Some(on) => {
                    let out = outward(body, f, &on, (&mut *budget, stop))?;
                    let asked = slides(&on, by, out);
                    let far = match (by, &on, asked.as_deref()) {
                        (Motion::Offset(d), ..) => Some(d),
                        (_, Surface::Plane(_), Some(&[(_, far)])) => {
                            Some(Length::from_mm(out * far))
                        }
                        _ => None,
                    };
                    (asked, far)
                }
                None => (None, None),
            };
            match (&mut outs, out) {
                (Some(outs), Some(out)) => outs.push((f, out)),
                (outs, _) => *outs = None,
            }
            match asked {
                Some(asked) => all.extend(asked),
                None => whole = false,
            }
        }
        if whole {
            kept.way = one_way(&all);
        }
        kept.outs = outs;
    }
    Ok(kept)
}

/// Whether the plane `f` has planes alone across its edges, and each of them turns from it by a right angle or more: then no two
/// of them would meet in a virtual edge, and it is no chamfer. In a section across a strip its two edges and the virtual
/// edge are a triangle, and the angle at each edge is that turn, outside corner or inside corner. Two of 90 degrees or more don't
/// fit in one. So the walls of a box are told for a unit or two an edge.
fn square_to_all(
    body: &Brep,
    f: FaceId,
    flats: &mut BTreeMap<FaceId, Option<Vec3>>,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let mut normal = |f: FaceId, meter: &mut Meter<'_>| -> Result<Option<Vec3>, LocalError> {
        meter.spend(1)?;
        if let Some(&known) = flats.get(&f) {
            return Ok(known);
        }
        let read = match body.face(f) {
            // (a net is only near its plane)
            Some(face) if matches!(face.surface(), Surface::Plane(_)) => meter.flat(face)?,
            _ => None,
        };
        let read = read.map(|(_, n, _)| n);
        flats.insert(f, read);
        Ok(read)
    };
    let (Some(own), Some(face)) = (normal(f, meter)?, body.face(f)) else {
        return Ok(false);
    };
    for u in face.uses() {
        for n in u.edge().fins() {
            if n.face == f {
                continue;
            }
            match normal(n.face, meter)? {
                Some(n) if own.dot(n) <= ROUNDED => {}
                _ => return Ok(false),
            }
        }
    }
    Ok(true)
}

fn of_look(e: BodyqError) -> LocalError {
    match e {
        BodyqError::Cancelled => LocalError::Stopped,
        e => LocalDefect::Query(e).into(),
    }
}

fn reason(why: &Unclear) -> NoChamfer {
    match why {
        Unclear::Pairs => NoChamfer::Pairs,
        Unclear::SideBySide(_) => NoChamfer::SideBySide,
        Unclear::Wide(_) => NoChamfer::Wide,
        Unclear::Uncertain => NoChamfer::Uncertain,
    }
}

fn warning(strip: FaceId, between: [FaceId; 2], why: NoChamfer) -> Warning {
    Warning {
        entity: Entity::Face(strip),
        kind: WarningKind::StripKeptPlane { between, why },
    }
}

/// The faces across the edges of `f`.
fn across(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut out = BTreeSet::new();
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        for n in u.edge().fins() {
            pay(budget, stop)?;
            out.insert(n.face);
        }
    }
    out.remove(&f);
    Ok(out)
}

/// The strips of `found` in chains that hold a `stored` one, a blend: two strips are of one chain where they share an
/// edge.
fn stored_chains(
    body: &Brep,
    found: &[(FaceId, ChamferShape)],
    stored: BTreeSet<FaceId>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<FaceId>, LocalError> {
    if stored.is_empty() {
        return Ok(stored);
    }
    let all: BTreeSet<FaceId> = found.iter().map(|(f, _)| *f).collect();
    let mut next: Vec<FaceId> = stored.iter().copied().collect();
    let mut off = stored;
    while let Some(f) = next.pop() {
        for g in across(body, f, budget, stop)? {
            if all.contains(&g) && off.insert(g) {
                next.push(g);
            }
        }
    }
    Ok(off)
}

/// Where the strip `f` of a stored chain stands at its setbacks beside its two moved sides; `None` where that can't be told.
fn stored_strip(
    body: &Brep,
    (face, shape, between): (FaceId, &ChamferShape, [FaceId; 2]),
    [a, b]: [&Side; 2],
) -> Option<StoredStrip> {
    let resolution = body.resolution();
    let slid = a.slides.as_ref().zip(b.slides.as_ref());
    let slid = slid.and_then(|(x, y)| one_way(&x.iter().chain(y).copied().collect::<Vec<_>>()));
    let edge = match slid {
        Some(by) => by,
        None => one_way(&[(a.normal, a.along?), (b.normal, b.along?)])?,
    };
    let sides = [&a.surface, &b.surface];
    let approx = resolution.approx().mm();
    let round = (sides.iter().filter_map(|s| axis(s)))
        .find(|z| sides.iter().all(|s| turns_about(s, *z, approx)));
    let rails = match round {
        Some((o, z)) => shape.section.rails.map(|p| Rail::Round(o, z, p + edge)),
        None if sides.iter().all(|s| matches!(s, Surface::Plane(_))) => {
            let along = a.normal.cross(b.normal).length_and_unit()?.1.as_vec();
            shape.section.rails.map(|p| Rail::Line(p + edge, along))
        }
        None => return None,
    };
    let least = (shape.sides.iter()).fold(f64::INFINITY, |least, s| least.min(s.setback.mm()));
    Some(StoredStrip {
        face,
        between,
        rails,
        loose: resolution.zone().mm().max(SAME_SIZE * least),
    })
}

/// The unit normal of `s` at its point nearest `p`.
fn normal_at(
    s: &Surface,
    p: Point3,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Vec3>, LocalError> {
    if let Surface::Plane(s) = s {
        return Ok(Some(s.frame().z().as_vec()));
    }
    match s.invert(p, None, None, budget, stop) {
        Ok(i) => Ok(s.normal(i.into_foot().at, ABOVE).map(UnitVec3::as_vec)),
        Err(e @ SurfaceError::Exhausted(_)) => Err(e.into()),
        Err(SurfaceError::Stopped) => Err(LocalError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the normal of the flat `on` points out of the material of `f`: 1 or -1, 1 for any other surface.
fn outward(
    body: &Brep,
    f: FaceId,
    on: &Surface,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<f64, LocalError> {
    let Surface::Plane(p) = on else {
        return Ok(1.0);
    };
    let at = p.frame().origin();
    let out = outward_normal_near(body, f, at, budget, stop);
    Ok(match out {
        Ok(Some(n)) => p.frame().z().as_vec().dot(n).signum(),
        Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
        Err(e @ BodyqError::Exhausted { .. }) => return Err(of_look(e)),
        Ok(None) | Err(_) => 1.0,
    })
}

/// What a translation must do to carry `on` where `by` does, `out` the sign of its normal out of the material: `None`
/// where none carries it there.
fn slides(on: &Surface, by: Motion, out: f64) -> Option<Vec<Demand>> {
    let straight = |t: Vec3| -> Vec<Demand> {
        match on {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                vec![(n, t.dot(n))]
            }
            // along its axis a cylinder stays where it is
            Surface::Cylinder(c) => {
                let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                vec![(x, t.dot(x)), (y, t.dot(y))]
            }
            _ => [Vec3::X, Vec3::Y, Vec3::Z].map(|x| (x, t.dot(x))).to_vec(),
        }
    };
    if let Some(t) = by.translation() {
        return Some(straight(t));
    }
    let Surface::Plane(p) = on else { return None };
    let n = p.frame().z().as_vec();
    if let Motion::Offset(d) = by {
        return Some(vec![(n, out * d.mm())]);
    }
    let Surface::Plane(to) = on.transformed(&by.rigid()?).ok()?.0 else {
        return None;
    };
    let m = to.frame().z().as_vec();
    (m.cross(n).length() <= SAME_WAY && m.dot(n) > 0.0)
        .then(|| vec![(n, n.dot(to.frame().origin() - p.frame().origin()))])
}

/// How the face `f`, read on `surface`, moves at `at`; `None` where its normal there isn't read.
fn goes(
    body: &Brep,
    (f, surface): (FaceId, &Surface),
    at: Point3,
    by: Option<Motion>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Side>, LocalError> {
    let Some(normal) = normal_at(surface, at, (&mut *budget, stop))? else {
        return Ok(None);
    };
    let Some(by) = by else {
        let still = Motion::Translate(Vec3::ZERO);
        return Ok(Some(Side {
            surface: surface.clone(),
            normal,
            slides: slides(surface, still, 1.0),
            along: Some(0.0),
            to: Some(surface.clone()),
        }));
    };
    let out = match outward_normal_near(body, f, at, budget, stop) {
        Ok(Some(n)) => normal.dot(n).signum(),
        Ok(None) => 1.0,
        Err(e) => return Err(of_look(e)),
    };
    let slides = slides(surface, by, out);
    let along = match (surface, by) {
        (_, Motion::Offset(d)) => Some(out * d.mm()),
        (Surface::Plane(_), _) => slides.as_ref().and_then(|s| s.first()).map(|s| s.1),
        // along its own axis alone
        (Surface::Cylinder(_), _) => slides
            .as_ref()
            .is_some_and(|s| s.iter().all(|d| d.1 == 0.0))
            .then_some(0.0),
        _ => None,
    };
    let to = by
        .rigid()
        .and_then(|m| surface.transformed(&m).ok())
        .map(|t| t.0);
    Ok(Some(Side {
        surface: surface.clone(),
        normal,
        slides,
        along,
        to,
    }))
}

/// The shortest vector that meets `all`; `None` where none does.
fn one_way(all: &[Demand]) -> Option<Vec3> {
    let mut basis: Vec<Demand> = Vec::new();
    for &(n, far) in all {
        let (mut rest, mut left) = (n, far);
        for &(b, h) in &basis {
            let k = n.dot(b);
            rest -= b * k;
            left -= k * h;
        }
        match rest.length_and_unit() {
            Some((long, unit)) if long > SAME_WAY => basis.push((unit.as_vec(), left / long)),
            // nothing new: the others must do for it
            _ if left.abs() > SAME_WAY * (1.0 + far.abs()) => return None,
            _ => {}
        }
    }
    let way = basis.iter().fold(Vec3::ZERO, |v, (b, h)| v + *b * *h);
    way.is_finite().then_some(way)
}

/// The axis of a surface of revolution.
fn axis(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        Surface::Cone(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        _ => None,
    }
}

/// Whether `s` turns on itself about the line through `o` along `z`.
fn turns_about(s: &Surface, (o, z): (Point3, Vec3), approx: f64) -> bool {
    match s {
        Surface::Plane(p) => p.frame().z().as_vec().cross(z).length() <= SAME_WAY,
        s => axis(s).is_some_and(|(p, d)| {
            d.cross(z).length() <= SAME_WAY && (p - o).cross(z).length() <= approx
        }),
    }
}

/// The strip `f` beside its two moved sides, and what a translation that carries all three there must do;
/// `Ok(None)` where it isn't made.
fn remade(
    body: &Brep,
    (f, shape, between): (FaceId, &ChamferShape, [FaceId; 2]),
    sides: [&Side; 2],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Remade>, LocalError> {
    let Some(own) = body.face(f).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let at = shape.section.rails[0];
    let out = match outward_normal_near(body, f, at, budget, stop) {
        Ok(n) => n,
        Err(e) => return Err(of_look(e)),
    };
    let [a, b] = sides;
    let (zone, approx) = (
        body.resolution().zone().mm(),
        body.resolution().approx().mm(),
    );
    let round = axis(&own).filter(|z| {
        [&a.surface, &b.surface]
            .iter()
            .all(|s| turns_about(s, *z, approx))
    });
    let along = a.normal.cross(b.normal).length_and_unit();
    // It goes by `by`; the sharp edge in place of it, and so each of its own two, by `edge` in the section.
    let slid = |by: Vec3, edge: Vec3| -> Result<KeptStrip, LocalError> {
        let rails = shape.section.rails.map(|p| match (round, along) {
            (Some((o, z)), _) => Rail::Round(o, z, p + edge),
            (None, Some((_, along))) if matches!(own, Surface::Plane(_)) => {
                Rail::Line(p + edge, along.as_vec())
            }
            _ => Rail::Curved,
        });
        Ok(KeptStrip {
            face: f,
            to: own.transformed(&Affine::translation(by))?.0,
            out: out.map(|n| Length::from_mm(n.dot(by))),
            between,
            by: Some(by),
            rails,
            no_room: no_room(shape, edge, zone),
            sampled: shape.sampled,
        })
    };
    if let (Some(x), Some(y)) = (&a.slides, &b.slides) {
        let all: Vec<Demand> = x.iter().chain(y).copied().collect();
        if let Some(by) = one_way(&all) {
            return Ok(Some((slid(by, by)?, Some(all))));
        }
    }
    if let (Some(x), Some(y)) = (a.along, b.along) {
        // both keep their directions: the virtual edge goes by this, in its section
        let by = one_way(&[(a.normal, x), (b.normal, y)]);
        if let (Some(by), Some((_, z)), Surface::Cone(_), Some(n)) = (by, round, &own, out) {
            // a cone moved along its axis is the cone beside it
            let far = n.dot(by) / n.dot(z);
            return Ok(if far.is_finite() {
                Some((slid(z * far, by)?, None))
            } else {
                None
            });
        }
    }
    let (Surface::Plane(was), Some(Surface::Plane(a)), Some(Surface::Plane(b))) =
        (&own, &a.to, &b.to)
    else {
        return Ok(None);
    };
    let Some((to, rails)) = turned(was, shape, [sides[0].normal, sides[1].normal], [a, b]) else {
        return Ok(None);
    };
    let strip = KeptStrip {
        face: f,
        to: Surface::Plane(to),
        out: None,
        between,
        by: None,
        rails,
        no_room: false,
        sampled: shape.sampled,
    };
    Ok(Some((strip, None)))
}

/// Whether the sharp edge in place of a strip, gone by `edge` in the section, leaves less of a face than the strip's
/// setback on it.
fn no_room(shape: &ChamferShape, edge: Vec3, zone: f64) -> bool {
    let corner = shape.section.corner;
    shape
        .sides
        .iter()
        .zip(&shape.section.rails)
        .any(|(side, rail)| {
            (*rail - corner)
                .length_and_unit()
                .is_some_and(|(_, inward)| {
                    side.width.mm() - edge.dot(inward.as_vec()) < side.setback.mm() - zone
                })
        })
}

/// The plane `was` of a strip between two planes of the normals `from`, which are `to` now: through the two lines
/// at its setbacks from where those meet.
fn turned(
    was: &Plane,
    shape: &ChamferShape,
    from: [Vec3; 2],
    to: [&Plane; 2],
) -> Option<(Plane, [Rail; 2])> {
    let along = |[a, b]: [Vec3; 2]| Some(a.cross(b).length_and_unit()?.1.as_vec());
    let now = to.map(|p| p.frame().z().as_vec());
    let (e, e_now) = (along(from)?, along(now)?);
    let corner = shape.section.corner;
    let demand = |k: usize| {
        let (n, p) = (now.get(k)?, to.get(k)?);
        Some((*n, n.dot(p.frame().origin() - corner)))
    };
    let corner_now = corner + one_way(&[demand(0)?, demand(1)?])?;
    let rail = |k: usize| {
        let back = *shape.section.rails.get(k)? - corner;
        let far = back.dot(e.cross(*from.get(k)?));
        Some((back, e_now.cross(*now.get(k)?) * far))
    };
    let ((a, a_now), (b, b_now)) = (rail(0)?, rail(1)?);
    let side = was.frame().z().as_vec().dot((a - b).cross(e)).signum();
    let z = (a_now - b_now).cross(e_now) * side;
    let plane = Plane::new(Frame::new(corner_now + a_now, z, e_now)?);
    Some((
        plane,
        [a_now, b_now].map(|p| Rail::Line(corner_now + p, e_now)),
    ))
}
