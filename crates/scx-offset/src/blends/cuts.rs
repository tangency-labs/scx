// Written for solidcorex. Apache-2.0.
//! Rounds that other faces cut along their length: a relief in the end of a sheet's bend, a slot
//! beside it (row `PF9490`).
//!
//! Such a round is still the round of the two faces it is tangent to ([`read`]) and follows them.
//! The cut's walls stand where they are, and the round made again runs into them. That is the part
//! as modelled, moved first and cut after, only while the walls still cut it as they did. [`held`]
//! reads that off the result's faces and refuses by name ([`BlendWhy::Cut`]) where not:
//!
//! - a cylinder made again must cover the run along its axis that it covered, with no gap: a cut
//!   that takes a whole contact line leaves no edge there to round, and the flat beside it would
//!   be left sharp. **A torus is not measured so**: only the next check is made of it;
//! - a wall that cut it borders it still, or the cylinder has moved clear of it and the wall opens
//!   on the round's faces, a mouth whose rims are convex all along. A wall that ends under one of
//!   them instead was covered by it: the move would fill the cut. Of a wall the move split, every
//!   piece must do so by itself.
//!
//! The pin takes such a round off with the faces round it extended, and refuses every one of
//! these moves that a cut along the round takes part in.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{ConvexAlong, convex_along};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, Face, FaceId, Located, Locus};
use scx_curve::{Circle, Curve};
use scx_local::{LocalCause, LocalError, LocalRefusal, TANGENT_ANGLE};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{
    Carried, PIN_TANGENCY_DEG, Route, at_an_angle, feet, middle_of, normal_at, parted, rules,
    unsupported,
};
use crate::error::{BlendWhy, OffsetError};

/// The two faces the cylinder or torus `f` of `radius` rolls on where cuts run along it too, one
/// of them asked and meeting at an angle. A face across a ruling is one of three things:
///
/// - proved tangent: a face the round rolls on;
/// - else proved more than `zone / radius` from tangent somewhere: read as a cut's wall (a relief in
///   the end of a sheet's bend, a slot along it). A convention: the balls touching two faces that
///   meet at an angle `a` have their centres `2 radius sin(a / 2)` apart, at most the resolution
///   within that angle. A larger one only fails this test of the angle: it proves no distance
///   between the faces, and nothing of what was meant. The pin's `identify_fillet` too reads a
///   blend by its section and its two contact lines, whatever cuts it. The tangency above, to
///   [`TANGENT_ANGLE`], goes first, so it decides for a radius over 1000 mm at the default zone;
/// - neither: not told, and a round that would follow with it is refused by name
///   ([`BlendWhy::NotTangent`]), never moved as an ordinary face.
///
/// A wall that is tangent too makes a third face it rolls on: refused ([`BlendWhy::Supports`]).
///
/// `None` for a face that is no such round: one tangent to one face alone, as an arc of an outline
/// that ends in a corner.
///
/// **Cost.** Only a face just refused as a round for one of its rulings is read: up to two
/// tangency proofs per ruling, all on one budget.
pub(super) fn read(
    body: &Brep,
    f: FaceId,
    radius: Length,
    asked: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Option<[FaceId; 2]>, OffsetError> {
    let mut balance = cx.budget();
    let (mut on, unsure) = cx.metered(&mut balance, |cx| tangent(body, f, radius, cx))?;
    on.extend(unsure.iter().map(|&(g, _)| g));
    if on.len() < 2 || !on.iter().any(|g| asked.contains_key(g)) {
        return Ok(None);
    }
    if let Some(&(_, edge)) = unsure.last() {
        return Err(unsupported(f, BlendWhy::NotTangent { edge }));
    }
    let mut it = on.iter().copied();
    let (Some(a), Some(b), None) = (it.next(), it.next(), it.next()) else {
        return Err(unsupported(f, BlendWhy::Supports));
    };
    match cx.metered(&mut balance, |cx| meet(body, f, &on, cx))? {
        Meet::AtAnAngle => Ok(Some([a, b])),
        Meet::Parallel => Ok(None),
        Meet::Unread => Err(unsupported(f, BlendWhy::NoSection)),
    }
}

/// The faces along a round's rulings proved tangent to it, and those not told ([`read`]), each with
/// its edge.
type Tangent = (BTreeSet<FaceId>, Vec<(FaceId, EdgeId)>);

/// The faces tangent to `f`, a round of `radius`. All its proofs are on one budget, and noted on every
/// way out.
fn tangent(
    body: &Brep,
    f: FaceId,
    radius: Length,
    cx: &mut Cx<'_>,
) -> Result<Tangent, OffsetError> {
    let mut balance = cx.budget();
    let read = tangent_on(body, f, radius, &mut balance, cx.stop);
    cx.scratch.note_charged(balance.used());
    read
}

fn tangent_on(
    body: &Brep,
    f: FaceId,
    radius: Length,
    balance: &mut Budget,
    stop: &Stop,
) -> Result<Tangent, OffsetError> {
    let mut on: BTreeSet<FaceId> = BTreeSet::new();
    let mut unsure: Vec<(FaceId, EdgeId)> = Vec::new();
    let Some(face) = body.face(f) else {
        return Ok((on, unsure));
    };
    let surface = face.surface();
    let most = body.resolution().zone().mm() / radius.mm();
    for u in face.uses() {
        feet::pay((&mut *balance, stop))?;
        let e = u.edge();
        if !rules(surface, e.shape()) {
            continue;
        }
        let mut across = e.fins().map(|n| n.face).filter(|g| *g != f);
        let (Some(g), None) = (across.next(), across.next()) else {
            continue;
        };
        if body.face(g).is_none_or(|h| h.surface() == surface) {
            continue;
        }
        if crate::standing::tangent_within(body, e.id(), balance, stop)? {
            on.insert(g);
            continue;
        }
        match scx_bodyq::tangent_all_along(body, e.id(), most, balance, stop) {
            Ok(scx_bodyq::Tangency::NotTangent { .. }) => {}
            Err(scx_bodyq::BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(scx_bodyq::BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => unsure.push((g, e.id())),
        }
    }
    Ok((on, unsure))
}

/// Refuses the cylinder or torus `f` of `radius`, asked itself, where it rounds an edge that the
/// round's own read did not follow, as where a cut's wall is `along` it ([`read`]): moved as a face,
/// about its own axis, it would leave the faces it rolls on. Asked with all of them it moves so
/// rightly.
///
/// # Errors
///
/// - [`BlendWhy::NotTangent`]: a rail a hair off tangent, as beside a piece of a support that leans.
/// - [`BlendWhy::Cut`]: a round between two supports that a cut runs along.
/// - [`BlendWhy::Supports`]: any other, as one with the faces beside a slot through its side.
///
/// **Cost.** That of [`read`], and a normal for each edge it rolls along.
pub(super) fn picked(
    body: &Brep,
    f: FaceId,
    radius: Length,
    (along, asked): (&BTreeSet<FaceId>, &BTreeMap<FaceId, Length>),
    cx: &mut Cx<'_>,
) -> Result<(), OffsetError> {
    let mut balance = cx.budget();
    let (mut on, unsure) = cx.metered(&mut balance, |cx| tangent(body, f, radius, cx))?;
    on.extend(unsure.iter().map(|&(g, _)| g));
    let d = parted::by(asked, f);
    if on.len() < 2 || on.iter().all(|&g| parted::by(asked, g) == d) {
        return Ok(());
    }
    if cx.metered(&mut balance, |cx| meet(body, f, &on, cx))? == Meet::Parallel {
        return Ok(());
    }
    if let Some(&(_, edge)) = unsure.last() {
        return Err(unsupported(f, BlendWhy::NotTangent { edge }));
    }
    let mut walls = along.difference(&on).copied();
    let why = match cx.metered(&mut balance, |cx| parted::supports(body, &on, asked, cx))? {
        Some(_) if on.len() < along.len() => BlendWhy::Cut {
            by: walls.next().filter(|_| walls.next().is_none()),
        },
        _ => BlendWhy::Supports,
    };
    Err(unsupported(f, why))
}

/// How the faces on the sides of a round stand to each other ([`meet`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Meet {
    /// Two of them at an angle ([`at_an_angle`]): the round rounds an edge.
    AtAnAngle,
    /// All of them parallel: the end of a slot, or the top of a ring rounded over whole.
    Parallel,
    /// One of them was not read and no two of the others are at an angle. That is no evidence that they
    /// are parallel.
    Unread,
}

/// How the faces `on` the sides of `f` stand to each other, in however many pieces they are.
///
/// The normals are compared in one section of `f`, that at the middle of the first edge: where the round
/// turns, two pieces of a wall have their middles at two places round it, and the wall's normals there
/// differ though the wall is one; those of two walls can agree there though they are at an angle, half a
/// turn apart. A round's parameters run along it and across it, so another edge's place in that section
/// has the first's parameter along and its own across.
///
/// In a section the directions, either way round, are angles from the first. Two of them are at an angle
/// where the least and the greatest are, whichever comes first.
///
/// **Cost.** A step for each use of the edges of `f`; no search.
pub(super) fn meet(
    body: &Brep,
    f: FaceId,
    on: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Meet, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(Meet::Unread);
    };
    let surface = face.surface();
    let ruled = matches!(surface, Surface::Cylinder(_) | Surface::Torus(_));
    // the first edge's place, its normal, the way across the round there, and whether the round runs
    // along its first parameter
    let mut first: Option<(Point2, Vec3, Vec3, bool)> = None;
    let mut read: BTreeSet<FaceId> = BTreeSet::new();
    let (mut least, mut most) = (0.0_f64, 0.0_f64);
    let limit = PIN_TANGENCY_DEG.to_radians();
    let mut balance = cx.budget();
    for u in face.uses() {
        feet::pay((&mut balance, cx.stop))?;
        cx.scratch.note_charged(1);
        if ruled && !rules(surface, u.edge().shape()) {
            continue;
        }
        let Some(other) = u.edge().fins().map(|n| n.face).find(|g| on.contains(g)) else {
            continue;
        };
        let Some((at, along)) = middle_of(u) else {
            continue;
        };
        let Some((place, normal, across, runs_u)) = first else {
            let jet = surface.jet::<1>(at, [Approach::Above; 2]);
            if let (Some(n), Some(du), Some(dv)) =
                (normal_at(face, at), jet.get(1, 0), jet.get(0, 1))
            {
                let turn = |d: Vec3| along.dot(d).abs() / d.length();
                first = Some((at, n, along.cross(n), turn(du) > turn(dv)));
                read.insert(other);
            }
            continue;
        };
        let there = if runs_u {
            Point2::new(place.x, at.y)
        } else {
            Point2::new(at.x, place.y)
        };
        let Some(n) = normal_at(face, there) else {
            continue;
        };
        if at_an_angle([normal, n]) {
            return Ok(Meet::AtAnAngle);
        }
        let turned = fmath::asin((n.dot(across) * n.dot(normal).signum()).clamp(-1.0, 1.0));
        (least, most) = (least.min(turned), most.max(turned));
        if most - least > limit {
            return Ok(Meet::AtAnAngle);
        }
        read.insert(other);
    }
    Ok(if read.len() == on.len() {
        Meet::Parallel
    } else {
        Meet::Unread
    })
}

/// The uses of the round `c` that run along its rulings, where [`walls_along`] may find the walls of
/// cuts. None for a round of a chain, whose others are along it, and for a stored or a net one.
fn uses_along<'a>(body: &'a Brep, c: &Carried) -> impl Iterator<Item = Option<scx_brep::Use<'a>>> {
    body.face(c.face)
        .filter(|_| !c.linked && !matches!(c.route, Route::Stays(_)))
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Torus(_)))
        .into_iter()
        .flat_map(|f| {
            f.uses()
                .map(move |u| rules(f.surface(), u.edge().shape()).then_some(u))
        })
}

/// The faces at the use `u` of the round `c` that it does not roll on and that are not more of it:
/// the test of a wall that cuts the round along it.
fn walls_along<'a>(
    body: &'a Brep,
    c: &'a Carried,
    u: scx_brep::Use<'a>,
) -> impl Iterator<Item = FaceId> + 'a {
    let round = body.face(c.face).map(Face::surface);
    let fins: Vec<FaceId> = u.edge().fins().map(|n| n.face).collect();
    fins.into_iter()
        .filter(move |g| *g != c.face && !c.supports.contains(g))
        .filter(move |g| body.face(*g).is_some_and(|h| Some(h.surface()) != round))
}

/// The faces along the rulings of the round `c` that it does not roll on: the walls of cuts that run
/// along it. Where it only matters whether there is one, [`is_cut`] tells.
pub(super) fn walls(body: &Brep, c: &Carried) -> BTreeSet<FaceId> {
    uses_along(body, c)
        .flatten()
        .flat_map(|u| walls_along(body, c, u))
        .collect()
}

/// Whether the round `c` has [`walls`], read no further than the first. `step` is asked before each
/// use of the round is read, and its refusal ends the walk.
pub(super) fn is_cut(
    body: &Brep,
    c: &Carried,
    mut step: impl FnMut() -> Result<(), OffsetError>,
) -> Result<bool, OffsetError> {
    for u in uses_along(body, c) {
        step()?;
        if u.is_some_and(|u| walls_along(body, c, u).next().is_some()) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The refusal `e` of the rounds `carried` made again, named after the one it is of where that one is
/// cut: the blend's own names a size that fits short of the cut, which no one asked for. `owners`
/// has the rounds each asked edge is the edge of. The round is the one whose edge `e` names, or the
/// only one asked; where that is not one round, or no wall cuts it, `e` stands as it is.
pub(super) fn renamed(
    body: &Brep,
    carried: &[Carried],
    owners: &BTreeMap<EdgeId, Vec<FaceId>>,
    e: OffsetError,
) -> OffsetError {
    use scx_num::error::ErrorKind;
    if !matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) {
        return e;
    }
    let mut of: BTreeSet<FaceId> = e
        .loci()
        .iter()
        .filter_map(|l| match l {
            Locus::Entity(Entity::Edge(e)) => owners.get(e),
            _ => None,
        })
        .flatten()
        .copied()
        .collect();
    if of.is_empty() {
        of = owners.values().flatten().copied().collect();
    }
    let mut of = of.into_iter();
    let (Some(face), None) = (of.next(), of.next()) else {
        return e;
    };
    let cut = carried
        .iter()
        .find(|c| c.face == face)
        .map_or_else(BTreeSet::new, |c| walls(body, c));
    if cut.is_empty() {
        return e;
    }
    unsupported(face, BlendWhy::Cut { by: only(&cut) })
}

/// What a cut round among `carried` is refused by where taking the rounds off fails: the first that
/// is cut, and its wall as in [`only`]. The removal names faces and not which of them is in its way,
/// but of a round that is cut and not taken off it is true that it is not made again.
pub(super) fn first_cut(body: &Brep, carried: &[Carried]) -> Option<(FaceId, Option<FaceId>)> {
    carried.iter().find_map(|c| {
        let cut = walls(body, c);
        (!cut.is_empty()).then(|| (c.face, only(&cut)))
    })
}

/// The refusal `e` of a removal, named after the cut round `cut` ([`first_cut`]) that was to come
/// off by it. Any other error stands.
pub(super) fn not_off(cut: Option<(FaceId, Option<FaceId>)>, e: OffsetError) -> OffsetError {
    let refused = matches!(
        &e,
        OffsetError::Local(
            LocalError::Refused(LocalRefusal::Delete(_))
                | LocalError::Unsupported(LocalCause::Delete(_))
        )
    );
    match cut {
        Some((face, by)) if refused => unsupported(face, BlendWhy::Cut { by }),
        _ => e,
    }
}

/// The wall of a round only one wall cuts; of several, which one is in the way is not told.
fn only(cut: &BTreeSet<FaceId>) -> Option<FaceId> {
    cut.first().copied().filter(|_| cut.len() == 1)
}

/// `v` along `axis`, with its rounding.
fn along(v: Vec3<Ivl>, axis: Vec3) -> Ivl {
    v.x * Ivl::from(axis.x) + v.y * Ivl::from(axis.y) + v.z * Ivl::from(axis.z)
}

/// The height of `p` over `o` along `axis`. From a point nearby, so that it is the same wherever the
/// part stands.
fn height(p: Point3, o: Point3, axis: Vec3) -> Ivl {
    let from = |a: f64, b: f64| Ivl::difference(a, b);
    along(
        Vec3::new(from(p.x, o.x), from(p.y, o.y), from(p.z, o.z)),
        axis,
    )
}

/// The heights over `o` along `axis` of the two ends of the edge `shape`: of its curve, which its
/// vertices may miss; of `at`, its vertex, where it is collapsed.
fn ends(shape: &EdgeShape, at: Point3, o: Point3, axis: Vec3) -> [Ivl; 2] {
    match shape {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()]
            .map(|t| along(curve.point_about(Ivl::from(t), o), axis)),
        EdgeShape::Collapsed => [height(at, o, axis); 2],
    }
}

/// The heights of a whole circle: its centre's, and to either side `radius` by how far its plane's
/// own two axes lean along `axis`. They are read as they are stored: a frame's x may lean, within its
/// tolerance, where its z is the axis to the bit.
fn round_about(c: &Circle, o: Point3, axis: Vec3) -> Ivl {
    let lean = |v: Vec3| along(Vec3::new(v.x.into(), v.y.into(), v.z.into()), axis).square();
    let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
    let most = (Ivl::from(c.radius().mm()) * (lean(x) + lean(y)).sqrt()).hi;
    height(c.frame().origin(), o, axis) + Ivl::new(-most, most)
}

/// Heights that hold all of the edge `shape`, `boxed` a box of its curve: a line's lie between its
/// ends, a circle's also in its whole circle's ([`round_about`]). `None` where they are not known:
/// another curve with no box.
fn holds(
    shape: &EdgeShape,
    boxed: Option<Extent3d>,
    at: Point3,
    o: Point3,
    axis: Vec3,
) -> Option<Ivl> {
    let in_box = || {
        let of = boxed?.corners().into_iter().map(|p| height(p, o, axis));
        of.reduce(Ivl::hull)
    };
    let all = match shape {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
        | EdgeShape::Collapsed => {
            let [a, b] = ends(shape, at, o, axis);
            Some(a.hull(b))
        }
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => {
            let all = round_about(c, o, axis);
            Some(in_box().map_or(all, |b| Ivl::new(all.lo.max(b.lo), all.hi.min(b.hi))))
        }
        EdgeShape::Curve { .. } => in_box(),
    };
    all.filter(|h| h.is_finite())
}

/// A run along `axis` from `o` that `face` surely covers: between the ends of its edges, each taken
/// at its least. Never the outer bound ([`within`]).
fn reaches(face: Face<'_>, o: Point3, axis: Vec3) -> [f64; 2] {
    face.uses()
        .map(scx_brep::Use::edge)
        .flat_map(|e| ends(e.shape(), e.start().point(), o, axis))
        .filter(|h| h.is_finite())
        .fold([f64::INFINITY, f64::NEG_INFINITY], |out, h| {
            [out[0].min(h.hi), out[1].max(h.lo)]
        })
}

/// A run along `axis` from `o` that `face` surely stays within, by all of each of its edges
/// ([`holds`]). `None` where one of them is not known.
fn within(face: Face<'_>, o: Point3, axis: Vec3) -> Option<[f64; 2]> {
    let mut out: Option<Ivl> = None;
    for e in face.uses().map(scx_brep::Use::edge) {
        let h = holds(e.shape(), e.curve_box(), e.start().point(), o, axis)?;
        out = Some(out.map_or(h, |a| a.hull(h)));
    }
    out.map(|h| [h.lo, h.hi])
}

/// Whether the runs `made` cover the run `was` with no gap over `tol`, its ends included. A face is
/// connected, so each covers all between its ends. Not told with the rounding is no.
fn covers(was: [f64; 2], mut made: Vec<[f64; 2]>, tol: f64) -> bool {
    let near = |a: f64, b: f64| Ivl::difference(a, b).hi <= tol;
    made.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut to = was[0];
    for [lo, hi] in made {
        if !near(lo, to) {
            break;
        }
        to = to.max(hi);
    }
    near(was[1], to)
}

/// Whether every one of `pieces`, what is left of one wall, is one of those `beside` the round made
/// again, or `opens` by itself. One piece never answers for another.
fn each_stands(
    pieces: &BTreeSet<FaceId>,
    beside: &BTreeSet<FaceId>,
    mut opens: impl FnMut(FaceId) -> Result<bool, OffsetError>,
) -> Result<bool, OffsetError> {
    for g in pieces {
        if !beside.contains(g) && !opens(*g)? {
            return Ok(false);
        }
    }
    Ok(!pieces.is_empty())
}

/// Whether the cuts of each round of `carried` cut it in the result as they did (module docs).
/// `new` holds the faces made again, each with the rounds it stands for.
///
/// # Errors
///
/// [`BlendWhy::Cut`], naming the round, and the wall where it is one wall's check that fails or
/// only one cuts the round. Stopped or exhausted by the proofs of the rims.
///
/// **Cost.** A round no face cuts costs a walk of its edges. A wall the round has moved clear of
/// costs a convexity proof for each of its rims, all spent from the caller's `budget`.
pub(super) fn held(
    body: &Brep,
    carried: &[Carried],
    new: &[(FaceId, Vec<FaceId>)],
    (out, changes): (&Brep, &Changes),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), OffsetError> {
    let now = |f: FaceId| -> BTreeSet<FaceId> {
        changes
            .faces
            .kept(f)
            .into_iter()
            .filter(|g| out.face(*g).is_some() && new.iter().all(|(n, _)| n != g))
            .collect()
    };
    let around = |b: &Brep, f: FaceId| -> BTreeSet<FaceId> {
        b.face(f).map_or_else(BTreeSet::new, |face| {
            face.uses()
                .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|g| *g != f)
                .collect()
        })
    };
    for c in carried {
        let cut = walls(body, c);
        let Some(old) = body.face(c.face).filter(|_| !cut.is_empty()) else {
            continue;
        };
        let refuse = |by: Option<FaceId>| Err(unsupported(c.face, BlendWhy::Cut { by }));
        let made: Vec<FaceId> = new
            .iter()
            .filter(|(_, of)| of.contains(&c.face))
            .map(|n| n.0)
            .collect();
        // a cylinder: over all the run along its axis that it had
        let clear = if let Surface::Cylinder(s) = old.surface() {
            let axis = s.frame().z().as_vec();
            let Some(o) = old.uses().next().map(|u| u.edge().start().point()) else {
                return refuse(only(&cut));
            };
            let is = made
                .iter()
                .filter_map(|f| out.face(*f))
                .map(|f| reaches(f, o, axis))
                .collect();
            let zone = body.resolution().zone().mm();
            if !within(old, o, axis).is_some_and(|was| covers(was, is, zone)) {
                return refuse(only(&cut));
            }
            true
        } else {
            false
        };
        let beside: BTreeSet<FaceId> = made.iter().flat_map(|f| around(out, *f)).collect();
        let on: BTreeSet<FaceId> = c.supports.iter().flat_map(|s| now(*s)).collect();
        for w in around(body, c.face) {
            if c.supports.contains(&w) || carried.iter().any(|o| o.face == w) {
                continue;
            }
            let is = now(w);
            // a wall flush with a face the round rolls on is one with it, and cuts nothing
            if !is.is_disjoint(&on)
                || !each_stands(&is, &beside, |g| {
                    Ok(clear && opens(out, g, &on, budget, stop)?)
                })?
            {
                return refuse(Some(w));
            }
        }
    }
    Ok(())
}

/// Whether the wall `of` meets the faces `on`, and only in edges proved convex along all of them.
/// Every proof spends from `budget`.
fn opens(
    b: &Brep,
    of: FaceId,
    on: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let rims: BTreeSet<EdgeId> = b
        .face(of)
        .into_iter()
        .flat_map(|f| f.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
        .filter(|e| e.fins().any(|n| on.contains(&n.face)))
        .map(scx_brep::Edge::id)
        .collect();
    for e in &rims {
        match convex_along(b, *e, TANGENT_ANGLE, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(scx_bodyq::BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(scx_bodyq::BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => return Ok(false),
        }
    }
    Ok(!rims.is_empty())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Ellipse, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::blend::Section;

    use super::super::AskSize;
    use super::*;

    const ZONE: f64 = 1e-5;

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    /// The face of `b` whose edges' ends all satisfy `on`.
    fn face(b: &Brep, on: impl Fn(Point3) -> bool) -> FaceId {
        let mut it = b
            .faces()
            .filter(|f| f.uses().all(|u| on(u.edge().start().point())));
        let (Some(f), None) = (it.next(), it.next()) else {
            panic!("not one face");
        };
        f.id()
    }

    /// A round with `bars` bars through its lower rail, and the round read of it: a block of 20
    /// about the origin, the edge of its lid towards -Y rounded by 2.5.
    fn barred(bars: u32, cx: &mut Cx<'_>) -> (Brep, Carried) {
        let b = block([-10.0; 3], [20.0; 3], cx);
        let on = |p: Point3| (p.y + 10.0).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9;
        let edge = b
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap()
            .id();
        let r = Length::from_mm(2.5);
        let ask = scx_blend::BlendAsk {
            edges: vec![edge],
            size: scx_blend::Size::Radius(r),
            section: Section::Circle,
        };
        let mut b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
        for k in 0..bars {
            let x = -8.0 + 3.0 * f64::from(k);
            let bar = block([x, -10.4, 7.35], [0.8, 1.4, 0.25], cx);
            b = boolean(&b, &bar, BooleanOp::Union, cx).unwrap().body;
        }
        let of = |on: &dyn Fn(&Surface) -> bool| {
            let mut it = b.faces().filter(|f| on(f.surface()));
            it.next().unwrap().id()
        };
        let flat = |n: Vec3| {
            let on = |p: Point3| (p.to_vec().dot(n) - 10.0).abs() < 1e-9;
            face(&b, on)
        };
        let c = Carried {
            face: of(&|s| matches!(s, Surface::Cylinder(_))),
            supports: [flat(Vec3::Z), flat(-Vec3::Y)],
            size: AskSize::Radius(r),
            section: Section::Circle,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        (b, c)
    }

    /// Whether a round is cut is told at its first wall, and as [`walls`] has it; the whole round
    /// is read only where nothing cuts it. A stop ends the walk where it is asked, and a round that
    /// is not read for cuts asks for none.
    #[test]
    fn a_cut_round_is_told_at_its_first_wall() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let told = |b: &Brep, c: &Carried, most: usize| {
            let mut steps = 0;
            let cut = is_cut(b, c, || {
                if steps == most {
                    return Err(OffsetError::Stopped);
                }
                steps += 1;
                Ok(())
            });
            (cut, steps)
        };
        for bars in [0, 1, 4] {
            let (b, mut c) = barred(bars, cx);
            let uses = b.face(c.face).unwrap().uses().count();
            assert_eq!(walls(&b, &c).is_empty(), bars == 0, "{bars}");
            let (cut, steps) = told(&b, &c, usize::MAX);
            assert_eq!(cut.unwrap(), bars > 0, "{bars}");
            if bars == 0 {
                assert_eq!(steps, uses);
            } else {
                assert!(steps < uses, "{bars}: {steps} of {uses}");
            }
            assert!(matches!(told(&b, &c, 0), (Err(OffsetError::Stopped), 0)));
            let last = told(&b, &c, steps - 1);
            assert!(matches!(last, (Err(OffsetError::Stopped), _)), "{bars}");
            c.linked = true;
            assert!(matches!(told(&b, &c, 0), (Ok(false), 0)), "{bars}");
        }
    }

    /// A round's low end taken in by 3 or 2 steps of 2^-18: over the resolution and under it, and
    /// decided the same at the origin and 2^34 out, where both ends are still exact.
    #[test]
    fn a_round_that_falls_short_is_told_the_same_far_from_the_origin() {
        let step = 1.0 / 262_144.0;
        let far = 17_179_869_184.0;
        for h in [0.0, far, -far] {
            let at = |x: f64| Point3::new(h + x, 0.0, 0.0);
            let run = |a: f64, b: f64| {
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(at(a), Vec3::X).unwrap()),
                    interval: Extent1d::new(0.0, b - a).unwrap(),
                };
                let [a, b] = ends(&shape, at(a), at(0.0), Vec3::X);
                [a.lo, b.hi]
            };
            let was = run(0.0, 16.0);
            for (steps, held) in [(0.0, true), (2.0, true), (3.0, false)] {
                let short = steps * step;
                assert_eq!(covers(was, vec![run(short, 16.0)], ZONE), held, "{h} low");
                let made = vec![run(0.0, 16.0 - short)];
                assert_eq!(covers(was, made, ZONE), held, "{h} high");
            }
        }
    }

    /// A circle square to the axis by its z to the bit, its x leaning by 2^-49 within the frame's
    /// tolerance: at 2^32 the arc `[0, 5.75]` rises 1.4e-5 over its ends. The heights that hold it hold
    /// that, so a round that reaches no more than its ends does not cover it.
    #[test]
    fn a_circle_whose_x_leans_rises_over_its_ends() {
        let x = Vec3::new(1.0, 0.0, -1.0 / 562_949_953_421_312.0);
        let o = Point3::new(0.0, 0.0, 0.0);
        let frame = Frame::from_axes(o, x, Vec3::Z).unwrap();
        let radius = Length::from_mm(4_294_967_296.0);
        let c = Circle::new(frame, radius, Sense::Forward).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: Extent1d::new(0.0, 5.75).unwrap(),
        };
        let [a, b] = ends(&shape, o, o, Vec3::Z);
        let at_pi = c.point(core::f64::consts::PI).z;
        assert!(at_pi - a.hi.max(b.hi) > 1.4 * ZONE);
        let all = holds(&shape, None, o, o, Vec3::Z).unwrap();
        assert!(all.lo <= a.lo.min(b.lo) && all.hi >= at_pi, "{all:?}");
        assert!(!covers(
            [all.lo, all.hi],
            vec![[a.hi.min(b.hi), a.lo.max(b.lo)]],
            ZONE
        ));
        // one of 6 square to the axis is level to far under the resolution
        let level = Circle::new(Frame::WORLD, Length::from_mm(6.0), Sense::Forward).unwrap();
        let h = round_about(&level, o, Vec3::Z);
        assert!(h.hi - h.lo < 1e-12, "{h:?}");
    }

    /// A line's heights are its curve's own, wherever its vertex stands. A curve that is no line and
    /// no circle, with no box, is not known.
    #[test]
    fn an_edge_is_read_from_its_curve_or_not_known() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let line = Line::new(o, Vec3::Z).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: Extent1d::new(1.0, 3.0).unwrap(),
        };
        let off = Point3::new(0.0, 0.0, 1.5);
        let h = holds(&shape, None, off, o, Vec3::Z).unwrap();
        assert!((h.lo - 1.0).abs() < 1e-12 && (h.hi - 3.0).abs() < 1e-12);
        let mm = Length::from_mm;
        let e = Ellipse::new(Frame::WORLD, mm(3.0), mm(2.0), Sense::Forward).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Ellipse(e),
            interval: Extent1d::new(0.0, 3.0).unwrap(),
        };
        assert!(holds(&shape, None, off, o, Vec3::X).is_none());
        let bx = Extent3d::from_bounds(-3.0, 0.0, 0.0, 3.0, 2.0, 0.0);
        let h = holds(&shape, bx, off, o, Vec3::X).unwrap();
        assert!(h.lo <= -3.0 && h.hi >= 3.0);
    }

    /// Two patches with a gap between them reach both ends of a run and do not cover it.
    #[test]
    fn two_patches_with_a_gap_do_not_cover_a_run() {
        let was = [0.0, 10.0];
        assert!(!covers(was, vec![[0.0, 4.0], [6.0, 10.0]], ZONE));
        assert!(!covers(was, vec![[6.0, 10.0], [0.0, 4.0]], ZONE));
        assert!(covers(was, vec![[4.0, 10.0], [0.0, 4.0]], ZONE));
        assert!(covers(was, vec![[0.0, 9.0], [2.0, 3.0], [8.0, 10.0]], ZONE));
        assert!(!covers(was, Vec::new(), ZONE));
    }

    /// A slot's walls open on the top by convex rims, a boss's stand on it by concave ones, and an
    /// end wall of the plate does not meet the slot's floor. Of two pieces of a wall, one that is
    /// beside the round or opens does not answer for one that does neither.
    #[test]
    fn each_piece_of_a_split_wall_answers_for_itself() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let plate = block([0.0; 3], [40.0, 20.0, 5.0], cx);
        let slot = block([10.0, -1.0, 2.0], [5.0, 30.0, 9.0], cx);
        let boss = block([25.0, 5.0, 4.0], [5.0, 5.0, 9.0], cx);
        let b = boolean(&plate, &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let b = boolean(&b, &boss, BooleanOp::Union, cx).unwrap().body;
        let is = |a: f64, b: f64| (a - b).abs() < 1e-9;
        // the two tops the slot leaves
        let on: BTreeSet<FaceId> = b
            .faces()
            .filter(|f| f.uses().all(|u| is(u.edge().start().point().z, 5.0)))
            .map(Face::id)
            .collect();
        assert_eq!(on.len(), 2);
        let wall = face(&b, |p| is(p.x, 10.0));
        let foot = face(&b, |p| is(p.x, 25.0));
        let floor = face(&b, |p| is(p.z, 2.0));
        let stop = Stop::new();
        let open =
            |g: FaceId, on: &BTreeSet<FaceId>, budget: &mut Budget| opens(&b, g, on, budget, &stop);
        let mut budget = Budget::new(100);
        assert!(open(wall, &on, &mut budget).unwrap());
        assert!(!open(foot, &on, &mut budget).unwrap());
        assert!(!open(floor, &on, &mut budget).unwrap());
        let stands = |pieces: &[FaceId], beside: &[FaceId]| {
            each_stands(
                &pieces.iter().copied().collect(),
                &beside.iter().copied().collect(),
                |g| open(g, &on, &mut Budget::new(100)),
            )
            .unwrap()
        };
        assert!(stands(&[wall], &[]));
        assert!(stands(&[wall, floor], &[floor]));
        assert!(!stands(&[wall, floor], &[wall]));
        assert!(!stands(&[wall, floor], &[]));
        assert!(!stands(&[wall, foot], &[]));
        assert!(!stands(&[], &[wall]));

        // The wall's rims on the top and on the plate's side cost a unit each, from one budget.
        let side = face(&b, |p| is(p.y, 0.0));
        let two: BTreeSet<FaceId> = on.iter().copied().chain([side]).collect();
        let mut enough = Budget::new(2);
        assert!(open(wall, &two, &mut enough).unwrap());
        assert_eq!(enough.used(), 2);
        let short = open(wall, &two, &mut Budget::new(1));
        assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
        // what one wall spent the next one does not have
        let mut left = Budget::new(1);
        assert!(open(wall, &on, &mut left).unwrap());
        let next = open(wall, &on, &mut left);
        assert!(matches!(next, Err(OffsetError::Exhausted)), "{next:?}");
        stop.set();
        let stopped = open(wall, &on, &mut Budget::new(100));
        assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
    }
}
