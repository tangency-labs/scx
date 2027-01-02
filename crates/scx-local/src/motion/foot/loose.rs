// Written for solidcorex. Apache-2.0.
//! The pieces of a foot round that a cut has parted from the flat face they run into (#4947).
//!
//! A slot along a wall's foot can take the strip where the round touches the floor. What is left of the
//! round hangs on the wall, has no edge on the floor and is found by nothing that reads the floor's own
//! outline. It is still the floor's round: drawn with the floor at its new height, the round and the
//! slot would give the same piece that much farther on. So it goes along, as [`super`]'s rounds do, or the
//! move is refused by name; it is never left behind (the pin's `fillet_cut_free` refuses them all).
//!
//! A face is such a piece where all of this holds:
//! - it is a cylinder or a torus that touches the flat's plane from its outer side, with the material
//!   outside the tube: a round in an inside corner;
//! - it stands on one side of the line where it would touch the plane, and begins below the tube's axis. What goes on
//!   past that line is a groove, and so are two pieces of one tube on either side of it;
//! - none of its edges is on a face of that plane: such a face has the round already;
//! - it bounds the same solid as the flat;
//! - no face of the plane that stays, drawn as a plane or as a net, is nearer to the line it lost. Where one is as
//!   near, or nearer to a part of it, it is not told whose the piece is, and the move is refused. That is told for
//!   the whole line ([`owner`]), not for places on it.
//!
//! The sides are read at the ends and middles of the piece's edges.

use super::{Reading, kind};
use crate::draft::out_side;
use crate::error::LocalError;
use crate::motion::unread::pay;
use crate::replace::absent;

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, edge_distance};
use scx_brep::{Brep, FaceId, FaceSide, RegionId, UvSide};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Surface, SurfaceError, same_surface};

/// A plane by a point and its outer normal.
type Flat = (Point3, Vec3);

/// A piece of round parted from the flat `on`.
pub(super) struct Loose {
    pub(super) on: FaceId,
    pub(super) round: FaceId,
    /// Whether it is told to be that flat's.
    pub(super) told: bool,
}

/// How far a net's points may be off the round they are read as, over the resolution's own fit: for the first look
/// alone, which the reading of the net then settles.
const ROUGH: f64 = 1.0e-3;

/// The faces of `body` on a tube that touches the plane of one of the flats `moved` from its outer side; a net
/// is asked at five points, and read after.
///
/// perf: one unit for each face of the body, and for each tube or net one more a flat moved.
pub(super) fn near(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut flats: Vec<Flat> = Vec::new();
    for &m in moved {
        pay(budget, stop)?;
        flats.extend(flat(body, m)?);
    }
    let mut near = BTreeSet::new();
    if flats.is_empty() {
        return Ok(near);
    }
    let zone = body.resolution().zone().mm();
    let fit = 4.0 * body.resolution().approx().mm();
    for f in body.faces() {
        pay(budget, stop)?;
        if moved.contains(&f.id()) {
            continue;
        }
        let s = f.surface();
        if !matches!(
            s,
            Surface::Cylinder(_) | Surface::Torus(_) | Surface::Nurbs(_)
        ) {
            continue;
        }
        let out = out_side(body, f.id())?;
        for &(at, n) in &flats {
            pay(budget, stop)?;
            let may = match (s, out) {
                (Surface::Nurbs(_), Some(out)) => f
                    .uv_box()
                    .is_some_and(|uv| may_touch(s, out, &uv, (at, n), fit)),
                (_, Some(_)) => touches(s, at, n, zone),
                _ => false,
            };
            if may {
                near.insert(f.id());
                break;
            }
        }
    }
    Ok(near)
}

/// The plane of the flat `m` with its outer normal; a net's is read at its middle.
fn flat(body: &Brep, m: FaceId) -> Result<Option<Flat>, LocalError> {
    let Some(out) = out_side(body, m)? else {
        return Ok(None);
    };
    let face = body.face(m).ok_or_else(|| absent(m.into()))?;
    Ok(match face.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec() * out)),
        s @ Surface::Nurbs(_) => face.uv_box().and_then(|uv| {
            let n = s.normal(uv.mid(), [Approach::Above; 2])?;
            Some((s.point(uv.mid()), n.as_vec() * out))
        }),
        _ => None,
    })
}

/// Whether the tube `s` touches the plane through `at` with the outer normal `n` from that side, within `zone`.
fn touches(s: &Surface, at: Point3, n: Vec3, zone: f64) -> bool {
    match s {
        Surface::Cylinder(c) => {
            let f = c.frame();
            let r = c.radius().mm();
            // (how far the axis leans is asked of the face's own places: [`Tube::heights`])
            let reach = (f.origin() - at).length().max(r);
            let foot = (f.origin() - at).dot(n);
            let lean = f.z().as_vec().dot(n).abs();
            (foot - r).abs() <= zone + lean * reach && lean <= super::APART
        }
        Surface::Torus(t) => {
            let f = t.frame();
            let wide = t.major().mm() + t.minor().mm();
            ((f.origin() - at).dot(n) - t.minor().mm()).abs() <= zone
                && f.z().as_vec().cross(n).length() * wide <= zone
        }
        _ => false,
    }
}

/// Whether the net `s` can be a tube that touches the plane: at each point the height over the plane and
/// the lean of the normal give one radius.
fn may_touch(s: &Surface, out: f64, over: &Extent2d, (at, n): Flat, fit: f64) -> bool {
    let mut read = Vec::with_capacity(5);
    let (lo, hi) = (over.min(), over.max());
    let corners = [lo, hi, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y)];
    for uv in corners.into_iter().chain([over.mid()]) {
        let Some(normal) = s.normal(uv, [Approach::Above; 2]) else {
            continue;
        };
        // the normal out of the material goes to the axis
        let fall = 1.0 - normal.as_vec().dot(n) * out;
        read.push(((s.point(uv) - at).dot(n), fall));
    }
    let Some(&(h, fall)) = read.iter().max_by(|a, b| a.1.total_cmp(&b.1)) else {
        return false;
    };
    let r = h / fall;
    r > fit
        && fall > ROUGH
        && read
            .iter()
            .all(|&(h, fall)| (h - r * fall).abs() <= fit + ROUGH * r)
}

/// A tube that touches a plane from its outer side.
enum Tube {
    Straight { from: Point3, axis: Vec3 },
    Ring { centre: Point3, major: f64 },
}

impl Tube {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Cylinder(c) => Some(Self::Straight {
                from: c.frame().origin(),
                axis: c.frame().z().as_vec(),
            }),
            Surface::Torus(t) => Some(Self::Ring {
                centre: t.frame().origin(),
                major: t.major().mm(),
            }),
            _ => None,
        }
    }

    /// How far `p` is to one side of the tube's axis over the plane with the normal `n`, and the point of the
    /// axis beside it; `None` on a ring's own axis.
    fn beside(&self, p: Point3, n: Vec3) -> Option<(f64, Point3)> {
        match *self {
            Self::Straight { from, axis } => {
                let on = from + axis * (p - from).dot(axis);
                Some(((p - on).dot(axis.cross(n)), on))
            }
            Self::Ring { centre, major } => {
                let off = p - centre;
                let out = off - n * off.dot(n);
                let far = out.length();
                (far > 0.0).then(|| (far - major, centre + out * (major / far)))
            }
        }
    }
}

/// The pieces among `near` that a cut has parted from the flats `moved`.
///
/// perf: for each of `near` its outline once a flat; where one is found, one unit for each face of the body and a net's
/// poles; where a face of its plane stays, a distance to each edge of the faces of that plane at each place
/// of the walk ([`owner`]), which are more the nearer the two come to a tie.
pub(super) fn loose(
    at: &mut Reading<'_, '_, '_>,
    moved: &BTreeSet<FaceId>,
    near: &BTreeSet<FaceId>,
) -> Result<Vec<Loose>, LocalError> {
    let res = at.body.resolution();
    let zone = res.zone().mm();
    let Some(over) = at.body.bounding_box().filter(|_| !near.is_empty()) else {
        return Ok(Vec::new());
    };
    let mut found: Vec<(Loose, f64)> = Vec::new();
    for &r in near {
        for &m in moved {
            pay(at.budget, at.cx.stop)?;
            let Some(side) = piece(at, r, m, (&over, zone))? else {
                continue;
            };
            let piece = Loose {
                on: m,
                round: r,
                told: true,
            };
            found.push((piece, side));
        }
    }
    // Two pieces of one tube on either side of its lowest line were a groove.
    let mut grooves = BTreeSet::new();
    for (i, (a, side)) in found.iter().enumerate() {
        for (b, other) in found.get(i + 1..).unwrap_or_default() {
            pay(at.budget, at.cx.stop)?;
            if side * other < 0.0
                && same_surface(at.surface(a.round)?, at.surface(b.round)?, &over, res)
            {
                grooves.extend([a.round, b.round]);
            }
        }
    }
    found.retain(|(l, ..)| !grooves.contains(&l.round));
    let mut level: BTreeMap<FaceId, [Vec<FaceId>; 2]> = BTreeMap::new();
    let mut told = Vec::with_capacity(found.len());
    for (mut l, _) in found {
        let [go, stay] = match level.entry(l.on) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(new) => new.insert(on_level(at, moved, l.on, &over)?),
        };
        match whose(at, go, stay, (l.round, l.on), zone)? {
            Some(true) => told.push(l),
            Some(false) => {}
            None => {
                l.told = false;
                told.push(l);
            }
        }
    }
    Ok(told)
}

/// On which side of its lowest line the round `r` stands, if it is a piece parted from the flat `m`.
fn piece(
    at: &mut Reading<'_, '_, '_>,
    r: FaceId,
    m: FaceId,
    (over, zone): (&Extent3d, f64),
) -> Result<Option<f64>, LocalError> {
    let s = at.surface(r)?;
    let (Some((o, n)), Some(out), Some(tube)) =
        (flat(at.body, m)?, out_side(at.body, r)?, Tube::of(s))
    else {
        return Ok(None);
    };
    let (radius, sense) = match s {
        Surface::Cylinder(c) => (c.radius().mm(), c.sense()),
        Surface::Torus(t) => (t.minor().mm(), t.sense()),
        _ => return Ok(None),
    };
    // (the material is outside the tube)
    if sense.sign() * out > 0.0
        || !touches(s, o, n, zone)
        || solid(at.body, r) != solid(at.body, m)
        || crate::blend::stored_supports(at.body, r).is_some()
    {
        return Ok(None);
    }
    let outline = at.outline(r)?;
    for g in outline.sides.iter().flat_map(|s| &s.fins) {
        pay(at.budget, at.cx.stop)?;
        if *g != r && levels(at, *g, m, over)? {
            return Ok(None);
        }
    }
    let (mut low, mut sides) = (f64::INFINITY, [0.0_f64; 2]);
    for &p in &outline.points {
        pay(at.budget, at.cx.stop)?;
        let Some((side, on)) = tube.beside(p, n) else {
            return Ok(None);
        };
        let high = (on - o).dot(n);
        if (high - radius).abs() > zone {
            return Ok(None);
        }
        low = low.min((p - o).dot(n));
        sides = [sides[0].min(side), sides[1].max(side)];
    }
    let [left, right] = sides;
    if low >= radius - zone || (left < -zone) == (right > zone) {
        return Ok(None);
    }
    Ok(Some(if right > zone { 1.0 } else { -1.0 }))
}

/// The solid `f` bounds, on the one side it has one.
fn solid(body: &Brep, f: FaceId) -> Option<RegionId> {
    let face = body.face(f)?;
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| face.shell(s).region());
    match (front.is_solid(), back.is_solid()) {
        (true, false) => Some(front.id()),
        (false, true) => Some(back.id()),
        _ => None,
    }
}

/// Whether `g`, a plane or a net, lies in the plane of the flat `m` and looks the same way.
fn levels(
    at: &mut Reading<'_, '_, '_>,
    g: FaceId,
    m: FaceId,
    over: &Extent3d,
) -> Result<bool, LocalError> {
    let Some(a @ (Surface::Plane(_) | Surface::Nurbs(_))) = kind(at.body, g) else {
        return Ok(false);
    };
    let (Some((flat_at, x)), Some((o, n))) = (flat(at.body, g)?, flat(at.body, m)?) else {
        return Ok(false);
    };
    if x.dot(n) <= 0.0 {
        return Ok(false);
    }
    let Surface::Nurbs(net) = a else {
        let b = at.surface(m)?;
        return Ok(match b {
            Surface::Plane(_) => same_surface(a, b, over, at.body.resolution()),
            // (a moved net that was not read as a plane)
            _ => (flat_at - o).dot(n).abs() <= at.body.resolution().approx().mm(),
        });
    };
    // A net is as flat as its poles are, over the part the face is on.
    let poles = net.points().points().len() as u64;
    at.cx.stop.check().map_err(|_| LocalError::Stopped)?;
    at.budget.charge(poles).map_err(CurveError::from)?;
    let tol = at.body.resolution().approx().mm();
    let level = |net: &NurbsSurface<3>| {
        (net.points().points().iter()).all(|&p| (Point3::from(p) - o).dot(n).abs() <= tol)
    };
    if level(net) {
        return Ok(true);
    }
    let part = at.body.face(g).and_then(scx_brep::Face::uv_enclosure);
    Ok(part
        .and_then(|uv| net.restrict(&uv).ok())
        .is_some_and(|part| level(&part)))
}

/// The faces in the plane of the flat `m` of its own solid: those moved, and those that stay.
fn on_level(
    at: &mut Reading<'_, '_, '_>,
    moved: &BTreeSet<FaceId>,
    m: FaceId,
    over: &Extent3d,
) -> Result<[Vec<FaceId>; 2], LocalError> {
    let own = solid(at.body, m);
    let [mut go, mut stay] = [Vec::new(), Vec::new()];
    for f in at.body.faces() {
        pay(at.budget, at.cx.stop)?;
        if f.id() == m || solid(at.body, f.id()) == own && levels(at, f.id(), m, over)? {
            if moved.contains(&f.id()) {
                go.push(f.id());
            } else {
                stay.push(f.id());
            }
        }
    }
    Ok([go, stay])
}

/// Whether the line on the flat `m` that the round `r` has lost is nearer to a face of `go` than to any of
/// `stay`, all along it: `Some(false)` where it is nearer to one that stays, `None` where neither is so.
fn whose(
    at: &mut Reading<'_, '_, '_>,
    go: &[FaceId],
    stay: &[FaceId],
    (r, m): (FaceId, FaceId),
    zone: f64,
) -> Result<Option<bool>, LocalError> {
    if stay.is_empty() {
        return Ok(Some(true));
    }
    let s = at.surface(r)?;
    let (Some((o, n)), Some(tube), Some(uv)) = (
        flat(at.body, m)?,
        Tube::of(s),
        at.body.face(r).and_then(scx_brep::Face::uv_enclosure),
    ) else {
        return Ok(None);
    };
    // The line runs with the tube's axis: a unit of its parameter is `pace` long.
    let (over, pace) = match &tube {
        Tube::Straight { .. } => (uv.y_interval(), 1.0),
        Tube::Ring { major, .. } => (uv.x_interval(), *major),
    };
    owner(over, pace, zone, |t| {
        pay(at.budget, at.cx.stop)?;
        let p = s.point(match &tube {
            Tube::Straight { .. } => Point2::new(uv.mid().x, t),
            Tube::Ring { .. } => Point2::new(t, uv.mid().y),
        });
        let Some((_, on)) = tube.beside(p, n) else {
            return Ok(0.0);
        };
        let lost = on - n * (on - o).dot(n);
        Ok(nearest(at, stay, lost)? - nearest(at, go, lost)?)
    })
}

/// The one sign of `lead` all over `over`, whose places are `pace` apart for a unit: `Some(true)` where it is above
/// `zone`, `Some(false)` where it is under minus that, `None` where it is neither, or not told to be.
///
/// `lead` is the difference of two distances, so it changes by no more than twice the way gone. Each
/// half is told by its middle, or halved again; the first place with no lead, or with the other sign, ends it.
fn owner<E>(
    over: Extent1d,
    pace: f64,
    zone: f64,
    mut lead: impl FnMut(f64) -> Result<f64, E>,
) -> Result<Option<bool>, E> {
    let mut left = vec![[over.min(), over.max()]];
    let mut owner = None;
    while let Some([a, b]) = left.pop() {
        let t = f64::midpoint(a, b);
        let by = lead(t)?;
        let goes = by > 0.0;
        if by.is_nan() || by.abs() <= zone || owner.is_some_and(|o| o != goes) {
            return Ok(None);
        }
        owner = Some(goes);
        let way = 0.5 * (b - a) * pace;
        if by.abs() - 2.0 * way > zone {
            continue;
        }
        if way <= zone || !(a < t && t < b) {
            return Ok(None);
        }
        left.extend([[a, t], [t, b]]);
    }
    Ok(owner)
}

/// How far `p`, in the plane of the flat `faces`, is from the nearest of them: none where it is on one.
fn nearest(at: &mut Reading<'_, '_, '_>, faces: &[FaceId], p: Point3) -> Result<f64, LocalError> {
    let mut least = f64::INFINITY;
    for &f in faces {
        pay(at.budget, at.cx.stop)?;
        let face = at.body.face(f).ok_or_else(|| absent(f.into()))?;
        let foot = face.surface().invert(p, None, None, at.budget, at.cx.stop);
        match foot {
            Ok(inv) if face.contains_uv(inv.foot().at) == Some(UvSide::Inside) => {
                // (a net's foot may be its border, beside `p`)
                least = least.min(inv.foot().distance);
            }
            Err(SurfaceError::Exhausted(x)) => return Err(SurfaceError::Exhausted(x).into()),
            Err(SurfaceError::Stopped) => return Err(LocalError::Stopped),
            // not on it, or no one foot: its edges tell
            _ => {}
        }
        let outline = at.outline(f)?;
        for side in &outline.sides {
            pay(at.budget, at.cx.stop)?;
            let far = edge_distance(at.body, side.edge.id(), p, at.budget, at.cx.stop);
            least = least.min(far.map_err(unread)?.mm());
        }
    }
    Ok(least)
}

fn unread(e: BodyqError) -> LocalError {
    match e {
        BodyqError::Cancelled => LocalError::Stopped,
        BodyqError::Exhausted { limit } => CurveError::Exhausted(Exhausted { limit }).into(),
        other => crate::error::LocalDefect::Tangency(other).into(),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// A stop set while the line is walked ends the walk before the next place is read, and so does a spent budget.
    #[test]
    fn a_stop_in_the_middle_of_the_walk_ends_it() {
        let over = Extent1d::new(0.0, 1000.0).unwrap();
        let walk = |grant: u64, stop_at: u32| {
            let (mut budget, stop, mut read) = (Budget::new(grant), Stop::new(), 0);
            let told = owner(over, 1.0, 1e-5, |_| {
                pay(&mut budget, &stop)?;
                read += 1;
                if read == stop_at {
                    stop.set();
                }
                Ok::<_, LocalError>(1.0)
            });
            (told, read)
        };
        let (told, whole) = walk(u64::MAX, 0);
        assert_eq!(told.unwrap(), Some(true));
        assert!(whole > 100, "{whole}");
        for at in [1, 2, whole / 2, whole - 1] {
            let (told, read) = walk(u64::MAX, at);
            assert!(matches!(told, Err(LocalError::Stopped)), "{at}: {told:?}");
            assert_eq!(read, at);
            let (told, read) = walk(u64::from(at), 0);
            let kind = told.map_err(|e| e.kind()).unwrap_err();
            assert_eq!((kind, read), (scx_num::error::ErrorKind::Exhausted, at));
        }
    }

    /// The other side's stretch is found wherever it is, and one that only touches is a doubt.
    #[test]
    fn another_owner_between_the_first_places_is_found() {
        let over = Extent1d::new(0.0, 40.0).unwrap();
        for k in 0..160_u32 {
            let x = 0.25 * f64::from(k) + 0.1;
            for (deep, want) in [(0.3, None), (0.0, None), (-0.3, Some(true))] {
                let lead = |t: f64| Ok::<_, LocalError>((2.0 * (t - x).abs() - deep).min(2.0));
                assert_eq!(owner(over, 1.0, 1e-5, lead).unwrap(), want, "{x} {deep}");
            }
        }
    }
}
