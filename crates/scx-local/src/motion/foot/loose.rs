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
//! - no face of the plane that stays is nearer to the line it lost. Where one is as near, or nearer to a
//!   part of it, it is not told whose the piece is, and the move is refused.
//!
//! The sides and the nearest face are read at the ends and middles of the piece's edges.

use super::{Reading, kind};
use crate::draft::out_side;
use crate::error::LocalError;
use crate::motion::unread::pay;
use crate::replace::absent;

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, edge_distance};
use scx_brep::{Brep, FaceId, FaceSide, RegionId};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, same_surface};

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
/// perf: for each of `near` its outline once a flat; where one is found, one unit for each face of the body, and
/// where a face of its plane stays three distances to each edge of the faces of that plane.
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
    let mut found: Vec<(Loose, f64, Vec<Point3>)> = Vec::new();
    for &r in near {
        for &m in moved {
            pay(at.budget, at.cx.stop)?;
            let Some(read) = piece(at, r, m, (&over, zone))? else {
                continue;
            };
            let (side, lost) = read;
            let piece = Loose {
                on: m,
                round: r,
                told: true,
            };
            found.push((piece, side, lost));
        }
    }
    // Two pieces of one tube on either side of its lowest line were a groove.
    let mut grooves = BTreeSet::new();
    for (i, (a, side, _)) in found.iter().enumerate() {
        for (b, other, _) in found.get(i + 1..).unwrap_or_default() {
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
    for (mut l, _, lost) in found {
        let [go, stay] = match level.entry(l.on) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(new) => new.insert(on_level(at, moved, l.on, &over)?),
        };
        match whose(at, go, stay, &lost, zone)? {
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

/// On which side of its lowest line the round `r` stands, if it is a piece parted from the flat `m`, and
/// the places of the line on the flat's plane beside the ends and middles of its edges.
fn piece(
    at: &mut Reading<'_, '_, '_>,
    r: FaceId,
    m: FaceId,
    (over, zone): (&Extent3d, f64),
) -> Result<Option<(f64, Vec<Point3>)>, LocalError> {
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
    let (mut low, mut sides, mut lost) = (f64::INFINITY, [0.0_f64; 2], Vec::new());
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
        lost.push(on - n * high);
    }
    let [left, right] = sides;
    if low >= radius - zone || (left < -zone) == (right > zone) {
        return Ok(None);
    }
    Ok(Some((if right > zone { 1.0 } else { -1.0 }, lost)))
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

/// Whether `g` lies in the plane of the flat `m` and looks the same way.
fn levels(
    at: &Reading<'_, '_, '_>,
    g: FaceId,
    m: FaceId,
    over: &Extent3d,
) -> Result<bool, LocalError> {
    let (Some(a @ Surface::Plane(_)), Some(b @ Surface::Plane(_))) =
        (kind(at.body, g), kind(at.body, m))
    else {
        return Ok(false);
    };
    let (Some((_, x)), Some((_, y))) = (flat(at.body, g)?, flat(at.body, m)?) else {
        return Ok(false);
    };
    Ok(x.dot(y) > 0.0 && same_surface(a, b, over, at.body.resolution()))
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

/// Whether the places `lost` are all nearer to a face of `go` than to any of `stay`: `Some(false)` where all are
/// nearer to one that stays, `None` where neither.
fn whose(
    at: &mut Reading<'_, '_, '_>,
    go: &[FaceId],
    stay: &[FaceId],
    lost: &[Point3],
    zone: f64,
) -> Result<Option<bool>, LocalError> {
    if stay.is_empty() {
        return Ok(Some(true));
    }
    let mut all = [true, true];
    for &p in lost {
        let a = nearest(at, go, p)?;
        let b = nearest(at, stay, p)?;
        all = [all[0] && a < b - zone, all[1] && b < a - zone];
    }
    Ok(match all {
        [true, _] => Some(true),
        [_, true] => Some(false),
        _ => None,
    })
}

/// How far `p` is from the nearest edge of `faces`.
fn nearest(at: &mut Reading<'_, '_, '_>, faces: &[FaceId], p: Point3) -> Result<f64, LocalError> {
    let mut least = f64::INFINITY;
    for &f in faces {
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
