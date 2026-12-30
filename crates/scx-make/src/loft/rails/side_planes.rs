// Written for solidcorex. Apache-2.0.
// A port of SolidCraft PR #29456 (after the pin, so no pin file to derive from): solidcore's
// `solidcore-sweep/src/sweep/loft_rails/side_planes.rs` there (`side_planes`, `kept_map`,
// `keeps_plane`, `crosses_well`, `directions`, `plane_through`, `other`; upstream: none, SMLib
// has no loft along rails). Changes: the columns are the sections' control points between
// corners ([`columns`](super::columns)), not the given curves; the PR's `loft_side_planes`
// and `move_rail_station` (an API for an application that builds its own stations) are not
// needed, SolidCraft calls `loft_rails`.

//! The planes a railed loft's stations keep: a side of the loft whose edge lies in one plane in
//! every section (a half body's face on its symmetry plane, a flat bottom) stays in that plane
//! between the sections when a rail lies in it.
//!
//! **Which planes ([`side_planes`]).** A column of the sections' control points (each
//! section's part under one wall) lies in a plane when all its control points do (within
//! [`FLAT`] of the loft's size) and span it (they are not all on one line). The plain loft
//! between the sections keeps such a column in its plane: every control point of a station is
//! an affine combination of the sections'. The plane is kept when one of the loft's one or two
//! rails lies in it (its control points do): the rail running in the plane says the side
//! belongs to it (a symmetry plane, a flat the design is drawn on). A side in a plane no rail
//! runs in is left to the stations' turn, as before. Planes whose normals are within [`ANGLE`]
//! of each other are parallel: the same plane when they stay within the tolerance of each
//! other over the whole loft (at every control point of its sections and rails), else two
//! parallel planes, each checked by the move. With two rails the kept planes run in up to
//! [`DIRECTIONS`] directions (parallel planes count once), with one in up to two; a loft whose
//! planes run in more keeps none. With three or more rails the stations are warped and keep none.
//!
//! **The move that keeps them ([`kept_map`]).** The turn of the plain station about the loft's
//! direction (`turn_map`) tilts every plane through that direction unless the turn is none, so
//! it cannot keep one. Instead the station is sized separately along two ways across a line `d`
//! the kept planes run along, each way lying in a kept plane or along its normal ([`Ways`]).
//! Every other kept plane is checked as one tilted from them. The ways are tried in this order
//! ([`ways`]), and a span takes the first that keep every plane at each of its stations:
//! - with two rails, along the line two crossing planes meet in and nothing square to it. This
//!   tilts neither plane, and is taken only where the rails ask for no more: between the sides of a
//!   plate that thins a little along the loft, whose line lies in the sections (issue 1498), however
//!   the loft leans along it;
//! - along two crossing planes, `d` the line they meet in, where that line runs nearer along the
//!   loft than across it;
//! - along one plane and its normal, `d` such a line in it;
//! - along one plane and its normal, `d` the loft's direction taken into the plane;
//! - along two crossing planes that meet in a line running across the loft. A station is not sized
//!   along `d`, only leaned: a plate's sections sized so would lean over where the rails widen them.
//!
//! The sizes are the rails':
//! - One rail: the station is sized as the turn sizes it (the rail's distance from the
//!   station's middle over the guided point's, across the loft's direction) and carried so its
//!   guided point lands on the rail: with [`RailFit::Scale`] that size both ways, with
//!   [`RailFit::Stretch`] the sizes the turn's stretch toward the rail gives each way (its
//!   diagonal: `1 + (k - 1) u_i^2` for the stretch's unit way `u`).
//! - Two rails: the station is carried with the guided point whose rail lies nearest a kept
//!   plane, and each way is sized by the rails' chord over the plain station's chord that way,
//!   leaning along `d` as the turn leans; a way neither chord runs takes the other way's size
//!   with [`RailFit::Scale`] and is kept with [`RailFit::Stretch`], as is the way across a kept
//!   plane both chords run in.
//!
//! **When the station turns instead.** Which move a station gets is decided from the geometry
//! before either is built. The move takes the one guided point to its rail and the other within about
//! twice the tolerance the planes are read to, what the skin is held to its rails being proved after
//! ([`guide`](super::super::guide)), so the kept move is made
//! exactly when the sizes the rails ask keep every kept plane, and the station is turned as
//! before otherwise: the kept planes are a gain where they hold, never a refusal or a miss.
//! The sizes cannot keep the planes when a size is not positive (a rail crosses a kept plane);
//! when a way the plain chord runs less than [`SPAN`] of its length is asked to change; or
//! when a kept plane's tilt or height is sized otherwise than the plane ([`keeps_plane`]).
//!
//! **Two planes crossing at a hair.** Sized along two crossing planes, the move parts what it
//! moves into the two ways by dividing by the sine `s` between the planes, which carries about
//! `4 EPSILON` times its length over `s^2` of rounding, sized with it. So the two are sized along
//! only when that rounding over the longest length the move carries or makes is within the loft's
//! tolerance ([`crosses_well`]). The same division makes a rail's point a hair off its plane one
//! that runs a good part along the other. Either way one plane is sized along then, and the other
//! kept where it is sized as much.
//!
//! **What is refused.** A span is kept or turned, never both, so what the turn refuses (a rail through
//! the station's middle, rails coming together) is refused only where the span is turned. A kept
//! span's sizes are positive at its stations, however small; its corners are proved apart on the
//! skin between the stations too ([`parted`](super::super::parted)).

use scx_num::vector3d::{Point3, Vec3};

use super::Affine;
use crate::sweep::RailFit;

/// Points lie in a plane within this fraction of the loft's size (the pin's `FLAT`, the
/// convention of its loft's collinearity check).
pub(super) const FLAT: f64 = 1e-9;

/// Two unit vectors are parallel when the sine of the angle between them is at most this (the
/// pin's `ANGLE`): two kept planes' normals, a kept plane's normal and the loft's direction.
pub(super) const ANGLE: f64 = 1e-6;

/// The least fraction of the plain station's chord (two rails) a way has to take for the rails
/// to size the station that way (the pin's `SPAN`).
pub(super) const SPAN: f64 = 1e-3;

/// The most directions the kept planes of a loft with two rails run in: a rail along a corner of
/// the sections runs in the two sides that meet there. (One rail in three planes is the line they
/// all meet in: such a loft keeps none.)
const DIRECTIONS: usize = 4;

/// The rounding of a move sized along two crossing planes, per unit length it carries, times
/// the square of the sine between them (the pin's `ROUNDING`): the dot of two computed unit
/// vectors is off by about `2 EPSILON`, and the two parts that cancel are each that share of a
/// length over the sine.
const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// A plane a railed loft's stations keep: a point of it and its unit normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct SidePlane {
    /// A point of the plane.
    pub(super) origin: Point3,
    /// Its unit normal.
    pub(super) normal: Vec3,
}

impl SidePlane {
    /// How far `p` is above the plane.
    fn height(&self, p: Point3) -> f64 {
        self.normal.dot(p - self.origin)
    }

    /// Whether every point of `pts` lies in the plane within `tol`.
    fn holds(&self, pts: &[Point3], tol: f64) -> bool {
        pts.iter().all(|p| self.height(*p).abs() <= tol)
    }

    /// Whether `other` is the same plane over the loft: parallel ([`ANGLE`]) and within `tol` of
    /// it at every point of `extent` (the loft's control points). The planes' separation is
    /// affine in the point, so its largest value over the points' hull is at one of the points.
    fn same(&self, other: &Self, extent: &[Point3], tol: f64) -> bool {
        let s = self.normal.dot(other.normal).signum();
        parallel(self.normal, other.normal)
            && extent
                .iter()
                .all(|x| (self.height(*x) - s * other.height(*x)).abs() <= tol)
    }
}

/// Whether the unit vectors `a` and `b` are parallel ([`ANGLE`]).
fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= ANGLE
}

/// `v` as a unit vector.
fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(scx_num::vector3d::UnitVec3::as_vec)
}

/// The plane through `pts` when they span one (not all within `tol` of one line) and all lie in
/// it within `tol`.
fn plane_through(pts: &[Point3], tol: f64) -> Option<SidePlane> {
    let a = *pts.first()?;
    let b = pts
        .iter()
        .copied()
        .max_by(|p, q| a.distance(*p).total_cmp(&a.distance(*q)))?;
    let ab = unit(b - a)?;
    let off = |p: Point3| {
        let v = p - a;
        v - ab * v.dot(ab)
    };
    let c = pts
        .iter()
        .copied()
        .max_by(|p, q| off(*p).length().total_cmp(&off(*q).length()))?;
    if off(c).length() <= tol {
        return None;
    }
    let normal = unit(ab.cross(off(c)))?;
    let plane = SidePlane { origin: a, normal };
    plane.holds(pts, tol).then_some(plane)
}

/// The directions the planes run in: of each, its first plane.
fn directions(planes: &[SidePlane]) -> Vec<SidePlane> {
    let mut out: Vec<SidePlane> = Vec::new();
    for p in planes {
        if !out.iter().any(|q| parallel(p.normal, q.normal)) {
            out.push(*p);
        }
    }
    out
}

/// What a kept move sizes a station along ([module](self) docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Ways {
    /// Along the line another plane meets the plane in alone, nothing sized or leaned square to it.
    Line(SidePlane, Vec3),
    /// Along each of two crossing planes, across the line they meet in.
    Crossing(SidePlane, SidePlane),
    /// Along one plane and its normal, across the line another plane meets it in, or where none is
    /// given across the loft's direction taken into it.
    Flat(SidePlane, Option<Vec3>),
}

/// How a span's stations keep the planes, one choice for all of them: the ways they are sized
/// along ([`ways`]) and which of two rails they are carried with ([`carried`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Keep {
    /// The ways.
    pub(super) ways: Ways,
    /// The rail.
    pub(super) carry: usize,
}

/// The ways a span's stations may be sized along to keep `planes`, the first that keeps every
/// plane at every station to be taken ([module](self) docs): `dirs` the loft's unit direction at
/// the stations.
pub(super) fn ways(planes: &[SidePlane], dirs: &[Vec3]) -> Vec<Ways> {
    let of = directions(planes);
    let (mut along, mut flat) = (Vec::new(), Vec::new());
    let (mut level, mut across) = (Vec::new(), Vec::new());
    for (i, &p) in of.iter().enumerate() {
        for &q in of.iter().skip(i + 1) {
            let Some(line) = unit(p.normal.cross(q.normal)) else {
                continue;
            };
            level.push(Ways::Line(p, line));
            let runs = |d: &Vec3| line.dot(*d).abs() >= line.cross(*d).length();
            if dirs.iter().all(runs) {
                along.push(Ways::Crossing(p, q));
                flat.extend([p, q].map(|x| Ways::Flat(x, Some(line))));
            } else {
                across.push(Ways::Crossing(p, q));
            }
        }
    }
    level.extend(along);
    level.extend(flat);
    level.extend(of.into_iter().map(|p| Ways::Flat(p, None)));
    level.extend(across);
    level
}

/// The planes a railed loft's stations keep ([module](self) docs): `columns[k][s]` holds the
/// control points of section `s` under wall `k`, `rails` each rail's control points, `size` the
/// loft's size. Empty when it keeps none (also for a value not finite, or not one or two rails).
pub(super) fn side_planes(
    columns: &[Vec<Vec<Point3>>],
    rails: &[Vec<Point3>],
    size: f64,
) -> Vec<SidePlane> {
    let usable = size.is_finite()
        && size > 0.0
        && (1..=2).contains(&rails.len())
        && rails
            .iter()
            .all(|r| !r.is_empty() && r.iter().all(|p| p.is_finite()));
    if !usable {
        return Vec::new();
    }
    let tol = FLAT * size;
    let extent: Vec<Point3> = columns
        .iter()
        .flatten()
        .flatten()
        .chain(rails.iter().flatten())
        .copied()
        .collect();
    if !extent.iter().all(|p| p.is_finite()) {
        return Vec::new();
    }
    let mut planes: Vec<SidePlane> = Vec::new();
    for column in columns {
        let pts: Vec<Point3> = column.iter().flatten().copied().collect();
        let Some(plane) = plane_through(&pts, tol) else {
            continue;
        };
        let kept = rails.iter().any(|r| plane.holds(r, tol));
        if kept && !planes.iter().any(|p| p.same(&plane, &extent, tol)) {
            planes.push(plane);
        }
    }
    let most = if rails.len() == 1 { 2 } else { DIRECTIONS };
    if directions(&planes).len() <= most {
        planes
    } else {
        Vec::new()
    }
}

/// The sizes a kept move gives a station, in its ways: `d` the line the planes run along (kept
/// as it is, leaning by `lean`), `e1` and `e2` the ways across it sized `k1` and `k2`, `f1` and
/// `f2` their dual ways scaled so that `v`'s part along `e1` is `v . f1`.
struct Sizing {
    d: Vec3,
    e1: Vec3,
    e2: Vec3,
    f1: Vec3,
    f2: Vec3,
    k1: f64,
    k2: f64,
    lean: Vec3,
}

impl Sizing {
    /// How the move sizes the heights over a plane of normal `m` it keeps: `m . M m`, `k2` for a
    /// plane along the first way, `k1` along the second, between the two for one tilted from both.
    fn across(&self, m: Vec3) -> f64 {
        m.dot(self.d) * (m.dot(self.d) + m.dot(self.lean))
            + self.k1 * m.dot(self.e1) * m.dot(self.f1)
            + self.k2 * m.dot(self.e2) * m.dot(self.f2)
    }
}

/// The station move that keeps `planes` ([module](self) docs), or `None` where the sizes the
/// rails ask cannot keep them at this station, decided from those sizes and the planes before
/// the move is built: `pairs` each guided point with its rail's point, `middle` the station's
/// middle, `dir` the loft's unit direction there, `size` the loft's size, and `keep` the ways the
/// station is sized along and, with two rails, the one it is carried with (both fixed for a whole
/// span by the caller, [`ways`], [`carried`]). Whether a span keeps its planes at all is the
/// caller's, decided once for the span (PF5455); this answers for one station.
pub(super) fn kept_map(
    pairs: &[(Point3, Point3)],
    planes: &[SidePlane],
    middle: Point3,
    dir: Vec3,
    fit: RailFit,
    size: f64,
    keep: Keep,
) -> Option<Affine> {
    // the longest a move carries: the station (within the loft's size) and the rails' chord
    let reach = match *pairs {
        [(g1, r1), (g2, r2)] => size.max(g1.distance(g2)).max(r1.distance(r2)),
        _ => size,
    };
    let long = |v: Vec3| if v.length() > ANGLE { unit(v) } else { None };
    // the line the planes run along, and the two ways across it the station is sized: along
    // the plane and its normal, or along each of two
    let (d, e1, e2) = match keep.ways {
        Ways::Line(p, line) => (unit(p.normal.cross(line))?, line, p.normal),
        Ways::Flat(p, line) => {
            let n = p.normal;
            let along = line.unwrap_or(dir);
            let d = long(along - n * along.dot(n))?;
            (d, n.cross(d), n)
        }
        Ways::Crossing(p, q) => {
            let d = long(p.normal.cross(q.normal))?;
            (d, p.normal.cross(d), q.normal.cross(d))
        }
    };
    // `v`'s parts along e1 and e2 (`v - d (v . d) = s e1 + t e2`), by the dual ways f1, f2
    let (f1, f2) = (e2.cross(d), d.cross(e1));
    let (n1, n2) = (e1.dot(f1), e2.dot(f2));
    if !(n1.abs() > ANGLE && n2.abs() > ANGLE) {
        return None;
    }
    let parts = |v: Vec3| (v.dot(f1) / n1, v.dot(f2) / n2);
    let tol = FLAT * size;
    // the turn's least length (`turn_map`'s)
    let tiny = 1e-6 * size.max(1e-9);
    // carried with the rail the caller chose for the span: from, to and the two chords from there
    let chords = |(g1, r1): (Point3, Point3), (g2, r2): (Point3, Point3)| {
        if keep.carry == 1 {
            (g2, r2, g1 - g2, r1 - r2)
        } else {
            (g1, r1, g2 - g1, r2 - r1)
        }
    };
    let (from, to, k1, k2, lean) = match (pairs, keep.ways) {
        (&[one, two], Ways::Line(_, line)) => {
            let (from, to, a, r) = chords(one, two);
            let k = alone(a, r, line, tol).filter(|_| a.length() > tiny)?;
            (from, to, k, 1.0, Vec3::ZERO)
        }
        (&[_], Ways::Line(..)) => return None, // one rail sizes a station both ways
        (&[(g, r)], _) => {
            // the turn's size, about the station's middle across the loft's direction
            let flat = |v: Vec3| v - dir * v.dot(dir);
            let (ap, rp) = (flat(g - middle), flat(r - middle));
            let (la, lr) = (ap.length(), rp.length());
            if !(la > tiny && lr > tiny) {
                return None;
            }
            let k = lr / la;
            let (k1, k2) = match fit {
                RailFit::Scale => (k, k),
                RailFit::Stretch => {
                    let u = ap * (1.0 / la);
                    (
                        1.0 + (k - 1.0) * u.dot(f1) * u.dot(e1) / n1,
                        1.0 + (k - 1.0) * u.dot(f2) * u.dot(e2) / n2,
                    )
                }
            };
            (g, r, k1, k2, Vec3::ZERO)
        }
        (&[one, two], _) => {
            let (from, to, a, r) = chords(one, two);
            let flat = a - d * a.dot(d);
            let len = flat.length();
            #[allow(clippy::neg_cmp_op_on_partial_ord)] // false for NaN too
            if !(len > tiny) {
                return None;
            }
            let ((a1, a2), (r1, r2)) = (parts(a), parts(r));
            // a way's size: none asked (both chords in that way's plane), the rails' over the
            // plain chord's where it runs that way, else no kept move
            let way = |ai: f64, ri: f64| -> Option<Option<f64>> {
                if ai.abs() <= 2.0 * tol && ri.abs() <= 2.0 * tol {
                    Some(None)
                } else if ai.abs() >= SPAN * len {
                    Some(Some(ri / ai))
                } else {
                    None
                }
            };
            let (k1, k2) = match (way(a1, r1)?, way(a2, r2)?) {
                (Some(k1), Some(k2)) => (k1, k2),
                (Some(k), None) => (k, other(k, fit)),
                (None, Some(k)) => (other(k, fit), k),
                (None, None) => return None,
            };
            let lead = (r - a).dot(d);
            (from, to, k1, k2, flat * (lead / (len * len)))
        }
        _ => return None,
    };
    if !(k1 > 0.0 && k2 > 0.0 && k1.is_finite() && k2.is_finite()) {
        return None;
    }
    // along two planes only where they cross well enough for the sizes to land what is moved
    if let Ways::Crossing(p, q) = keep.ways
        && !crosses_well(p.normal, q.normal, reach.max(size * k1.max(k2)), size)
    {
        return None;
    }
    // Decided from the geometry, before a move is built ([`keeps_plane`]): the sizes keep every
    // plane or the station turns. The one guided point lands on its rail, the other as near as the ways
    // read the chords (`2 tol` for each).
    let sizing = Sizing {
        d,
        e1,
        e2,
        f1: f1 * (1.0 / n1),
        f2: f2 * (1.0 / n2),
        k1,
        k2,
        lean,
    };
    // stretched, a station is not sized across a plane both chords run in, whatever ways it is
    // sized along
    if let ([(g1, r1), (g2, r2)], RailFit::Stretch) = (pairs, fit) {
        let runs =
            |m: Vec3| [*g2 - *g1, *r2 - *r1].map(|c| m.dot(c).abs() <= 2.0 * tol) == [true; 2];
        let across = |pl: &SidePlane| (sizing.across(pl.normal) - 1.0).abs();
        if planes
            .iter()
            .any(|pl| runs(pl.normal) && across(pl) > 4.0 * FLAT)
        {
            return None;
        }
    }
    // a point within `tol` of a plane (the guided point, its rail's point) moves within
    // (1 + k) tol of it: anything past that is a point that was not in the plane
    let slack = 2.0 * tol * (1.0 + k1.max(k2));
    if !planes
        .iter()
        .all(|pl| keeps_plane(pl, &sizing, (from, to), size, slack))
    {
        return None;
    }
    let map = |v: Vec3| {
        d * (v.dot(d) + v.dot(lean)) + e1 * (k1 * v.dot(f1) / n1) + e2 * (k2 * v.dot(f2) / n2)
    };
    Some(Affine {
        from,
        to,
        m: [map(Vec3::X), map(Vec3::Y), map(Vec3::Z)],
    })
}

/// How far `x` is from the nearest of `planes`.
pub(super) fn off(planes: &[SidePlane], x: Point3) -> f64 {
    planes
        .iter()
        .map(|pl| pl.height(x).abs())
        .fold(f64::INFINITY, f64::min)
}

/// Which of two rails a span's stations are carried with: the one whose points `targets` (per
/// rail, its points at the span's stations) stay nearest a kept plane, the farthest of each
/// taken (a rail in a kept plane is 0 throughout). On a tie, the rail whose first point is
/// least by its coordinates in turn, so the choice does not depend on the order the rails are
/// given in (both land either way, within what the chords are read to).
pub(super) fn carried(planes: &[SidePlane], targets: &[Vec<Point3>]) -> usize {
    let worst = |r: &[Point3]| r.iter().map(|&x| off(planes, x)).fold(0.0_f64, f64::max);
    let first = |r: &[Point3]| r.first().map_or([0.0; 3], |p| p.to_array());
    match targets {
        [a, b] => {
            let by_first = || {
                first(b)
                    .iter()
                    .zip(first(a))
                    .map(|(x, y)| x.total_cmp(&y))
                    .find(|o| o.is_ne())
                    .is_some_and(std::cmp::Ordering::is_lt)
            };
            match worst(b).total_cmp(&worst(a)) {
                std::cmp::Ordering::Less => 1,
                std::cmp::Ordering::Equal if by_first() => 1,
                _ => 0,
            }
        }
        _ => 0,
    }
}

/// Whether the sizes `s` keep the plane `pl`, carried from `moved.0` to `moved.1`, decided before
/// any move is built. The move `M` keeps a plane of normal `m` when its transpose takes `m` to a
/// multiple `k m` of itself, and then sizes the plane's heights by `k` ([`Sizing::across`]). So it
/// keeps the plane when, each within `slack` over `size`, its tilt (what is left of its normal
/// sized otherwise than `k`) is none, and its height above the carried point's image is its height
/// above the carried point times `k`.
fn keeps_plane(
    pl: &SidePlane,
    s: &Sizing,
    (from, to): (Point3, Point3),
    size: f64,
    slack: f64,
) -> bool {
    let m = pl.normal;
    let k = s.across(m);
    // the moved plane's height over a point `x` is `k` times the plane's height there plus
    // `tilt . (x - from)`: `tilt` is the part of the normal the move sizes otherwise than `k`
    let tilt = (s.d * (1.0 - k) + s.lean) * m.dot(s.d)
        + s.f1 * ((s.k1 - k) * m.dot(s.e1))
        + s.f2 * ((s.k2 - k) * m.dot(s.e2));
    // two ways in the plane: `d` taken into it, or where it is the plane's normal the first way,
    // and square to that
    let into = |w: Vec3| Some(w - m * w.dot(m)).filter(|w| w.length() > ANGLE);
    let Some(u) = into(s.d).or_else(|| into(s.e1)).and_then(unit) else {
        return false;
    };
    let v = m.cross(u);
    // at the plane's point, and a size away from it two ways in it
    let at = pl.height(to) - k * pl.height(from) + tilt.dot(pl.origin - from);
    [at, at + tilt.dot(u) * size, at + tilt.dot(v) * size]
        .iter()
        .all(|h| h.abs() <= slack)
}

/// Whether the planes with unit normals `a` and `b` cross well enough for the move to size the
/// station along each: the move's rounding over the longest length it carries, `ROUNDING reach
/// / s^2` for the sine `s` between them, is within the loft's tolerance (`FLAT size`).
fn crosses_well(a: Vec3, b: Vec3, reach: f64, size: f64) -> bool {
    let s = a.cross(b).length();
    // false for NaN too
    ROUNDING * reach <= s * s * FLAT * size
}

/// The size along the unit `line` alone that takes the plain station's chord `a` to the rails' `r`
/// within twice `tol`: `None` where they ask for more, all of what is left counted together, or for a
/// size along a line `a` hardly runs ([`SPAN`]).
fn alone(a: Vec3, r: Vec3, line: Vec3, tol: f64) -> Option<f64> {
    let asked = r - a;
    if (asked - line * asked.dot(line)).length() > 2.0 * tol {
        None
    } else if a.dot(line).abs() >= SPAN * a.length() {
        Some(r.dot(line) / a.dot(line))
    } else {
        (asked.length() <= 2.0 * tol).then_some(1.0)
    }
}

/// The size of a way the plain chord does not span: the other way's with [`RailFit::Scale`],
/// kept with [`RailFit::Stretch`].
fn other(k: f64, fit: RailFit) -> f64 {
    match fit {
        RailFit::Scale => k,
        RailFit::Stretch => 1.0,
    }
}

#[cfg(test)]
mod tests {
    // PR #29456's unit tests of `side_planes.rs`, each checked against hand-computed images.
    use scx_num::vector3d::{Point3, Vec3};

    use super::super::{Affine, turn_map};
    use super::{Keep, SidePlane, Ways, alone, carried, kept_map, side_planes, ways};
    use crate::sweep::RailFit;

    const SIZE: f64 = 10.0;

    /// Kept planes and the station's guided points with their rails' points.
    type Case<'a> = (&'a [SidePlane], Vec<(Point3, Point3)>);

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn plane(origin: Point3, normal: Vec3) -> SidePlane {
        SidePlane { origin, normal }
    }

    fn unit(v: Vec3) -> Vec3 {
        v.normalized().unwrap().as_vec()
    }

    fn near(a: Point3, b: Point3) -> bool {
        a.distance(b) <= 1e-12
    }

    fn map(
        pairs: &[(Point3, Point3)],
        planes: &[SidePlane],
        middle: Point3,
        dir: Vec3,
        fit: RailFit,
    ) -> Affine {
        let turned = turn(pairs, middle, dir, fit);
        kept(pairs, planes, middle, dir, fit).unwrap_or(turned)
    }

    /// The kept move of one station, carried with the rail whose point is nearest a kept
    /// plane ([`carried`] on this station alone): these tests read a station's kept move or,
    /// where it has none, its turn, as a span of such stations would be decided.
    fn kept(
        pairs: &[(Point3, Point3)],
        planes: &[SidePlane],
        middle: Point3,
        dir: Vec3,
        fit: RailFit,
    ) -> Option<Affine> {
        let targets: Vec<Vec<Point3>> = pairs.iter().map(|&(_, r)| vec![r]).collect();
        let carry = carried(planes, &targets);
        ways(planes, &[dir])
            .into_iter()
            .find_map(|ways| kept_map(pairs, planes, middle, dir, fit, SIZE, Keep { ways, carry }))
    }

    fn turn(pairs: &[(Point3, Point3)], middle: Point3, dir: Vec3, fit: RailFit) -> Affine {
        turn_map(pairs, middle, dir, fit, SIZE, 0).unwrap()
    }

    /// One kept plane x = 0, the loft along y, two rails: the first guided point stays on its
    /// rail at the origin, the second's chord (2, 0, 3) goes to (3, 0, 6), so the station is
    /// sized 2 along z (in the plane) and 1.5 along x (its normal): (1, 0, 1) goes to
    /// (1.5, 0, 2), the guided points land and the plane maps into itself.
    #[test]
    fn two_rails_and_one_plane_size_along_and_across_it() {
        let x0 = [plane(p(0.0, 0.0, 0.0), Vec3::X)];
        let pairs = [
            (p(0.0, 0.0, 0.0), p(0.0, 0.0, 0.0)),
            (p(2.0, 0.0, 3.0), p(3.0, 0.0, 6.0)),
        ];
        for fit in [RailFit::Scale, RailFit::Stretch] {
            let m = map(&pairs, &x0, p(1.0, 0.0, 1.0), Vec3::Y, fit);
            let got = m.apply(p(1.0, 0.0, 1.0));
            assert!(near(got, p(1.5, 0.0, 2.0)), "{got:?}");
            for (g, r) in pairs {
                assert!(near(m.apply(g), r), "{g:?} went to {:?}", m.apply(g));
            }
            for x in [p(0.0, 4.0, -7.0), p(0.0, -3.0, 5.0)] {
                assert_eq!(m.apply(x).x, 0.0, "{x:?} left x = 0");
            }
        }
    }

    /// Two kept planes x = 0 and z = 0, the loft along y: the guided point (0, 0, 3) of the
    /// rail in x = 0 goes to (0, 0, 6), the one at (2, 0, 0) in z = 0 to (3, 0, 0), so z is
    /// sized 2 and x 1.5: (1, 0, 1) goes to (1.5, 0, 2), and both planes map into themselves.
    #[test]
    fn two_rails_and_two_planes_size_along_each() {
        let planes = [
            plane(p(0.0, 0.0, 0.0), Vec3::X),
            plane(p(0.0, 0.0, 0.0), Vec3::Z),
        ];
        let pairs = [
            (p(0.0, 0.0, 3.0), p(0.0, 0.0, 6.0)),
            (p(2.0, 0.0, 0.0), p(3.0, 0.0, 0.0)),
        ];
        let m = map(&pairs, &planes, p(1.0, 0.0, 1.0), Vec3::Y, RailFit::Scale);
        for (x, want) in [
            (p(1.0, 0.0, 1.0), p(1.5, 0.0, 2.0)),
            (p(0.0, 5.0, 7.0), p(0.0, 5.0, 14.0)),
            (p(4.0, 1.0, 0.0), p(6.0, 1.0, 0.0)),
        ] {
            assert!(near(m.apply(x), want), "{x:?} went to {:?}", m.apply(x));
        }
        for (g, r) in pairs {
            assert!(near(m.apply(g), r), "{g:?} went to {:?}", m.apply(g));
        }
    }

    /// One rail in the kept plane x = 0, the station's middle at (6, 0, 0): the guided point
    /// (0, 0, 8) is 10 from it across the loft and the rail's point (0, 1, 4.5) 7.5, so the
    /// turn's size is 0.75. Scaled 0.75 both ways about the guided point and carried onto the
    /// rail, (2, 0, 0) goes to (1.5, 1, -1.5) and (0, 3, 5) to (0, 4, 2.25), still on x = 0;
    /// stretched, the sizes are 0.84 along z and 0.91 along x, so (2, 0, 0) goes to
    /// (1.82, 1, -2.22). The turn instead tilts x = 0.
    #[test]
    fn one_rail_in_a_plane_sizes_the_station_as_the_turn_without_turning_it() {
        let x0 = [plane(p(0.0, 0.0, 0.0), Vec3::X)];
        let pairs = [(p(0.0, 0.0, 8.0), p(0.0, 1.0, 4.5))];
        let middle = p(6.0, 0.0, 0.0);
        let m = map(&pairs, &x0, middle, Vec3::Y, RailFit::Scale);
        let got = m.apply(p(2.0, 0.0, 0.0));
        assert!(near(got, p(1.5, 1.0, -1.5)), "{got:?}");
        let got = m.apply(p(0.0, 3.0, 5.0));
        assert!(near(got, p(0.0, 4.0, 2.25)), "{got:?}");
        assert!(near(m.apply(pairs[0].0), pairs[0].1));
        let m = map(&pairs, &x0, middle, Vec3::Y, RailFit::Stretch);
        let got = m.apply(p(2.0, 0.0, 0.0));
        assert!(near(got, p(1.82, 1.0, -2.22)), "{got:?}");
        assert!(near(m.apply(pairs[0].0), pairs[0].1));
        let t = turn(&pairs, middle, Vec3::Y, RailFit::Scale);
        let got = t.apply(p(0.0, 3.0, 5.0));
        assert!(got.x.abs() > 0.1, "{got:?}");
    }

    /// One rail in x = 0 a hair above and below the foot of the station's middle: the size
    /// stays the turn's, within 1e-5 of one, instead of 1.5 or a refusal.
    #[test]
    fn one_rail_near_the_middle_line_keeps_the_turns_size() {
        let x0 = [plane(p(0.0, 0.0, 0.0), Vec3::X)];
        let middle = p(0.42, 0.0, 0.0);
        for z in [0.0015, -0.002] {
            let pairs = [(p(0.0, 0.0, 0.001), p(0.0, 0.0, z))];
            let m = map(&pairs, &x0, middle, Vec3::Y, RailFit::Scale);
            let size = m
                .apply(p(1.0, 0.0, 0.0))
                .distance(m.apply(p(0.0, 0.0, 0.0)));
            assert!((size - 1.0).abs() <= 1e-5, "z {z}: size {size}");
            assert!(near(m.apply(pairs[0].0), pairs[0].1));
            assert_eq!(m.apply(p(0.0, 2.0, 3.0)).x, 0.0);
        }
    }

    /// Where the kept move cannot follow the rails the station turns as before, with no
    /// refusal and no miss: a rail crossing the kept plane, rails nearly level along the plane
    /// moving apart along it (just under and just over the least chord), a guided point off the
    /// plane its rail lies in.
    #[test]
    fn stations_the_kept_move_cannot_make_turn_as_before() {
        let x0 = [plane(p(0.0, 0.0, 0.0), Vec3::X)];
        let z0 = [plane(p(0.0, 0.0, 0.0), Vec3::Z)];
        let o = p(0.0, 0.0, 0.0);
        let level = |dx: f64| {
            vec![
                (p(1.0, 0.0, 0.0), p(1.0, 0.0, 0.0)),
                (p(1.0 + dx, 0.0, 5.0), p(3.0, 0.0, 5.0)),
            ]
        };
        let cases: [Case<'_>; 5] = [
            (&x0, vec![(o, o), (p(2.0, 0.0, 3.0), p(-1.0, 0.0, 3.0))]),
            (&z0, level(0.0)),
            (&z0, level(1.1e-6 * SIZE)),
            (&z0, level(0.9e-6 * SIZE)),
            (&x0, vec![(p(0.5, 0.0, 3.0), p(0.0, 0.0, 4.0))]),
        ];
        for (planes, pairs) in cases {
            let middle = p(2.0, 0.0, 1.0);
            let m = map(&pairs, planes, middle, Vec3::Y, RailFit::Scale);
            let t = turn(&pairs, middle, Vec3::Y, RailFit::Scale);
            for x in [p(1.0, 2.0, 3.0), p(-4.0, 0.5, 2.0)] {
                assert!(near(m.apply(x), t.apply(x)), "{pairs:?}: not the turn");
            }
            for (g, r) in &pairs {
                let miss = m.apply(*g).distance(*r);
                assert!(miss <= 1e-12, "{pairs:?}: {g:?} missed by {miss}");
            }
        }
    }

    /// Rails coming together along the loft's direction: no kept move (the chord has no part
    /// across the line the plane runs along), so the span turns and the turn refuses it as
    /// shrinking.
    #[test]
    fn rails_coming_together_have_no_kept_move_and_the_turn_refuses() {
        use crate::loft::{LoftError, LoftRefusal};
        let x0 = [plane(p(0.0, 0.0, 0.0), Vec3::X)];
        let pairs = [
            (p(0.0, 0.0, 1.0), p(0.0, 3.0, 1.0)),
            (p(0.0, 1.0, 1.0), p(0.0, 4.0, 1.0)),
        ];
        let middle = p(1.0, 0.0, 0.0);
        assert!(kept(&pairs, &x0, middle, Vec3::Y, RailFit::Scale).is_none());
        let got = turn_map(&pairs, middle, Vec3::Y, RailFit::Scale, SIZE, 3);
        assert!(
            matches!(
                got,
                Err(LoftError::Refused(LoftRefusal::Shrinks { span: 3 }))
            ),
            "rails coming together were not refused"
        );
    }

    fn square_column(x: f64) -> Vec<Vec<Point3>> {
        vec![
            vec![p(x, 0.0, 0.0), p(x, 0.0, 4.0)],
            vec![p(x, 10.0, 0.0), p(x, 10.0, 4.0)],
        ]
    }

    /// Which planes a loft keeps: a column in x = 0 with a rail in it; not with the rail
    /// 2e-9 of the size off it; nothing for a value not finite; a flat side split in two
    /// columns with 1e-10 of noise is one plane; two parallel sides each with a rail are both
    /// kept; three directions keep none; two planes 2e-7 rad apart through one line are two.
    #[test]
    fn the_planes_a_loft_keeps() {
        let rail_in = |x: f64| vec![p(x, 0.0, 4.0), p(x, 10.0, 4.0)];
        let kept = side_planes(&[square_column(0.0)], &[rail_in(0.0)], SIZE);
        assert_eq!(kept.len(), 1);
        assert!(kept[0].normal.cross(Vec3::X).length() <= 1e-15, "{kept:?}");
        assert!(side_planes(&[square_column(0.0)], &[rail_in(2e-9 * SIZE)], SIZE).is_empty());
        let nan = [vec![p(f64::NAN, 0.0, 0.0)]];
        assert!(side_planes(&[square_column(0.0)], &nan, SIZE).is_empty());
        let noisy = vec![
            vec![p(0.0, 0.0, 0.0), p(1e-10 * SIZE, 0.0, 2.0)],
            vec![p(0.0, 10.0, 0.0), p(0.0, 10.0, 2.0)],
        ];
        let upper = vec![
            vec![p(0.0, 0.0, 2.0), p(-1e-10 * SIZE, 0.0, 4.0)],
            vec![p(0.0, 10.0, 2.0), p(0.0, 10.0, 4.0)],
        ];
        assert_eq!(side_planes(&[noisy, upper], &[rail_in(0.0)], SIZE).len(), 1);
        let both = side_planes(
            &[square_column(0.0), square_column(3.0)],
            &[rail_in(0.0), rail_in(3.0)],
            SIZE,
        );
        assert_eq!(both.len(), 2, "{both:?}");
        let bottom = vec![
            vec![p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0)],
            vec![p(0.0, 10.0, 0.0), p(3.0, 10.0, 0.0)],
        ];
        let slope = vec![
            vec![p(3.0, 0.0, 0.0), p(0.0, 0.0, 4.0)],
            vec![p(3.0, 10.0, 0.0), p(0.0, 10.0, 4.0)],
        ];
        let corner = vec![p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)];
        let slope_rail = vec![p(3.0, 0.0, 0.0), p(0.0, 0.0, 4.0), p(0.0, 10.0, 4.0)];
        let three = side_planes(
            &[square_column(0.0), bottom, slope],
            &[corner, slope_rail],
            SIZE,
        );
        assert_eq!(three.len(), 3, "two rails, each in two of them: {three:?}");
        // (one rail, the line all three meet in)
        let (across, over) = ([p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0)], Vec3::Y * 10.0);
        let through = vec![across.to_vec(), across.map(|x| x + over).to_vec()];
        let leaning = [p(0.0, 0.0, 0.0), p(3.0, 0.0, 3.0)];
        let leaning = vec![leaning.to_vec(), leaning.map(|x| x + over).to_vec()];
        let line = vec![p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)];
        let one = side_planes(&[square_column(0.0), through, leaning], &[line], SIZE);
        assert!(one.is_empty(), "{one:?}");
        let nearly = vec![
            vec![p(0.0, 0.0, 0.0), p(0.0, 0.0, 4.0)],
            vec![p(2e-6, 10.0, 0.0), p(2e-6, 10.0, 4.0)],
        ];
        let nearly_rail = vec![p(0.0, 0.0, 4.0), p(2e-6, 10.0, 4.0)];
        let two = side_planes(
            &[square_column(0.0), nearly],
            &[rail_in(0.0), nearly_rail],
            SIZE,
        );
        assert_eq!(
            two.len(),
            2,
            "two planes 2e-7 rad apart part by 2e-6: {two:?}"
        );
    }

    /// The planes x = 0 and x = 2e-7 y meet on the loft's z axis but part by 2e-6 at
    /// y = -10: both are kept. Stretched, the rails size y by 1.5 and keep x, which would tilt
    /// the second plane 1e-6 off over the loft, so with both planes the sizes are rejected
    /// before a move is built and the station turns; scaled, x is sized 1.5 too and both
    /// planes are kept exactly.
    #[test]
    fn two_planes_through_one_line_a_hair_apart_are_both_kept_and_moved() {
        let col = |x: f64, y: f64| {
            vec![
                vec![p(0.0, 0.0, 0.0), p(x, y, 0.0)],
                vec![p(0.0, 0.0, 10.0), p(x, y, 10.0)],
            ]
        };
        let rails = [
            vec![p(0.0, 0.0, 0.0), p(0.0, 0.0, 10.0)],
            vec![p(0.0, 10.0, 0.0), p(0.0, 20.0, 10.0)],
        ];
        let planes = side_planes(&[col(0.0, 10.0), col(-2e-6, -10.0)], &rails, SIZE);
        assert_eq!(planes.len(), 2, "{planes:?}");
        let off = |m: &Affine, x: Point3| {
            let y = m.apply(x);
            (y.x - 2e-7 * y.y).abs()
        };
        let side = p(-2e-6, -10.0, 5.0);
        let pairs = [
            (p(0.0, 0.0, 5.0), p(0.0, 0.0, 5.0)),
            (p(0.0, 10.0, 5.0), p(0.0, 15.0, 5.0)),
        ];
        let middle = p(0.0, 0.0, 5.0);
        let first_only = kept(&pairs, &planes[..1], middle, Vec3::Z, RailFit::Stretch).unwrap();
        assert!(
            off(&first_only, side) > 9e-7,
            "{:?}",
            first_only.apply(side)
        );
        assert!(
            kept(&pairs, &planes, middle, Vec3::Z, RailFit::Stretch).is_none(),
            "sizes tilting the second side 1e-6 off its plane kept it"
        );
        let m = map(&pairs, &planes, middle, Vec3::Z, RailFit::Stretch);
        let t = turn(&pairs, middle, Vec3::Z, RailFit::Stretch);
        for x in [side, p(1.0, 2.0, 3.0)] {
            assert!(near(m.apply(x), t.apply(x)), "{x:?}: not the turn");
        }
        let m = map(&pairs, &planes, middle, Vec3::Z, RailFit::Scale);
        assert!(off(&m, side) <= 1e-12, "{:?}", m.apply(side));
        assert!(m.apply(p(0.0, 3.0, 7.0)).x.abs() <= 1e-12);
        for (g, r) in pairs {
            assert!(near(m.apply(g), r), "{g:?} went to {:?}", m.apply(g));
        }
    }

    /// Two planes 1e-7 rad apart that do not meet are one direction of planes: a station that
    /// would not keep the second turns as before, one that keeps both keeps them.
    #[test]
    fn nearly_parallel_planes_are_kept_only_where_the_move_keeps_both() {
        let planes = [
            plane(p(0.0, 0.0, 0.0), Vec3::X),
            plane(p(3.0, 0.0, 0.0), unit(Vec3::new(1.0, -1e-7, 0.0))),
        ];
        for (to, kept) in [(p(4.5, 0.0, 3.0), false), (p(3.0, 0.0, 6.0), true)] {
            let pairs = [(p(0.0, 0.0, 0.0), p(0.0, 0.0, 0.0)), (p(3.0, 0.0, 3.0), to)];
            let middle = p(1.0, 0.0, 1.0);
            let m = map(&pairs, &planes, middle, Vec3::Y, RailFit::Scale);
            let t = turn(&pairs, middle, Vec3::Y, RailFit::Scale);
            let x = p(0.0, 2.0, 5.0);
            assert_eq!(near(m.apply(x), t.apply(x)), !kept, "{to:?}");
            if kept {
                assert!(near(m.apply(x), p(0.0, 2.0, 10.0)), "{:?}", m.apply(x));
            }
        }
    }

    /// Two planes through the origin whose normals (1, 2, 3) and (1 + delta, 2, 3) cross at a
    /// sine of about 2.6e-6 up to 2.6e-2: whatever move a station gets, its guided points land
    /// within the loft's tolerance, and when the kept move is chosen each plane maps into
    /// itself. Resolved along two planes crossing at 2.6e-6 a guided point would land 2.5e-5
    /// off (rounding over the sine squared).
    #[test]
    fn planes_crossing_at_a_hair_still_land_the_guided_points() {
        let o = p(0.0, 0.0, 0.0);
        let n1 = unit(Vec3::new(1.0, 2.0, 3.0));
        for delta in [1e-5, 1e-4, 1e-3, 1e-2, 1e-1] {
            let n2 = unit(Vec3::new(1.0 + delta, 2.0, 3.0));
            let planes = [plane(o, n1), plane(o, n2)];
            let dir = unit(n1.cross(n2));
            for to in [p(1.5, 3.0, 0.0), p(1.5, 2.5, 0.0)] {
                let pairs = [(o, o), (p(1.0, 2.0, 0.0), to)];
                for fit in [RailFit::Scale, RailFit::Stretch] {
                    let m = map(&pairs, &planes, p(1.0, 1.0, 1.0), dir, fit);
                    for (g, r) in pairs {
                        let miss = m.apply(g).distance(r);
                        assert!(miss <= 1e-9 * SIZE, "delta {delta} {to:?} {fit:?}: {miss}");
                    }
                    let Some(kept) = kept(&pairs, &planes, o, dir, fit) else {
                        continue;
                    };
                    for pl in planes {
                        for x in [o + dir * 4.0, o + pl.normal.cross(dir) * 5.0] {
                            let off = pl.height(kept.apply(x)).abs();
                            assert!(off <= 1e-8 * SIZE, "delta {delta} {fit:?}: {off}");
                        }
                    }
                }
            }
        }
    }

    /// A half box with a flat top: its inner side on x = 0, its bottom on z = 0 and its top on
    /// z = 4, a rail along the top of the inner side and one along the bottom's outer corner.
    /// The three planes run in two directions, so all three are kept: the outer corner
    /// (3, 0, 0) going to (4.5, 0, 0) sizes x by 1.5 and z by 1.
    #[test]
    fn a_half_box_with_a_flat_top_keeps_all_three_planes() {
        let flat = |a: [f64; 2], b: [f64; 2]| {
            vec![
                vec![p(a[0], 0.0, a[1]), p(b[0], 0.0, b[1])],
                vec![p(a[0], 10.0, a[1]), p(b[0], 10.0, b[1])],
            ]
        };
        let columns = [
            flat([0.0, 0.0], [3.0, 0.0]),
            flat([3.0, 4.0], [0.0, 4.0]),
            square_column(0.0),
        ];
        let rails = [
            vec![p(0.0, 0.0, 4.0), p(0.0, 10.0, 4.0)],
            vec![p(3.0, 0.0, 0.0), p(3.0, 10.0, 0.0)],
        ];
        let planes = side_planes(&columns, &rails, SIZE);
        assert_eq!(planes.len(), 3, "{planes:?}");
        let pairs = [
            (p(0.0, 0.0, 4.0), p(0.0, 0.0, 4.0)),
            (p(3.0, 0.0, 0.0), p(4.5, 0.0, 0.0)),
        ];
        let m = map(&pairs, &planes, p(1.0, 0.0, 2.0), Vec3::Y, RailFit::Scale);
        for (x, want) in [
            (p(1.0, 0.0, 1.0), p(1.5, 0.0, 1.0)),
            (p(2.0, 5.0, 4.0), p(3.0, 5.0, 4.0)),
            (p(2.0, 1.0, 0.0), p(3.0, 1.0, 0.0)),
            (p(0.0, 3.0, 2.0), p(0.0, 3.0, 2.0)),
        ] {
            assert!(near(m.apply(x), want), "{x:?} went to {:?}", m.apply(x));
        }
    }

    /// Issue 1498: two planes that lean from each other by a hair and meet in a line across the loft
    /// (a thinning plate's sides, y = 0 and one 4 over it): the station widens between them, 2 to 3
    /// along x, about the guided point it is carried with. Sized across the line they meet in, x
    /// stayed as it was and the station leaned.
    #[test]
    fn planes_that_meet_across_the_loft_are_sized_along_one() {
        let slope = 0.01;
        let planes = [
            plane(p(0.0, 0.0, 0.0), Vec3::Z),
            plane(p(0.0, 0.0, 4.0), unit(Vec3::new(0.0, slope, 1.0))),
        ];
        let pairs = [
            (p(0.0, 0.0, 0.0), p(0.0, 0.0, 0.0)),
            (p(2.0, 0.0, 4.0), p(3.0, 0.0, 4.0)),
        ];
        assert_eq!(
            ways(&planes, &[Vec3::Y]).last(),
            Some(&Ways::Crossing(planes[0], planes[1])),
            "the line across the loft comes last"
        );
        for fit in [RailFit::Scale, RailFit::Stretch] {
            let m = kept(&pairs, &planes, p(1.0, 0.0, 2.0), Vec3::Y, fit).unwrap();
            for (x, want) in [
                (p(2.0, 0.0, 0.0), p(3.0, 0.0, 0.0)),
                (p(0.0, 0.0, 4.0), p(0.0, 0.0, 4.0)),
                (p(1.0, 5.0, 2.0), p(1.5, 5.0, 2.0)),
            ] {
                assert!(near(m.apply(x), want), "{x:?} went to {:?}", m.apply(x));
            }
        }
    }

    /// Two planes square to each other that meet along y, the loft leaning along y by a half: rails
    /// that ask for a size along y alone, 2 to 3, get it, and x and z stay as they are.
    /// Rails whose chord runs less than [`SPAN`] of its length along the line size nothing by it,
    /// whichever plane is listed first.
    #[test]
    fn a_station_is_sized_along_the_line_two_planes_meet_in() {
        let planes = [
            plane(p(0.0, 0.0, 0.0), Vec3::X),
            plane(p(0.0, 0.0, 0.0), Vec3::Z),
        ];
        let pairs = [
            (p(0.0, 0.0, 0.0), p(0.0, 0.0, 0.0)),
            (p(0.0, 2.0, 0.0), p(0.0, 3.0, 0.0)),
        ];
        let dir = unit(Vec3::new(1.0, 1.0, 1.0));
        for planes in [planes, [planes[1], planes[0]]] {
            for fit in [RailFit::Scale, RailFit::Stretch] {
                let m = kept(&pairs, &planes, p(1.0, 1.0, 1.0), dir, fit).unwrap();
                let got = m.apply(p(1.0, 4.0, 5.0));
                assert!(near(got, p(1.0, 6.0, 5.0)), "{fit:?}: {got:?}");
                let pairs = [
                    (p(0.0, 0.0, 4.0), p(0.0, 0.0, 4.0)),
                    (p(3.0, 0.002, 0.0), p(3.0, 0.5, 0.0)),
                ];
                let line = Ways::Line(planes[0], planes[0].normal.cross(planes[1].normal));
                let keep = Keep {
                    ways: line,
                    carry: 0,
                };
                let mid = p(1.0, 0.0, 1.0);
                assert!(kept_map(&pairs, &planes, mid, dir, fit, SIZE, keep).is_none());
            }
        }
    }

    /// Rails whose chord hardly runs along the line, asked for 1.9 tolerances along it and as much
    /// across: each is within twice the tolerance, and the two together are not.
    #[test]
    fn what_is_left_over_beside_a_line_is_counted_whole() {
        let (a, tol) = (Vec3::X * 3.0, 1e-9);
        let asked = |along: f64, across: f64| {
            alone(
                a,
                a + Vec3::Y * (along * tol) + Vec3::Z * (across * tol),
                Vec3::Y,
                tol,
            )
        };
        assert_eq!(asked(1.9, 0.0), Some(1.0));
        assert_eq!(asked(0.0, 1.9), Some(1.0));
        assert_eq!(asked(1.9, 1.9), None);
    }

    /// Issue 1498: the sizes a move carries are part of its rounding. Two planes `1.5e-3` apart, the
    /// guided chord a tenth long and sized a hundred times: along the two planes a point a size away
    /// lands about 1e-7 off, and along one it lands to the last digits. (Sized as much both ways, the
    /// station is only scaled, so where each point goes is known.)
    #[test]
    fn a_large_size_counts_in_the_rounding_of_two_crossing_planes() {
        let o = p(0.0, 0.0, 0.0);
        let n1 = unit(Vec3::new(1.0, 2.0, 3.0));
        let n2 = unit(Vec3::new(1.0 + 1.5e-3 * 14f64.sqrt(), 2.0, 3.0));
        let planes = [plane(o, n1), plane(o, n2)];
        let d = unit(n1.cross(n2));
        let g = o + n1.cross(d) * 0.1;
        let to = o + (g - o) * 100.0;
        let m = kept(&[(o, o), (g, to)], &planes, o, d, RailFit::Scale).unwrap();
        for way in [
            n1.cross(d),
            n2.cross(d),
            n1,
            unit(Vec3::new(3.0, -1.0, 0.5)),
        ] {
            let x = way * SIZE;
            let want = o + d * x.dot(d) + (x - d * x.dot(d)) * 100.0;
            let miss = m.apply(o + x).distance(want);
            assert!(miss <= 1e-9 * SIZE, "{way:?}: {miss}");
        }
    }

    /// Issue 1498: a rail's point a hair off its plane (`5e-10` of the size) at two planes that cross
    /// at half a degree. Scaled, both are kept; stretched along the first, the second would be kept
    /// only by a station sized across the first as well, which its chord does not ask: it has no kept
    /// move.
    #[test]
    fn a_chord_a_hair_off_its_plane_sizes_nothing_across_it() {
        let o = p(0.0, 0.0, 0.0);
        let (sin, cos) = scx_num::fmath::sin_cos(0.5f64.to_radians());
        let planes = [plane(o, Vec3::Z), plane(o, Vec3::new(-sin, 0.0, cos))];
        let hair = 5e-10 * SIZE;
        let pairs = [(o, o), (p(2.0, 0.0, 0.0), p(3.0, 0.0, hair))];
        let m = kept(&pairs, &planes, p(1.0, 0.0, 1.0), Vec3::Y, RailFit::Scale).unwrap();
        for (x, want) in [
            (p(2.0, 0.0, 0.0), p(3.0, 0.0, 0.0)),
            (p(1.0, 4.0, 2.0), p(1.5, 4.0, 3.0)),
        ] {
            assert!(near(m.apply(x), want), "{x:?} went to {:?}", m.apply(x));
        }
        let stretched = kept(&pairs, &planes, p(1.0, 0.0, 1.0), Vec3::Y, RailFit::Stretch);
        assert!(stretched.is_none());
    }
}
