// Written for solidcorex. Apache-2.0.
//! The side a recognised surface's normals take against the given surface's, proved over
//! the whole extent (row `PF2065`): a replacement whose deviation is within the accuracy but
//! whose normal is turned a quarter turn somewhere (a band shorter than the accuracy read as
//! the plane across it) is refused, not oriented by the given normal at one point.
//!
//! The extent is cut at the net's knots and the pieces are halved, [`ANGLE_SPLITS`] times at
//! most. On each piece the given normal `S_u x S_v` is enclosed
//! ([`Surface::normal_direction_over`]) and so is the recognised kind's forward normal at
//! every point of the piece's certified box ([`Surface::box_over`]): a plane's `z`, a
//! sphere's `p - c`, a cylinder's radial part, a cone's `|r| (r / |r| - k z)` and a torus's
//! `|r| w - R r` (positive multiples of the kind's normal at the foot of `p`; `w = p - o`,
//! `r` its part square to the axis). The piece's sign is that of the product's interval
//! when it excludes zero. All the pieces in one sign keep or reverse the surface; a piece of
//! the other sign, or one still undecided when it can be split no more, refuses it. No
//! angle is bounded: only the sign is proved.
//!
//! Two exceptions, stated, each an unproved site that owes a tag. The first is
//! [`Owed::SingularPiece`]: a piece of the last split whose forward box comes no farther from
//! the zero vector than it is wide is not counted. Its points reach as near the kind's own
//! singular set (a cone's apex, the axis a nearly horn torus touches, a sphere's centre),
//! where the kind has no normal, as the piece is wide, and no box of them separates the
//! directions around it; the sign there is not proved.
//! Such a piece is `1 / 4^8` of its knot span at most and never arises for a plane, whose
//! normal is one vector. The second is [`Owed::UnreadSpan`]: a knot span no wider than the
//! rounding of its parameter range (a face's box rounded outward past a net's end) is a line
//! of the parameter plane, not a piece, and is not read while a wider span exists on its
//! axis: its enclosures are not finite.
//!
//! On a piece along a side of the extent that is one point exactly ([`Surface::collapse`] at
//! reach 0: a pole, where `S_u x S_v` vanishes), the normal's direction is read from the
//! mean-value form instead: with `S_u = 0` on the side `v = v0`, `S_u(u, v) = (v - v0)
//! S_uv(u, t)` for a `t` in the piece, so `S_u x S_v` is `(v - v0)` times a vector of
//! `S_uv x S_v`'s box ([`Surface::swept_jet_over`]); along `u = u0`, `(u - u0)` times one of
//! `S_u x S_uv`'s.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Collapse, ParamAxis};

use crate::certificate::Local;
use crate::error::SurfaceError;
use crate::normal_angle::{ANGLE_SPLITS, cuts};
use crate::surface::Surface;

/// The forward normal field of a recognised kind (its normal for [`scx_num::frame::Sense::
/// Forward`]), up to a positive factor at each point.
#[derive(Debug, Clone, Copy)]
pub(super) enum Forward {
    /// A plane: its frame's `z`.
    Plane { z: Vec3 },
    /// A sphere: away from its centre.
    Sphere { c: Point3 },
    /// A cylinder: away from its axis.
    Cylinder { o: Point3, z: Vec3 },
    /// A cone of slope `k` along `z`: `D - k z`, `D` the radial direction.
    Cone { o: Point3, z: Vec3, k: f64 },
    /// A torus of major radius `big`: away from its core circle.
    Torus { o: Point3, z: Vec3, big: f64 },
}

impl Forward {
    /// The forward field of `built`, read as `local` describes it; `None` for a pairing the
    /// recognition does not build.
    pub(super) fn of(built: &Surface, local: &Local) -> Option<Self> {
        let axis = |f: &scx_num::frame::Frame| (f.origin(), f.z().as_vec());
        Some(match (local, built) {
            (Local::Plane, Surface::Plane(k)) => Self::Plane {
                z: k.frame().z().as_vec(),
            },
            (Local::Sphere { .. }, Surface::Sphere(k)) => Self::Sphere {
                c: k.frame().origin(),
            },
            (Local::Cylinder { .. }, Surface::Cylinder(k)) => {
                let (o, z) = axis(k.frame());
                Self::Cylinder { o, z }
            }
            (Local::Cone { k: slope, .. }, Surface::Cone(k)) => {
                let (o, z) = axis(k.frame());
                Self::Cone { o, z, k: *slope }
            }
            (Local::Torus { big, .. }, Surface::Torus(k)) => {
                let (o, z) = axis(k.frame());
                Self::Torus { o, z, big: *big }
            }
            _ => return None,
        })
    }

    /// The natural normal field of the analytic surface `exact` as built, in any sense: its
    /// kind's forward field and whether `exact`'s sense turns it (`true`), so the surface's
    /// normal is a positive multiple of the field, or of its negative, at every point off the
    /// kind's singular set (a plane carries no sense; the others' normal is the forward one
    /// times the sense, a cone's forward field read about its axis as the sense turns it).
    /// `None` for a surface of any other kind.
    pub(super) fn natural(exact: &Surface) -> Option<(Self, bool)> {
        let axis = |f: &scx_num::frame::Frame| (f.origin(), f.z().as_vec());
        let turned = |s: Sense| s == Sense::Reversed;
        Some(match exact {
            Surface::Plane(k) => (
                Self::Plane {
                    z: k.frame().z().as_vec(),
                },
                false,
            ),
            Surface::Sphere(k) => (
                Self::Sphere {
                    c: k.frame().origin(),
                },
                turned(k.sense()),
            ),
            Surface::Cylinder(k) => {
                let (o, z) = axis(k.frame());
                (Self::Cylinder { o, z }, turned(k.sense()))
            }
            Surface::Cone(k) => {
                let (o, z) = axis(k.frame());
                let z = z * k.sense().sign();
                (Self::Cone { o, z, k: k.slope() }, turned(k.sense()))
            }
            Surface::Torus(k) => {
                let (o, z) = axis(k.frame());
                (
                    Self::Torus {
                        o,
                        z,
                        big: k.major().mm(),
                    },
                    turned(k.sense()),
                )
            }
            _ => return None,
        })
    }

    /// A box holding a positive multiple of the field at every point of `p`.
    fn over(self, p: Vec3<Ivl>) -> Vec3<Ivl> {
        let iv = |v: Vec3| v.map(Ivl::from);
        let pt = |q: Point3| iv(q.to_vec());
        // `w = p - o` and its part square to `z`
        let radial = |o: Point3, z: Vec3| {
            let (w, zi) = (p - pt(o), iv(z));
            (w, w - zi * w.dot(zi), zi)
        };
        match self {
            Self::Plane { z } => iv(z),
            Self::Sphere { c } => p - pt(c),
            Self::Cylinder { o, z } => radial(o, z).1,
            Self::Cone { o, z, k } => {
                let (_, r, zi) = radial(o, z);
                r - zi * (r.norm() * Ivl::from(k))
            }
            Self::Torus { o, z, big } => {
                let (w, r, _) = radial(o, z);
                w * r.norm() - r * Ivl::from(big)
            }
        }
    }
}

/// The side the given surface's normals take against an analytic kind's, and what the
/// proof left unread.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NormalSide {
    /// Whether the given normals oppose the kind's normal (its forward field inside this
    /// module; the surface's own, in its sense, from [`super::normals_oppose`]).
    pub opposed: bool,
    /// [`Owed::SingularPiece`] and [`Owed::UnreadSpan`], each where its exception applied.
    pub owed: Vec<Owed>,
}

/// The [`NormalSide`] of the given surface's normals over `over` against `forward`, or `None`
/// where they are not proved to take one side: module docs. One unit of `budget` per piece.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub(super) fn opposed(
    given: &Surface,
    over: &Extent2d,
    forward: Forward,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NormalSide>, SurfaceError> {
    let (lo, hi) = (over.min(), over.max());
    if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
        return Ok(None);
    }
    let poles = Poles::of(given, over);
    let net = match given {
        Surface::Nurbs(n) => Some(&**n),
        Surface::Procedural(p) => p.exact_net(),
        _ => None,
    };
    // a knot span no wider than the rounding of its parameter range is a line of the
    // parameter plane, not a piece (a face's box rounded outward past a net's end: the
    // restricted net's sliver span there has no finite enclosure); it owes
    // `Owed::UnreadSpan` (module docs)
    let wide = |c: &[f64; 2], lo: f64, hi: f64| c[1] - c[0] > f64::EPSILON * lo.abs().max(hi.abs());
    let mut stack: Vec<(Extent2d, usize)> = Vec::new();
    let us = cuts(lo.x, hi.x, net.map(|n| n.knots(ParamAxis::U)));
    let vs = cuts(lo.y, hi.y, net.map(|n| n.knots(ParamAxis::V)));
    let mut unread = false;
    let mut keep = |cs: Vec<[f64; 2]>, lo: f64, hi: f64| {
        let wides: Vec<[f64; 2]> = cs.iter().copied().filter(|c| wide(c, lo, hi)).collect();
        if wides.is_empty() {
            return cs;
        }
        unread |= wides.len() < cs.len();
        wides
    };
    let (xs, ys) = (keep(us, lo.x, hi.x), keep(vs, lo.y, hi.y));
    for x in xs {
        for y in &ys {
            if let Some(r) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                stack.push((r, 0));
            }
        }
    }
    let mut side: Option<bool> = None;
    let mut singular = false;
    while let Some((r, depth)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        match piece_sign(given, &r, forward, &poles) {
            Piece::Sign(neg) => {
                if side.is_some_and(|s| s != neg) {
                    return Ok(None);
                }
                side = Some(neg);
            }
            // the kind's own singular set, not counted: owes `Owed::SingularPiece` (module docs)
            Piece::Singular if depth >= ANGLE_SPLITS => singular = true,
            Piece::Undecided if depth >= ANGLE_SPLITS => return Ok(None),
            Piece::Singular | Piece::Undecided => {
                stack.extend(quarters(r).into_iter().map(|q| (q, depth + 1)));
            }
        }
    }
    let owed = [(unread, Owed::UnreadSpan), (singular, Owed::SingularPiece)]
        .into_iter()
        .filter_map(|(applied, kind)| applied.then_some(kind))
        .collect();
    Ok(side.map(|opposed| NormalSide { opposed, owed }))
}

/// The sides of the extent that are one point exactly: `v` low and high (the iso-line along
/// `u` collapsed), `u` low and high.
struct Poles {
    over: Extent2d,
    v: [bool; 2],
    u: [bool; 2],
}

impl Poles {
    fn of(given: &Surface, over: &Extent2d) -> Self {
        let (lo, hi, m) = (over.min(), over.max(), over.mid());
        let at = |uv: Point2| given.collapse(uv, 0.0).ok();
        let along_u = |c: Option<Collapse>| matches!(c, Some(Collapse::U | Collapse::Both));
        let along_v = |c: Option<Collapse>| matches!(c, Some(Collapse::V | Collapse::Both));
        Self {
            over: *over,
            v: [
                along_u(at(Point2::new(m.x, lo.y))),
                along_u(at(Point2::new(m.x, hi.y))),
            ],
            u: [
                along_v(at(Point2::new(lo.x, m.y))),
                along_v(at(Point2::new(hi.x, m.y))),
            ],
        }
    }
}

/// What a piece's enclosures settle.
enum Piece {
    /// The given normal's sign against the field throughout (`true`: negative).
    Sign(bool),
    /// Not settled, the field's box holding the zero vector.
    Singular,
    /// Not settled otherwise.
    Undecided,
}

/// The sign of the given normal against the field over the piece `r`.
fn piece_sign(given: &Surface, r: &Extent2d, forward: Forward, poles: &Poles) -> Piece {
    let Some(b) = given.box_over(*r) else {
        return Piece::Undecided;
    };
    let f = forward.over(boxed(b));
    match normal_sign(given, r, f, poles) {
        Some(neg) => Piece::Sign(neg),
        None if near_zero(f) => Piece::Singular,
        None => Piece::Undecided,
    }
}

/// The sign of the given normal over `r` against the field's box `f`, or `None`.
fn normal_sign(given: &Surface, r: &Extent2d, f: Vec3<Ivl>, poles: &Poles) -> Option<bool> {
    let sign = |n: Vec3<Ivl>| {
        let d = n.dot(f);
        if d.lo > 0.0 {
            Some(false)
        } else if d.hi < 0.0 {
            Some(true)
        } else {
            None
        }
    };
    if let Some(s) = given.normal_direction_over(*r).and_then(sign) {
        return Some(s);
    }
    // along a pole side: the mean-value form (module docs); a piece on two is not read
    let (lo, hi) = (r.min(), r.max());
    let (olo, ohi) = (poles.over.min(), poles.over.max());
    let on = [
        poles.v[0] && lo.y == olo.y,
        poles.v[1] && hi.y == ohi.y,
        poles.u[0] && lo.x == olo.x,
        poles.u[1] && hi.x == ohi.x,
    ];
    let which = match on {
        [true, false, false, false] => 0,
        [false, true, false, false] => 1,
        [false, false, true, false] => 2,
        [false, false, false, true] => 3,
        _ => return None,
    };
    let j = given.swept_jet_over(*r)?;
    let n = match which {
        0 => j.suv.cross(j.sv),
        1 => j.sv.cross(j.suv),
        2 => j.su.cross(j.suv),
        _ => j.suv.cross(j.su),
    };
    sign(n)
}

/// Whether the box `f` comes no farther from the zero vector than it is wide: the
/// directions it holds are not narrowed (module docs).
fn near_zero(f: Vec3<Ivl>) -> bool {
    let width = Vec3::new(f.x.hi - f.x.lo, f.y.hi - f.y.lo, f.z.hi - f.z.lo).length();
    !(f.norm().lo > width)
}

/// A certified box as intervals.
fn boxed(b: Extent3d) -> Vec3<Ivl> {
    let (lo, hi) = (b.min(), b.max());
    Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    )
}

/// `r` quartered.
fn quarters(r: Extent2d) -> Vec<Extent2d> {
    let (lo, hi, m) = (r.min(), r.max(), r.mid());
    let mut out = Vec::with_capacity(4);
    for x in [[lo.x, m.x], [m.x, hi.x]] {
        for y in [[lo.y, m.y], [m.y, hi.y]] {
            if let Some(q) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                out.push(q);
            }
        }
    }
    out
}
