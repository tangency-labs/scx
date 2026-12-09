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
//! A torus piece the boxes above leave unsigned is read a second time about the axis turned
//! to the piece (row `PF2562`). On a thin tube round a large core (major 500, minor 0.5) a
//! box about the world axes is as wide as the piece's arc, and the field `|r| w - R r` over
//! it holds zero long after the piece is narrower than the tube. So take a frame `e1` (the
//! piece's middle, square to the axis), `e2 = z x e1`, `z`, and enclose `q = M w` row by row
//! ([`Surface::range_along`]'s mean-value form; each row is linear in the point, so any
//! vectors do). Then `|r|^2 = |w|^2 - (2 - |z|^2) h^2` with `h = q_3` and `|w|^2 = q^T (M
//! M^T)^{-1} q`, the inverse held by `I - E` and the Neumann tail `|E|^2 / (1 - |E|)` (`E = M
//! M^T - I`, rounding small), and the field is `(|r| - R) w + R h z`: its distance from the
//! core is as wide as the piece's sagitta about the axis, not its arc. The given normal is
//! met there with the piece's tight jet's `S_u x S_v` (its Taylor form met with its Bernstein
//! form). Both are met with the first boxes, so a piece's sign is only ever added; a piece the
//! first boxes call singular stays so. A torus piece is also split by its sagitta: halved
//! across one side alone while its knot cell's bound on `|S_uu| du^2` (or `|S_vv| dv^2`),
//! quartered at each halving, is more than four times the other's, else quartered; each side
//! is still halved [`ANGLE_SPLITS`] times at most, so the last pieces are the same.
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
    // a torus piece's sagitta along u and v (its knot cell's bound on `|S_uu| du^2` and
    // `|S_vv| dv^2`, a quarter of it each time that side is halved), so a piece bent far more
    // along one side is halved across that side alone (module docs); `None` for another kind
    let lengths = |r: &Extent2d| -> Option<[f64; 2]> {
        if !matches!(forward, Forward::Torus { .. }) {
            return None;
        }
        let j = given.jet_over(*r)?;
        let (lo, hi) = (r.min(), r.max());
        let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
        let l = [j.suu.norm().hi * du * du, j.svv.norm().hi * dv * dv];
        l.iter().all(|x| x.is_finite()).then_some(l)
    };
    let mut stack: Vec<(Extent2d, [usize; 2], Option<[f64; 2]>)> = Vec::new();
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
                stack.push((r, [0, 0], lengths(&r)));
            }
        }
    }
    let mut side: Option<bool> = None;
    let mut singular = false;
    while let Some((r, splits, len)) = stack.pop() {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let last = splits.iter().all(|&k| k >= ANGLE_SPLITS);
        match piece_sign(given, &r, forward, &poles) {
            Piece::Sign(neg) => {
                if side.is_some_and(|s| s != neg) {
                    return Ok(None);
                }
                side = Some(neg);
            }
            // the kind's own singular set, not counted: owes `Owed::SingularPiece` (module docs)
            Piece::Singular if last => singular = true,
            Piece::Undecided if last => return Ok(None),
            Piece::Singular | Piece::Undecided => stack.extend(split(r, splits, len)),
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
    let p = boxed(b);
    let f = forward.over(p);
    let n = given.normal_direction_over(*r);
    if let Some(neg) = normal_sign(given, r, f, n, poles) {
        return Piece::Sign(neg);
    }
    // a torus piece whose box about the world axes is wider than the tube: its field read
    // about the axis turned to the piece (module docs), met with the first
    if let Forward::Torus { o, z, big } = forward {
        let turned = turned_torus(given, r, o, z, big, p).and_then(|t| meet(f, t));
        // `S_u x S_v` from the piece's tight jet (its Taylor form met with its Bernstein
        // form), met with the first; a procedural surface has none
        let tight = given.jet1_over(*r).map(|j| j.su.cross(j.sv));
        let n = match (n, tight) {
            (Some(a), Some(b)) => meet(a, b),
            (a, b) => a.or(b),
        };
        if let Some(neg) = turned.and_then(|t| normal_sign(given, r, t, n, poles)) {
            return Piece::Sign(neg);
        }
    }
    // the singular set is read from the box about the world axes, as before the turned box
    // (a piece it calls singular stays so; only signs are added)
    if near_zero(f) {
        Piece::Singular
    } else {
        Piece::Undecided
    }
}

/// A box holding a positive multiple of the torus field `|r| w - R r` (`R` is `big`, `w = p -
/// o`, `r = w - z (w . z)`) at every point `p` of `given` over `r`, its distance from the
/// axis read about the axis turned to the piece: module docs. `w` is the piece's box less
/// `o`. `None` where the piece's middle lies on the axis or a range has no enclosure.
fn turned_torus(
    given: &Surface,
    r: &Extent2d,
    o: Point3,
    z: Vec3,
    big: f64,
    p: Vec3<Ivl>,
) -> Option<Vec3<Ivl>> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let w = p - iv(o.to_vec());
    // the frame: `e1` towards the piece's middle square to the axis, `e2 = z x e1`, `z`
    let c = w.map(Ivl::mid);
    let e1 = (c - z * c.dot(z)).normalized()?.as_vec();
    let rows = [e1, z.cross(e1), z];
    // `q = M w`, each row's range over the piece (linear in the point: any vector will do)
    let form = given.along_form(*r)?;
    let mut q = [Ivl::from(0.0); 3];
    for (qi, e) in q.iter_mut().zip(rows) {
        *qi = form.range_along(e)? - iv(e).dot(iv(o.to_vec()));
        if !qi.is_finite() {
            return None;
        }
    }
    // `|w|^2 = q^T (M M^T)^-1 q`, `(M M^T)^-1 = (I + E)^-1` held by `I - E` and a tail of
    // at most `|E|^2 / (1 - |E|)` per entry (the Neumann series, `|E|` the row-sum norm)
    let one = |i: usize, j: usize| Ivl::from(if i == j { 1.0 } else { 0.0 });
    let mut i = 0;
    let e = rows.map(|a| {
        let mut j = 0;
        let row = rows.map(|b| {
            let d = iv(a).dot(iv(b)) - one(i, j);
            j += 1;
            d
        });
        i += 1;
        row
    });
    let norm = e
        .iter()
        .map(|row| {
            row.iter()
                .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()))
        })
        .fold(0.0, |a: f64, s| a.max(s.hi));
    if !(norm < 0.5) {
        return None;
    }
    let tail = (Ivl::from(norm) * Ivl::from(norm) / (Ivl::from(1.0) - Ivl::from(norm))).hi;
    let g = |x: Ivl, id: f64| Ivl::from(id) - x + Ivl::new(-tail, tail);
    let [[e00, e01, e02], [_, e11, e12], [_, _, e22]] = e;
    let (g00, g11, g22) = (g(e00, 1.0), g(e11, 1.0), g(e22, 1.0));
    let (g01, g02, g12) = (g(e01, 0.0), g(e02, 0.0), g(e12, 0.0));
    let sq = |x: Ivl| {
        let s = x * x;
        Ivl::new(s.lo.max(0.0), s.hi)
    };
    // `|r|^2 = |w|^2 - (2 - |z|^2) h^2`, `h = z . w = q[2]`, the `h^2` terms taken together
    let zz = iv(z).dot(iv(z));
    let two = Ivl::from(2.0);
    let [x, y, h] = q;
    let rr = g00 * sq(x)
        + g11 * sq(y)
        + (g22 - two + zz) * sq(h)
        + two * (g01 * x * y + g02 * x * h + g12 * y * h);
    let rho = Ivl::new(rr.lo.max(0.0), rr.hi).sqrt();
    if !rho.is_finite() {
        return None;
    }
    // `|r| w - R r = (|r| - R) w + R h z`
    let big = Ivl::from(big);
    Some(w * (rho - big) + iv(z) * (big * h))
}

/// The componentwise meet of two boxes each holding the same values; `None` where they miss
/// (a box not finite).
fn meet(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Option<Vec3<Ivl>> {
    let one = |a: Ivl, b: Ivl| {
        let m = Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi));
        (m.lo <= m.hi).then_some(m)
    };
    Some(Vec3::new(one(a.x, b.x)?, one(a.y, b.y)?, one(a.z, b.z)?))
}

/// The sign of the given normal over `r` against the field's box `f`, or `None`; `n` is
/// [`Surface::normal_direction_over`] over `r`.
fn normal_sign(
    given: &Surface,
    r: &Extent2d,
    f: Vec3<Ivl>,
    n: Option<Vec3<Ivl>>,
    poles: &Poles,
) -> Option<bool> {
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
    if let Some(s) = n.and_then(sign) {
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

/// `r` split, with the times each side has been halved and its lengths: quartered, or
/// halved across `u` (or `v`) alone where `r` is more than twice as long along it as along
/// the other, or where the other has been halved [`ANGLE_SPLITS`] times. Without lengths
/// it is quartered (both sides halved together, so both reach the last split at once).
fn split(
    r: Extent2d,
    splits: [usize; 2],
    len: Option<[f64; 2]>,
) -> Vec<(Extent2d, [usize; 2], Option<[f64; 2]>)> {
    let [su, sv] = splits;
    let open = [su < ANGLE_SPLITS, sv < ANGLE_SPLITS];
    let (along_u, along_v) = match len {
        Some([lu, lv]) => match open {
            [true, true] if lu > 4.0 * lv => (true, false),
            [true, true] if lv > 4.0 * lu => (false, true),
            [u, v] => (u, v),
        },
        None => (true, true),
    };
    let (lo, hi, m) = (r.min(), r.max(), r.mid());
    let xs: &[[f64; 2]] = if along_u {
        &[[lo.x, m.x], [m.x, hi.x]]
    } else {
        &[[lo.x, hi.x]]
    };
    let ys: &[[f64; 2]] = if along_v {
        &[[lo.y, m.y], [m.y, hi.y]]
    } else {
        &[[lo.y, hi.y]]
    };
    let splits = [su + usize::from(along_u), sv + usize::from(along_v)];
    let len = len.map(|[lu, lv]| {
        [
            if along_u { lu / 4.0 } else { lu },
            if along_v { lv / 4.0 } else { lv },
        ]
    });
    let mut out = Vec::with_capacity(4);
    for x in xs {
        for y in ys {
            if let Some(q) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                out.push((q, splits, len));
            }
        }
    }
    out
}
