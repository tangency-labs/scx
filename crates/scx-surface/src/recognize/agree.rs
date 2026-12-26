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
//! of the parameter plane, not a piece, and does not settle the side while a wider span exists
//! on its axis: in a net cut there its enclosures are not finite. It is read last, and owes nothing
//! where its sign is the others'.
//!
//! Beside a side drawn to a point (a pole, where `S_u x S_v` vanishes), the normal's direction is
//! read from the mean-value form instead: from the line `v = v0` along that side,
//! `S_u(u, v) = S_u(u, v0) + (v - v0) S_uv(u, t)` for a `t` between, so `S_u x S_v` is `(v - v0)` times a
//! vector of `(S_uv + S_u(., v0) / (v - v0)) x S_v`'s box ([`Surface::swept_jet_over`]); beside
//! `u = u0` the same with `S_v` and `S_u x`. Which lines are read so is asked at reach 0
//! ([`Surface::collapse`]: one point to its rounding), and the term left on the line is kept:
//!
//! - it is zero where the line is proved one point as numbers
//!   ([`NurbsSurface::one_point_exactly`](scx_nurbs_surface::NurbsSurface::one_point_exactly));
//! - else, off the line, it is enclosed, and is as small as the rounding over the distance;
//! - else, on the line, nothing bounds it: a net whose row is spread by its rounding may turn
//!   beside it, and where the row's weights are small beside the others that rounding is no small
//!   length (row `PF6775`: a net whose row runs 2e-4 mm backwards was proved to have one side). The
//!   piece is then read short of the line, by a strip whose image is enclosed in a box no longer
//!   across than the length the caller allows ([`Strips`]). Where no strip is that small, or it is
//!   lost to the parameter's rounding, the side is not proved. A piece not signed that lies wholly
//!   in such a strip (a thin knot span beside the line) is left out with it.
//!
//! A side proved short of such lines is claimed over one box ([`NormalSide::short`], row `PF6664`):
//! the extent cut at every end a strip was left out by, at the farthest any piece was read from. An
//! end no strip was left out by is not cut. The sign on the strips is missing, however short their
//! images are: `(u (v - e), v, 1)`, `e = 2^-52`, faces down below `v = e` and up above. The answer
//! owes it ([`Owed::RoundedPole`]). No nearness of the line's points to one point clears that: the
//! patch above lies in its plane exactly, and how far its points are apart beside their coordinates
//! changes with where the part stands, not with which way it faces.

pub(super) mod repaired;

use std::cell::OnceCell;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;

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
#[derive(Debug, Clone, PartialEq)]
pub struct NormalSide {
    /// Whether the given normals oppose the kind's normal (its forward field inside this
    /// module; the surface's own, in its sense, from [`super::normals_oppose`]).
    pub opposed: bool,
    /// [`Owed::SingularPiece`] and [`Owed::UnreadSpan`], each where its exception applied, and
    /// [`Owed::RoundedPole`] where [`NormalSide::short`] is a box.
    pub owed: Vec<Owed>,
    /// The box the side is proved over, where that is not the whole extent (but for what the other
    /// two debts name): the extent ends on a line that is one point to rounding only, not proved
    /// one as numbers, and the box stops short of it (module docs). Each strip left out has an
    /// image no longer across than the length allowed.
    pub short: Option<Extent2d>,
}

/// The [`NormalSide`] of the given surface's normals over `over` against `forward`, or `None`
/// where they are not proved to take one side ([`read`]). A strip along a line that is one point
/// to rounding only may be left out where its image is no longer across than `within`, mm (none for
/// `0`). One unit of `budget` per piece.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub(super) fn opposed(
    given: &Surface,
    over: &Extent2d,
    forward: Forward,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NormalSide>, SurfaceError> {
    let read = read(given, over, forward, within, budget, stop)?;
    Ok(read.and_then(|r| {
        r.side.map(|opposed| NormalSide {
            opposed,
            owed: r.owed,
            short: r.short,
        })
    }))
}

/// What the pieces of an extent settle ([`read`]).
struct Read {
    /// The one side its signed pieces take, `None` where the kind's own singular set is all there is.
    side: Option<bool>,
    /// [`NormalSide::owed`].
    owed: Vec<Owed>,
    /// [`NormalSide::short`].
    short: Option<Extent2d>,
}

/// The pieces of `over` read against `forward`: module docs. `None` where two take different sides,
/// one is not settled, or nothing is left of the extent off the strips.
fn read(
    given: &Surface,
    over: &Extent2d,
    forward: Forward,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, SurfaceError> {
    let (lo, hi) = (over.min(), over.max());
    if !(lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite()) {
        return Ok(None);
    }
    let poles = Poles::of(given, over);
    let strips = Strips::new(&poles, within);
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
    // each span with whether it is a piece, all of them where none is wide
    let keep = |cs: Vec<[f64; 2]>, lo: f64, hi: f64| -> Vec<([f64; 2], bool)> {
        let any = cs.iter().any(|c| wide(c, lo, hi));
        cs.into_iter()
            .map(|c| (c, !any || wide(&c, lo, hi)))
            .collect()
    };
    let (xs, ys) = (keep(us, lo.x, hi.x), keep(vs, lo.y, hi.y));
    let mut thin = Vec::new();
    for &(x, across) in &xs {
        for &(y, along) in &ys {
            if let Some(r) = Extent2d::from_bounds(x[0], y[0], x[1], y[1]) {
                if across && along {
                    stack.push((r, [0, 0], lengths(&r)));
                } else {
                    thin.push(r);
                }
            }
        }
    }
    let mut side: Option<bool> = None;
    let mut singular = false;
    // the box off every strip left out, and the signed pieces where one may be
    let (mut kept, mut signed) = (Kept::of(over), Vec::new());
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
                if strips.any(&poles) {
                    signed.push(r);
                }
            }
            // on a line that is one point to rounding only: read short of it (module docs)
            // perf: each piece on such a line is asked twice, and the line's strip enclosed once
            Piece::Singular | Piece::Undecided
                if let Some(cut) = strips.cut(given, over, &r, &poles) =>
            {
                kept.cut(&cut);
                stack.extend(cut.rest.map(|rest| (rest, splits, len)));
            }
            // the kind's own singular set, not counted: owes `Owed::SingularPiece` (module docs)
            Piece::Singular if last => singular = true,
            Piece::Undecided if last => return Ok(None),
            Piece::Singular | Piece::Undecided => stack.extend(split(r, splits, len)),
        }
    }
    let unread = side.is_some_and(|neg| {
        !thin
            .iter()
            .all(|r| matches!(piece_sign(given, r, forward, &poles), Piece::Sign(s) if s == neg))
    });
    let short = if kept.any {
        // one box off every strip, holding a piece that was signed; never the whole extent again
        let Some(b) = kept.extent() else {
            return Ok(None);
        };
        let holds = |r: &Extent2d| {
            r.intersect(b)
                .is_some_and(|m| m.x_length() > 0.0 && m.y_length() > 0.0)
        };
        if side.is_some() && !signed.iter().any(holds) {
            return Ok(None);
        }
        Some(b)
    } else {
        None
    };
    let owed = [
        (unread, Owed::UnreadSpan),
        (singular, Owed::SingularPiece),
        (short.is_some(), Owed::RoundedPole),
    ]
    .into_iter()
    .filter_map(|(applied, kind)| applied.then_some(kind))
    .collect();
    Ok(Some(Read { side, owed, short }))
}

/// How far across the image of `given` over `part` is, by the box that encloses it, mm.
pub(super) fn image_across(given: &Surface, part: Extent2d) -> Option<f64> {
    let b = boxed(given.box_over(part)?);
    let across = Vec3::new(b.x, b.y, b.z)
        .map(|x| Ivl::from(x.hi) - Ivl::from(x.lo))
        .norm()
        .hi;
    Some(across)
}

/// A line of the parameter plane drawn to a point, beside an end of the extent.
#[derive(Clone, Copy)]
struct PoleLine {
    /// The direction the line runs along.
    along: ParamAxis,
    /// The other parameter's value on it.
    at: f64,
    /// Whether the extent lies above it (its low end), or below.
    low: bool,
    /// Whether it is proved one point as numbers, not to rounding alone.
    exact: bool,
}

/// The lines beside the extent's ends that are one point to rounding.
///
/// One whose collapse is not decided (an offset's, over a net its bound does not settle) is left
/// out. That says nothing of the surface there: no strip is kept from it, and the sign test owes
/// its proof over the whole extent, that line included.
struct Poles(Vec<PoleLine>);

/// The part of an extent's side a claim is kept from a pole by ([`clear_of_poles`]): a last
/// piece's part of the extent's area.
const STRIP: f64 = 1.0 / (1_u64 << (2 * ANGLE_SPLITS)) as f64;

/// The same for a cone's own apex: four last pieces wide, so that a last piece is at most a quarter
/// as long as its distance from the apex and the cone's normal is narrow over it.
const APEX_STRIP: f64 = 4.0 / (1_u64 << ANGLE_SPLITS) as f64;

impl Poles {
    fn of(given: &Surface, over: &Extent2d) -> Self {
        let (lo, hi) = (over.min(), over.max());
        // a side is one point past the domain where it is in it (its row of control points is
        // one point), but is only asked for there
        let within = |t: f64, d: ParamDomain| match d {
            ParamDomain::Bounded(e) => t.clamp(e.min(), e.max()),
            _ => t,
        };
        let (d, m) = (given.domain(), over.mid());
        let m = Point2::new(within(m.x, d.u), within(m.y, d.v));
        // an extent that stops a strip short of the domain's end is beside that end's line
        let line = |end: f64, size: f64, own: ParamDomain, low: bool| match own {
            ParamDomain::Bounded(e) => {
                let to = if low { e.min() } else { e.max() };
                let short = if low { end - to } else { to - end };
                if short > 0.0 && short <= 2.0 * STRIP * size {
                    to
                } else {
                    end
                }
            }
            _ => end,
        };
        let (w, h) = (hi.x - lo.x, hi.y - lo.y);
        let ends = [
            (ParamAxis::U, line(lo.y, h, d.v, true), true),
            (ParamAxis::U, line(hi.y, h, d.v, false), false),
            (ParamAxis::V, line(lo.x, w, d.u, true), true),
            (ParamAxis::V, line(hi.x, w, d.u, false), false),
        ];
        Self(
            ends.into_iter()
                .filter(|&(along, at, _)| {
                    let uv = match along {
                        ParamAxis::U => Point2::new(m.x, at),
                        ParamAxis::V => Point2::new(at, m.y),
                    };
                    given.collapse(uv, 0.0).is_ok_and(|c| c.along(along))
                })
                .map(|(along, at, low)| PoleLine {
                    along,
                    at,
                    low,
                    exact: matches!(given, Surface::Nurbs(n) if n.one_point_exactly(along, at)),
                })
                .collect(),
        )
    }
}

/// `over` drawn in by a strip ([`STRIP`], [`APEX_STRIP`]) from each end where `given` is drawn to a point no claim of
/// the side can reach: one that is a point to rounding only, whose normals may turn within that
/// rounding, or, with `apex`, any (a cone's own apex, where the cone has no normal).
pub(super) fn clear_of_poles(given: &Surface, over: &Extent2d, apex: bool) -> Extent2d {
    let (mut lo, mut hi) = (over.min(), over.max());
    let strip = if apex { APEX_STRIP } else { STRIP };
    let (w, h) = ((hi.x - lo.x) * strip, (hi.y - lo.y) * strip);
    for l in Poles::of(given, over).0 {
        if l.exact && !apex {
            continue;
        }
        match (l.along, l.low) {
            (ParamAxis::U, true) => lo.y = lo.y.max(l.at + h),
            (ParamAxis::U, false) => hi.y = hi.y.min(l.at - h),
            (ParamAxis::V, true) => lo.x = lo.x.max(l.at + w),
            (ParamAxis::V, false) => hi.x = hi.x.min(l.at - w),
        }
    }
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap_or(*over)
}

/// How far from each line that is one point to rounding only a piece is read (module docs), worked
/// out where a piece on the line first asks.
struct Strips {
    /// The longest a strip's image may be across, mm.
    within: f64,
    /// For each line of [`Poles`], the strip's width in the parameter across it, `None` where no
    /// strip is small enough; not set until asked for.
    widths: Vec<OnceCell<Option<f64>>>,
}

impl Strips {
    fn new(poles: &Poles, within: f64) -> Self {
        Self {
            within,
            widths: vec![OnceCell::new(); poles.0.len()],
        }
    }

    /// Whether a line may have a strip at all: one of them is one point to rounding only.
    fn any(&self, poles: &Poles) -> bool {
        self.within > 0.0 && poles.0.iter().any(|l| !l.exact)
    }

    /// What is left out of the piece `r` of `over` beside a line that is one point to rounding only:
    /// a strip where `r` ends on it, or all of `r` where it lies in the line's strip. `None` where it
    /// does neither, or the line has no strip.
    fn cut(&self, given: &Surface, over: &Extent2d, r: &Extent2d, poles: &Poles) -> Option<Cut> {
        for (l, kept) in poles.0.iter().zip(&self.widths) {
            let far = l.far(r);
            let size = l.across(over);
            // no strip is wider than `STRIP`: a piece past that is not asked about
            let inside = l.reaches(STRIP * size, far);
            if l.exact || !(l.ends(r) || inside) {
                continue;
            }
            let width = (*kept.get_or_init(|| l.strip(given, over, self.within)))?;
            if l.reaches(width, far) {
                return Some(Cut {
                    along: l.along,
                    low: l.low,
                    at: l.off(width),
                    rest: None,
                });
            }
            if !l.ends(r) {
                continue;
            }
            // a narrower strip claims more: never more than a small part of the piece itself
            let at = l.off(width.min(STRIP * l.across(r)));
            let (lo, hi) = (r.min(), r.max());
            let (a, b) = match (l.along, l.low) {
                (ParamAxis::U, true) => (Point2::new(lo.x, at), hi),
                (ParamAxis::U, false) => (lo, Point2::new(hi.x, at)),
                (ParamAxis::V, true) => (Point2::new(at, lo.y), hi),
                (ParamAxis::V, false) => (lo, Point2::new(at, hi.y)),
            };
            let rest = Extent2d::from_bounds(a.x, a.y, b.x, b.y)?;
            // a strip lost to the parameter's own rounding leaves the piece on the line: no cut
            return (!l.ends(&rest)).then_some(Cut {
                along: l.along,
                low: l.low,
                at,
                rest: Some(rest),
            });
        }
        None
    }
}

/// What [`Strips::cut`] leaves out of a piece.
struct Cut {
    /// The direction the line runs along, and whether the extent lies above it.
    along: ParamAxis,
    low: bool,
    /// The strip's far edge, the other parameter's value: the image up to it is enclosed.
    at: f64,
    /// The piece past it, `None` where the whole piece is left out.
    rest: Option<Extent2d>,
}

/// The extent less the strips left out of it.
struct Kept {
    lo: Point2,
    hi: Point2,
    /// Whether a strip was left out.
    any: bool,
}

impl Kept {
    fn of(over: &Extent2d) -> Self {
        Self {
            lo: over.min(),
            hi: over.max(),
            any: false,
        }
    }

    /// Drawn in to `cut`'s edge, where it is not already.
    fn cut(&mut self, cut: &Cut) {
        self.any = true;
        match (cut.along, cut.low) {
            (ParamAxis::U, true) => self.lo.y = self.lo.y.max(cut.at),
            (ParamAxis::U, false) => self.hi.y = self.hi.y.min(cut.at),
            (ParamAxis::V, true) => self.lo.x = self.lo.x.max(cut.at),
            (ParamAxis::V, false) => self.hi.x = self.hi.x.min(cut.at),
        }
    }

    /// The box, `None` where nothing is left of it.
    fn extent(&self) -> Option<Extent2d> {
        (self.lo.x < self.hi.x && self.lo.y < self.hi.y)
            .then(|| Extent2d::from_bounds(self.lo.x, self.lo.y, self.hi.x, self.hi.y))?
    }
}

impl PoleLine {
    /// The size of `r` across the line.
    fn across(&self, r: &Extent2d) -> f64 {
        match self.along {
            ParamAxis::U => r.y_length(),
            ParamAxis::V => r.x_length(),
        }
    }

    /// The parameter `w` off the line, into the extent.
    fn off(&self, w: f64) -> f64 {
        if self.low { self.at + w } else { self.at - w }
    }

    /// The end of `r` farther from the line.
    fn far(&self, r: &Extent2d) -> f64 {
        let (lo, hi) = (r.min(), r.max());
        match (self.along, self.low) {
            (ParamAxis::U, true) => hi.y,
            (ParamAxis::U, false) => lo.y,
            (ParamAxis::V, true) => hi.x,
            (ParamAxis::V, false) => lo.x,
        }
    }

    /// Whether the parameter `t` is no farther off the line than `w`.
    fn reaches(&self, w: f64, t: f64) -> bool {
        if self.low {
            t <= self.off(w)
        } else {
            t >= self.off(w)
        }
    }

    /// Whether `r` ends on the line.
    #[allow(clippy::float_cmp)] // a piece's end on the line is the line's own number
    fn ends(&self, r: &Extent2d) -> bool {
        let (lo, hi) = (r.min(), r.max());
        self.at
            == match (self.along, self.low) {
                (ParamAxis::U, true) => lo.y,
                (ParamAxis::U, false) => hi.y,
                (ParamAxis::V, true) => lo.x,
                (ParamAxis::V, false) => hi.x,
            }
    }

    /// The width, across the line, of a strip of `over` along it whose image's box is no longer
    /// across than `within`: [`STRIP`] of `over`, or less by the share its box is too long. `None`
    /// where the line itself is longer, or the strip is lost to the parameter's rounding.
    fn strip(&self, given: &Surface, over: &Extent2d, within: f64) -> Option<f64> {
        /// The times the strip is narrowed at most.
        const TRIES: usize = 6;
        let (lo, hi) = (over.min(), over.max());
        let mut w = STRIP * self.across(over);
        for _ in 0..TRIES {
            let at = self.at;
            let part = match (self.along, self.low) {
                (ParamAxis::U, true) => Extent2d::from_bounds(lo.x, at, hi.x, at + w),
                (ParamAxis::U, false) => Extent2d::from_bounds(lo.x, at - w, hi.x, at),
                (ParamAxis::V, true) => Extent2d::from_bounds(at, lo.y, at + w, hi.y),
                (ParamAxis::V, false) => Extent2d::from_bounds(at - w, lo.y, at, hi.y),
            }?;
            let across = image_across(given, part)?;
            if across <= within {
                return Some(w);
            }
            w *= 0.5 * within / across;
            if !(w > 0.0) {
                return None;
            }
        }
        None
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
    let jet = |e| given.swept_jet_over(e).map(|j| [j.su, j.sv, j.suv]);
    if let Some(neg) = normal_sign(jet, r, f, n, poles) {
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
        if let Some(neg) = turned.and_then(|t| normal_sign(jet, r, t, n, poles)) {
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

/// The sign of the given normal over `r` against the field's box `f`, or `None`; `jet` encloses the
/// surface's `S_u`, `S_v` and `S_uv` ([`Surface::swept_jet_over`]) and `n` is
/// [`Surface::normal_direction_over`] over `r`. On a line that is one point to rounding only the
/// mean-value form settles nothing: `None`, and the piece is read short of it ([`Strips`]).
fn normal_sign(
    jet: impl Fn(Extent2d) -> Option<[Vec3<Ivl>; 3]>,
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
    // beside a pole's line: the mean-value form (module docs), for a piece nearer it than
    // its own size; a piece beside two is not read
    let (lo, hi) = (r.min(), r.max());
    let beside = |l: &&PoleLine| {
        let (a, b) = match l.along {
            ParamAxis::U => (lo.y, hi.y),
            ParamAxis::V => (lo.x, hi.x),
        };
        let gap = if l.low { a - l.at } else { l.at - b };
        (0.0..b - a).contains(&gap)
    };
    let mut near = poles.0.iter().filter(beside);
    let (Some(l), None) = (near.next(), near.next()) else {
        return None;
    };
    // the piece run on to the line, and the line's part beside it
    let at = l.at;
    let (whole, line, far) = match (l.along, l.low) {
        (ParamAxis::U, true) => ([lo.x, at, hi.x, hi.y], [lo.x, at, hi.x, at], [lo.y, hi.y]),
        (ParamAxis::U, false) => ([lo.x, lo.y, hi.x, at], [lo.x, at, hi.x, at], [hi.y, lo.y]),
        (ParamAxis::V, true) => ([at, lo.y, hi.x, hi.y], [at, lo.y, at, hi.y], [lo.x, hi.x]),
        (ParamAxis::V, false) => ([lo.x, lo.y, at, hi.y], [at, lo.y, at, hi.y], [hi.x, lo.x]),
    };
    let jet = |[a, b, c, d]: [f64; 4]| jet(Extent2d::from_bounds(a, b, c, d)?);
    let [near_end, far_end] = far.map(|t| {
        let t = Ivl::from(t) - Ivl::from(at);
        if l.low { t } else { t * Ivl::from(-1.0) }
    });
    // on a line not proved a point nothing bounds the partial left on it
    if !l.exact && !(near_end.lo > 0.0) {
        return None;
    }
    let [su, sv, suv] = jet(whole)?;
    // the partial along the line over the distance from it
    let by = if l.low { suv } else { suv * Ivl::from(-1.0) };
    let by = if l.exact {
        by
    } else {
        let [on_u, on_v, _] = jet(line)?;
        let left = match l.along {
            ParamAxis::U => on_u,
            ParamAxis::V => on_v,
        };
        let t = Ivl::new(near_end.lo, far_end.hi);
        by + left.map(|x| x / t)
    };
    let n = match l.along {
        ParamAxis::U => by.cross(sv),
        ParamAxis::V => su.cross(by),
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
