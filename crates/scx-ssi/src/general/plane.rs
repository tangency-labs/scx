// Written for solidcorex. Apache-2.0.
//! The pin's boundary plane test, proved (row PF693): two NURBS patches on opposite sides of
//! the plane of a rim each has in it meet only along those rims.
//!
//! The pin's `do_boundary_plane_test` (`intersect/surface_intersector/p2.rs`) asks, for every
//! pair of planar sides of two B-spline patches whose planes face each other, whether five
//! samples of each side lie on the far side of the other's plane. If they lie within the
//! planes' tolerance it intersects the two side curves (`global_curve_intersect`) and answers
//! with what they share: a point is a touch, a stretch a curve along the side. Two bands of a
//! loft joined at a section are such a pair (`sweeps/1140`, `booleans/1140`): the survey
//! cannot settle them, as the two surfaces agree to first order all along the rim.
//!
//! Here the same answer is proved, up to the rims' meetings, which are kept sampled where
//! the curve search does not prove them, as the pin keeps them (below).
//!
//! # The proof
//!
//! A candidate plane `Π` (unit normal `n`, through `p0`) is that of a side of either patch
//! whose control row lies in a plane, the row's points within `e` of it ([`Side`]). Write
//! `h(x) = n . (x - p0)`. The other patch qualifies when one of its sides has its row within
//! `e'` of `Π` too. Of each patch only the control points whose B-splines reach its clip are
//! read: the clip's points are convex combinations of those.
//!
//! - Every such point of the first patch off its rim row has `h >= m > 0`, and every one of
//!   the second off its rim row `h <= -m' < 0` (or the other way about). So the first patch
//!   lies in `h >= -e`, the second in `h <= e'`, and a point within the coincidence `c` of both
//!   has `h` in `[-e - c, e' + c]`: the slab.
//! - At a point of the first patch over `(u, v)`, with `v` across its rim, `h = Σ R_ij h_ij >=
//!   -e + m W`, where `W` is the sum of the rational B-splines off the rim row. With the
//!   weights' least ratio `r`, `W >= r (1 - N(v))`, `N` the rim row's B-spline across, which
//!   on the clamped end span of length `s` is `(1 - x)^p` at `x` of the span from the rim, and
//!   `0` past it. `1 - (1 - x)^p >= x`, so inside the slab `x <= w / r` with `w = (e + e' + 2c)
//!   / m`: the point is within `ρ = s w / r` of the rim in the parameter, within
//!   `δ = ρ max |S_v|` in space. The second patch alike.
//! - Each `δ` at most a quarter of the coincidence (as [`shared_rims`](super::shared) asks),
//!   every place where the patches come within `c` of each other lies within `c + δ` of each
//!   rim curve, so where the two rim curves meet within `c` ([`Curve::meetings`], proved): a
//!   point is a touch, a stretch along both rims a curve.
//!
//! Where any step before the rims' meetings does not close, the pair goes on to the survey,
//! as before.
//!
//! # Two straight rims
//!
//! A straight rim row has no plane of its own: every plane through its line has it in it. The
//! narrow flat side of a loft beside its mirror image is such a pair, and the survey sweeps the
//! shared line box by box to the resolution before it can say so. Where a rim of each patch lies on
//! one line, the plane asked is the one through that line midway between the two patches as seen
//! along it: with the second patch's points taken through the line, all points off the rims then
//! lie on one side, within less than a quarter turn of the normal, if any plane through the line
//! parts the patches. The plane is only offered: the proof above reads both nets against it.
//!
//! One line means one to the rounding of the coordinates, never to the coincidence. Rims that only
//! run beside each other within the coincidence (two flat sheets that go on over a step, or that
//! cross just past the rim) may share nothing, or less than the rims' stretch, and stay the
//! survey's.
//!
//! # The rims' meetings, sampled where the search does not prove them
//!
//! The pin takes whatever `global_curve_intersect` answers. So here, parity first: where
//! [`Curve::meetings`] does not prove its meetings to be all of them (and its stretches do
//! not cover both rims whole), the meetings it found are the answer all the same, and the
//! result owes [`Owed::BoundaryPlaneMeetings`]; where a stretch is not proved along, it owes
//! the overlap's [`Owed::MeetingOverlapSampled`] as the search gives it. [`Traced`] carries
//! one kind: where both apply, the unproved meetings' kind is recorded and the overlap's is
//! shadowed, so whoever certifies `BoundaryPlaneMeetings` re-checks the overlaps too. No
//! fit and no second try: one search, its answer kept as the pin keeps it.
//!
//! # The net cut to the clip
//!
//! The pin asks the test of the patch the face's clip cuts from the surface (its
//! `extract_patch`). So here: where the clip stops inside the domain along a clamped direction,
//! the net is first cut there ([`NurbsSurface::split`], as [`NurbsSurface::restrict`]), and
//! the clip's sides are the cut net's rims (row PF693, the `booleans/1140` pairs whose clips
//! stop at the halving cut). The cut keeps the parameters, so the rim curves, the uvs and the
//! partials across the strip are read from the surface itself; only the cut net's points and
//! weights, which the plane, the stand and the end span are read from, carry the cut's
//! rounding, and [`Cut`] bounds it: every distance from the plane is widened by it and every
//! weight ratio narrowed by it, so the proof is that of the exact cut net.

use std::sync::{Arc, OnceLock};

use scx_curve::{Curve, Curve2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve, bezier, mapped_parameter};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::net::up;
use super::pieces::{Keep, extent_bits};
use super::shared::{line_on, slope};
use super::traced::{Branch, Certificate, CurveBound, End, Ends, OnSurface, Rim, Touch, Traced};
use crate::error::SsiError;

/// The control points that one unit of the budget pays for where [`boundary_plane`] asks a plane
/// through a line.
const POINTS: usize = 16;

/// The roundings of a coordinate within which two straight rims are one line
/// ([module docs](self#two-straight-rims)).
const ROUNDINGS: usize = 64;

/// The units for reading `a` control points of one patch and `b` of another.
fn points_read(a: usize, b: usize) -> u64 {
    u64::try_from(a.saturating_add(b).div_ceil(POINTS)).unwrap_or(u64::MAX)
}

/// A side of a patch's domain: where parameter `axis` is at its least (`high` false) or its
/// greatest.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Side {
    axis: ParamAxis,
    high: bool,
}

const SIDES: [Side; 4] = [
    Side {
        axis: ParamAxis::U,
        high: false,
    },
    Side {
        axis: ParamAxis::V,
        high: false,
    },
    Side {
        axis: ParamAxis::U,
        high: true,
    },
    Side {
        axis: ParamAxis::V,
        high: true,
    },
];

const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// `x`'s range along `axis`.
fn range(x: &Extent2d, axis: ParamAxis) -> (f64, f64) {
    match axis {
        ParamAxis::U => (x.x_min(), x.x_max()),
        ParamAxis::V => (x.y_min(), x.y_max()),
    }
}

/// A surface's net cut to a clip ([module docs](self#the-net-cut-to-the-clip)), with bounds
/// on how far the computed net is from the exact one.
#[derive(Debug)]
pub(super) struct Cut {
    /// The net over the clip along every clamped direction it stops inside; the domain
    /// elsewhere.
    net: NurbsSurface<3>,
    /// A bound on each control point's distance from the exact cut's (per coordinate,
    /// so also on any unit direction's dot product); 0 where nothing is cut.
    point: f64,
    /// A bound on each weight's distance from the exact cut's.
    weight: f64,
    /// The plane of each side's rim row over the clip and how the patch stands on it
    /// ([`Patch::own`]), by the side's place in [`SIDES`], read at the first pair that asks
    /// and kept with the cut for the rest (row PF4238).
    own: [OnceLock<Option<(Plane, Stand)>>; 4],
}

/// `n` cut to `clip` along each direction whose knots are clamped and which the clip stops
/// inside, with the rounding bounds of [`Cut`]; `None` where a split is refused or the
/// bounds give no positive weight.
///
/// Each split inserts its knot up to the degree (Boehm's insertion, the complement factors):
/// every new homogeneous coordinate is `a A + b B` with `a = alpha` (one division of two
/// differences, relative error at most `gamma(3)`), `b = 1 - fl(alpha)` (absolute error at
/// most `gamma(4)`) and `|a| + |b| <= 1 + gamma(4)`, so each level of insertion adds at most
/// `gamma(12) M` (`M` the net's greatest homogeneous coordinate or weight, which convex
/// combinations do not grow) and carries the error before it times `1 + gamma(4)`: after `L`
/// levels at most `gamma(16 L + 4) M`. A rational net's points are its homogeneous points over
/// its weights, which moves each by at most `(e_h (1 + |P|)) / (w - e_h)` and the division's
/// own `gamma(2) |P|`.
fn cut(n: &NurbsSurface<3>, clip: &Extent2d) -> Option<Cut> {
    let axes = [ParamAxis::U, ParamAxis::V];
    // The spans the clip meets first, so each split edits their lines alone, bit for bit as on the
    // whole net (`NurbsSurface::spans`).
    let met = axes.map(|axis| {
        let (a, b) = range(&n.domain(), axis);
        let (lo, hi) = range(clip, axis);
        let inside = |x| a < x && x < b;
        let cut = n.knot_vector(axis).is_clamped() && (inside(lo) || inside(hi));
        cut.then_some((lo, hi))
    });
    let mut net = match n.spans_both(met).ok()? {
        Some(piece) => piece,
        None => n.clone(),
    };
    let mut levels = 0_usize;
    for axis in axes {
        let kv = n.knot_vector(axis);
        if !kv.is_clamped() {
            continue;
        }
        let (a, b) = range(&n.domain(), axis);
        let (lo, hi) = range(clip, axis);
        if a < lo && lo < b {
            net = net.split_rounded(axis, lo).ok()?.1;
            levels += kv.degree();
        }
        if a < hi && hi < b {
            net = net.split_rounded(axis, hi).ok()?.0;
            levels += kv.degree();
        }
    }
    if levels == 0 {
        return Some(Cut {
            net,
            point: 0.0,
            weight: 0.0,
            own: Default::default(),
        });
    }
    let biggest = |xs: &mut dyn Iterator<Item = f64>| xs.fold(0.0_f64, |m, x| m.max(x.abs()));
    let m_h = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => biggest(&mut wp.points().iter().flatten().copied())
            .max(biggest(&mut w.points().iter().copied())),
        _ => biggest(&mut n.points().points().iter().flatten().copied()),
    };
    let e_h = up(gamma(16 * levels + 4) * m_h);
    let p_max = biggest(&mut net.points().points().iter().flatten().copied());
    let (point, weight) = match net.weights() {
        None => (e_h, 0.0),
        Some(w) => {
            let w_min = w.points().iter().copied().fold(f64::INFINITY, f64::min);
            (moved(e_h, p_max, w_min)?, e_h)
        }
    };
    (point.is_finite() && weight.is_finite()).then_some(Cut {
        net,
        point,
        weight,
        own: Default::default(),
    })
}

/// How far a rational net's or curve's points move when each homogeneous coordinate and weight
/// is within `e_h` of the exact one's: `e_h (1 + |P|) / (w - e_h)`, with the division's own
/// `gamma(2) |P|` (`p_max` the greatest point coordinate, `w_min` the least weight); `None`
/// where `e_h` leaves no positive weight.
fn moved(e_h: f64, p_max: f64, w_min: f64) -> Option<f64> {
    let room = (Ivl::from(w_min) - Ivl::from(e_h)).lo;
    if room.is_nan() || room <= 0.0 {
        return None;
    }
    Some(
        (Ivl::from(e_h) * (Ivl::from(1.0) + Ivl::from(p_max)) / Ivl::from(room)
            + Ivl::from(gamma(2)) * Ivl::from(p_max))
        .hi,
    )
}

/// One patch over its clip, with a side whose rim the clip reaches.
struct Patch<'s> {
    /// The surface: its rim curves, uvs and partials.
    n: &'s NurbsSurface<3>,
    /// Its net cut to the clip: its points, weights and knots across.
    cut: &'s Cut,
    clip: Extent2d,
    side: Side,
    /// The fixed parameter of the side.
    at: f64,
    /// The indices along the side whose B-splines reach the clip.
    along: Vec<usize>,
    /// The indices across the side whose B-splines reach the clip; the rim row's is one of
    /// them.
    across: Vec<usize>,
    /// The rim row's index across.
    rim: usize,
}

/// The indices of `kv`'s B-splines whose supports reach `[lo, hi]`.
fn reach(kv: &KnotVector, lo: f64, hi: f64) -> Vec<usize> {
    let (deg, k) = (kv.degree(), kv.knots());
    (0..kv.point_count())
        .filter(|&i| {
            let (Some(&s0), Some(&s1)) = (k.get(i), k.get(i + deg + 1)) else {
                return false;
            };
            s0 <= hi && s1 >= lo
        })
        .collect()
}

impl<'s> Patch<'s> {
    /// `n` over `clip` at `side`, when the clip reaches that side of the cut net's domain and
    /// the knots across it are clamped.
    fn of(n: &'s NurbsSurface<3>, cut: &'s Cut, clip: &Extent2d, side: Side) -> Option<Self> {
        let net = &cut.net;
        let d = net.domain();
        let (lo, hi) = range(&d, side.axis);
        let (clo, chi) = range(clip, side.axis);
        let at = if side.high { hi } else { lo };
        if (side.high && chi != hi) || (!side.high && clo != lo) {
            return None;
        }
        let kx = net.knot_vector(side.axis);
        if !kx.is_clamped() || kx.degree() == 0 {
            return None;
        }
        let ka = net.knot_vector(other(side.axis));
        let (alo, ahi) = range(clip, other(side.axis));
        let along = reach(ka, alo, ahi);
        let across = reach(kx, clo, chi);
        let rim = if side.high { kx.point_count() - 1 } else { 0 };
        if along.len() < 2 || across.len() < 2 || !across.contains(&rim) {
            return None;
        }
        Some(Self {
            n,
            cut,
            clip: *clip,
            side,
            at,
            along,
            across,
            rim,
        })
    }

    /// The control point at index `a` along the side and `c` across.
    fn point(&self, a: usize, c: usize) -> Option<[f64; 3]> {
        let net = &self.cut.net;
        let nv = net.knot_vector(ParamAxis::V).point_count();
        let (i, j) = match self.side.axis {
            ParamAxis::U => (c, a),
            ParamAxis::V => (a, c),
        };
        net.points().points().get(i * nv + j).copied()
    }

    /// The weight at index `a` along and `c` across.
    fn weight(&self, a: usize, c: usize) -> Option<f64> {
        let net = &self.cut.net;
        let nv = net.knot_vector(ParamAxis::V).point_count();
        let (i, j) = match self.side.axis {
            ParamAxis::U => (c, a),
            ParamAxis::V => (a, c),
        };
        match net.weights() {
            None => Some(1.0),
            Some(w) => w.points().get(i * nv + j).copied(),
        }
    }

    /// The plane of the rim row read over the clip, by Newell's normal through its first
    /// point: `None` where the row has no area to give one a normal (a straight or point
    /// rim).
    fn plane(&self) -> Option<Plane> {
        let pts: Vec<[f64; 3]> = self
            .along
            .iter()
            .map(|&a| self.point(a, self.rim))
            .collect::<Option<_>>()?;
        let mut nrm = [0.0_f64; 3];
        for (k, p) in pts.iter().enumerate() {
            let q = pts.get((k + 1) % pts.len())?;
            nrm[0] += (p[1] - q[1]) * (p[2] + q[2]);
            nrm[1] += (p[2] - q[2]) * (p[0] + q[0]);
            nrm[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        let len = (nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]).sqrt();
        if !(len.is_finite() && len > 0.0) {
            return None;
        }
        Some(Plane {
            n: [nrm[0] / len, nrm[1] / len, nrm[2] / len],
            p0: *pts.first()?,
        })
    }

    /// The plane of the side's rim row ([`Self::plane`]) and how the patch stands on it
    /// ([`Self::stand`]), kept with the cut: both depend on the cut net, the clip and the side
    /// alone.
    fn own(&self) -> Option<(Plane, Stand)> {
        let k = SIDES.iter().position(|&s| s == self.side)?;
        *self.cut.own.get(k)?.get_or_init(|| {
            let plane = self.plane()?;
            Some((plane, self.stand(&plane, None)?))
        })
    }

    /// The line through the first and the last point of the side's rim row over the clip; `None`
    /// where the two are one.
    fn chord(&self) -> Option<Chord> {
        let at = |a: Option<&usize>| Some(Point3::from(self.point(*a?, self.rim)?));
        let (from, to) = (at(self.along.first())?, at(self.along.last())?);
        let dir = (to - from).normalized()?.into();
        Some(Chord { from, to, dir })
    }

    /// Whether every point of the rim row is within `off` of `line`.
    fn lies_on(&self, line: &Chord, off: f64) -> bool {
        self.along.iter().all(|&a| {
            self.point(a, self.rim)
                .is_some_and(|p| line.distance(Point3::from(p)) <= off)
        })
    }

    /// The directions, square to `line`, from it to each point off the rim row, `sign` times each.
    fn away(&self, line: &Chord, sign: f64) -> impl Iterator<Item = Option<Vec3>> {
        self.across
            .iter()
            .filter(move |&&c| c != self.rim)
            .flat_map(move |&c| self.along.iter().map(move |&a| self.point(a, c)))
            .map(move |p| {
                let d = Point3::from(p?) - line.from;
                let d = d - line.dir * d.dot(line.dir);
                Some(Vec3::from(d.normalized()?) * sign)
            })
    }

    /// How the patch stands on `plane`: its rim row's distance from it and the least distance
    /// of the rest, with the side they lie on; `None` where the rest is not strictly on one
    /// side, or where `facing` is given and the rest lies on that side (a point off the rim
    /// row there ends the pass: the stand asked is one on the other side). Each distance is
    /// widened by the cut's rounding, each weight by its own.
    fn stand(&self, plane: &Plane, facing: Option<f64>) -> Option<Stand> {
        let (ep, ew) = (self.cut.point, self.cut.weight);
        let mut e = 0.0_f64;
        let mut sign = 0.0_f64;
        let mut m = f64::INFINITY;
        let (mut wlo, mut whi) = (f64::INFINITY, 0.0_f64);
        for &c in &self.across {
            for &a in &self.along {
                let h = plane.h(self.point(a, c)?) + Ivl::new(-ep, ep);
                let w = self.weight(a, c)?;
                wlo = wlo.min((Ivl::from(w) - Ivl::from(ew)).lo);
                whi = whi.max((Ivl::from(w) + Ivl::from(ew)).hi);
                if c == self.rim {
                    e = e.max(h.mag());
                    continue;
                }
                let (s, mag) = if h.lo > 0.0 {
                    (1.0, h.lo)
                } else if h.hi < 0.0 {
                    (-1.0, -h.hi)
                } else {
                    return None;
                };
                if (sign != 0.0 && s != sign) || facing == Some(s) {
                    return None;
                }
                sign = s;
                m = m.min(mag);
            }
        }
        if sign == 0.0 || !(m > 0.0 && m.is_finite() && e.is_finite() && wlo > 0.0) {
            return None;
        }
        Some(Stand {
            e,
            m,
            sign,
            ratio: (Ivl::from(wlo) / Ivl::from(whi)).lo,
        })
    }

    /// The bound `δ` in space on how far a point of the clip with `W <= w` lies from the rim
    /// (module docs), or `None` where it gives none.
    fn reach_in_space(&self, w: f64, ratio: f64) -> Option<f64> {
        let kx = self.cut.net.knot_vector(self.side.axis);
        let k = kx.knots();
        let p = kx.degree();
        let s = if self.side.high {
            k.get(k.len().checked_sub(p + 1)?)? - k.get(k.len().checked_sub(p + 2)?)?
        } else {
            k.get(p + 1)? - k.get(p)?
        };
        let x = (Ivl::from(w) / Ivl::from(ratio)).hi;
        if !(s > 0.0 && x.is_finite() && x < 1.0) {
            return None;
        }
        let rho = (Ivl::from(x) * Ivl::from(s)).hi;
        let (clo, chi) = range(&self.clip, self.side.axis);
        let strip = if self.side.high {
            Ivl::new((chi - rho).max(clo), chi)
        } else {
            Ivl::new(clo, (clo + rho).min(chi))
        };
        let (alo, ahi) = range(&self.clip, other(self.side.axis));
        let along = Ivl::new(alo, ahi);
        let b = match self.side.axis {
            ParamAxis::U => [strip, along],
            ParamAxis::V => [along, strip],
        };
        let jet = self.n.partials_over::<1>(b, 0, About::Middle).ok()?;
        let d = match self.side.axis {
            ParamAxis::U => jet.get(1, 0)?,
            ParamAxis::V => jet.get(0, 1)?,
        };
        let speed = Vec3::new(d[0], d[1], d[2]).norm().hi;
        let delta = (Ivl::from(rho) * Ivl::from(speed)).hi;
        delta.is_finite().then_some(delta)
    }

    /// The rim curve over the clip, and its parameter range.
    fn rim_curve(&self) -> Option<(NurbsCurve<3>, Extent1d)> {
        let c = self.n.iso(self.side.axis, self.at).ok()?;
        let (lo, hi) = range(&self.clip, other(self.side.axis));
        Some((c, Extent1d::new(lo, hi)?))
    }

    /// The uv of the rim at parameter `t` along it.
    fn uv(&self, t: f64) -> Point2 {
        match self.side.axis {
            ParamAxis::U => Point2::new(self.at, t),
            ParamAxis::V => Point2::new(t, self.at),
        }
    }
}

/// A plane, `h(x) = n . (x - p0)`.
#[derive(Clone, Copy, Debug)]
struct Plane {
    n: [f64; 3],
    p0: [f64; 3],
}

impl Plane {
    /// `h` of `x`, enclosed.
    fn h(&self, x: [f64; 3]) -> Ivl {
        self.n
            .iter()
            .zip(x)
            .zip(self.p0)
            .fold(Ivl::from(0.0), |acc, ((&n, x), p)| {
                acc + Ivl::from(n) * (Ivl::from(x) - Ivl::from(p))
            })
    }
}

/// The line through a rim row's ends ([`Patch::chord`]), in rounded numbers: it only offers a
/// plane.
#[derive(Clone, Copy, Debug)]
struct Chord {
    from: Point3,
    to: Point3,
    /// The unit direction from `from` to `to`.
    dir: Vec3,
}

impl Chord {
    /// How far the rims of `x` and `y` may be read from this line, the first's, and be on it: the
    /// rounding of the coordinates and of the nets' cuts, and never over `tol`.
    fn rounding(&self, x: &Patch<'_>, y: &Patch<'_>, tol: f64) -> f64 {
        let ends = [self.from, self.to];
        let most = ends.iter().flat_map(|p| [p.x, p.y, p.z]);
        let most = most.fold(0.0_f64, |m, c| m.max(c.abs()));
        tol.min(gamma(ROUNDINGS) * most + x.cut.point + y.cut.point)
    }

    /// The distance of `p` from the line.
    fn distance(&self, p: Point3) -> f64 {
        let d = p - self.from;
        (d - self.dir * d.dot(self.dir)).length()
    }
}

/// The plane through the one line of two straight rims `line`, turned about it to lie midway
/// between the patches `p` ([module docs](self#two-straight-rims)): `None` where the points
/// off the rims, those of the second patch taken through the line, span half a turn or more.
/// The first patch lies on the side of its normal.
fn midway(p: [&Patch<'_>; 2], line: &Chord) -> Option<Plane> {
    let all = || p[0].away(line, 1.0).chain(p[1].away(line, -1.0));
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for d in all() {
        sum += d?;
    }
    let mid = Vec3::from(sum.normalized()?);
    let side = line.dir.cross(mid);
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for d in all() {
        let d = d?;
        let turn = fmath::atan2(d.dot(side), d.dot(mid));
        (lo, hi) = (lo.min(turn), hi.max(turn));
    }
    // Half a turn or more has no plane beside it; [`Patch::stand`] refuses one that is not clear.
    if hi - lo >= core::f64::consts::PI {
        return None;
    }
    let turn = 0.5 * (lo + hi);
    let n = mid * fmath::cos(turn) + side * fmath::sin(turn);
    Some(Plane {
        n: [n.x, n.y, n.z],
        p0: [line.from.x, line.from.y, line.from.z],
    })
}

/// How a patch stands on a plane ([`Patch::stand`]).
#[derive(Clone, Copy, Debug)]
struct Stand {
    /// The rim row's greatest distance from the plane.
    e: f64,
    /// The rest's least distance from it.
    m: f64,
    /// The side the rest lies on.
    sign: f64,
    /// The least weight over the greatest, a lower bound.
    ratio: f64,
}

/// The two patches' meetings when they lie on opposite sides of the plane of a rim each has
/// in it (module docs), in the caller's order when `swap`; `None` where no such plane is
/// found or the proof does not close. Each net's cut to its clip is taken from `keep` where
/// an earlier pair made it for the same surface over the same extent, and kept there
/// otherwise: it depends on the surface and the clip alone, so the bits are the same.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn boundary_plane(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    tol: f64,
    swap: bool,
    mut keep: Keep<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
        return Ok(None);
    };
    let (Some(ca), Some(cb)) = (
        kept_cut(&mut keep, 0, a, e[0]),
        kept_cut(&mut keep, 1, b, e[1]),
    ) else {
        return Ok(None);
    };
    let (pa, pb) = (sides(a, &ca, e[0]), sides(b, &cb, e[1]));
    if pa.is_empty() || pb.is_empty() {
        return Ok(None);
    }
    // The candidate planes: the first patch's sides, then the second's (the pin's order).
    let planes: Vec<(bool, &Patch<'_>)> = pa
        .iter()
        .map(|p| (false, p))
        .chain(pb.iter().map(|p| (true, p)))
        .collect();
    for (of_b, by) in planes {
        stop.check()?;
        // The plane of the side and how each patch stands on it are passes over the nets
        // read; a step is charged only where a pair stands on opposite sides and the proof
        // runs, so that the cut, which makes every clipped face's sides candidates (planar
        // faces' twins whose rims have no area or whose rows lie in the plane), adds no
        // budgeted work where no plane qualifies.
        let Some((plane, sa)) = by.own() else {
            continue;
        };
        let others = if of_b { &pa } else { &pb };
        for other in others {
            // Only a stand on the other side of the plane is read on: the pass ends at the
            // first point of the rest on the plane's own side (row PF4238).
            let Some(sb) = other.stand(&plane, Some(sa.sign)) else {
                continue;
            };
            budget.charge(1)?;
            let (x, y) = if of_b { (other, by) } else { (by, other) };
            let (ax, ay) = if of_b { (sb, sa) } else { (sa, sb) };
            if let Some(t) = answer([x, y], [ax, ay], s, tol, swap, budget, stop)? {
                return Ok(Some(t));
            }
        }
    }
    // Straight rims have no plane of their own. Where two lie on one line, the plane through it
    // midway between the patches is asked. The ends of the rims are looked at for every pair of
    // sides, no more than sixteen; a row or a net is paid for before it is read.
    // perf: both rows, then both nets three times over, for two sides whose ends are on one line.
    for x in &pa {
        let Some(line) = x.chord() else {
            continue;
        };
        for y in &pb {
            let off = line.rounding(x, y, tol);
            let ends_on = |c: Chord| line.distance(c.from) <= off && line.distance(c.to) <= off;
            if !y.chord().is_some_and(ends_on) {
                continue;
            }
            stop.check()?;
            budget.charge(points_read(x.along.len(), y.along.len()))?;
            if !(x.lies_on(&line, off) && y.lies_on(&line, off)) {
                continue;
            }
            let net = |p: &Patch<'_>| p.along.len().saturating_mul(p.across.len());
            budget.charge(points_read(net(x), net(y)))?;
            let Some(plane) = midway([x, y], &line) else {
                continue;
            };
            let Some(sx) = x.stand(&plane, None) else {
                continue;
            };
            let Some(sy) = y.stand(&plane, Some(sx.sign)) else {
                continue;
            };
            if let Some(t) = answer([x, y], [sx, sy], s, tol, swap, budget, stop)? {
                return Ok(Some(t));
            }
        }
    }
    Ok(None)
}

/// [`cut`] of side `side`'s net `n` to `clip`, from `keep` where it is kept there (and kept
/// there where it is not), made afresh without a store.
fn kept_cut(
    keep: &mut Keep<'_>,
    side: usize,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
) -> Option<Arc<Cut>> {
    let Some((store, ids)) = keep.as_mut() else {
        return cut(n, clip).map(Arc::new);
    };
    let id = *ids.get(side)?;
    store
        .cuts
        .entry((id, extent_bits(clip)))
        .or_insert_with(|| cut(n, clip).map(Arc::new))
        .clone()
}

/// The sides of `n`, cut to `clip` as `cut`, that its clip reaches.
fn sides<'s>(n: &'s NurbsSurface<3>, cut: &'s Cut, clip: &Extent2d) -> Vec<Patch<'s>> {
    SIDES
        .iter()
        .filter_map(|&side| Patch::of(n, cut, clip, side))
        .collect()
}

/// The answer for the first patch's side `p[0]` and the second's `p[1]` standing on opposite
/// sides of one plane, or `None` where the strips are wider than a quarter of `tol`. Meetings
/// the search does not prove are kept, owing (module docs).
fn answer(
    p: [&Patch<'_>; 2],
    st: [Stand; 2],
    s: [&Surface; 2],
    tol: f64,
    swap: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let slab = Ivl::from(st[0].e) + Ivl::from(st[1].e);
    // Each patch within a quarter of the coincidence of its rim wherever the two meet.
    for (pk, sk) in p.iter().zip(st) {
        let w = (slab / Ivl::from(sk.m)).hi;
        let Some(d) = pk.reach_in_space(w, sk.ratio) else {
            return Ok(None);
        };
        if d.is_nan() || d > 0.25 * tol {
            return Ok(None);
        }
    }
    let (Some((ca, ra)), Some((cb, rb))) = (p[0].rim_curve(), p[1].rim_curve()) else {
        return Ok(None);
    };
    let (ka, kb) = (
        Curve::Nurbs(Arc::new(ca.clone())),
        Curve::Nurbs(Arc::new(cb.clone())),
    );
    let met = match ka.meetings(ra, &kb, rb, tol, budget, stop) {
        Ok(m) => m,
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(x.into()),
        Err(scx_curve::CurveError::Stopped) => return Err(SsiError::Stopped),
        Err(_) => return Ok(None),
    };
    // Every meeting is proved, or the stretches cover both rims whole: nothing is left
    // where another could be. Otherwise the meetings found are the pin's answer, sampled
    // (module docs): the unproved search's kind shadows an overlap's where both apply.
    let whole = met
        .meets
        .iter()
        .all(|m| matches!(m, Meeting::Overlap { over, .. } if over[0] == ra && over[1] == rb));
    let owed = if met.proved || whole {
        met.owed
    } else {
        Some(Owed::BoundaryPlaneMeetings)
    };
    let mut out = Traced {
        owed,
        ..Traced::default()
    };
    for m in &met.meets {
        match *m {
            Meeting::Point { t, .. } => {
                let uv = [p[0].uv(t[0]), p[1].uv(t[1])];
                out.touches.push(Touch {
                    point: s[0].point(uv[0]),
                    uv: if swap { [uv[1], uv[0]] } else { uv },
                });
            }
            Meeting::Overlap { over, reversed, .. } => {
                let Some(b) = branch(p, [&ca, &cb], over, reversed, tol, swap) else {
                    return Ok(None);
                };
                out.branches.push(b);
            }
        }
    }
    Ok(Some(out))
}

/// The stretch `over` (its range on each rim) that the rims `c` of `p` share as a branch
/// along the first, in the caller's order when `swap`; `None` where the rims are not one
/// curve on one parameter ([`one_curve`]). On one knot vector the stretch is the same range
/// on both, and weights a rounding apart (a circle's `sqrt(2) / 2` rounded on each side,
/// `booleans/1140`) are one basis to within [`reweighed`], when that is within a quarter of
/// `tol`. On different knots the second's parameter is the first's mapped onto its domain,
/// and its pcurve is the second rim's iso line at that parameter.
///
/// Where the rims run opposite ways (`reversed`, the pin's swapped second interval), the
/// second rim is read reversed ([`NurbsCurve::reversed`], exact: its knots negated, its points
/// and weights in reverse order) and its stretch negated, so the same tests apply on the
/// negated parameter; its pcurve is the iso line at the negated mapped parameter.
fn branch(
    p: [&Patch<'_>; 2],
    c: [&NurbsCurve<3>; 2],
    over: [Extent1d; 2],
    reversed: bool,
    tol: f64,
    swap: bool,
) -> Option<Branch> {
    let [ca, cb] = c;
    let flipped;
    let (cb, over, sign) = if reversed {
        flipped = cb.reversed();
        let back = Extent1d::new(-over[1].max(), -over[1].min())?;
        (&flipped, [over[0], back], -1.0)
    } else {
        (cb, over, 1.0)
    };
    let (map, diff) = if ca.knot_vector() == cb.knot_vector() {
        if over[0] != over[1] {
            return None;
        }
        // The weights' share held to the strips' bar (a quarter of the coincidence), so that
        // the rims are one curve on one parameter to within it.
        let reweighed = reweighed(ca, cb).filter(|&r| r <= 0.25 * tol)?;
        let diff = (Ivl::from(apart(ca, cb)) + Ivl::from(reweighed)).hi;
        (None, diff)
    } else {
        let one = one_curve(ca, cb, tol).ok()?;
        (Some(one.map), one.gap)
    };
    let over = over[0];
    let round = |q: &Patch<'_>| {
        let size =
            q.n.points()
                .points()
                .iter()
                .flatten()
                .fold(0.0_f64, |m, x| m.max(x.abs()));
        Some(up(
            gamma(64) * (size + slope(q.n, &q.clip)? * q.clip.max_dimension())
        ))
    };
    let (ra, rb) = (round(p[0])?, round(p[1])?);
    let curve = ca.trimmed(over).ok()?;
    let kv = curve.knot_vector().clone();
    let pa = line_on(&kv, |t| p[0].uv(t))?;
    let pb = line_on(&kv, |t| {
        p[1].uv(sign * map.map_or(t, |[onto, from]| mapped_parameter(t, onto, from)))
    })?;
    let on = [up(ra), up(diff + ra + rb)];
    let far = Length::from_mm(on[0].max(on[1]));
    let on = on.map(|d| OnSurface::Within(Length::from_mm(d)));
    let pcurves = [Curve2::Nurbs(Arc::new(pa)), Curve2::Nurbs(Arc::new(pb))];
    let [pc0, pc1] = pcurves;
    let [on0, on1] = on;
    Some(Branch {
        curve: Arc::new(curve),
        pcurves: if swap { [pc1, pc0] } else { [pc0, pc1] },
        ends: Ends::Open {
            start: End::Rim(Rim::Both),
            end: End::Rim(Rim::Both),
        },
        certificate: Certificate {
            curve: CurveBound::ToSurfaces(far),
            on_surface: if swap { [on1, on0] } else { [on0, on1] },
            away: None,
            definitions: None,
            walls: None,
            read: None,
            displaced: false,
            at_cut: false,
            stretch: None,
        },
    })
}

/// The rims' distance for their points alone, by the partition of unity of their one basis:
/// the greatest distance between their control points (their weights' share is
/// [`reweighed`]'s).
fn apart(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> f64 {
    a.points()
        .iter()
        .zip(b.points())
        .fold(Ivl::from(0.0), |d, (x, y)| {
            let v = Vec3::new(
                Ivl::from(x[0]) - Ivl::from(y[0]),
                Ivl::from(x[1]) - Ivl::from(y[1]),
                Ivl::from(x[2]) - Ivl::from(y[2]),
            );
            Ivl::from(d.hi.max(v.norm().hi))
        })
        .hi
}

/// Why two rims on different knots that share a stretch are not one curve on one parameter
/// ([`one_curve`]); the pair then goes on to the survey.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum NotOneCurve {
    /// The second rim's domain does not map onto the first's exactly: a knot's affine image
    /// is no float, so the mapped rim is another curve.
    Map,
    /// The two could not be cut into Bezier pieces of one degree (unclamped knots, or an
    /// insertion or a raise refused).
    Basis,
    /// On one basis the rims are farther apart than a quarter of the coincidence, or their
    /// weights are too far apart to bound ([`reweighed`]).
    Apart,
}

/// Two rims on one basis ([`one_curve`]).
#[derive(Clone, Copy, Debug)]
pub(super) struct OneCurve {
    /// The first rim's domain and the second's: the second's parameter at the first's `t` is
    /// `mapped_parameter(t, map[0], map[1])`.
    pub(super) map: [[f64; 2]; 2],
    /// A bound on the distance between the rims at those parameters.
    pub(super) gap: f64,
}

/// Rims `a` and `b` on different knots as one curve: the second's domain mapped onto the
/// first's (affinely, every knot's image exact), each cut into Bezier pieces at every knot
/// either has (Boehm's insertion up to its degree), the pieces of the lower degree raised to
/// the higher ([`bezier::elevate`]), so that piece by piece their distance at each parameter is
/// bounded by their points' and weights' differences ([`apart`], [`reweighed`]) and each one's
/// rounding from its own curve ([`Pieces`]). That is the pin's shared stretch (it trims the
/// first rim and leaves the second's parameter to its drop), with the second's pcurve exact.
///
/// # Errors
///
/// [`NotOneCurve`]: where no exact map, no Bezier pieces, or no bound within a quarter of
/// `tol`.
pub(super) fn one_curve(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    tol: f64,
) -> Result<OneCurve, NotOneCurve> {
    let (da, db) = (a.domain(), b.domain());
    let (onto, from) = ([da.min(), da.max()], [db.min(), db.max()]);
    let mapped = if onto == from {
        b.clone()
    } else {
        let knots: Vec<f64> = b
            .knots()
            .iter()
            .map(|&k| mapped_parameter(k, from, onto))
            .collect();
        if !b
            .knots()
            .iter()
            .zip(&knots)
            .all(|(&k, &kp)| maps_exactly(k, kp, from, onto))
        {
            return Err(NotOneCurve::Map);
        }
        let kv = KnotVector::new(b.degree(), knots).map_err(|_| NotOneCurve::Map)?;
        NurbsCurve::new(kv, b.points().to_vec(), b.weights().map(<[f64]>::to_vec))
            .map_err(|_| NotOneCurve::Map)?
    };
    let mut cuts: Vec<f64> = [a, &mapped]
        .iter()
        .flat_map(|c| c.knot_vector().breakpoints().map(|(k, _)| k))
        .filter(|&k| onto[0] < k && k < onto[1])
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let degree = a.degree().max(b.degree());
    let pa = Pieces::of(a, &cuts, degree).ok_or(NotOneCurve::Basis)?;
    let pb = Pieces::of(&mapped, &cuts, degree).ok_or(NotOneCurve::Basis)?;
    let rational = a.weights().is_some() || b.weights().is_some();
    let mut gap = Ivl::from(0.0);
    for (x, y) in pa.pieces.iter().zip(&pb.pieces) {
        let (x, y) = (
            bezier_piece(x, rational).ok_or(NotOneCurve::Basis)?,
            bezier_piece(y, rational).ok_or(NotOneCurve::Basis)?,
        );
        let w = reweighed(&x, &y).ok_or(NotOneCurve::Apart)?;
        gap = Ivl::from(gap.hi.max((Ivl::from(apart(&x, &y)) + Ivl::from(w)).hi));
    }
    let gap = (gap + Ivl::from(pa.rounding) + Ivl::from(pb.rounding)).hi;
    if gap.is_nan() || gap > 0.25 * tol {
        return Err(NotOneCurve::Apart);
    }
    Ok(OneCurve {
        map: [onto, from],
        gap,
    })
}

/// Whether `k` on the domain `from` maps onto `kp` on `onto` exactly: `(kp - a) (d - c) =
/// (k - c) (b - a)` in exact arithmetic, every difference exact.
fn maps_exactly(k: f64, kp: f64, [c, d]: [f64; 2], [a, b]: [f64; 2]) -> bool {
    let diffs = [
        two_sum(kp, -a),
        two_sum(k, -c),
        two_sum(d, -c),
        two_sum(b, -a),
    ];
    if diffs.iter().any(|&(x, e)| e != 0.0 || !x.is_finite()) {
        return false;
    }
    let [(x, _), (y, _), (s, _), (r, _)] = diffs;
    two_prod(x, s) == two_prod(y, r)
}

/// A curve as Bezier pieces of one degree, in homogeneous points `[w x, w y, w z, w]` (weight
/// one where it is not rational), with a bound on how far each piece's points are from the
/// exact ones, as points of space.
///
/// Each insertion level adds at most `gamma(12) M` to a homogeneous coordinate and carries what
/// came before times `1 + gamma(4)` (as [`cut`]'s), so after `L` levels the error is at most
/// `gamma(16 L + 4) M`, `M` the curve's greatest homogeneous coordinate or weight. Raising a
/// piece by `t` takes each new point as `sum_j m_j q_j` with `m_j = C(p, j) C(t, i - j) / C(p +
/// t, i)`, positive and summing to one, each rounded within `gamma(3)` (the binomials are
/// integers held exactly): the error before is carried times `1 + gamma(3)` and the sum adds at
/// most `gamma(p + 4) M` (a sum of `p + 1` products); `gamma(2 (p + t) + 8)` is used. A rational
/// curve's points then move as [`moved`] says.
struct Pieces {
    pieces: Vec<Vec<[f64; 4]>>,
    rounding: f64,
}

impl Pieces {
    /// `c` cut at `cuts` (its interior knots among them) and raised to `degree`; `None` where
    /// `c` is not clamped, an insertion or a raise is refused, or the bound leaves no weight.
    fn of(c: &NurbsCurve<3>, cuts: &[f64], degree: usize) -> Option<Self> {
        if !c.knot_vector().is_clamped() {
            return None;
        }
        let p = c.degree();
        let mut cut = c.clone();
        let mut levels = 0_usize;
        for &u in cuts {
            let have = cut.knot_vector().multiplicity(u);
            if have < p {
                cut = cut.insert_knot(u, p - have).ok()?;
                levels += p - have;
            }
        }
        let homogeneous: Vec<[f64; 4]> = match (cut.weighted_points(), cut.weights()) {
            (Some(wp), Some(w)) => wp
                .iter()
                .zip(w)
                .map(|(q, &w)| [q[0], q[1], q[2], w])
                .collect(),
            _ => cut
                .points()
                .iter()
                .map(|q| [q[0], q[1], q[2], 1.0])
                .collect(),
        };
        if homogeneous.len() != p * (cuts.len() + 1) + 1 {
            return None;
        }
        let biggest = |xs: &mut dyn Iterator<Item = f64>| xs.fold(0.0_f64, |m, x| m.max(x.abs()));
        let m = match (c.weighted_points(), c.weights()) {
            (Some(wp), Some(w)) => {
                biggest(&mut wp.iter().flatten().copied()).max(biggest(&mut w.iter().copied()))
            }
            _ => biggest(&mut c.points().iter().flatten().copied()),
        };
        let times = degree.checked_sub(p)?;
        let mut pieces = Vec::with_capacity(cuts.len() + 1);
        for k in 0..=cuts.len() {
            let piece = homogeneous.get(k * p..=k * p + p)?;
            pieces.push(if times == 0 {
                piece.to_vec()
            } else {
                bezier::elevate(piece, times).ok()?
            });
        }
        let mut e_h = Ivl::from(gamma(16 * levels + 4)) * Ivl::from(m);
        if times > 0 {
            e_h = e_h * (Ivl::from(1.0) + Ivl::from(gamma(3)))
                + Ivl::from(gamma(2 * degree + 8)) * Ivl::from(m);
        }
        let e_h = e_h.hi;
        let rounding = if c.weights().is_some() {
            let p_max = biggest(&mut pieces.iter().flatten().flat_map(|q| {
                let w = q[3];
                [q[0] / w, q[1] / w, q[2] / w]
            }));
            let w_min = pieces
                .iter()
                .flatten()
                .map(|q| q[3])
                .fold(f64::INFINITY, f64::min);
            moved(e_h, p_max, w_min)?
        } else {
            e_h
        };
        rounding.is_finite().then_some(Self { pieces, rounding })
    }
}

/// A Bezier piece's homogeneous points as a curve on `[0, 1]`: rational where `rational`.
fn bezier_piece(q: &[[f64; 4]], rational: bool) -> Option<NurbsCurve<3>> {
    let n = q.len().checked_sub(1)?;
    let kv = KnotVector::new(n, [vec![0.0; n + 1], vec![1.0; n + 1]].concat()).ok()?;
    if rational {
        let weighted = q.iter().map(|x| [x[0], x[1], x[2]]).collect();
        NurbsCurve::from_homogeneous(kv, weighted, q.iter().map(|x| x[3]).collect()).ok()
    } else {
        NurbsCurve::new(kv, q.iter().map(|x| [x[0], x[1], x[2]]).collect(), None).ok()
    }
}

/// A bound on how far the second rim `b` moves from the first `a` at each parameter for its
/// weights alone, when both are on one knot vector: `0` where the weights are the same (or
/// neither is rational), `None` where only one is rational or the weights are far apart.
///
/// With `b`'s weights `v_i = w_i (1 + e_i)`, `|e_i| <= e < 1`, its rational basis is
/// `R'_i = R_i (1 + e_i) / (1 + sum_j R_j e_j)`, so `sum_i |R'_i - R_i| <= 2 e / (1 - e)`.
/// Both bases sum to one, so `sum_i (R'_i - R_i) P_i = sum_i (R'_i - R_i) (P_i - X)` for any
/// `X`: with `X` the middle of `a`'s control points' box, at most `2 e / (1 - e)` times that
/// box's half diagonal. The points' own differences are the caller's (`sum_i R'_i (Q_i - P_i)`).
fn reweighed(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> Option<f64> {
    let (wa, wb) = match (a.weights(), b.weights()) {
        (None, None) => return Some(0.0),
        (Some(x), Some(y)) if x == y => return Some(0.0),
        (Some(x), Some(y)) if x.len() == y.len() => (x, y),
        _ => return None,
    };
    let e = wa.iter().zip(wb).try_fold(0.0_f64, |m, (&w, &v)| {
        (w > 0.0 && v > 0.0).then(|| m.max(((Ivl::from(v) - Ivl::from(w)) / Ivl::from(w)).mag()))
    })?;
    if e.is_nan() || e >= 1.0 {
        return None;
    }
    let pts = a.points();
    let (lo, hi) = pts.iter().fold(
        ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
        |(lo, hi), p| {
            (
                [lo[0].min(p[0]), lo[1].min(p[1]), lo[2].min(p[2])],
                [hi[0].max(p[0]), hi[1].max(p[1]), hi[2].max(p[2])],
            )
        },
    );
    let half = Vec3::new(
        (Ivl::from(hi[0]) - Ivl::from(lo[0])) / Ivl::from(2.0),
        (Ivl::from(hi[1]) - Ivl::from(lo[1])) / Ivl::from(2.0),
        (Ivl::from(hi[2]) - Ivl::from(lo[2])) / Ivl::from(2.0),
    )
    .norm();
    let share = Ivl::from(2.0) * Ivl::from(e) / (Ivl::from(1.0) - Ivl::from(e));
    let r = (share * half).hi;
    r.is_finite().then_some(r)
}
