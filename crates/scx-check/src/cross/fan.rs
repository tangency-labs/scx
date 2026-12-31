// Written for solidcorex. Apache-2.0.
//! A fan of faces round a shared vertex (row `PF2206`): faces that leave a vertex `V` with one
//! tangent plane, each between two rims that leave `V` along one line `L` of it or square to
//! it (a torus slid square to its axis: the plane, cylinder and torus pieces round the top
//! circle's point over the slide). Two such faces lie within the coincidence reach of each
//! other near `V` further than [`super::kept`]'s radius, because their rims part only as
//! `s^2`; their contact there is the vertex's, not a touch.
//!
//! **The plane.** `n` the faces' common normal at `V`, `l` along the rims that leave along
//! the plane, `w = n x l`; a point's place is `(s, w)`, its offsets along `l` and `w`. Each
//! face is a graph over the plane near `V` (a plane, a cylinder or a torus whose normal at
//! `V` is `n`, within half its least radius of curvature), so its part near `V` is the part
//! of the disc between its two rims' traces on the plane:
//! - a line along `l`: `w = 0`;
//! - a circle in a plane parallel to the tangent plane, tangent to `l`, radius `R`, centre on
//!   the `w` side `c`: `w = c (R - sqrt(R^2 - s^2)) = c s^2 / (R + sqrt(R^2 - s^2))`, so
//!   `w / s^2` lies in `c [1 / (2R), 1 / ((1 + sqrt(3/4)) R)]` for `|s| <= R / 2`;
//! - a line or circle in a plane holding `n` (a meridian or a section): a segment through
//!   `V` on the plane, along `l` (`w = 0`) or along `w` (`s = 0`);
//! - the touching loop of a torus and a cylinder seen from a node
//!   ([`general::touching_loop`], axis along `l`): `w = -(o . w) s^2 / (4 R)` exactly, `o`
//!   the loop's outward direction, give or take the edge's recorded accuracy.
//!
//! Each rim has a place on the turn round `V` (`t` in `[0, 4)`: `-w` at 0, `+l` at 1, `+w`
//! at 2, `-l` at 3; a rim `w = k s^2` sits at `1 + (2/pi) atan(k rho)` on the `+l` side and
//! `3 - (2/pi) atan(k rho)` on the `-l` side, `rho` a probe radius), and the face is one of
//! the two arcs between them: the one a probe on the wider arc finds it in (or not).
//!
//! **The gap.** Where the two faces' arcs are disjoint, take a side where both are present,
//! `a` above `b`: `a`'s points there have `w >= k_a s^2 - e_a` and `b`'s `w <= k_b s^2 + e_b`,
//! `D = k_a - k_b > 0`. A point of `a` at `s` and one of `b` within `beat` of it (`|ds| <=
//! beat`, so on the same side or `|s| <= beat`) have `w_a - w_b >= D s^2 - e - k (2 |s|
//! beat + beat^2)`, `k` the largest `|k|` of a rim and `e = e_a + e_b`: past `s_h`, where
//! that is `beat`, they are further apart than `beat = 3 r_v`, the coincidence reach the
//! touch scores against. Points of a face nearer `V` along `l` than `s_h` are within
//! `s_h (1 + k s_h) + e` of `V` in the plane, except on a face whose arc holds the `w` axis
//! (`t` = 0 or 2); there the other face's points are bounded by `w <= k s^2 + e` on both
//! sides (its arc misses that half-axis), so a point of the first at `|s| < s_h` and
//! further than `sqrt(s_h^2 + (beat + k (s_h + beat)^2 + e)^2)` from `V` is too. The hold's
//! radius `H` is the larger of the two, lifted to space (`rho (1 + rho / (2 r_min))`, the
//! faces' heights over the plane), plus `r_v` and the `2 allowed` [`super::kept`] adds.
//!
//! **Over a plane** (ruled 12-08 (A): the faces meet there to fourth order, so the hold is
//! sized from that order). Where the arcs overlap, one face a plane and the other a cylinder
//! along `l` or a torus about `n`, the plane is the surface's tangent plane along a contact
//! curve through `V` (the cylinder's top line, `w = 0`; the torus's top or bottom circle,
//! `w = k s^2` as a rim), and a point of the plane `x` from it in the plane lies
//! `sqrt(x^2 + rho^2) - rho = x^2 / (sqrt(x^2 + rho^2) + rho) >= x^2 / (2 rho + x)` from the
//! surface (`rho` the cylinder's radius or the torus's minor radius; for the torus `x` is
//! `|rho_axis - R|`, exactly the distance to the circle). So a point of the plane face within
//! `b` of the curved face (`b` the beat and twice `r_v`, the plane through `V` within `r_v`
//! of the tangent plane) lies in the band `x <= x_b`, `x_b^2 = b (2 rho + x_b)`, which is
//! `|w - k s^2| <= x_b / sqrt(1 - (2 k s)^2)` along `w`. On each side the band parts from
//! the plane face's range or from the curved face's (as in "The gap", the band's error
//! `x_b`) past some `s`; past the larger of the two sides' `s_h` no point of the plane face
//! lies within `b` of the curved one, and the hold's radius follows as before. The gap at
//! `s` grows as `(D s^2)^2 / (2 rho)`, fourth order: at `r_v = 3e-5` the slice's plane over
//! its torus piece holds to about 1 mm.
//!
//! **Held only so.** Every rim of both faces at `V` is one of the four kinds, two per face,
//! along `l` or `w`; the surfaces are planes, cylinders or tori with normal `n` at `V`; the
//! arcs are disjoint; nothing else of either face lies within twice the hold's radius (the
//! bounds' boxes), which stays within half of each rim's reach and each face's graph radius;
//! and the item passes within `r_v` of `V`. The item is held below `H` at `V` alone: a
//! second item near `V` keeps [`super::kept`]'s radius and is still found, and any other
//! configuration keeps the bare radius. No tolerance is chosen: `H` follows from the rims'
//! exact forms and the vertex's radius.
//!
//! **Transversal rims** (row `PF2506`, [`cone`]). Where a rim is not of the four kinds (a
//! branch curve, or a line or circle at an angle to `l`), the faces' parts near `V` are
//! bounded by the cones of their rims' derivatives instead, and held where they lie apart
//! at first order (or the plane face's band about its contact lies apart from the curved
//! face). Rims that leave `V` along one ray at first order are not held there.

use core::f64::consts::FRAC_PI_2;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general;
use scx_surface::Surface;

use super::{Bound, Halt, Item, Pair, box_lower};
use crate::gaps::reach;

mod cone;

/// A rim of a face at the vertex, seen on the tangent plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Rim {
    /// `w = k s^2` give or take `err`, `k` within `[lo, hi]`, on the side of `V` where `s`
    /// has the sign of `side`, for `|s|` up to `reach`.
    Along {
        side: f64,
        lo: f64,
        hi: f64,
        err: f64,
        reach: f64,
    },
    /// `s = 0`, leaving along `side * w`, for `|w|` up to `reach`.
    Across { side: f64, reach: f64 },
}

impl Rim {
    /// Its place on the turn round `V`, at probe radius `rho`, with `k` taken as `k`.
    fn t_at(self, k: f64, rho: f64) -> f64 {
        match self {
            Self::Along { side, .. } if side > 0.0 => {
                1.0 + scx_num::fmath::atan(k * rho) / FRAC_PI_2
            }
            Self::Along { .. } => 3.0 - scx_num::fmath::atan(k * rho) / FRAC_PI_2,
            Self::Across { side, .. } => {
                if side > 0.0 {
                    2.0
                } else {
                    0.0
                }
            }
        }
    }

    /// Its least and greatest place (`k` over `[lo, hi]`).
    fn t_range(self, rho: f64) -> (f64, f64) {
        match self {
            Self::Along { side, lo, hi, .. } => {
                let (x, y) = (self.t_at(lo, rho), self.t_at(hi, rho));
                if side > 0.0 { (x, y) } else { (y, x) }
            }
            Self::Across { .. } => {
                let t = self.t_at(0.0, rho);
                (t, t)
            }
        }
    }

    fn reach(self) -> f64 {
        match self {
            Self::Along { reach, .. } | Self::Across { reach, .. } => reach,
        }
    }

    fn k_most(self) -> f64 {
        match self {
            Self::Along { lo, hi, .. } => lo.abs().max(hi.abs()),
            Self::Across { .. } => 0.0,
        }
    }
}

/// A face's part near `V`: the arc of the turn from rim `from` to rim `to`, counter-clockwise.
#[derive(Clone, Copy, Debug)]
pub(super) struct Arc {
    pub(super) from: Rim,
    pub(super) to: Rim,
}

/// Where `x` lies on the turn counted from `origin`, in `[0, 4)`.
fn on_turn(x: f64, origin: f64) -> f64 {
    (x - origin).rem_euclid(4.0)
}

/// The hold's radius in the tangent plane for two faces' arcs, `rv` the vertex's radius and
/// `beat` the reach scored against (module doc, "The gap"); `None` where the arcs meet or no
/// derivation covers them.
pub(super) fn plane_radius(a: Arc, b: Arc, rho: f64, beat: f64) -> Option<f64> {
    // Outer places: an arc starts at its first rim's least place and ends at its last's
    // greatest.
    let a0 = a.from.t_range(rho).0;
    let a1 = on_turn(a.to.t_range(rho).1, a0);
    let b0 = on_turn(b.from.t_range(rho).0, a0);
    let b1 = on_turn(b.to.t_range(rho).1, a0);
    if !(a1 < b0 && b0 < b1 && b1 < 4.0) {
        return None;
    }
    let k_most = [a.from, a.to, b.from, b.to]
        .iter()
        .map(|r| r.k_most())
        .fold(0.0, f64::max);
    // Each junction: from an arc's last rim to the next arc's first.
    let mut s_h = beat;
    let mut err_most = 0.0_f64;
    for (p, q) in [(a.to, b.from), (b.to, a.from)] {
        if let (
            Rim::Along {
                side: sp,
                lo: lp,
                hi: hp,
                err: ep,
                ..
            },
            Rim::Along {
                side: sq,
                lo: lq,
                hi: hq,
                err: eq,
                ..
            },
        ) = (p, q)
        {
            err_most = err_most.max(ep).max(eq);
            if sp != sq {
                continue;
            }
            // On one side, the junction between them: `q` above `p` on the `+l` side
            // (places grow with `k`), below it on the `-l` side.
            let gap = if sp > 0.0 { lq - hp } else { lp - hq };
            if gap.is_nan() || gap <= 0.0 {
                return None;
            }
            let e = ep + eq;
            // `gap s^2 - 2 beat k s - (e + beat + beat^2 k) >= 0`.
            let c = e + beat + beat * beat * k_most;
            let root = beat * k_most + (beat * beat * k_most * k_most + gap * c).sqrt();
            s_h = s_h.max(root / gap);
        }
    }
    if !s_h.is_finite() {
        return None;
    }
    let e = 2.0 * err_most;
    let cusp = s_h * (1.0 + k_most * s_h) + e;
    let lift = beat + k_most * (s_h + beat) * (s_h + beat) + e;
    let axis = (s_h * s_h + lift * lift).sqrt();
    // Rounded up by a few ulps.
    Some(cusp.max(axis) * (1.0 + 8.0 * f64::EPSILON))
}

/// How an arc covers one side of `V` ([`side_range`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Cover {
    /// Not at all.
    Missed,
    /// Over this `k` range (`w = k s^2`), each end with its error.
    Range([(f64, f64); 2]),
    /// In two pieces (not derived).
    Split,
}

/// The `k` range an arc covers on the side `side` of `V` (`s` of that sign).
fn side_range(arc: Arc, side: f64, rho: f64) -> Cover {
    let ta = arc.from.t_range(rho).0;
    let tb = ta + on_turn(arc.to.t_range(rho).1, ta);
    let (k_of, err_of) = (
        |r: Rim, hi: bool| match r {
            Rim::Along { lo, hi: h, .. } => {
                if hi {
                    h
                } else {
                    lo
                }
            }
            Rim::Across { .. } => f64::NAN,
        },
        |r: Rim| match r {
            Rim::Along { err, .. } => err,
            Rim::Across { .. } => 0.0,
        },
    );
    let starts: [f64; 2] = if side > 0.0 { [0.0, 4.0] } else { [2.0, 6.0] };
    let mut found = None;
    for j in starts {
        let (lo, hi) = (ta.max(j), tb.min(j + 2.0));
        if lo >= hi {
            continue;
        }
        if found.is_some() {
            return Cover::Split;
        }
        // Where the piece starts or ends at the arc's own rim, that rim bounds it; else
        // it runs to the half-axis (`k` unbounded).
        let (from_in, to_in) = (lo == ta && ta > j, hi == tb && tb < j + 2.0);
        found = Some(if side > 0.0 {
            [
                if from_in {
                    (k_of(arc.from, false), err_of(arc.from))
                } else {
                    (f64::NEG_INFINITY, 0.0)
                },
                if to_in {
                    (k_of(arc.to, true), err_of(arc.to))
                } else {
                    (f64::INFINITY, 0.0)
                },
            ]
        } else {
            [
                if to_in {
                    (k_of(arc.to, false), err_of(arc.to))
                } else {
                    (f64::NEG_INFINITY, 0.0)
                },
                if from_in {
                    (k_of(arc.from, true), err_of(arc.from))
                } else {
                    (f64::INFINITY, 0.0)
                },
            ]
        });
    }
    match found {
        None => Cover::Missed,
        Some(r) if r.iter().any(|(k, _)| k.is_nan()) => Cover::Split,
        Some(r) => Cover::Range(r),
    }
}

/// Where two `k` ranges (with their ends' errors) part past `beat`: the `s` past which
/// `w`'s gap `D s^2 - e - k (2 s beat + beat^2)` exceeds `beat` (module doc, "The gap");
/// `None` where they overlap.
fn parting(x: [(f64, f64); 2], y: [(f64, f64); 2], k_most: f64, beat: f64) -> Option<f64> {
    let [(xl, exl), (xh, exh)] = x;
    let [(yl, eyl), (yh, eyh)] = y;
    let (gap, e) = if xh < yl {
        (yl - xh, exh + eyl)
    } else if yh < xl {
        (xl - yh, eyh + exl)
    } else {
        return None;
    };
    if !(gap.is_finite() && gap > 0.0) {
        return None;
    }
    let c = e + beat + beat * beat * k_most;
    let root = beat * k_most + (beat * beat * k_most * k_most + gap * c).sqrt();
    Some(root / gap)
}

/// Where the tangent plane touches a curved face's surface (module doc, "Over a plane"): the
/// curve `w = k s^2`, `k` in `[lo, hi]`, through `V`, the radius `rho` with which a point
/// of the plane `x` from it in the plane lies `x^2 / (2 rho + x)` or more from the surface,
/// and the reach over which that holds.
#[derive(Clone, Copy, Debug)]
struct Contact {
    lo: f64,
    hi: f64,
    rho: f64,
    reach: f64,
}

/// The tangent plane's contact with a cylinder along `l` (its top line, `k = 0`) or a torus
/// about `n` (its top or bottom circle); `None` for any other.
fn contact(s: &Surface, tan: &Tangent, tilt: f64, rv: f64) -> Option<Contact> {
    match s {
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            (z.cross(tan.l).length() <= tilt).then(|| Contact {
                lo: 0.0,
                hi: 0.0,
                rho: c.radius().mm(),
                reach: f64::INFINITY,
            })
        }
        Surface::Torus(t) => {
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            let (big, small) = (t.major().mm(), t.minor().mm());
            if z.cross(tan.n).length() > tilt {
                return None;
            }
            let d = tan.q - o;
            let foot = o + z * d.dot(z);
            let radial = tan.q - foot;
            if (radial.length() - big).abs() > rv {
                return None;
            }
            // The circle bends towards the axis.
            let bend = (foot - tan.q).normalized()?.as_vec();
            if bend.dot(tan.l).abs() > tilt {
                return None;
            }
            let c = bend.dot(tan.w);
            let (lo, hi) = (1.0 / (2.0 * big), 1.0 / ((1.0 + 0.75_f64.sqrt()) * big));
            let (lo, hi) = (
                lo * (1.0 - 8.0 * f64::EPSILON),
                hi * (1.0 + 8.0 * f64::EPSILON),
            );
            let (lo, hi) = if c >= 0.0 {
                (c * lo, c * hi)
            } else {
                (c * hi, c * lo)
            };
            Some(Contact {
                lo,
                hi,
                rho: small,
                reach: big / 2.0,
            })
        }
        _ => None,
    }
}

/// The hold's radius in the tangent plane for a plane face's arc `p` over a curved face's
/// arc `c` whose surface touches the plane along `touch` (module doc, "Over a plane");
/// `None` where no derivation covers them.
fn over_plane(
    p: Arc,
    c: Arc,
    touch: &Contact,
    rho: f64,
    reach: f64,
    beat: f64,
    rv: f64,
) -> Option<f64> {
    // A point of the plane face within `beat` of the surface lies within `x` of the contact
    // in the plane: `x^2 = b (2 rho + x)`, `b` the beat and twice the vertex's radius (the
    // plane through `V` within `r_v` of the surface's tangent plane).
    let b = beat + 2.0 * rv;
    let x = 0.5 * (b + (b * b + 8.0 * touch.rho * b).sqrt());
    let k_most = [p.from, p.to, c.from, c.to]
        .iter()
        .map(|r| r.k_most())
        .fold(touch.lo.abs().max(touch.hi.abs()), f64::max);
    // ... and within `x / cos` of it along `w`, the contact's slope `2 k s` at most.
    let slope = 2.0 * k_most * reach;
    if slope.is_nan() || slope >= 1.0 {
        return None;
    }
    let x = x / (1.0 - slope * slope).sqrt();
    let band = [(touch.lo, x), (touch.hi, x)];
    let mut s_h = beat;
    let mut err_most = x;
    for side in [1.0, -1.0] {
        let (rp, rc) = match (side_range(p, side, rho), side_range(c, side, rho)) {
            (Cover::Split, _) | (_, Cover::Split) => return None,
            (Cover::Range(rp), Cover::Range(rc)) => (rp, rc),
            _ => continue,
        };
        err_most = rp.iter().chain(&rc).fold(err_most, |m, &(_, e)| m.max(e));
        // Past `s`, the band misses the plane face, or the curved face's points within
        // `beat`.
        let s = [
            parting(band, rp, k_most, beat),
            parting(band, rc, k_most, beat),
        ]
        .into_iter()
        .flatten()
        .fold(f64::INFINITY, f64::min);
        if !s.is_finite() {
            return None;
        }
        s_h = s_h.max(s);
    }
    let cusp = s_h * (1.0 + k_most * s_h) + err_most + beat;
    let lift = beat + k_most * (s_h + beat) * (s_h + beat) + err_most;
    let axis = (s_h * s_h + lift * lift).sqrt();
    Some(cusp.max(axis) * (1.0 + 8.0 * f64::EPSILON))
}

/// The tangent plane at the vertex.
#[derive(Clone, Copy, Debug)]
struct Tangent {
    q: Point3,
    n: Vec3,
    l: Vec3,
    w: Vec3,
}

/// A surface's unit normal at `q` (either sense) and its least radius of curvature: a
/// plane, a cylinder or a torus; `None` for any other.
fn normal_at(s: &Surface, q: Point3) -> Option<(Vec3, f64)> {
    match s {
        Surface::Plane(p) => Some((p.frame().z().as_vec(), f64::INFINITY)),
        Surface::Cylinder(c) => {
            let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
            let d = q - o;
            let n = (d - z * d.dot(z)).normalized()?.as_vec();
            Some((n, c.radius().mm()))
        }
        Surface::Torus(t) => {
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            let d = q - o;
            let radial = (d - z * d.dot(z)).normalized()?.as_vec();
            let (big, small) = (t.major().mm(), t.minor().mm());
            let n = (q - (o + radial * big)).normalized()?.as_vec();
            Some((n, small.min(big - small)))
        }
        _ => None,
    }
}

/// What a rim's curve is near `V`, before the plane's `l` is known.
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// Its trace on the plane is a segment through `V` along `d`, for `reach`.
    Straight { d: Vec3, reach: f64 },
    /// It leaves `V` along `d` (unit, away from `V`) and bends by `k s^2` towards `bend`
    /// (unit, `k` in `[lo, hi]`, `err` its distance from that form), for `reach`.
    Curved {
        d: Vec3,
        bend: Vec3,
        lo: f64,
        hi: f64,
        err: f64,
        reach: f64,
    },
}

impl Pair<'_> {
    /// The holds of a touch item through vertices `V` the faces share, where the faces fan
    /// out of them (module doc): `(V, H + 2 allowed)` for the first two such vertices the
    /// item passes within `r_v` of; none where no derivation covers one.
    pub(super) fn fan_hold(
        &self,
        it: &Item<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[Option<(Point3, f64)>; 2], Halt> {
        let bx = it.curve.enclose_over(it.s0, it.s1);
        let bx = [bx.x, bx.y, bx.z];
        let mut out = [None; 2];
        let mut slots = out.iter_mut();
        for &(q, r) in &self.kept {
            let rv = r - 2.0 * self.allowed;
            if box_lower(q, &bx) > rv {
                continue;
            }
            if let Some(h) = self.fan_at(q, rv, budget, stop)? {
                let Some(slot) = slots.next() else {
                    break;
                };
                *slot = Some((q, h + 2.0 * self.allowed));
            }
        }
        Ok(out)
    }

    /// The hold's radius at `q` (without the allowance), or `None`.
    fn fan_at(
        &self,
        q: Point3,
        rv: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let [fa, fb] = &self.faces;
        let (Some((na, ra)), Some((nb, rb))) =
            (normal_at(fa.surface(), q), normal_at(fb.surface(), q))
        else {
            return Ok(None);
        };
        let r_min = ra.min(rb);
        // The normals agree within what `V`'s place allows.
        let tilt = rv / ra.min(rb).min(1.0 / f64::EPSILON) * 2.0 + 64.0 * f64::EPSILON;
        if na.cross(nb).length() > tilt {
            return Ok(None);
        }
        let n = na;
        let ends_at = |b: &Bound<'_>| {
            [b.over.min(), b.over.max()]
                .iter()
                .any(|&t| (b.curve.point(t) - q).length() <= rv)
        };
        // Each face's two rims at `V`.
        let mut at_v: Vec<[&Bound<'_>; 2]> = Vec::with_capacity(2);
        for bounds in &self.bounds {
            let rims: Vec<&Bound<'_>> = bounds.iter().filter(|b| ends_at(b)).collect();
            let [x, y] = rims[..] else {
                return Ok(None);
            };
            at_v.push([x, y]);
        }
        let [ra, rb] = at_v[..] else {
            return Ok(None);
        };
        // Rims along one line or square to it ([`Shape`]); any other fan's rims leave `V`
        // at angles ([`cone`], row `PF2506`).
        let shaped =
            |[x, y]: [&Bound<'_>; 2]| Some([self.shape(x, q, n, rv)?, self.shape(y, q, n, rv)?]);
        let (Some(sa), Some(sb)) = (shaped(ra), shaped(rb)) else {
            return self.transversal(q, [ra, rb], n, rv, tilt, r_min, budget, stop);
        };
        let shapes = [sa, sb];
        // `l`: a curved rim's direction, else the first rim's.
        let first = shapes.iter().flatten().find_map(|s| match s {
            Shape::Curved { d, .. } => Some(*d),
            Shape::Straight { .. } => None,
        });
        let l = match (first, shapes.first()) {
            (Some(d), _) => d,
            (None, Some([Shape::Straight { d, .. }, _])) => *d,
            _ => return Ok(None),
        };
        let Some(w) = n.cross(l).normalized().map(scx_num::math::UnitVec3::as_vec) else {
            return Ok(None);
        };
        let tan = Tangent { q, n, l, w };
        let mut rims: Vec<[Rim; 2]> = Vec::with_capacity(2);
        for pair in &shapes {
            let (Some(x), Some(y)) = (rim_of(pair[0], &tan, tilt), rim_of(pair[1], &tan, tilt))
            else {
                return self.transversal(q, [ra, rb], n, rv, tilt, r_min, budget, stop);
            };
            rims.push([x, y]);
        }
        // Nothing else of either face within the reach (the bounds' boxes).
        let clear = self
            .bounds
            .iter()
            .flat_map(|b| b.iter())
            .filter(|e| !ends_at(e))
            .map(|e| box_lower(q, &e.bx))
            .fold(f64::INFINITY, f64::min);
        let reach = rims
            .iter()
            .flatten()
            .map(|r| r.reach())
            .fold(r_min.min(clear), f64::min);
        // The probe radius: well inside every rim's reach.
        let rho = reach / 2.0;
        let mut arcs = Vec::with_capacity(2);
        for (k, pair) in rims.iter().enumerate() {
            let Some(arc) = self.arc_of(k, *pair, &tan, rho, budget, stop)? else {
                return Ok(None);
            };
            arcs.push(arc);
        }
        let [a, b] = arcs[..] else {
            return Ok(None);
        };
        let beat = 3.0 * rv;
        let (in_plane, reach) = if let Some(r) = plane_radius(a, b, rho, beat) {
            (r, reach)
        } else {
            // A plane face over a curved one (module doc, "Over a plane").
            let (c, arc_p, arc_c) = match (fa.surface(), fb.surface()) {
                (Surface::Plane(_), s) => (s, a, b),
                (s, Surface::Plane(_)) => (s, b, a),
                _ => return Ok(None),
            };
            let Some(touch) = contact(c, &tan, tilt, rv) else {
                return Ok(None);
            };
            let reach = reach.min(touch.reach);
            let Some(r) = over_plane(arc_p, arc_c, &touch, rho, reach, beat, rv) else {
                return Ok(None);
            };
            (r, reach)
        };
        let lifted = in_plane * (1.0 + in_plane / (2.0 * r_min));
        let h = rv + lifted;
        // Within the fan's reach, the points of the other face near the hold too.
        Ok((h.is_finite() && h + beat < reach).then_some(h))
    }

    /// The shape of the rim `b` near `q` ([`Shape`]).
    fn shape(&self, b: &Bound<'_>, q: Point3, n: Vec3, rv: f64) -> Option<Shape> {
        let at_start = (b.curve.point(b.over.min()) - q).length() <= rv;
        let (t, far) = if at_start {
            (b.over.min(), b.over.max())
        } else {
            (b.over.max(), b.over.min())
        };
        let side = if at_start {
            Approach::Above
        } else {
            Approach::Below
        };
        let mut d = b.curve.tangent_dir(t, side)?.as_vec();
        if !at_start {
            d = -d;
        }
        let other = (b.curve.point(far) - q).length();
        match b.curve {
            Curve::Line(_) => Some(Shape::Straight { d, reach: other }),
            Curve::Circle(c) => {
                let (centre, cn, big) =
                    (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
                if cn.cross(n).length() <= rv / big {
                    let reach = other.min(big / 2.0);
                    // In a plane parallel to the tangent plane: bends towards its centre.
                    if (centre - q).dot(n).abs() > rv {
                        return None;
                    }
                    let bend = (centre - q).normalized()?.as_vec();
                    let lo = 1.0 / (2.0 * big);
                    let hi = 1.0 / ((1.0 + 0.75_f64.sqrt()) * big);
                    Some(Shape::Curved {
                        d,
                        bend,
                        lo: lo * (1.0 - 8.0 * f64::EPSILON),
                        hi: hi * (1.0 + 8.0 * f64::EPSILON),
                        err: rv,
                        reach,
                    })
                } else if cn.dot(n).abs() <= rv / big {
                    // In a plane holding the normal: a segment on the tangent plane, the arc
                    // within `R` of `V` being within a quarter turn of it.
                    Some(Shape::Straight {
                        d,
                        reach: other.min(big),
                    })
                } else {
                    None
                }
            }
            _ => {
                // The touching loop of the edge's two faces, seen from a node at `V`.
                let e = self.body.edge(b.edge)?;
                let mut surfaces = e.uses().map(|u| u.face().surface().clone());
                let (sx, sy) = (surfaces.next()?, surfaces.next()?);
                let lp = general::touching_loop(&sx, &sy)
                    .or_else(|| general::touching_loop(&sy, &sx))?;
                if !lp.nodes.iter().any(|p| (*p - q).length() <= rv) {
                    return None;
                }
                let err = reach(e.accuracy(), self.body.resolution()) + rv;
                // `w = coefficient s^2` away from `out` along the branch from the node to the
                // edge's other end.
                let reach = other / 2.0;
                let d = if lp.axis.dot(d) >= 0.0 {
                    lp.axis
                } else {
                    -lp.axis
                };
                Some(Shape::Curved {
                    d,
                    bend: -lp.out,
                    lo: lp.coefficient,
                    hi: lp.coefficient,
                    err,
                    reach,
                })
            }
        }
    }

    /// The arc of face `k` between its two rims (module doc): the one a probe at `rho`
    /// on the wider arc finds the face on; `None` where the probe cannot say.
    fn arc_of(
        &self,
        k: usize,
        [x, y]: [Rim; 2],
        tan: &Tangent,
        rho: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Arc>, Halt> {
        let mid = |r: Rim| match r {
            Rim::Along { lo, hi, .. } => r.t_at(0.5 * (lo + hi), rho),
            Rim::Across { .. } => r.t_at(0.0, rho),
        };
        let (tx, ty) = (mid(x), mid(y));
        // The arc from `x` to `y` and its complement; probe the wider.
        let span = on_turn(ty, tx);
        let (probe, wide) = if span >= 2.0 {
            (tx + span / 2.0, Arc { from: x, to: y })
        } else {
            (ty + (4.0 - span) / 2.0, Arc { from: y, to: x })
        };
        let phi = (probe - 1.0) * FRAC_PI_2;
        let p = tan.q + (tan.l * scx_num::fmath::cos(phi) + tan.w * scx_num::fmath::sin(phi)) * rho;
        let (sd, _, _) = self.sd(k, p, budget, stop)?;
        Ok(if sd.lo > 0.0 {
            Some(wide)
        } else if sd.hi < 0.0 {
            Some(Arc {
                from: wide.to,
                to: wide.from,
            })
        } else {
            None
        })
    }
}

/// The rim a shape is on the tangent plane `tan`: along `l` or across it within `tilt`.
fn rim_of(s: Shape, tan: &Tangent, tilt: f64) -> Option<Rim> {
    let flat = |d: Vec3| d.dot(tan.n).abs() <= tilt;
    match s {
        Shape::Straight { d, reach } => {
            if !flat(d) {
                return None;
            }
            let (dl, dw) = (d.dot(tan.l), d.dot(tan.w));
            if dw.abs() <= tilt {
                Some(Rim::Along {
                    side: dl.signum(),
                    lo: 0.0,
                    hi: 0.0,
                    err: 0.0,
                    reach,
                })
            } else if dl.abs() <= tilt {
                Some(Rim::Across {
                    side: dw.signum(),
                    reach,
                })
            } else {
                None
            }
        }
        Shape::Curved {
            d,
            bend,
            lo,
            hi,
            err,
            reach,
        } => {
            let dl = d.dot(tan.l);
            if !flat(d) || d.dot(tan.w).abs() > tilt || bend.dot(tan.l).abs() > tilt {
                return None;
            }
            // `w = (bend . w) k s^2`.
            let c = bend.dot(tan.w);
            let (lo, hi) = if c >= 0.0 {
                (c * lo, c * hi)
            } else {
                (c * hi, c * lo)
            };
            Some(Rim::Along {
                side: dl.signum(),
                lo,
                hi,
                err,
                reach,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::{Brep, Document, Face, FaceId};

    fn along(side: f64, k: f64) -> Rim {
        Rim::Along {
            side,
            lo: k,
            hi: k,
            err: 0.0,
            reach: 1.0,
        }
    }

    /// The slice's fan at `(0, 10, 2)` (row `PF2206`): the torus piece above the trace
    /// `w = -s^2 / 40` against the torus piece below the top circle `w ~ -s^2 / 20`, both on
    /// `+l` from the meridian `s = 0` (its upper half for the first, the lower for the
    /// second). They part as `s^2 / 40`: held to about `sqrt(40 beat)` along `l`.
    #[test]
    fn two_pieces_parting_as_s_squared_hold_to_their_parting() {
        let up = Rim::Across {
            side: 1.0,
            reach: 1.0,
        };
        let down = Rim::Across {
            side: -1.0,
            reach: 1.0,
        };
        let a = Arc {
            from: along(1.0, -1.0 / 40.0),
            to: up,
        };
        let b = Arc {
            from: down,
            to: along(1.0, -1.0 / 20.0),
        };
        let beat = 9e-5;
        let Some(h) = plane_radius(a, b, 0.5, beat) else {
            panic!("held")
        };
        let bare = (40.0 * beat).sqrt();
        assert!(h > bare && h < 1.2 * bare, "{h} vs {bare}");
        // The same pieces overlapping (the trace below the circle) are not held.
        let c = Arc {
            from: along(1.0, -1.0 / 10.0),
            to: up,
        };
        assert_eq!(plane_radius(c, b, 0.5, beat), None);
        // Nor where both hold the `+w` half-axis.
        let d = Arc {
            from: along(-1.0, 0.0),
            to: along(1.0, 0.0),
        };
        assert_eq!(plane_radius(a, d, 0.5, beat), None);
    }

    fn circle(side: f64, c: f64) -> Rim {
        // A top circle of radius 10 bending towards `c * w`.
        let (lo, hi) = (1.0 / 20.0, 1.0 / ((1.0 + 0.75_f64.sqrt()) * 10.0));
        let (lo, hi) = if c > 0.0 { (lo, hi) } else { (-hi, -lo) };
        Rim::Along {
            side,
            lo,
            hi,
            err: 3e-5,
            reach: 5.0,
        }
    }

    fn trace(side: f64, k: f64) -> Rim {
        Rim::Along {
            side,
            lo: k,
            hi: k,
            err: 5e-5,
            reach: 2.0,
        }
    }

    /// The slice's plane piece over the torus piece at `(0, 10, 2)` (row `PF2206`, order
    /// four): the plane between the line `w = 0` and the top circle `w ~ -s^2 / 20`, the
    /// torus above the trace `w = -s^2 / 40` up to the meridian. Their projections overlap,
    /// but the torus lies `x^2 / (2 r + x)` below the plane `x` from the top circle, at least
    /// `s^2 / 40` there: held to about `(40^2 2 r b)^(1/4)`, `b` the beat and twice the
    /// vertex's radius. Not held: the torus piece reaching the top circle (its trace on it),
    /// or a plane piece over a torus piece across the circle from it.
    #[test]
    fn a_plane_piece_over_a_torus_piece_is_held_to_its_fourth_order_parting() {
        let (rv, beat) = (3e-5, 9e-5);
        let up = Rim::Across {
            side: 1.0,
            reach: 2.0,
        };
        let plane = Arc {
            from: circle(1.0, -1.0),
            to: along(1.0, 0.0),
        };
        let torus = Arc {
            from: trace(1.0, -1.0 / 40.0),
            to: up,
        };
        let touch = Contact {
            lo: -1.0 / ((1.0 + 0.75_f64.sqrt()) * 10.0),
            hi: -1.0 / 20.0,
            rho: 2.0,
            reach: 5.0,
        };
        assert_eq!(plane_radius(plane, torus, 1.0, beat), None, "they overlap");
        let Some(h) = over_plane(plane, torus, &touch, 1.0, 2.0, beat, rv) else {
            panic!("held")
        };
        let b = beat + 2.0 * rv;
        let order_four = (1600.0 * 2.0 * 2.0 * b).sqrt().sqrt();
        assert!(
            h > order_four && h < 1.3 * order_four,
            "{h} vs {order_four}"
        );
        // The torus piece down to the top circle: no parting.
        let reaching = Arc {
            from: circle(1.0, -1.0),
            to: up,
        };
        assert_eq!(
            over_plane(plane, reaching, &touch, 1.0, 2.0, beat, rv),
            None
        );
        // Moved closer by twice the beat at the hold: the trace nearer the circle by
        // `2 beat / H^2` in `k` holds further out, never nearer.
        let nearer = Arc {
            from: trace(1.0, -1.0 / 40.0 - 2.0 * beat / (h * h)),
            to: up,
        };
        let further = over_plane(plane, nearer, &touch, 1.0, 2.0, beat, rv);
        assert!(further.is_none_or(|f| f > h), "{further:?} vs {h}");
    }

    /// A plane piece below both top circles (`w <= -s^2 / 20` either side, through `-w`)
    /// covers `k <= -1/20` on each side, the half-axis unbounded.
    #[test]
    fn an_arc_through_a_half_axis_covers_it_on_both_sides() {
        let arc = Arc {
            from: circle(-1.0, -1.0),
            to: circle(1.0, -1.0),
        };
        for side in [1.0, -1.0] {
            let Cover::Range([(lo, _), (hi, _)]) = side_range(arc, side, 1.0) else {
                panic!("covered on {side}")
            };
            assert_eq!(lo, f64::NEG_INFINITY);
            assert!((hi + 1.0 / 20.0).abs() < 1e-12, "{hi}");
        }
    }

    /// The slid torus's cut parts (rows `PF2206`, `PF2282`), as its record: a ring torus (`R
    /// = 10`, `r = 2`) slid square to its axis by 30, which `sweep_selected` cuts into four
    /// parts whose faces meet at the top and bottom circles' points over the slide.
    fn slid_torus() -> Brep {
        scx_record::decode(
            include_bytes!("../../tests/data/slid_torus_30.scxr"),
            &Document::default(),
            scx_record::Limits::default(),
        )
        .unwrap()
    }

    const ALLOWED: f64 = 1e-5;

    /// The touch pair of faces `a` and `b` as the check builds it, with its shared vertices.
    fn touching<'a>(body: &'a Brep, a: Face<'a>, b: Face<'a>) -> Option<Pair<'a>> {
        use super::super::{bounds, corners, settles, span_of};
        use crate::gaps::NEAR;
        let (ba, bb) = (bounds(a)?, bounds(b)?);
        Some(Pair {
            body,
            faces: [a, b],
            bounds: [ba, bb],
            caps: [a, b].map(span_of),
            width: NEAR * ALLOWED * 0.25,
            allowed: ALLOWED,
            settles: settles(ALLOWED, 0.0),
            offset: 2.0 * ALLOWED,
            kept: super::super::kept(&corners(body, a, b), ALLOWED),
            corners: Vec::new(),
            runs: Vec::new(),
            trims: super::super::band::Trims::default(),
            claim: 0.0,
            locals: core::cell::OnceCell::new(),
            grazes: Vec::new(),
            flat: [None, None],
        })
    }

    /// `fan_at` of every shared vertex of every pair of the body's faces: `(a, b, vertex,
    /// the vertex's radius, the hold)`.
    fn holds(body: &Brep) -> Vec<(FaceId, FaceId, Point3, f64, Option<f64>)> {
        let fs: Vec<_> = body.faces().collect();
        let mut out = Vec::new();
        for (i, &a) in fs.iter().enumerate() {
            for &b in &fs[i + 1..] {
                let Some(pair) = touching(body, a, b) else {
                    continue;
                };
                for &(q, r) in &pair.kept {
                    let rv = r - 2.0 * ALLOWED;
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let Ok(h) = pair.fan_at(q, rv, &mut budget, &stop) else {
                        panic!("a hold is decided at {q:?}")
                    };
                    out.push((a.id(), b.id(), q, rv, h));
                }
            }
        }
        out
    }

    /// Row `PF2282`, the pair level of `PF2206`: on the real cut faces the fan is held at
    /// both orders (the torus pieces' contacts to about 0.05 mm, a plane piece over a curved
    /// one to about 0.65 mm: module doc), and not held where the fan's own conditions fail.
    /// The vertex a pair does not use, or one 2 `r_v` off the rims' ends, is no fan; an item
    /// 1 mm from the vertex has no hold there; a vertex radius so large that the hold would
    /// pass the fan's reach is refused rather than clipped.
    #[test]
    fn the_slid_torus_pairs_are_held_at_their_vertices_and_nowhere_else() {
        let body = slid_torus();
        let all = holds(&body);
        let held: Vec<_> = all.iter().filter(|h| h.4.is_some()).collect();
        let plane_over = |a: FaceId, b: FaceId| {
            [a, b].iter().any(|&f| {
                body.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
            })
        };
        let (mut two, mut four) = (0, 0);
        for &&(a, b, _, _, h) in &held {
            let Some(h) = h else { continue };
            if h > 0.3 {
                // Order four (a plane piece over a curved one): about a millimetre at this
                // radius, never between two curved pieces.
                assert!(plane_over(a, b) && h < 1.2, "{a:?} {b:?}: {h}");
                four += 1;
            } else if h > 1e-3 {
                // Order two: `sqrt(40 beat)` is 0.035 at `beat = 3 r_v` (0.015 to 0.050 here, by the rims' curvatures), the lift and the
                // rims' errors on top.
                assert!(h > 1e-2 && h < 0.06, "{a:?} {b:?}: {h}");
                two += 1;
            }
        }
        assert!(
            two >= 8 && four >= 4,
            "{two} order-two and {four} order-four holds"
        );
        // Not held where the faces are not a fan: the cut's other pairs (the cylinder and
        // torus pieces meeting at a common edge) are refused at some vertex.
        assert!(all.iter().any(|h| h.4.is_none()), "every vertex held");

        // A pair with no shared vertex at the vertex: another pair's vertex.
        let Some(&(a, b, q, rv, Some(_))) = held.iter().find(|h| plane_over(h.0, h.1)).copied()
        else {
            panic!("a held plane piece")
        };
        let other = held.iter().find(|h| (h.2 - q).length() > 1.0).map(|h| h.2);
        let Some(other) = other else {
            panic!("another vertex")
        };
        let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
            panic!("the faces")
        };
        let Some(pair) = touching(&body, fa, fb) else {
            panic!("the pair")
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        assert!(matches!(
            pair.fan_at(q, rv, &mut budget, &stop),
            Ok(Some(_))
        ));
        let at_other = pair.fan_at(other, rv, &mut budget, &stop);
        assert!(matches!(at_other, Ok(None)), "{at_other:?}");
        // The vertex moved 2 r_v off the rims' ends along the common normal's direction.
        let off = Point3::new(q.x, q.y, q.z + 2.0 * rv * q.z.signum());
        let moved = pair.fan_at(off, rv, &mut budget, &stop);
        assert!(matches!(moved, Ok(None)), "{moved:?}");
        // A vertex radius whose hold passes the fan's reach.
        let wide = pair.fan_at(q, 1.0, &mut budget, &stop);
        assert!(matches!(wide, Ok(None)), "{wide:?}");

        // The item: through the vertex it is held; 1 mm from it, it is not.
        let Ok(line) = scx_curve::Line::new(q, Vec3::new(1.0, 0.0, 0.0)) else {
            panic!("a line")
        };
        let line = Curve::Line(line);
        let near = Item::on(&line, -1e-6, 1e-6);
        let held_item = pair.fan_hold(&near, &mut budget, &stop);
        assert!(matches!(held_item, Ok([Some(_), _])), "{held_item:?}");
        let Ok(away) = scx_curve::Line::new(q + Vec3::new(0.0, 0.0, 1.0 * -q.z.signum()), Vec3::X)
        else {
            panic!("a line")
        };
        let away = Curve::Line(away);
        let item = Item::on(&away, -1e-6, 1e-6);
        let not = pair.fan_hold(&item, &mut budget, &stop);
        assert!(matches!(not, Ok([None, None])), "{not:?}");
    }
}
