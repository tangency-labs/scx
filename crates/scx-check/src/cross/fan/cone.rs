// Written for solidcorex. Apache-2.0.
//! Transversal rims (row `PF2506`): a fan whose rims leave the shared vertex `V` at angles
//! to one another, not all along one line `l` or square to it (the two tori's tangent nodes
//! of a torus slid square by less than its hole, where the top circles cross the ring
//! pair's branches; the slid cylinder walls where a branch crosses them).
//!
//! **Cones.** On the faces' common tangent plane at `V` (normal `n`), a direction is an
//! angle about `n` counted from `l` towards `w = n x l`. A rim's part within `rho` of `V`
//! lies in the cone of its projected first derivative over that part (the projected chord
//! from its end is the integral of the projected derivative, so it lies in the derivative's
//! cone, by the mean value theorem); the cone is read from [`Curve::enclose_derivs_centred`]
//! over the parameter range up to where the rim first leaves `rho`, and the rest of the rim
//! is shown to stay about as far by boxes. A cone narrower than a quarter turn
//! also makes the distance from the rim's end grow along that part, so the rim leaves the
//! disc once.
//!
//! **Sectors.** Each face is a graph over the plane near `V` (as in the module above), and
//! only its two rims bound it within the reach, so its part there lies in one of the two
//! sectors between its rims' cones (cones included), the one a probe in the wider gap
//! between them finds it in (or not). The rims end within `r_v` of `V`, so every point `p`
//! of the face near `V` has `p - V` within `r_v` of its sector.
//!
//! **Apart.** Two angular sets `X` and `Y` with least angle `g > 0` between them: a point
//! `x` of `X` lies `|x| sin(min(g, pi/2))` or more from `Y`. So a point `p` within `e_x` of
//! `X` and `e_y` of `Y` has `|p| <= (e_x + e_y) / sin(min(g, pi/2)) + min(e_x, e_y)`. A
//! point of face `a` within `beat` of face `b` is within `r_v` of `a`'s sector and `beat +
//! r_v` of `b`'s.
//!
//! **Over a plane, transversal.** Where one face is a plane and the other a cylinder or a
//! torus whose tangent plane it is along a contact line or circle through `V` (module above,
//! "Over a plane"), a point of the plane face within `beat` of the curved face lies within
//! `x_b` of the contact in the plane (`x_b^2 = b (2 rho + x_b)`, `b` the beat and twice
//! `r_v`). The contact near `V` lies in two opposite cones (the line's direction, or the
//! circle's tangent widened by `asin(reach / (2 R))`, its chord's turn), so such a point is
//! within `x_b + r_v` of them: paired with the curved face's sector (`beat + r_v`) or the
//! plane face's own (`r_v`), **Apart** bounds it where they are apart.
//!
//! The in-plane radius is the least such bound over the pairs that are apart; the hold
//! follows from it as in the module above (lifted to space, plus `r_v`), within the fan's
//! reach. No tolerance is chosen: the hold follows from the rims' derivative enclosures,
//! the contact's exact form and the vertex's radius.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_num::wrap_angle;
use scx_surface::Surface;

use super::super::{Bound, Halt, Pair, box_lower};
use super::Tangent;

/// Rounding of an angle read through `atan2` and of the bounds below, a few ulps of a turn.
const ROUND: f64 = 16.0 * f64::EPSILON;

/// An angular set on the tangent plane: from `from` counter-clockwise by `len`, `len` in
/// `[0, 2 pi)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Sector {
    from: f64,
    len: f64,
}

impl Sector {
    /// From `lo` counter-clockwise to `hi`.
    fn span(lo: f64, hi: f64) -> Self {
        Self {
            from: lo.rem_euclid(TAU),
            len: (hi - lo).rem_euclid(TAU),
        }
    }

    fn to(self) -> f64 {
        self.from + self.len
    }

    /// The least angle between the two, `0` where they meet.
    pub(super) fn gap(self, o: Self) -> f64 {
        let o0 = (o.from - self.from).rem_euclid(TAU);
        let o1 = o0 + o.len;
        if o0 <= self.len || o1 >= TAU {
            return 0.0;
        }
        (o0 - self.len).min(TAU - o1)
    }

    /// The same set turned by a half turn.
    fn opposite(self) -> Self {
        Self {
            from: (self.from + PI).rem_euclid(TAU),
            len: self.len,
        }
    }
}

/// **Apart** (module doc): the radius within which a point within `ex` of `x` and `ey` of
/// `y` lies; `None` where they meet.
pub(super) fn apart(x: Sector, ex: f64, y: Sector, ey: f64) -> Option<f64> {
    let g = x.gap(y) - 2.0 * ROUND;
    if g.is_nan() || g <= 0.0 {
        return None;
    }
    let s = scx_num::fmath::sin(g.min(FRAC_PI_2)) * (1.0 - ROUND);
    let r = (ex + ey) / s + ex.min(ey);
    r.is_finite().then_some(r * (1.0 + ROUND))
}

/// The angle of `d` on the tangent plane.
fn angle(d: Vec3, tan: &Tangent) -> f64 {
    scx_num::fmath::atan2(d.dot(tan.w), d.dot(tan.l))
}

/// A rim's cone near `V` and how far from `V` it holds (module doc, "Cones").
#[derive(Clone, Copy, Debug)]
struct Cone {
    sector: Sector,
    reach: f64,
}

/// The cone of an enclosure of directions `(dl, dw)` on the plane: `None` where it holds
/// the zero vector or is a quarter turn wide or more.
fn cone_of(dl: Ivl, dw: Ivl) -> Option<Sector> {
    if !(dl.lo > 0.0 || dl.hi < 0.0 || dw.lo > 0.0 || dw.hi < 0.0) {
        return None;
    }
    let mid = scx_num::fmath::atan2(dw.mid(), dl.mid());
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (x, y) in [
        (dl.lo, dw.lo),
        (dl.lo, dw.hi),
        (dl.hi, dw.lo),
        (dl.hi, dw.hi),
    ] {
        let rel = wrap_angle(scx_num::fmath::atan2(y, x) - mid);
        lo = lo.min(rel);
        hi = hi.max(rel);
    }
    let (lo, hi) = (mid + lo - ROUND, mid + hi + ROUND);
    (hi - lo < FRAC_PI_2).then(|| Sector::span(lo, hi))
}

/// Where a contact's band lies in the plane (module doc, "Over a plane, transversal"): its
/// two cones and the band's half-width about it, the vertex's radius included.
struct Band {
    cones: [Sector; 2],
    err: f64,
    reach: f64,
}

/// The band of the tangent plane's contact with a cylinder whose axis lies in the plane, or
/// a torus about `n` with `V` on its top or bottom circle; `None` for any other.
fn band(s: &Surface, tan: &Tangent, tilt: f64, rv: f64, reach: f64, beat: f64) -> Option<Band> {
    let b = beat + 2.0 * rv;
    let x_of = |rho: f64| 0.5 * (b + (b * b + 8.0 * rho * b).sqrt()) * (1.0 + ROUND);
    match s {
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            if z.dot(tan.n).abs() > tilt {
                return None;
            }
            let t = angle(z, tan);
            let cone = Sector::span(t - ROUND, t + ROUND);
            Some(Band {
                cones: [cone, cone.opposite()],
                err: x_of(c.radius().mm()) + rv,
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
            let radial = d - z * d.dot(z);
            if (radial.length() - big).abs() > rv {
                return None;
            }
            let err = x_of(small) + rv;
            // The circle's points within the reach (and the band) of `V` turn from its
            // tangent by at most half the angle their chord subtends.
            let chord = (reach + err) / (2.0 * big);
            if chord.is_nan() || chord >= 0.5 {
                return None;
            }
            let turn = scx_num::fmath::asin(chord) * (1.0 + ROUND) + ROUND;
            let t = angle(tan.n.cross(radial), tan);
            let cone = Sector::span(t - turn, t + turn);
            Some(Band {
                cones: [cone, cone.opposite()],
                err,
                reach: big / 2.0,
            })
        }
        _ => None,
    }
}

impl Pair<'_> {
    /// The hold's radius at `q` through transversal rims (module doc), `rims` each face's
    /// two rims at `q`, `n` the common normal and `r_min` the faces' least radius of
    /// curvature; `None` where no derivation covers them.
    #[expect(
        clippy::too_many_arguments,
        reason = "the fan's measures at the vertex"
    )]
    pub(super) fn transversal(
        &self,
        q: Point3,
        rims: [[&Bound<'_>; 2]; 2],
        n: Vec3,
        rv: f64,
        tilt: f64,
        r_min: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        // `l` along the first rim's tangent at `V`, projected (any direction in the plane
        // serves as the angles' origin).
        let first = rims[0][0];
        let (at, side) = if (first.curve.point(first.over.min()) - q).length() <= rv {
            (first.over.min(), scx_nurbs::Approach::Above)
        } else {
            (first.over.max(), scx_nurbs::Approach::Below)
        };
        let Some(d) = first.curve.tangent_dir(at, side) else {
            return Ok(None);
        };
        let d = d.as_vec();
        let Some(l) = (d - n * d.dot(n))
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return Ok(None);
        };
        let w = n.cross(l);
        let tan = Tangent { q, n, l, w };
        // Nothing else of either face near `V`: every other boundary edge lies beyond the
        // radius, by its boxes halved, the radius being the least of the faces' radius of
        // curvature and how far the rims run.
        let run = rims
            .iter()
            .flatten()
            .map(|b| {
                let ends = [b.over.min(), b.over.max()].map(|t| (b.curve.point(t) - q).length());
                ends[0].max(ends[1])
            })
            .fold(r_min, f64::min);
        let floor = run;
        let clear = self
            .bounds
            .iter()
            .flat_map(|b| b.iter())
            .filter(|e| !rims.iter().flatten().any(|r| r.edge == e.edge))
            .map(|e| {
                if box_lower(q, &e.bx) >= floor {
                    floor
                } else {
                    lower_bound(e.curve, e.over.min(), e.over.max(), q, floor)
                }
            })
            .fold(floor, f64::min);
        let radius = clear;
        let mut reach = radius;
        let mut cones = Vec::with_capacity(4);
        for b in rims.iter().flatten() {
            let Some(c) = rim_cone(b, &tan, rv, radius) else {
                return Ok(None);
            };
            reach = reach.min(c.reach);
            cones.push(c.sector);
        }
        let [a0, a1, b0, b1] = cones[..] else {
            return Ok(None);
        };
        let rho = reach / 2.0;
        let (Some(sa), Some(sb)) = (
            self.sector_of(0, [a0, a1], &tan, rho, budget, stop)?,
            self.sector_of(1, [b0, b1], &tan, rho, budget, stop)?,
        ) else {
            return Ok(None);
        };
        let beat = 3.0 * rv;
        let mut s_h = apart(sa, rv, sb, beat + rv);
        // A plane face over a curved one.
        let [fa, fb] = &self.faces;
        let over = match (fa.surface(), fb.surface()) {
            (Surface::Plane(_), Surface::Plane(_)) => None,
            (Surface::Plane(_), s) => Some((s, sa, sb)),
            (s, Surface::Plane(_)) => Some((s, sb, sa)),
            _ => None,
        };
        if let Some((s, sp, sc)) = over
            && let Some(bd) = band(s, &tan, tilt, rv, reach, beat)
        {
            reach = reach.min(bd.reach);
            for cone in bd.cones {
                for r in [
                    apart(cone, bd.err, sc, beat + rv),
                    apart(cone, bd.err, sp, rv),
                ]
                .into_iter()
                .flatten()
                {
                    s_h = Some(s_h.map_or(r, |s| s.min(r)));
                }
            }
        }
        let Some(in_plane) = s_h else {
            return Ok(None);
        };
        let lifted = in_plane * (1.0 + in_plane / (2.0 * r_min));
        let h = rv + lifted;
        Ok((h.is_finite() && h + beat < reach).then_some(h))
    }

    /// The sector face `k` fills between its rims' cones `[x, y]` (module doc, "Sectors"):
    /// the one a probe at `rho` in the wider gap between them finds it in; `None` where the
    /// cones meet or the probe cannot say.
    fn sector_of(
        &self,
        k: usize,
        [x, y]: [Sector; 2],
        tan: &Tangent,
        rho: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Sector>, Halt> {
        let g = x.gap(y);
        if g.is_nan() || g <= 0.0 {
            return Ok(None);
        }
        // The gap from `x` to `y` and the one from `y` to `x`.
        let g1 = (y.from - x.to()).rem_euclid(TAU);
        let g2 = (x.from - y.to()).rem_euclid(TAU);
        let (phi, in_g1) = if g1 >= g2 {
            (x.to() + g1 / 2.0, true)
        } else {
            (y.to() + g2 / 2.0, false)
        };
        let p = tan.q + (tan.l * scx_num::fmath::cos(phi) + tan.w * scx_num::fmath::sin(phi)) * rho;
        let (sd, _, _) = self.sd(k, p, budget, stop)?;
        let inside = if sd.lo > 0.0 {
            true
        } else if sd.hi < 0.0 {
            false
        } else {
            return Ok(None);
        };
        // In the gap from `x` to `y`: from `x`'s start to `y`'s end; else the other way.
        Ok(Some(if inside == in_g1 {
            Sector::span(x.from, y.to())
        } else {
            Sector::span(y.from, x.to())
        }))
    }
}

/// The cone of rim `b` at `q` (module doc, "Cones"): over its part up to where it first
/// leaves `radius` of `q`, with the reach its remainder is shown to stay beyond.
fn rim_cone(b: &Bound<'_>, tan: &Tangent, rv: f64, radius: f64) -> Option<Cone> {
    let q = tan.q;
    let (t0, tf) = if (b.curve.point(b.over.min()) - q).length() <= rv {
        (b.over.min(), b.over.max())
    } else {
        (b.over.max(), b.over.min())
    };
    let dist = |t: f64| (b.curve.point(t) - q).length();
    // Where the rim first leaves `radius`, by halving (any crossing serves: the cone and the
    // remainder's boxes below are what prove it).
    let t1 = if dist(tf) <= radius {
        tf
    } else {
        let (mut inside, mut out) = (t0, tf);
        for _ in 0..64 {
            let m = 0.5 * (inside + out);
            if m == inside || m == out {
                break;
            }
            if dist(m) <= radius {
                inside = m;
            } else {
                out = m;
            }
        }
        out
    };
    let (lo, hi) = if t0 < t1 { (t0, t1) } else { (t1, t0) };
    if lo.is_nan() || hi.is_nan() || lo >= hi {
        return None;
    }
    let j = b.curve.enclose_derivs_centred::<1>(Ivl::new(lo, hi));
    let [d] = j.d;
    let dot = |u: Vec3| {
        let v = d.x * Ivl::from(u.x) + d.y * Ivl::from(u.y) + d.z * Ivl::from(u.z);
        // Away from `V`: the derivative's sense where `V` is the rim's end.
        if t0 < t1 { v } else { Ivl::new(-v.hi, -v.lo) }
    };
    let sector = cone_of(dot(tan.l), dot(tan.w))?;
    // The remainder stays beyond about the radius, by halving its boxes.
    let reach = if t1 == tf {
        f64::INFINITY
    } else {
        let (a, z) = if t1 < tf { (t1, tf) } else { (tf, t1) };
        lower_bound(b.curve, a, z, q, radius)
    };
    Some(Cone { sector, reach })
}

/// How many times a curve's piece is halved to show it stays beyond a floor.
const HALVINGS: u32 = 16;

/// A lower bound on the distance from `q` of `curve` over `[a, z]`, read from its boxes
/// halved until each lies `floor` or more from `q` (then `floor` is the bound) or
/// [`HALVINGS`] deep (then the least such box's distance is).
fn lower_bound(curve: &scx_curve::Curve, a: f64, z: f64, q: Point3, floor: f64) -> f64 {
    let mut least = floor;
    let mut todo = vec![(a, z, 0_u32)];
    while let Some((a, z, depth)) = todo.pop() {
        let bx = curve.enclose_over(a, z);
        let low = box_lower(q, &[bx.x, bx.y, bx.z]);
        if low >= floor {
            continue;
        }
        let m = 0.5 * (a + z);
        if depth >= HALVINGS || m <= a || m >= z {
            least = least.min(low);
            continue;
        }
        todo.push((a, m, depth + 1));
        todo.push((m, z, depth + 1));
    }
    least
}

#[cfg(test)]
mod tests {
    use super::*;

    fn deg(x: f64) -> f64 {
        x.to_radians()
    }

    /// Sectors meet or lie apart by the least angle between them, across the turn's end.
    #[test]
    fn sectors_lie_apart_by_their_least_angle() {
        let a = Sector::span(deg(-14.5), deg(14.5));
        let b = Sector::span(deg(29.0), deg(90.0));
        assert!((a.gap(b) - deg(14.5)).abs() < 1e-12, "{}", a.gap(b));
        assert!((b.gap(a) - deg(14.5)).abs() < 1e-12);
        // Across the turn's end: from 350 to 10 degrees against 20 to 340.
        let c = Sector::span(deg(350.0), deg(10.0));
        let d = Sector::span(deg(20.0), deg(340.0));
        assert!((c.gap(d) - deg(10.0)).abs() < 1e-12, "{}", c.gap(d));
        // Overlapping, or touching (to the angles' rounding, which [`apart`] takes off).
        assert_eq!(a.gap(Sector::span(deg(10.0), deg(20.0))), 0.0);
        assert!(a.gap(Sector::span(deg(14.5), deg(20.0))) < ROUND);
        assert_eq!(apart(a, 1.0, Sector::span(deg(14.5), deg(20.0)), 1.0), None);
        assert_eq!(a.gap(Sector::span(deg(-90.0), deg(90.0))), 0.0);
    }

    /// **Apart**: the bound is reached by the worst pair (a point of `X` on the ray nearest
    /// `Y`), never exceeded on a grid of points, and refused where the sets meet.
    #[test]
    fn points_near_two_sectors_lie_within_the_apart_radius() {
        let x = Sector::span(deg(10.0), deg(30.0));
        let y = Sector::span(deg(-60.0), deg(-5.0));
        let (ex, ey) = (1e-3, 2e-3);
        let Some(r) = apart(x, ex, y, ey) else {
            panic!("apart")
        };
        let dist = |p: (f64, f64), s: Sector| {
            // Distance from `p` to the sector (a wedge from the origin).
            let a = scx_num::fmath::atan2(p.1, p.0);
            let rel = (a - s.from).rem_euclid(TAU);
            if rel <= s.len {
                return 0.0;
            }
            let ray = |t: f64| {
                let (c, sn) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
                let along = p.0 * c + p.1 * sn;
                if along <= 0.0 {
                    scx_num::fmath::hypot(p.0, p.1)
                } else {
                    (p.0 * sn - p.1 * c).abs()
                }
            };
            ray(s.from).min(ray(s.to()))
        };
        let mut most = 0.0_f64;
        for i in 0..400 {
            for j in 0..400 {
                let p = (f64::from(i - 200) * 1e-4, f64::from(j - 200) * 1e-4);
                if dist(p, x) <= ex && dist(p, y) <= ey {
                    most = most.max(scx_num::fmath::hypot(p.0, p.1));
                }
            }
        }
        assert!(most > 0.0 && most <= r, "{most} vs {r}");
        assert!(
            most > 0.5 * r,
            "{most} vs {r}: the bound is near the worst point"
        );
        assert_eq!(apart(x, ex, Sector::span(deg(20.0), deg(40.0)), ey), None);
    }

    /// A box of directions gives the cone of its corners; one holding the zero vector or a
    /// quarter turn wide gives none.
    #[test]
    fn a_box_of_directions_gives_its_corners_cone() {
        let Some(c) = cone_of(Ivl::new(1.0, 1.1), Ivl::new(-0.1, 0.1)) else {
            panic!("a cone")
        };
        let half = scx_num::fmath::atan2(0.1, 1.0);
        assert!((c.len - 2.0 * half).abs() < 1e-12, "{c:?}");
        // Across the negative axis (the turn's end of atan2).
        let Some(c) = cone_of(Ivl::new(-1.1, -1.0), Ivl::new(-0.1, 0.1)) else {
            panic!("a cone")
        };
        assert!((c.len - 2.0 * half).abs() < 1e-12, "{c:?}");
        assert_eq!(Sector::span(PI - 0.01, PI + 0.01).gap(c), 0.0);
        assert_eq!(cone_of(Ivl::new(-0.1, 1.0), Ivl::new(-0.1, 0.1)), None);
        assert_eq!(cone_of(Ivl::new(0.1, 1.0), Ivl::new(-1.0, 1.0)), None);
    }
    /// The band of a torus's top circle (`R = 10`, `r = 2`) at the point it shares with the
    /// circle slid by 5 (the slid torus's tangent node): two opposite cones about the
    /// circle's tangent, as wide as its chord turns over the reach, and as far as a plane
    /// point within the beat lies from the circle (`x_b^2 = b (2 r + x_b)`). A cylinder's
    /// band lies along its axis; a torus tilted from the normal or a point off its top circle
    /// has none.
    #[test]
    fn a_top_circle_s_band_lies_about_its_tangent() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let y = (100.0_f64 - 6.25).sqrt();
        let q = Point3::new(2.5, y, 2.0);
        let (n, l) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let tan = Tangent {
            q,
            n,
            l,
            w: n.cross(l),
        };
        let Some(frame) = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X) else {
            panic!("a frame")
        };
        let Ok(torus) = scx_surface::Torus::new(
            frame,
            Length::from_mm(10.0),
            Length::from_mm(2.0),
            Sense::Forward,
        ) else {
            panic!("a torus")
        };
        let torus = Surface::Torus(torus);
        let (rv, beat, reach) = (1e-5, 3e-5, 0.16);
        let Some(bd) = band(&torus, &tan, 1e-9, rv, reach, beat) else {
            panic!("a band")
        };
        let b = beat + 2.0 * rv;
        let x = 0.5 * (b + (b * b + 16.0 * b).sqrt());
        assert!(
            bd.err >= x + rv && bd.err < (x + rv) * (1.0 + 1e-12),
            "{}",
            bd.err
        );
        // The tangent at -14.48 degrees (the circle runs clockwise past its top-right).
        let t = scx_num::fmath::atan2(-2.5, y);
        let mid = |s: Sector| s.from + s.len / 2.0;
        let turn = |a: f64, b: f64| wrap_angle(a - b).abs();
        let [c0, c1] = bd.cones;
        assert!(
            turn(mid(c0), t + PI).min(turn(mid(c0), t)) < 1e-12,
            "{c0:?}"
        );
        assert!(turn(mid(c0), mid(c1)) > PI - 1e-12, "{c0:?} {c1:?}");
        let half = scx_num::fmath::asin((reach + bd.err) / 20.0);
        assert!(
            c0.len >= 2.0 * half && c0.len < 2.0 * half + 1e-12,
            "{c0:?}"
        );
        // Off the circle by twice the vertex's radius, or tilted: none.
        let off = Tangent {
            q: Point3::new(2.5, y + 2.0 * rv, 2.0),
            ..tan
        };
        assert!(band(&torus, &off, 1e-9, rv, reach, beat).is_none());
        let tilted = Tangent {
            n: Vec3::new(1e-3, 0.0, 1.0),
            ..tan
        };
        assert!(band(&torus, &tilted, 1e-9, rv, reach, beat).is_none());
        // A cylinder along y, its top line through `q`: the band along y, either way.
        let Some(frame) = Frame::new(Point3::new(2.5, 0.0, 0.0), Vec3::Y, Vec3::X) else {
            panic!("a frame")
        };
        let Ok(cyl) = scx_surface::Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward)
        else {
            panic!("a cylinder")
        };
        let Some(bd) = band(&Surface::Cylinder(cyl), &tan, 1e-9, rv, reach, beat) else {
            panic!("a band")
        };
        let [c0, c1] = bd.cones;
        assert!(
            turn(mid(c0), FRAC_PI_2).min(turn(mid(c1), FRAC_PI_2)) < 1e-12,
            "{c0:?}"
        );
        assert!(c0.len < 1e-12);
    }
}
