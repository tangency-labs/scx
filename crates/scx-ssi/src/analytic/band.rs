// Written for solidcorex. Apache-2.0.
//! Two parallel cylinders crossing at a small angle: the band within the tolerance about each
//! crossing is one coincident place (PF670, the coordinator's 12-06 ruling "walls within a
//! few zones", amended).
//!
//! Near a crossing at angle `theta` the walls part by `s sin theta` at a distance `s` from
//! it, so they stay within the tolerance `z` of each other over a band about `2 z / sin
//! theta` wide. Within it they are one surface by the kernel's resolution, and the crossing
//! line is a tie. Where the walls cross under stage 4's small-angle bar
//! ([`SMALL_ANGLE_SINE`]: the band at least `16 z` wide, its edges resolvable apart), the
//! answer is the band as a coincident piece and the two lines bounding it as curves
//! ([`Intersection::Mixed`], as an extrusion partly in a plane gives its crease directrix,
//! PF1075); no crossing is traced inside it. Above the bar the crossing stands, and so it
//! does wherever the exact route is proved to resolve: where the thinner crescent between
//! the crossings parts the walls by more than twice the tolerance, so a point off both walls
//! decides its material (the coordinator's 12-06 ruling on boolean28's slice 1).
//!
//! In `a`'s cross-section (centre `0`, radius `r_a`; `b`'s centre `c`, radius `r_b`) the
//! points of `a`'s wall whose gap to `b`'s is `+- z` are where `a`'s circle meets the
//! circles of radius `r_b +- z` about `c` (closed form, the radical line). Each band end is
//! then placed midway between that point `p` and its foot on `b`, `m = c + u (r_b +- z / 2)`
//! with `u` the unit from `c` to `p`: `m` is `z / 2` from `b`'s wall along its normal and at
//! most `z / 2` from `a`'s (it is `z / 2` from `p`, on `a`), and both distances are measured
//! and carried as the curve's `near` with their rounding. The coincident piece is the band
//! between the two ends' angles on each wall, by the heights both extents share, split at
//! each wall's own seam.
//!
//! Two bars end to end share one height and no wall: there is no strip for a band to be one place
//! over, only the two rims, which cross at the crossing itself (PF12533). So a band needs a shared
//! height no thinner than the tolerance ([`shared_heights`]); with less the crossings stay plain,
//! at any distance of the axes.

use std::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use super::Contact::Transversal;
use super::clip::{Clip, FULL_TURN, Raw, Shape};
use super::coaxial::{Revolution, on_axis};
use super::overlap::{Map1, Span1, rectangles, spans};
use super::{IntersectionCurve, Overlap};

pub(super) mod planes;

/// The largest sine of the angle two walls cross at for which the band about the crossing
/// is read as one place: `2 / OBLIQUE`, stage 4's small-angle bar (scx-boolean's
/// `faceface::OBLIQUE`, 16, about 7 degrees), the coordinator's amended PF670 ruling. The
/// band is then at least `16 z` wide.
pub(crate) const SMALL_ANGLE_SINE: f64 = 2.0 / 16.0;

/// What [`bands`] makes of the crossings: the band pieces and the curves bounding them,
/// and the crossings left plain (indices into the crossings given).
pub(super) struct Banded {
    pub(super) overlaps: Vec<Overlap>,
    pub(super) curves: Vec<IntersectionCurve>,
    pub(super) plain: Vec<usize>,
}

/// The cross-section's 2D cross product.
fn cross(a: Point2, b: Point2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// `x` moved by whole turns into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    let t = x.rem_euclid(TAU);
    if t > PI { t - TAU } else { t }
}

/// The point of the circle `(0, r)` on the circle `(c, big)` on `q`'s side of the line
/// through `0` and `c`; `None` when the circles do not cross.
fn meet(r: f64, c: Point2, big: f64, q: Point2) -> Option<Point2> {
    let d = c.to_vec().length();
    if d == 0.0 {
        return None;
    }
    let u = c.to_vec() / d;
    // r^2 - big^2 as a product: exact enough where the two are close.
    let x = 0.5 * (d + (r - big) * (r + big) / d);
    let h2 = (r - x) * (r + x);
    if h2.is_nan() || h2 < 0.0 {
        return None;
    }
    let w = Point2::new(-u.y, u.x).to_vec() * h2.sqrt();
    let base = Point2::ORIGIN + u * x;
    let side = cross(c, q).signum();
    let p = if cross(c, base + w).signum() == side {
        base + w
    } else {
        base - w
    };
    Some(p)
}

/// The pieces of the angle interval `[lo, hi]` (unwrapped) inside the extent's angles
/// `around`: one piece, two where it straddles a whole turn's seam or both ends of a partial
/// extent; `None` where none of it falls inside. A band reaching past a face's extent is the
/// part of it on the face: no geometry lies beyond to part the walls (the coordinator's 12-08
/// PF2238 ruling; the band was the plain crossing before).
fn in_turn(lo: f64, hi: f64, around: [f64; 2]) -> Option<Vec<[f64; 2]>> {
    let [a0, a1] = around;
    let k = ((lo - a0) / TAU).floor();
    let (l, h) = (lo - k * TAU, hi - k * TAU);
    if a1 - a0 >= FULL_TURN {
        let end = a0 + TAU;
        return Some(if h <= end {
            vec![[l, h]]
        } else {
            vec![[l, end], [a0, h - TAU]]
        });
    }
    // `l` lies in `[a0, a0 + TAU)`: the band's turn before it may reach into the extent too.
    let pieces: Vec<[f64; 2]> = [l - TAU, l]
        .into_iter()
        .filter_map(|s| {
            let (x0, x1) = (s.max(a0), (s + (h - l)).min(a1));
            (x0 < x1).then_some([x0, x1])
        })
        .collect();
    (!pieces.is_empty()).then_some(pieces)
}

/// The angles on `a`'s wall (its own, as `around`) of the two extents' shared stretch: `a`'s
/// extent met with the angles `b`'s extent subtends from `a`'s axis (each point of `b`'s wall
/// seen along its ray from `a`'s axis, one to one since that axis lies inside `b`'s circle),
/// widened by the angles' rounding and the tilt's reach `delta` (seen from `a`'s axis, at
/// least `r2 - |c|` away) so it is never narrower than the faces share. `None` where both
/// extents are whole turns.
fn shared(
    ra: &Revolution,
    rb: &Revolution,
    r2: f64,
    c: Point2,
    delta: f64,
) -> Option<Vec<[f64; 2]>> {
    let full = |[x0, x1]: [f64; 2]| x1 - x0 >= FULL_TURN;
    if full(rb.around) {
        return (!full(ra.around)).then(|| vec![ra.around]);
    }
    let back = |xb: f64| {
        let (s, c) = fmath::sin_cos(xb);
        let p = ra.axes.local(rb.axes.point([r2 * c, r2 * s, 0.0]));
        fmath::atan2(p[1], p[0])
    };
    let [b0, b1] = rb.around;
    // `b`'s extent is under a whole turn, so each end lies within half a turn of its middle
    // seen from `a` (the axes `delta` apart, far less than the radii).
    let mid = back(0.5 * (b0 + b1));
    let (y0, y1) = (mid + wrap(back(b0) - mid), mid + wrap(back(b1) - mid));
    let near = r2 - c.to_vec().length();
    if near <= delta {
        return (!full(ra.around)).then(|| vec![ra.around]);
    }
    let pad = gamma(8) * (1.0 + y0.abs().max(y1.abs())) + 2.0 * delta / near;
    in_turn(y0.min(y1) - pad, y0.max(y1) + pad, ra.around)
}

/// The radial gap from `a`'s wall at angle `x` to `b`'s wall: `|r1 u(x) - c| - r2`.
fn gap(r1: f64, r2: f64, c: Point2, x: f64) -> f64 {
    let (s, k) = fmath::sin_cos(x);
    (Point2::new(r1 * k, r1 * s) - c).length() - r2
}

/// The least, over the crescents (the stretches of one sign of [`gap`]) the angles `over`
/// meet, of the widest the walls part within `over` there. The gap runs monotone between the
/// angle of `c` and its opposite, so within each piece of `over` it is widest at a piece end
/// or at one of those two; each crescent holds one of the two, so every crescent `over` meets
/// has a candidate in it.
///
/// A candidate whose gap is within `slack` of zero lies on a crossing as far as the closed
/// forms tell, and joins neither crescent. `slack` is what [`resolved`] already takes off
/// every parting: the closed forms' rounding ([`rounding_of`]) and the tilt's reach `delta`
/// (the gap read in one cross-section moves by up to `delta` over the heights). A face
/// trimmed at the crossing has its box end there, and the gap's sign at that end is noise:
/// - row PF2755: the hole wall of a screw 2.2e-5 off its hole, cut at the crossing, met the
///   shank's other crescent by 2e-16 (the rounding) and read unresolved, so the check read
///   the exact crossings as a band and listed the body's own walls as crossing;
/// - row PF2766: with the shank tilted by 1e-10 to 1e-8, the shared stretch (the faces'
///   boxes, padded by `2 delta / near`) ends up to 1e-7 rad past the section's crossing,
///   where the walls part by up to 2e-12 in the other crescent: under the tilt's reach (6e-10
///   to 6e-8), and the same listing followed.
///
/// Since the gap is monotone between candidates, the part of a crescent a piece holds past
/// such an end parts by no more than that end's gap, no more than [`resolved`] discounts
/// anyway. Where no candidate is off the crossing the widest is that within-slack gap,
/// never resolved.
fn parting_over(r1: f64, r2: f64, c: Point2, over: &[[f64; 2]], slack: f64) -> f64 {
    let xc = fmath::atan2(c.y, c.x);
    // The widest |gap| met on each sign: `(outside, inside)`, `None` where unmet.
    let (mut out, mut inn): (Option<f64>, Option<f64>) = (None, None);
    // The widest gap read on a crossing (within the slack).
    let mut on: f64 = 0.0;
    for &[x0, x1] in over {
        let extremes = [xc, xc + PI]
            .into_iter()
            .map(|x| x0 + (x - x0).rem_euclid(TAU))
            .filter(|&x| x <= x1);
        for x in [x0, x1].into_iter().chain(extremes) {
            let g = gap(r1, r2, c, x);
            if g.abs() <= slack {
                on = on.max(g.abs());
                continue;
            }
            let w = if g < 0.0 { &mut inn } else { &mut out };
            *w = Some(w.map_or(g.abs(), |m| m.max(g.abs())));
        }
    }
    if out.is_none() && inn.is_none() {
        return on;
    }
    [out, inn]
        .into_iter()
        .flatten()
        .fold(f64::INFINITY, f64::min)
}

/// The rounding of the cross-section's closed forms (the band ends' and the parting's).
fn rounding_of(r1: f64, r2: f64, c: Point2) -> f64 {
    gamma(8) * (r1 + r2 + c.to_vec().length())
}

/// Whether the exact crossing route resolves the pair (the coordinator's 12-06 ruling on
/// boolean28's slice 1): it decides the material of the crescents between the crossings at
/// a point off both walls by more than the tolerance, so only where the thinner crescent
/// parts the walls by more than `2 tol` somewhere. Its widest parting is `|c| - |r_a - r_b|`
/// (the centres' offset less the radii's difference), less the tilt's reach `delta` along
/// the axes and the rounding. Where that is proved, every crossing stays plain and exact (as
/// on main, the #24064 screws and SolidCraft #1984); otherwise every point of the thinner
/// crescent is within the tolerance of a wall, and the band answers.
///
/// The parting is read over the faces' `shared` angles where they are no whole turn
/// ([`shared`]; the coordinator's 12-08 PF2238 ruling): outside them no geometry exists to
/// part, so each crescent the shared stretch meets must part by more than `2 tol` within it
/// ([`parting_over`]). That only ever lowers the whole circles' parting: a whole turn reads
/// as before.
fn resolved(
    r1: f64,
    r2: f64,
    c: Point2,
    tol: f64,
    delta: f64,
    shared: Option<&[[f64; 2]]>,
) -> bool {
    let rounding = rounding_of(r1, r2, c);
    let parting = c.to_vec().length() - (r1 - r2).abs() - delta - rounding;
    let over = shared.map_or(f64::INFINITY, |over| {
        parting_over(r1, r2, c, over, rounding + delta) - delta - rounding
    });
    parting.min(over) > 2.0 * tol
}

/// The two ends of the band about crossing `q` (module docs), each midway between `a`'s
/// point at gap `+- z` and its foot on `b`, with its distance off the walls; `None` where the
/// crossing stays plain: above the small-angle bar, or walls facing apart there (two
/// cylinders side by side, overlapping by a hair: the touching closed forms downstream take
/// them; PF670 scope: the band is for walls lying along each other, one inside the other).
fn ends(
    r1: f64,
    r2: f64,
    c: Point2,
    q: Point2,
    tol: f64,
    rounding: f64,
) -> Option<[(Point2, f64); 2]> {
    let na = q.to_vec() / r1;
    let nb = (q - c) / r2;
    let sine = (na.x * nb.y - na.y * nb.x).abs();
    let facing = na.x * nb.x + na.y * nb.y > 0.0;
    if sine > SMALL_ANGLE_SINE || !facing {
        return None;
    }
    let mut out = Vec::with_capacity(2);
    for s in [1.0, -1.0] {
        let p = meet(r1, c, r2 + s * tol, q)?;
        let u = (p - c).normalized()?;
        let m = c + *u * (r2 + 0.5 * s * tol);
        let near = (m.to_vec().length() - r1)
            .abs()
            .max(((m - c).length() - r2).abs())
            + rounding;
        out.push((m, near));
    }
    let [e0, e1] = out[..] else { return None };
    Some([e0, e1])
}

/// The band between ends `m0` and `m1` about the crossing `q`, in the angles `ang` gives,
/// unwrapped about the crossing's angle: `(lo, hi)`.
fn span(ang: &dyn Fn(Point2) -> f64, q: Point2, m0: Point2, m1: Point2) -> (f64, f64) {
    let aq = ang(q);
    let (x0, x1) = (aq + wrap(ang(m0) - aq), aq + wrap(ang(m1) - aq));
    (x0.min(x1), x0.max(x1))
}

/// The heights both extents share, on each wall; `None` where that is undecided. A wall's
/// strip thinner than the tolerance is no band: two bars end to end, or past each other's ends by
/// less than the tolerance, meet in their rims alone.
fn shared_heights(ra: &Revolution, rb: &Revolution, tol: f64, delta: f64) -> Option<Vec<Span1>> {
    let (shift, _) = on_axis(&ra.axes, rb.axes.o);
    let height = Map1 {
        s: rb.axes.z.dot(ra.axes.z).signum(),
        shift,
        turns: false,
    };
    spans(ra.along, rb.along, height, tol, tol + delta)
}

/// Whether one of the `heights` two walls share ([`shared_heights`]) is a strip of them, no
/// thinner than the tolerance.
fn a_strip(heights: &[Span1], tol: f64) -> bool {
    heights.iter().any(|s| s.width() >= tol)
}

/// Whether `p`, a point of `a`'s cross-section (in `a`'s axes) on both walls, lies in a band
/// [`bands`] makes of the same crossings: the pair shares [a strip](a_strip) of its walls and is not
/// [`resolved`], and `p`'s angle on `a` is within the band about a crossing under the bar. An edge of either wall crossing the
/// other wall there meets it at no determined place: the walls are one surface over the band
/// (PF670 edge-level R2, the coordinator's 12-06 ruling for boolean48's slice 2).
pub(super) fn holds(
    (ra, r1): (&Revolution, f64),
    (rb, r2): (&Revolution, f64),
    c: Point2,
    crossings: &[Point2],
    tol: f64,
    delta: f64,
    p: Point2,
) -> bool {
    if !shared_heights(ra, rb, tol, delta).is_some_and(|h| a_strip(&h, tol)) {
        return false;
    }
    if resolved(
        r1,
        r2,
        c,
        tol,
        delta,
        shared(ra, rb, r2, c, delta).as_deref(),
    ) {
        return false;
    }
    let rounding = rounding_of(r1, r2, c);
    let angle_a = |x: Point2| fmath::atan2(x.y, x.x);
    crossings.iter().any(|&q| {
        let Some([(m0, _), (m1, _)]) = ends(r1, r2, c, q, tol, rounding) else {
            return false;
        };
        let (lo, hi) = span(&angle_a, q, m0, m1);
        let aq = angle_a(q);
        let x = aq + wrap(angle_a(p) - aq);
        lo <= x && x <= hi
    })
}

/// The bands of two cylinders whose axes are parallel within the tolerance (`delta` the
/// tilt's reach), `crossings` the meeting points of their cross-sections (in `a`'s axes,
/// `c` `b`'s centre there): module docs. `None` where the heights both extents share are
/// undecided (every crossing then stays plain, as before).
pub(super) fn bands(
    (a, ra, r1): (&Surface, &Revolution, f64),
    (b, rb, r2): (&Surface, &Revolution, f64),
    c: Point2,
    crossings: &[Point2],
    clip: &Clip<'_>,
    tol: f64,
    delta: f64,
) -> Option<Banded> {
    let mut out = Banded {
        overlaps: Vec::new(),
        curves: Vec::new(),
        plain: Vec::new(),
    };
    let mut vs: Option<Vec<Span1>> = None;
    let za = ra.axes.z;
    let angle_a = |p: Point2| fmath::atan2(p.y, p.x);
    let angle_b = |p: Point2| {
        let l = rb.axes.local(ra.axes.point([p.x, p.y, 0.0]));
        fmath::atan2(l[1], l[0])
    };
    // The exact route resolves the pair, or the band answers ([`resolved`]).
    let rounding = rounding_of(r1, r2, c);
    if resolved(
        r1,
        r2,
        c,
        tol,
        delta,
        shared(ra, rb, r2, c, delta).as_deref(),
    ) {
        out.plain.extend(0..crossings.len());
        return Some(out);
    }
    for (i, &q) in crossings.iter().enumerate() {
        let Some([(m0, n0), (m1, n1)]) = ends(r1, r2, c, q, tol, rounding) else {
            out.plain.push(i);
            continue;
        };
        let span_of = |ang: &dyn Fn(Point2) -> f64| span(ang, q, m0, m1);
        let (lo, hi) = span_of(&angle_a);
        let Some(on_a) = in_turn(lo, hi, ra.around) else {
            out.plain.push(i);
            continue;
        };
        let (blo, bhi) = span_of(&angle_b);
        let Some(on_b) = in_turn(blo, bhi, rb.around) else {
            out.plain.push(i);
            continue;
        };
        if vs.is_none() {
            vs = Some(shared_heights(ra, rb, tol, delta)?);
        }
        let heights = vs.as_deref().unwrap_or(&[]);
        if heights.is_empty() {
            // The extents share no heights: nothing of the pair meets here.
            continue;
        }
        if !a_strip(heights, tol) {
            out.plain.push(i);
            continue;
        }
        // `a`'s band, cut where either wall's seam falls in it; each cut's angle on `b` is
        // the angle of `a`'s point there, put in `b`'s pieces.
        let point_a = |x: f64| {
            let (s, c) = fmath::sin_cos(x);
            Point2::new(r1 * c, r1 * s)
        };
        let b_cuts: Vec<f64> = on_b.iter().flat_map(|&[x0, x1]| [x0, x1]).collect();
        let mut cuts: Vec<f64> = on_a.iter().flat_map(|&[x0, x1]| [x0, x1]).collect();
        // Map `b`'s piece ends back onto `a` by the angle of `b`'s point there seen from `a`.
        let back = |xb: f64| {
            let (s, c) = fmath::sin_cos(xb);
            let lb = [r2 * c, r2 * s, 0.0];
            let p = ra.axes.local(rb.axes.point(lb));
            fmath::atan2(p[1], p[0])
        };
        for &xb in &b_cuts {
            let xa = back(xb);
            for &[x0, x1] in &on_a {
                let t = x0 + (xa - x0).rem_euclid(TAU);
                if x0 < t && t < x1 {
                    cuts.push(t);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        // `b`'s angle of `a`'s point at `x`, unwrapped about `near`.
        let b_of = |x: f64, near: f64| near + wrap(angle_b(point_a(x)) - near);
        let mut us = Vec::new();
        for w in cuts.windows(2) {
            let &[x0, x1] = w else { continue };
            if !on_a.iter().any(|&[l, h]| l <= x0 && x1 <= h) || x1 <= x0 {
                continue;
            }
            // The piece's middle placed in `b`'s pieces, its ends about it.
            let raw = angle_b(point_a(0.5 * (x0 + x1)));
            let Some(mid) = on_b.iter().find_map(|&[l, h]| {
                let t = l + (raw - l).rem_euclid(TAU);
                (t <= h).then_some(t)
            }) else {
                continue;
            };
            us.push(Span1 {
                a: [x0, x1],
                b: [b_of(x0, mid), b_of(x1, mid)],
            });
        }
        out.overlaps.extend(rectangles(a, b, &us, heights)?);
        for (m, near) in [(m0, n0), (m1, n1)] {
            let raw = Raw::new(
                Shape::Line {
                    o: ra.axes.point([m.x, m.y, 0.0]),
                    d: za,
                },
                Transversal,
            );
            let mut curves = Vec::new();
            let mut points = Vec::new();
            clip.clip(vec![raw], &mut curves, &mut points)?;
            for mut k in curves {
                k.near = Length::from_mm(near);
                debug_assert!(matches!(k.curve, Curve::Line(_)));
                out.curves.push(k);
            }
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Cylinder;

    use super::*;

    #[test]
    fn the_band_ends_are_where_the_gap_is_the_tolerance() {
        // Two unit circles 1e-3 apart: a's points at gap 1e-5 to b.
        let c = Point2::new(0.0, -1e-3);
        let q = Point2::new(1.0, -5e-4);
        for s in [1.0, -1.0] {
            let p = meet(1.0, c, 1.0 + s * 1e-5, q).unwrap();
            assert!((p.to_vec().length() - 1.0).abs() < 1e-14);
            assert!(((p - c).length() - 1.0 - s * 1e-5).abs() < 1e-14);
            assert!(p.x > 0.0);
        }
    }

    #[test]
    fn a_band_across_a_whole_turns_seam_is_two_pieces() {
        assert_eq!(in_turn(-0.1, 0.1, [0.0, TAU]).unwrap().len(), 2);
        assert_eq!(in_turn(1.0, 1.2, [0.0, TAU]).unwrap().len(), 1);
        assert!(in_turn(2.0, 2.2, [0.0, 1.1]).is_none());
    }

    #[test]
    fn a_band_past_a_partial_extent_is_its_part_on_the_face() {
        // The 12-08 PF2238 ruling: the band is clipped to the face, no longer refused.
        assert_eq!(in_turn(1.0, 1.2, [0.0, 1.1]).unwrap(), vec![[1.0, 1.1]]);
        let [[l, h]] = in_turn(-0.1, 0.1, [0.0, 1.1]).unwrap()[..] else {
            panic!("one piece")
        };
        assert!(l == 0.0 && (h - 0.1).abs() < 1e-15, "{l} {h}");
        // Wider than the extent: the whole extent.
        assert_eq!(in_turn(0.9, 2.0, [1.0, 1.5]).unwrap(), vec![[1.0, 1.5]]);
        // Over both ends of a partial extent across the seam.
        let both = in_turn(0.5, 0.5 + TAU - 0.1, [0.0, 1.0]).unwrap();
        assert_eq!(both.len(), 2);
    }

    #[test]
    fn the_parting_over_a_stretch_is_read_per_crescent() {
        // Equal unit circles 1e-3 apart along y cross where sin x = 5e-4, near 0 and pi.
        let c = Point2::new(0.0, 1e-3);
        let x = fmath::asin(5e-4);
        let whole = c.to_vec().length();
        // Over the whole turn each crescent parts by |c|.
        let all = parting_over(1.0, 1.0, c, &[[-PI, PI]], rounding_of(1.0, 1.0, c));
        assert!((all - whole).abs() < 1e-12, "{all}");
        // A stretch of 1e-6 about the crossing near 0: the walls part by about 5e-10 there.
        let sliver = parting_over(
            1.0,
            1.0,
            c,
            &[[x - 5e-7, x + 5e-7]],
            rounding_of(1.0, 1.0, c),
        );
        assert!(sliver < 1e-9, "{sliver}");
        // A stretch in one crescent only, far from the crossings: its own widest.
        let one = parting_over(1.0, 1.0, c, &[[1.0, 2.0]], rounding_of(1.0, 1.0, c));
        assert!((one - whole).abs() < 1e-9, "{one}");
    }

    #[test]
    fn a_stretch_ending_on_a_crossing_meets_only_its_own_crescent() {
        // A hole wall cut at its crossings with a shank 2.2 zones off (PF2755): the stretch
        // runs from crossing to crossing over the crescent that parts by 2.2 zones, its ends a
        // rounding past each crossing as a face's box may be.
        let (r, d, tol) = (1.5, 2.2e-5, 1e-5);
        let c = Point2::new(0.0, -d);
        let q = fmath::asin(-0.5 * d / r);
        let rounding = rounding_of(r, r, c);
        for slack in [0.0, 1e-15, 4e-15, -4e-15] {
            let over = [[q - slack, PI - q + slack]];
            let parting = parting_over(r, r, c, &over, rounding);
            assert!((parting - d).abs() < 1e-12, "{slack}: {parting}");
            assert!(resolved(r, r, c, tol, 0.0, Some(&over)), "{slack}");
        }
        // Reaching a thousandth of a radian into the other crescent meets it: the walls
        // part by about 2e-8 there, inside the band, so the pair is not resolved.
        let over = [[q - 1e-3, PI - q]];
        assert!(parting_over(r, r, c, &over, rounding) < 3e-8);
        assert!(!resolved(r, r, c, tol, 0.0, Some(&over)));
        // A stretch wholly on a crossing within the rounding parts by no more than it.
        let at = parting_over(r, r, c, &[[q, q]], rounding);
        assert!(at <= rounding, "{at}");
        assert!(!resolved(r, r, c, tol, 0.0, Some(&[[q, q]])));
    }

    #[test]
    fn a_stretch_ending_within_the_tilts_reach_of_a_crossing_meets_only_its_own_crescent() {
        // PF2766: the hole wall of a screw 2.2 zones off its hole, the shank tilted 1e-8
        // (reach 5.5e-8 over its extent): the stretch runs from the crossing near 0 to 1e-7
        // rad past the one near pi, where the walls part by 2e-12 in the other crescent.
        let (r, d, tol, delta) = (1.5, 2.196e-5, 1e-5, 5.5e-8);
        let c = Point2::new(0.0, d);
        let q = fmath::asin(0.5 * d / r);
        let rounding = rounding_of(r, r, c);
        let over = [[2.0 * q, PI - q + 1e-7]];
        let end = gap(r, r, c, over[0][1]);
        assert!(end > 100.0 * rounding && end < 1e-11, "{end}");
        let parting = parting_over(r, r, c, &over, rounding + delta);
        assert!((parting - d).abs() < 1e-12, "{parting}");
        assert!(resolved(r, r, c, tol, delta, Some(&over)));
        // Read with no tilt, that end meets the other crescent.
        assert!(parting_over(r, r, c, &over, rounding) <= end);
        assert!(!resolved(r, r, c, tol, 0.0, Some(&over)));
        // A stretch a hundredth of a radian into the other crescent, where the walls part by
        // 2e-7, past the tilt's reach, still meets it.
        let far = [[2.0 * q, PI - q + 1e-2]];
        assert!(!resolved(r, r, c, tol, delta, Some(&far)));
    }

    #[test]
    fn a_pair_resolved_over_its_circles_is_not_over_a_sliver_they_share() {
        let c = Point2::new(0.0, 1e-3);
        let x = fmath::asin(5e-4);
        let tol = 1e-7;
        assert!(resolved(1.0, 1.0, c, tol, 0.0, None));
        assert!(resolved(1.0, 1.0, c, tol, 0.0, Some(&[[-PI, PI]])));
        assert!(!resolved(
            1.0,
            1.0,
            c,
            tol,
            0.0,
            Some(&[[x - 5e-7, x + 5e-7]])
        ));
        // Never more resolved than over the whole circles.
        let near = Point2::new(0.0, 1.5e-7);
        assert!(!resolved(1.0, 1.0, near, tol, 0.0, None));
        assert!(!resolved(1.0, 1.0, near, tol, 0.0, Some(&[[1.0, 2.0]])));
    }

    #[test]
    fn a_band_needs_a_strip_of_both_walls() {
        // Two bars of radius 12, their axes 1.5 tolerances apart (PF12533): the crossing at a
        // quarter turn is in a band where they share the walls' height, and is the rims' own where
        // they stand end to end, or run past each other's ends by less than the tolerance.
        let (r, d, tol) = (12.0, 1.5e-5, 1e-5);
        let c = Point2::new(d, 0.0);
        let q = Point2::new(0.5 * d, r);
        let bar = |x: f64, lo: f64, hi: f64| {
            let f = Frame::new(Point3::new(x, 0.0, lo), Vec3::Z, Vec3::X).unwrap();
            let s =
                Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap());
            let e = Extent2d::from_bounds(0.0, 0.0, TAU * r, hi - lo).unwrap();
            Revolution::of(&s, &e).unwrap()
        };
        let a = bar(0.0, 0.0, 30.0);
        for (lo, banded) in [
            (30.0, false),
            (30.0 - 0.5 * tol, false),
            (30.0 + 0.5 * tol, false),
            (30.0 - 2.0 * tol, true),
            (0.0, true),
        ] {
            let b = bar(d, lo, 60.0);
            let at = holds((&a, r), (&b, r), c, &[q], tol, 0.0, q);
            assert_eq!(at, banded, "from {lo}");
        }
    }
}
