// Written for solidcorex. Apache-2.0.
//! Point welds at the resolution (PF2785, W2-1; Brett's sub-resolution ruling (a), (c)).
//!
//! Two solids a union joins that overlap by less than the resolution are one solid exactly,
//! through a neck `2 sqrt(2 R o)` across (`R` the pair's relative radius of curvature, `o` the
//! overlap): two balls of radius 5 overlapping by 1e-6 meet in a circle 2.2e-3 across. The
//! closed forms' one tangency rule (`scx_ssi::analytic`'s module docs) reads every lens no
//! deeper than the tolerance as one touch at its deepest point, so stage 4 would write a touch
//! there and the union would be two solids meeting at a point. What is under the resolution
//! there is the lens inside and the crevice outside, which the ruling's (a) closes.
//!
//! So where a union's pair is such a touch and the solids overlap there (`o` past rounding),
//! the pair is asked again on its two surfaces moved out of their material by half the reach
//! each (the tolerance within which the closed forms read two places as one,
//! [`Operands::coincidence`]): those cross by `o` plus the reach, past it, along one closed
//! curve, the weld, half the reach off each surface. Stage 4 takes that curve as the pair's
//! section in place of the touch, cut where it passes a seam of either face (a ball's pole
//! under the touch: [`crate::faceface`]'s `weld_seams`). The pieces of the two faces on the
//! touch's side of it (the lens and the crevice about it, every point within the reach of the
//! other surface) are in the other operand (`classify::welded`, which floods the band from
//! the curve and refuses it where it reaches the face's boundary), and those outside are as
//! before: the result is one solid, its faces meeting along the weld where they part by the
//! reach, the crevice closed at the resolution, its volume the exact union's and a band half
//! the reach deep round the neck. The weld's edge records its distance off each surface
//! ([`Weld::off`]): half the reach, exactly, since the moved surfaces are the faces' parallel
//! offsets, within the closed form's rounding; nothing is sampled.
//!
//! What is asked: a ball and a plane or two balls, read with the exact distance their own
//! kind has, each convex toward the other where they touch (a ball from outside; a plane
//! either way), and the moved pair answered by one circle crossing. Only those pairs cross in
//! a conic about a point touch once moved: a ball on a rod, two crossed rods or a ring
//! standing on a plate cross in a quartic, so a cylinder or a torus is not moved at all
//!. Anything else keeps its touch: a gap or an exact touch (`o` at or under
//! rounding: two solids exactly), a lens the resolution deep or deeper (welded strictly under
//! it), and every selection that is not a union's, including a union selected from a shared
//! merge (no pinch is read there; two solids meeting at the point, as before). Refused by name
//! ([`BooleanRefusal::ThinnerThanResolution`]): a weld whose curve a face's extent clips or
//! whose band reaches a boundary of its face (W2-2 offsets the body there), a weld whose
//! circle runs across a seam within the resolution of it, and welds whose
//! bands meet ([`apart`]: each band is marked alone, never chained through another);
//! [`BooleanRefusal::ShorterThanResolution`]: a weld whose circle crosses two seams less than
//! the reach apart, not at one place (the piece between them would be an edge that short).

use scx_brep::{Face, FaceId, FaceSide};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, Intersection};
use scx_surface::{Closed, Surface, UvMap};

use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::Operands;

/// Whether a union welds two solids whose surfaces stand apart at the touch by less than the
/// resolution (the gap side of the 12-10 sub-resolution ruling (a)). The moved surfaces cross
/// there too, by the reach less the gap, and the same curve and band close the gap. Off: the
/// gap side is not yet approved, so gaps and exact touches stay two solids.
const WELD_GAPS: bool = false;

/// A turn less the rounding of a closed conic's span.
const FULL_TURN: f64 = core::f64::consts::TAU - 1e-9;

/// A union's touch read as a weld (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Weld {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The touch the weld replaces: the deepest point of the lens.
    pub(crate) at: Point3,
    /// How far the solids overlap there (below 0 across a gap, [`WELD_GAPS`]).
    pub(crate) depth: f64,
    /// How far the weld's curve stands off `a`'s surface, then `b`'s: half the reach each by
    /// construction, with the rounding of the closed form (a bound, [`weld`]).
    pub(crate) off: [f64; 2],
    /// How far the weld's curve reaches from `at`: the band's radius.
    pub(crate) radius: f64,
    /// A bound on the rounding of [`Weld::radius`]: the closed form's and the frames' (the
    /// curve's standoff rounding) and that of the arithmetic reading the radius from them.
    pub(crate) rounding: f64,
}

impl Weld {
    /// An upper bound on the area of the crevice the weld closes (PF2819 plan A, the 12-10
    /// sub-resolution ruling (d)), in mm²: `pi (radius + |depth| + rounding)^2`, with the
    /// product's rounding. `at` is the lens's deepest point, inside each solid by up to
    /// `|depth|`, so its foot on either face's plane or ball lies within `|depth|` of it, and
    /// every point of the band within [`Weld::radius`] (its rounding [`Weld::rounding`]
    /// added) of `at`: within `radius + |depth| + rounding` of the foot, by the triangle
    /// inequality. The part of a plane or a ball within a distance `r` of one of its points
    /// is at most `pi r^2` in area (a disc on a plane; on a ball a cap, whose area is `pi`
    /// times the square of its chord from the pole to the rim, Archimedes). Measured from
    /// `at` itself the cap can be larger than `pi radius^2` (weld-review-5 (c)): a point
    /// `delta` inside a ball of radius `R` sees a cap of chord² `(r² - delta²) R / (R -
    /// delta)`. The gap the weld closes there is under the reach, so this times the
    /// resolution bounds the volume it adds.
    pub(crate) fn area(&self) -> f64 {
        let r = self.radius + self.depth.abs() + self.rounding;
        // Eight roundings: the sum's two (twice, squared), the product's three and `PI`'s own
        // (the f64 below pi).
        core::f64::consts::PI * r * r * (1.0 + scx_num::certified::gamma(8))
    }
}

/// The exact distance from `p` to `s`, positive out of `face`'s material, and whether `s`
/// curves away from the outside there (convex toward it). `None` for any kind but a plane and
/// a sphere: only those pairs cross in a conic about a point touch once moved (a plane and a
/// ball, two balls); a cylinder's or a torus's does not (a ball on a rod, two crossed rods, a
/// ring standing on a plate cross in a quartic), so they are not moved at all.
fn outside(face: Face<'_>, s: &Surface, p: Point3) -> Option<(f64, bool)> {
    // The surface's normal points out of the material where the face's front is void.
    let out = if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    };
    match s {
        Surface::Plane(k) => {
            let f = k.frame();
            Some((out * (p - f.origin()).dot(f.z().as_vec()), true))
        }
        Surface::Sphere(k) => {
            let f = k.frame();
            let d = (p - f.origin()).length() - k.radius().mm();
            let sense = out * k.sense().sign();
            Some((sense * d, sense > 0.0))
        }
        _ => None,
    }
}

/// The weld that takes the place of the pair's touch in `answer`, with the answer it gives
/// (the weld's curve, crossing, `near` its gap), or `answer` as it is with no weld (module
/// docs). `ua` and `ub` are the faces' uv boxes, `acc` their accuracies where they meet.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the pair where the weld's curve is clipped by
/// a face's extent (its band reaches the face's boundary); the moved surfaces' and the closed
/// forms' errors.
pub(crate) fn weld(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    [ua, ub]: [&scx_num::extent2d::Extent2d; 2],
    acc: [Option<Accuracy>; 2],
    answer: Intersection,
) -> Result<(Intersection, Option<Weld>), BooleanError> {
    let Intersection::Pieces { curves, points } = &answer else {
        return Ok((answer, None));
    };
    let [p] = points.as_slice() else {
        return Ok((answer, None));
    };
    if !curves.is_empty() || p.contact != Contact::Tangent {
        return Ok((answer, None));
    }
    let at = p.point;
    let [fa, fb] = faces;
    let (sa, sb) = (fa.surface(), fb.surface());
    if matches!((sa, sb), (Surface::Plane(_), Surface::Plane(_))) {
        return Ok((answer, None));
    }
    let (Some((da, ca)), Some((db, cb))) = (outside(fa, sa, at), outside(fb, sb, at)) else {
        return Ok((answer, None));
    };
    // The sum of the two distances is constant along the common normal through the touch,
    // so the overlap there is read exactly at the touch the closed form gives.
    let depth = -(da + db);
    // Strictly under the resolution (12-11 review): a lens the resolution deep keeps its
    // touch, as the pin keeps a gap of exactly the resolution open.
    let res = ops.a.resolution().zone().mm();
    let rounding = crate::guard::feet_rounding(faces, at);
    let overlap = depth > rounding;
    // The gap side: solids apart by under the resolution, welded across the gap. Off until
    // approved ([`WELD_GAPS`]).
    let gap_side = WELD_GAPS && depth < -rounding && -depth < res;
    if !(ca && cb) || !(overlap || gap_side) || depth >= res {
        return Ok((answer, None));
    }
    let gap = 0.5 * ops.coincidence(acc[0], acc[1]);
    let moved = |face: Face<'_>, s: &Surface, uv: &scx_num::extent2d::Extent2d| {
        let out = if face.shell(FaceSide::Front).region().is_solid() {
            -1.0
        } else {
            1.0
        };
        let (m, map): (Surface, UvMap) = match s {
            Surface::Plane(k) => k
                .offset(Length::from_mm(out * gap))
                .map(|(k, m)| (Surface::Plane(k), m)),
            Surface::Sphere(k) => k
                .offset(Length::from_mm(out * gap))
                .map(|(k, m)| (Surface::Sphere(k), m)),
            _ => return Ok(None),
        }
        .map_err(|_| {
            BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
                faces: [fa.id(), fb.id()],
            })
        })?;
        let box_ = scx_num::extent2d::Extent2d::hull([map.apply(uv.min()), map.apply(uv.max())]);
        Ok::<_, BooleanError>(box_.map(|b| (m, b)))
    };
    let (Some((ma, ea)), Some((mb, eb))) = (moved(fa, sa, ua)?, moved(fb, sb, ub)?) else {
        return Ok((answer, None));
    };
    let Closed::Solved(Intersection::Pieces {
        curves: mut moved_curves,
        points: moved_points,
    }) = ops.closed_form([&ma, &mb], [&ea, &eb], acc[0], acc[1])?
    else {
        return Ok((answer, None));
    };
    // The moved surfaces read tangent too (or answer more than one curve): the touch as it
    // was.
    if !moved_points.is_empty() || moved_curves.len() != 1 {
        return Ok((answer, None));
    }
    let Some(mut c) = moved_curves.pop() else {
        return Ok((answer, None));
    };
    if c.contact != Contact::Transversal {
        return Ok((answer, None));
    }
    // The circle's own frame and radius: the band's radius is read from them. A plane and a
    // ball, or two balls, cross in a circle or not at all.
    let (frame, semi) = match &c.curve {
        scx_curve::Curve::Circle(k) => (*k.frame(), k.radius().mm()),
        _ => return Ok((answer, None)),
    };
    if c.span.length() < FULL_TURN {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution {
                faces: [fa.id(), fb.id()],
            },
        ));
    }
    // The farthest the circle reaches from `at`: with `h` the height of `at` over the circle's
    // plane and `rho` its distance from the circle's axis, no point of a circle of radius
    // `semi` is farther than `hypot(h, rho + semi)`.
    let d = at - frame.origin();
    let h = d.dot(frame.z().as_vec());
    let rho = (d - frame.z().as_vec() * h).length();
    let radius = scx_num::fmath::hypot(h, rho + semi);
    // The circle lies on both moved surfaces, and a plane or a ball moved `gap` along its
    // normal is its parallel offset ([`outside`] admits no other kind), every point of which stands exactly `gap` off the face's own surface. So the
    // distance off each face is `gap` within the rounding of the closed form and of the
    // moved frames, at coordinates no larger than `at`'s plus `radius`: a bound, not a
    // measure (PF2785; no sample is taken).
    let inf = at.x.abs().max(at.y.abs()).max(at.z.abs()) + radius;
    let rounding = crate::guard::feet_rounding(faces, Point3::new(inf, inf, inf));
    let off = [gap + rounding; 2];
    // The radius's rounding: the circle's placement (its frame and radius, within the
    // closed form's `rounding`) and the 16 or so roundings reading `h`, `rho` and their
    // hypot from them, each relative to a length under `|d| + semi + radius`.
    let radius_rounding = rounding + scx_num::certified::gamma(16) * (d.length() + semi + radius);
    c.near = Length::from_mm(gap + rounding);
    c.pcurves = [None, None];
    Ok((
        Intersection::Pieces {
            curves: vec![c],
            points: Vec::new(),
        },
        Some(Weld {
            faces: [fa.id(), fb.id()],
            at,
            depth,
            off,
            radius,
            rounding: radius_rounding,
        }),
    ))
}

/// Refuses welds whose bands meet or come within `zone` of each other: each weld's
/// classification marks its own band alone, so bands that meet would be chained through
/// each other; read once, from where the stage put them.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the first weld's pair whose band meets
/// another's.
pub(crate) fn apart(welds: &[Weld], zone: f64) -> Result<(), BooleanError> {
    for (i, w) in welds.iter().enumerate() {
        for v in welds.get(i + 1..).unwrap_or_default() {
            if w.at.distance(v.at) <= w.radius + v.radius + zone {
                return Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { faces: w.faces },
                ));
            }
        }
    }
    Ok(())
}

/// The parameters at which `circle` passes the half-plane of the seam `edge` of `sphere`
/// (closed form, no sampling): a ball's seam is a meridian, the trace on the ball of the
/// half-plane through its axis toward the seam, and the foot of a point on the ball keeps that
/// half-plane (the foot runs along the ray from the centre). So where the weld's circle
/// crosses that plane, on the seam's side of the axis, its foot crosses the seam. With the
/// circle `c + U cos t + V sin t` (its frame's centre and the points at `0` and a quarter turn)
/// and the plane's normal `n` through the centre `o`, that is `a cos t + b sin t = -d` with
/// `a = n.U`, `b = n.V` and `d = n.(c - o)`: none, or the two roots `atan2(b, a) +- acos(-d /
/// hypot(a, b))`, equal where the circle grazes the plane. Each is returned in `span`. Which half-plane is the
/// seam's is read at the edge's middle, off the axis; a root on the other half is far from the
/// edge, and the caller's foot on the edge (which proves each crossing) drops it. `None` where
/// the edge's middle lies on the axis (a seam is a meridian, so never).
pub(crate) fn seam_crossings(
    circle: &scx_curve::Circle,
    span: scx_num::extent1d::Extent1d,
    sphere: &scx_surface::Sphere,
    edge_mid: Point3,
) -> Option<Vec<f64>> {
    use scx_num::fmath;
    let f = sphere.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let q = edge_mid - o;
    let radial = q - z * q.dot(z);
    let n = z.cross(radial).normalized()?.as_vec();
    let c = circle.frame().origin();
    let u = circle.point(0.0) - c;
    let v = circle.point(0.5 * core::f64::consts::PI) - c;
    let (a, b, d) = (n.dot(u), n.dot(v), n.dot(c - o));
    let h = fmath::hypot(a, b);
    if !h.is_finite() || h <= 0.0 || d.abs() > h {
        return Some(Vec::new());
    }
    let mid = fmath::atan2(b, a);
    let w = fmath::acos((-d / h).clamp(-1.0, 1.0));
    let into = |t: f64| {
        let turns = ((span.min() - t) / core::f64::consts::TAU).ceil();
        t + turns * core::f64::consts::TAU
    };
    Some(vec![into(mid - w), into(mid + w)])
}
