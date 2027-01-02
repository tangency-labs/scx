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
//! standing on a plate cross in a quartic, so a cylinder or a torus is not moved at all.
//! Anything else keeps its touch: a gap or an exact touch (`o` at or under
//! rounding: two solids exactly), a lens deeper than the resolution (welded at it and under
//! it, as the pin welds a ball sunk exactly the resolution into a block, PF2958), and every selection that is not a union's, including a union selected from a shared
//! merge (no pinch is read there; two solids meeting at the point, as before).
//!
//! Under the resolution, never refused (PF3421, Brett's 12-12 sub-resolution rule): a weld
//! whose circle runs across a ball's seam and back within the coincidence of it is held at
//! the touch, the neck removed, named and recorded ([`Welded::Held`]); one whose circle
//! crosses the two balls' seams less than the reach apart is built, the circle's piece between
//! the crossings gone into one point, named and recorded (`faceface`'s `weld_seams`). A
//! plane on a torus's outer half (PF3553), which cannot be moved into a conic, is held the
//! same way, the neck bounded by the ball that holds the torus at the touch ([`torus_ball`]);
//! a neck reaching a rim of either face is refused as a clipped weld is. So is a plane face
//! whose extent clips that touch out while its rim comes within the neck's reach
//! ([`clipped_torus_touch`]): the torus crosses the face beside it under the resolution.
//! A weld whose circle a plane face's extent clips at one straight square edge (a right
//! dihedral) to another plane's face (a ball's touch near or on a block's edge, PF4075) is
//! built across the edge: the neighbour is moved too, and its arc with the moved ball is the
//! weld's other half ([`Beside`]). So is a ball whose touch lies just past such an edge,
//! off the face, while its lens still reaches back over the edge (PF4146,
//! [`clipped_ball_touch`]): the pair answers empty, so the touch is read from the closed
//! forms, and the weld is made about it as about a touch on the face. Refused by name
//! ([`BooleanRefusal::ThinnerThanResolution`]; PF3939 owes them, each with no case yet built
//! clean): any other clip of a weld's curve by its face's extent (a convex edge at any other
//! angle, PF4147; a curved or concave neighbour, two edges, a band past the edge's ends), and
//! welds whose bands meet ([`apart`]: each band is marked alone, never chained through
//! another).

use scx_brep::{Edge, EdgeId, Face, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::line::nearest_on_segments;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{BallAtPlane, Contact, Intersection, IntersectionCurve, ball_at_plane};
use scx_surface::{Closed, Surface, UvMap};

use crate::contact::On;
use crate::error::{BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side, edge_foot, face_foot, recorded};
use crate::points::Point;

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
    /// Across a block's edge (PF4075): the neighbour's pair and its arc, the weld's other
    /// half.
    pub(crate) beside: Option<Beside>,
}

/// The other half of a weld across a convex edge of a plane's face (PF4075, [`weld`]): the
/// ball's face and the plane's neighbour across the edge, `a`'s then `b`'s, and the arc the
/// moved ball crosses the moved neighbour in, which takes that pair's sections' place.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Beside {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The arc.
    pub(crate) curve: IntersectionCurve,
    /// The edge between the two, where it only parts the plane (PF8416, [`seams_crossed`]).
    pub(crate) seam: Option<EdgeId>,
}

impl Weld {
    /// The face pairs whose sections are the weld's curves: its own, and its neighbour's
    /// across an edge ([`Beside`]).
    pub(crate) fn pairs(&self) -> impl Iterator<Item = [FaceId; 2]> + '_ {
        core::iter::once(self.faces).chain(self.beside.as_ref().map(|b| b.faces))
    }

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
        // PF3553: a torus's distance is the tube's about its core circle's nearest point; it
        // curves away from the outside in both directions only on its outer half (farther
        // from the axis than the core circle), where the tube and the parallel both bend
        // away from the normal. A torus is never moved ([`Welded::Held`] instead).
        Surface::Torus(k) => {
            let (rho, z) = torus_place(k, p);
            let d = scx_num::fmath::hypot(rho - k.major().mm(), z) - k.minor().mm();
            let sense = out * k.sense().sign();
            Some((sense * d, sense > 0.0 && rho > k.major().mm()))
        }
        _ => None,
    }
}

/// `p`'s distance from the axis of `k` and its height along it.
fn torus_place(k: &scx_surface::Torus, p: Point3) -> (f64, f64) {
    let f = k.frame();
    let q = p - f.origin();
    let z = q.dot(f.z().as_vec());
    ((q - f.z().as_vec() * z).length(), z)
}

/// PF3553: the radius of the ball about the point `at` of the torus `k`'s outer half that
/// holds the torus there: the torus is the core circle swept by a ball of its minor radius,
/// and every core point stands the same distance from the point of the axis where `at`'s
/// normal meets it, so the torus lies inside the ball about that point of radius that
/// distance plus the minor radius, tangent to it at `at` (Meusnier's sphere of the
/// parallel). `None` where the normal runs parallel to the axis (no such point).
fn torus_ball(k: &scx_surface::Torus, at: Point3) -> Option<f64> {
    let (rho, z) = torus_place(k, at);
    let (big, small) = (k.major().mm(), k.minor().mm());
    // The normal's share across the axis, `cos phi` of the tube angle.
    let across = (rho - big) / scx_num::fmath::hypot(rho - big, z);
    (across > 0.0).then(|| small + big / across)
}

/// PF3553: whether a rim edge of `faces` (one their loops use once: a seam, used twice, by one
/// face or by the two it parts, is not a rim) may come within `reach` of `p`: closed form for a line (the segment's distance) and a
/// circle (the whole circle's, no farther than its arc's); `true` for any other curve, which
/// is not read. `body` is the faces' operand. With `tube` (a segment and a reach), a line
/// must also come within that reach of the segment ([`neck_tube`]).
fn rim_within(
    body: &scx_brep::Brep,
    faces: &[Face<'_>],
    p: Point3,
    reach: f64,
    tube: Option<([Point3; 2], f64)>,
) -> bool {
    let mut uses: Vec<EdgeId> = faces
        .iter()
        .flat_map(|f| f.loops())
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .collect();
    uses.sort_unstable();
    let seams: Vec<EdgeId> = uses
        .array_windows::<2>()
        .filter(|[x, y]| x == y)
        .map(|[e, _]| *e)
        .collect();
    uses.dedup();
    uses.into_iter()
        .filter(|e| !seams.contains(e))
        .filter_map(|e| body.edge(e))
        .any(|e| match e.shape() {
            scx_brep::EdgeShape::Collapsed => false,
            scx_brep::EdgeShape::Curve { curve, interval } => match curve {
                scx_curve::Curve::Line(_) => {
                    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                    scx_num::line::distance_to_segment(p, a, b) <= reach
                        && tube.is_none_or(|(seg, r)| within(segments_apart([a, b], seg), r))
                }
                scx_curve::Curve::Circle(c) => {
                    let f = c.frame();
                    let q = p - f.origin();
                    let h = q.dot(f.z().as_vec());
                    let rho = (q - f.z().as_vec() * h).length();
                    scx_num::fmath::hypot(h, rho - c.radius().mm()) <= reach
                }
                _ => true,
            },
        })
}

/// PF3553: the neck of a plane overlapping the torus `k`'s outer half by `deep` at its
/// deepest point `at`, with its rounding: the neck lies inside the ball that holds the torus
/// at `at` ([`torus_ball`], radius `rho`), whose cap that deep is within `sqrt(2 rho deep)` of
/// `at`, a bound from the closed forms (nothing is sampled); and, for a plane face's line rims,
/// within the tube about the core arc ([`neck_tube`]), the ball being loose across the tube.
#[derive(Debug, Clone, Copy)]
struct Neck {
    /// The ball's bound, `sqrt(2 rho deep)`.
    radius: f64,
    /// The rounding of the lengths read.
    rounding: f64,
    /// The tube's segment and reach, with their rounding.
    tube: Option<([Point3; 2], f64)>,
}

impl Neck {
    /// `None` where no ball holds the torus at `at` (the normal along the axis).
    fn of(faces: [Face<'_>; 2], k: &scx_surface::Torus, at: Point3, deep: f64) -> Option<Self> {
        let rho = torus_ball(k, at)?;
        let radius = (2.0 * rho * deep).sqrt();
        let inf = at.x.abs().max(at.y.abs()).max(at.z.abs()) + radius;
        let rounding = crate::guard::feet_rounding(faces, Point3::new(inf, inf, inf));
        // The rounding of `rho`, the depth and the root: a few roundings of the lengths read.
        let rounding = rounding + scx_num::certified::gamma(16) * (rho + radius + inf);
        let tube = neck_tube(faces, k, deep).map(|(seg, r)| {
            (
                seg,
                r + rounding + scx_num::certified::gamma(16) * (r + inf),
            )
        });
        Some(Self {
            radius,
            rounding,
            tube,
        })
    }

    /// Whether a rim of `face` (of the operand `body`) may come within the neck about `at`:
    /// within the ball's bound, and a plane face's line rim within the tube's too.
    /// The rims are those of the stretch of the surface the face is a piece of
    /// ([`crate::mouth::sheet`]): over a seam that only parts it the solid goes on as it would
    /// unparted (PF8416).
    ///
    /// # Errors
    ///
    /// As [`crate::mouth::sheet`].
    // perf: a walk over the uses of the faces of each face's stretch.
    fn reaches_rim(
        &self,
        body: &scx_brep::Brep,
        face: Face<'_>,
        at: Point3,
    ) -> Result<bool, BooleanError> {
        let tube = self
            .tube
            .filter(|_| matches!(face.surface(), Surface::Plane(_)));
        let sheet = crate::mouth::sheet(body, face)?;
        Ok(rim_within(
            body,
            &sheet,
            at,
            self.radius + self.rounding,
            tube,
        ))
    }
}

/// PF3553: the neck of a plane overlapping the torus `k`'s outer half by `deep` (the depth
/// plus the reach, as the moved surfaces cross) at its deepest point `at` ([`Neck`]): its
/// ball's bound and rounding. `None` where no ball holds the torus there.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] where a rim of either face comes within the
/// neck's reach (a block's edge within the band of the touch): the torus crosses the face
/// beyond that rim within the resolution too, which a held touch keeps (`ShellsTouch`), as
/// for a ball's clipped circle. Refused as that is until the crossing is read too (PF3939).
fn torus_neck(
    ops: Operands<'_>,
    [fa, fb]: [Face<'_>; 2],
    k: &scx_surface::Torus,
    at: Point3,
    deep: f64,
) -> Result<Option<(f64, f64)>, BooleanError> {
    let Some(neck) = Neck::of([fa, fb], k, at, deep) else {
        return Ok(None);
    };
    if neck.reaches_rim(ops.a, fa, at)? || neck.reaches_rim(ops.b, fb, at)? {
        return Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution {
                faces: [fa.id(), fb.id()],
            },
        ));
    }
    Ok(Some((neck.radius, neck.rounding)))
}

/// PF3553: the tube about the core circle's arc that holds a plane's neck on a torus, a second
/// bound beside the ball's (which is loose across the tube: its radius is the parallel's,
/// `small + big / s`, where the tube bends by `small`). With `w` the plane's unit normal
/// pointing from the torus's centre out through the touch, `s` its share across the axis and
/// `e_r` that share's direction, the core point `c0 = big e_r` is the one nearest the plane,
/// and a core point `theta` round from it lies `big s (1 - cos theta)` farther. A point of the
/// plane within `small + delta` of the core circle (in the torus grown by `delta`, the neck
/// being `deep = depth + delta` deep) is within that of a core point at most `deep` farther
/// than `c0`, so `|theta| <= theta_m`, `1 - cos theta_m = deep / (big s)`; and its distance
/// across from that point's foot is at most `sqrt((small + delta)^2 - (small - depth)^2) <=
/// sqrt(deep (2 small + deep))`. The arc lies within its sagitta `deep / s` of its chord, and
/// the feet are a projection (no farther apart), so the neck lies within `sqrt(deep (2 small +
/// deep)) + deep / s` of the chord's feet on the plane: that segment and that reach. `None`
/// with no plane face, the normal along the axis, or the arc reaching round past a quarter turn.
/// Closed forms; nothing is sampled.
fn neck_tube(
    faces: [Face<'_>; 2],
    k: &scx_surface::Torus,
    deep: f64,
) -> Option<([Point3; 2], f64)> {
    let plane = faces.iter().find_map(|f| match f.surface() {
        Surface::Plane(p) => Some(*p.frame()),
        _ => None,
    })?;
    let (n, p0) = (plane.z().as_vec(), plane.origin());
    let f = k.frame();
    let (o, axis) = (f.origin(), f.z().as_vec());
    // `w` points from the torus's centre out through the touch: the plane lies along it.
    let w = if n.dot(p0 - o) >= 0.0 { n } else { n * -1.0 };
    let radial = w - axis * w.dot(axis);
    let s = radial.length();
    if s.is_nan() || s <= 0.0 {
        return None;
    }
    let (big, small) = (k.major().mm(), k.minor().mm());
    let e_r = radial * (1.0 / s);
    let e_t = axis.cross(e_r);
    let cos_m = 1.0 - deep / (big * s);
    if cos_m.is_nan() || cos_m <= 0.0 {
        return None;
    }
    let sin_m = (1.0 - cos_m * cos_m).sqrt();
    let foot = |c: Point3| c - n * n.dot(c - p0);
    let end = |side: f64| foot(o + e_r * (big * cos_m) + e_t * (side * big * sin_m));
    Some((
        [end(-1.0), end(1.0)],
        (deep * (2.0 * small + deep)).sqrt() + deep / s,
    ))
}

/// Whether a distance read as `apart` may be within `reach`: one that overflowed to NaN tells
/// nothing, so it may.
const fn within(apart: f64, reach: f64) -> bool {
    apart.is_nan() || apart <= reach
}

/// The distance between the segments `[a, b]` and `[c, d]`, by their nearest points: no less
/// than the true one but for rounding, and up to some 2e-8 of their length more where they are
/// all but parallel ([`nearest_on_segments`]). NaN where the squares of their lengths multiplied
/// overflow.
fn segments_apart([a, b]: [Point3; 2], [c, d]: [Point3; 2]) -> f64 {
    let [s, t] = nearest_on_segments([a, b], [c, d]);
    (a + (b - a) * s).distance(c + (d - c) * t)
}

/// PF3553: a plane face and a torus face whose touch is clipped off the plane face, where the
/// plane overlaps the torus's outer half past rounding and under the resolution: the face's
/// extent clipped out the touch at the deepest point (a block whose rim stands just beside
/// the touch), while the face may still cross the lens about it. The deepest point is the
/// torus's farthest along the plane face's inward normal `w`: its core circle's point
/// `big e_r` (`e_r` the unit radial part of `w`) moved `small w`, read with [`outside`]'s
/// exact distances as the touch is. The torus, the plane face, the deepest point, the depth
/// and the feet's rounding there, and whether the plane face is `a`'s; `None` for any other
/// pair or depth.
///
/// perf: a few closed-form lengths per plane-torus pair answered empty or with a touch left off
/// the faces.
fn clipped_dip<'f>(
    ops: Operands<'_>,
    faces: [Face<'f>; 2],
) -> Option<(scx_surface::Torus, Face<'f>, Point3, f64, f64, bool)> {
    let [fa, fb] = faces;
    let (sa, sb) = (fa.surface(), fb.surface());
    let (k, flat, plane, flat_a) = match (sa, sb) {
        (Surface::Torus(k), Surface::Plane(p)) => (*k, fb, p, false),
        (Surface::Plane(p), Surface::Torus(k)) => (*k, fa, p, true),
        _ => return None,
    };
    // Into the plane face's material: its normal points out where its front is void.
    let into = if flat.shell(FaceSide::Front).region().is_solid() {
        1.0
    } else {
        -1.0
    };
    let w = plane.frame().z().as_vec() * into;
    let f = k.frame();
    let axis = f.z().as_vec();
    let radial = w - axis * w.dot(axis);
    let s = radial.length();
    if s.is_nan() || s <= 0.0 {
        return None;
    }
    let at = f.origin() + radial * (k.major().mm() / s) + w * k.minor().mm();
    let ((da, ca), (db, cb)) = (outside(fa, sa, at)?, outside(fb, sb, at)?);
    let depth = -(da + db);
    let rounding = crate::guard::feet_rounding(faces, at);
    (ca && cb && depth > rounding && depth <= ops.a.resolution().zone().mm())
        .then_some((k, flat, at, depth, rounding, flat_a))
}

/// PF3553 (seam-subres-review-1): a union's plane face and torus face answered empty at a
/// touch clipped off the face ([`clipped_dip`]). The face still crosses the lens about the
/// touch wherever its rim comes within the neck's reach, and the torus crosses the block's
/// side face there too: built, the union was two solids meeting at a vertex
/// (`VertexNotManifold`) with no warning. Read as the touch on the face is ([`torus_neck`]:
/// refused `ThinnerThanResolution` where a rim is within the reach, PF3939 owing the build); a
/// face whose rim stays out of the reach is apart from the lens, as answered.
///
/// perf: a rim walk only where the pair overlaps under the resolution.
fn clipped_torus_touch(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    acc: [Option<Accuracy>; 2],
) -> Result<(), BooleanError> {
    let Some((k, _, at, depth, _, _)) = clipped_dip(ops, faces) else {
        return Ok(());
    };
    let gap = 0.5 * ops.coincidence(acc[0], acc[1]);
    torus_neck(ops, faces, &k, at, depth + 2.0 * gap).map(|_| ())
}

/// PF3553 (seam-subres-fix-2): the deepest point of a plane face and a torus face whose
/// touch is clipped off the plane face, by the closed forms (answered empty) or by stage 4's
/// place reading (the touch on or just past the face's rim) ([`clipped_dip`]), where the lens
/// about it, past
/// what the operands cannot tell apart (the feet's rounding and the faces' accuracies `acc`),
/// reaches into the plane face: a rim of that face comes within the lens's own neck
/// ([`Neck`], `deep` the depth with that rounding and those accuracies, not the reach a
/// union's weld moves the surfaces by). The section's touch reading leaves that piece of the
/// lens out as it leaves out the whole lens of a touch on the face, so it is named and
/// recorded as that is (`removed::lenses`, the 12-12 sub-resolution ruling: gone, never
/// silently); a union refuses first ([`clipped_torus_touch`]). The lens is convex (the outer
/// half curves away from the plane both ways), so with its middle off the face it meets the
/// face only across a rim. `None` where it stays off the face.
///
/// perf: a rim walk per such plane-torus pair that overlaps under the resolution.
pub(crate) fn clipped_torus_lens(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    acc: [Option<Accuracy>; 2],
) -> Result<Option<Point3>, BooleanError> {
    let Some((k, flat, at, depth, rounding, flat_a)) = clipped_dip(ops, faces) else {
        return Ok(None);
    };
    let own: f64 = acc.iter().flatten().map(|a| a.length().mm()).sum();
    if depth <= rounding + own {
        return Ok(None);
    }
    let Some(neck) = Neck::of(faces, &k, at, depth + rounding + own) else {
        return Ok(None);
    };
    let body = if flat_a { ops.a } else { ops.b };
    Ok(neck.reaches_rim(body, flat, at)?.then_some(at))
}

/// PF4146: the touch of a plane face and a ball face answered empty because the plane face's
/// extent clipped the touch out (the ball's point deepest into the plane's material lies just
/// past one of the face's straight edges), where the ball overlaps the plane there under the
/// resolution and its lens (the cap past the plane, `sqrt(depth (2 R - depth))` about the
/// touch's foot) still reaches back over that edge into the face: the ball overlaps the block
/// across the edge, which the touch reading left out (two solids overlapping, Full
/// `ShellsTouch`, unnamed). The pin builds the union one solid there. The touch, for
/// [`weld`] to weld across the edge as it welds a touch on the face beside it (PF4075,
/// [`Beside`]); `None` for any other pair, a depth at rounding or at the resolution, or a lens
/// that stays off the face or meets anything but one straight convex edge to a plane's face
/// ([`edge_beside`]). Decided from the closed forms before the pair's answer is written.
///
/// perf: a few closed-form lengths per plane-ball pair of a union answered empty, and an edge
/// walk of the plane face only where the ball overlaps the plane under the resolution.
fn clipped_ball_touch(ops: Operands<'_>, faces: [Face<'_>; 2]) -> Option<Point3> {
    let [fa, fb] = faces;
    let (sa, sb) = (fa.surface(), fb.surface());
    let (k, flat, plane, body) = match (sa, sb) {
        (Surface::Sphere(k), Surface::Plane(p)) => (k, fb, p, ops.b),
        (Surface::Plane(p), Surface::Sphere(k)) => (k, fa, p, ops.a),
        _ => return None,
    };
    // Into the plane face's material: its normal points out where its front is void.
    let into = if flat.shell(FaceSide::Front).region().is_solid() {
        1.0
    } else {
        -1.0
    };
    let w = plane.frame().z().as_vec() * into;
    let big = k.radius().mm();
    let at = k.frame().origin() + w * big;
    let ((da, ca), (db, cb)) = (outside(fa, sa, at)?, outside(fb, sb, at)?);
    let depth = -(da + db);
    let rounding = crate::guard::feet_rounding(faces, at);
    let told = ball_at_plane(
        k,
        plane,
        ops.coincidence(None, None),
        ops.a.resolution().zone().mm(),
    );
    if !(ca && cb && depth > rounding && matches!(told, BallAtPlane::Touch { .. })) {
        return None;
    }
    let lens = (depth * (2.0 * big - depth)).sqrt();
    // Past a seam that only parts the plane the touch is on the piece there, whose own pair
    // welds it (PF8416).
    edge_beside(body, flat, at, lens + rounding)
        .filter(|b| !b.seam)
        .map(|_| at)
}

/// What [`weld`] makes of a union's touch.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Welded {
    /// No weld: the touch is as it was (no overlap under the resolution, or a pair the weld
    /// does not move).
    No,
    /// The weld's curve takes the touch's place.
    Weld(Weld),
    /// The solids overlap under the resolution, but the weld's band cannot be built on these
    /// faces (PF3421, Brett's 12-12 sub-resolution rule: removed with a warning, never
    /// refused): its circle runs across a ball's seam within the coincidence of it
    /// ([`grazes_seam`]). The touch is kept, the two solids
    /// meeting at the point (the 12-12 ruling's (b): leftovers touching at a vertex build
    /// valid and warn), and the neck under the resolution that joined them is removed: the
    /// build names the pieces about the touch and records the weld's band
    /// ([`Weld::area`], `Removal::Collapsed`, as a dip's lens at a point, PF3435). Decided
    /// here from the closed form, before the pair's answer is written; not a retry.
    Held(Weld),
}

/// The weld that takes the place of the pair's touch in `answer`, with the answer it gives
/// (the weld's curve, crossing, `near` its gap), or `answer` as it is with no weld or a weld
/// held at the touch ([`Welded`], module docs). `ua` and `ub` are the faces' uv boxes, `acc`
/// their accuracies where they meet.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] where a face's surface cannot be moved, or the
/// weld's curve is clipped by a face's extent (its band reaches the face's boundary); the
/// moved surfaces' and the closed forms' errors.
pub(crate) fn weld(
    ops: Operands<'_>,
    faces: [Face<'_>; 2],
    [ua, ub]: [&Extent2d; 2],
    acc: [Option<Accuracy>; 2],
    answer: Intersection,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(Intersection, Welded), BooleanError> {
    let at = match &answer {
        Intersection::Pieces { curves, points } => {
            let [p] = points.as_slice() else {
                return Ok((answer, Welded::No));
            };
            if !curves.is_empty() || p.contact != Contact::Tangent {
                return Ok((answer, Welded::No));
            }
            p.point
        }
        Intersection::Empty => {
            clipped_torus_touch(ops, faces, acc)?;
            // PF4146: a ball's touch just past a plane face's straight edge, its lens still
            // reaching back over the edge: welded across it as a touch beside the edge is.
            let Some(at) = clipped_ball_touch(ops, faces) else {
                return Ok((answer, Welded::No));
            };
            at
        }
        _ => return Ok((answer, Welded::No)),
    };
    let [fa, fb] = faces;
    let (sa, sb) = (fa.surface(), fb.surface());
    if matches!((sa, sb), (Surface::Plane(_), Surface::Plane(_))) {
        return Ok((answer, Welded::No));
    }
    let (Some((da, ca)), Some((db, cb))) = (outside(fa, sa, at), outside(fb, sb, at)) else {
        return Ok((answer, Welded::No));
    };
    // The sum of the two distances is constant along the common normal through the touch,
    // so the overlap there is read exactly at the touch the closed form gives.
    let depth = -(da + db);
    // Under the resolution. A ball and a plane are not asked again (PF7694): the section gave a touch
    // because it proved their cap thinner than the zone ([`scx_ssi::analytic::ball_at_plane`]), and
    // the depth read here at the stored touch may round past it. At the zone they cross, and there
    // is no touch to weld.
    let res = ops.a.resolution().zone().mm();
    let rounding = crate::guard::feet_rounding(faces, at);
    let overlap = depth > rounding;
    // The gap side: solids apart by under the resolution, welded across the gap. Off until
    // approved ([`WELD_GAPS`]).
    let gap_side = WELD_GAPS && depth < -rounding && -depth < res;
    let reach = ops.coincidence(acc[0], acc[1]);
    let told = match (sa, sb) {
        (Surface::Sphere(k), Surface::Plane(p)) | (Surface::Plane(p), Surface::Sphere(k)) => {
            matches!(ball_at_plane(k, p, reach, res), BallAtPlane::Touch { .. })
        }
        _ => depth <= res,
    };
    if !(ca && cb) || !(overlap || gap_side) || !told {
        return Ok((answer, Welded::No));
    }
    let gap = 0.5 * ops.coincidence(acc[0], acc[1]);
    // PF3553 (Brett's 12-12 sub-resolution rule): a plane and a torus overlapping under the
    // resolution at a touch on the torus's outer half. Moved, they cross in a spiric oval,
    // not a conic, so no band is welded: the touch is held, the two solids meeting at the
    // point, and the neck under the resolution removed, named and recorded
    // ([`Welded::Held`]), as a weld the faces cannot hold. The neck lies inside the ball
    // that holds the torus at the touch ([`torus_ball`], radius `rho`), whose cap past the
    // plane moved out by the reach (`depth + 2 gap` deep, as the moved surfaces cross) is
    // within `sqrt(2 rho (depth + 2 gap))` of the touch: the band's radius, a bound from the
    // closed forms (nothing is sampled). A ball on a torus is not read (the two balls' lens
    // has no such cap): its touch stays as before.
    // perf: one closed-form bound per plane-torus touch of a union that overlaps under the
    // resolution; none elsewhere.
    let torus_plane = match (sa, sb) {
        (Surface::Torus(k), Surface::Plane(_)) | (Surface::Plane(_), Surface::Torus(k)) => Some(k),
        _ => None,
    };
    if let Some(k) = torus_plane {
        let Some((radius, rounding)) = torus_neck(ops, faces, k, at, depth + 2.0 * gap)? else {
            return Ok((answer, Welded::No));
        };
        let weld = Weld {
            faces: [fa.id(), fb.id()],
            at,
            depth,
            off: [gap + rounding; 2],
            radius,
            rounding,
            beside: None,
        };
        return Ok((answer, Welded::Held(weld)));
    }
    let refused = || {
        BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
            faces: [fa.id(), fb.id()],
        })
    };
    // A face's surface moved `gap` out of its material, over its uv box widened by `grow`
    // (a plane's uv is its frame's, in mm; only planes are widened, PF4075).
    let moved = |face: Face<'_>, s: &Surface, uv: &Extent2d, grow: f64| {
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
        .map_err(|_| refused())?;
        let uv = if grow > 0.0 {
            uv.expanded(grow).ok_or_else(refused)?
        } else {
            *uv
        };
        let box_ = Extent2d::hull([map.apply(uv.min()), map.apply(uv.max())]);
        Ok::<_, BooleanError>(box_.map(|b| (m, b)))
    };
    // The moved pair's one crossing, a circle: a plane and a ball, or two balls, cross in a
    // circle or not at all. `None` where they read tangent too or answer anything else.
    let cross = |s: [&Surface; 2], e: [&Extent2d; 2]| {
        let Closed::Solved(Intersection::Pieces { mut curves, points }) = ops.closed_form(
            s,
            e,
            acc[0],
            acc[1],
            // Moved surfaces: the faces' rims are not on them.
            scx_ssi::analytic::Rims::default(),
        )?
        else {
            return Ok::<_, BooleanError>(None);
        };
        if !points.is_empty() || curves.len() != 1 {
            return Ok(None);
        }
        Ok(curves.pop().filter(|c| {
            c.contact == Contact::Transversal && matches!(c.curve, scx_curve::Curve::Circle(_))
        }))
    };
    let (Some((ma, ea)), Some((mb, eb))) = (moved(fa, sa, ua, 0.0)?, moved(fb, sb, ub, 0.0)?)
    else {
        return Ok((answer, Welded::No));
    };
    let Some(mut c) = cross([&ma, &mb], [&ea, &eb])? else {
        return Ok((answer, Welded::No));
    };
    // The farthest a circle reaches from `at`, with its frame and radius: with `h` the height
    // of `at` over the circle's plane and `rho` its distance from the circle's axis, no point
    // of a circle of radius `semi` is farther than `hypot(h, rho + semi)`.
    let reach_of = |k: &IntersectionCurve| match &k.curve {
        scx_curve::Curve::Circle(k) => {
            let (frame, semi) = (*k.frame(), k.radius().mm());
            let d = at - frame.origin();
            let h = d.dot(frame.z().as_vec());
            let rho = (d - frame.z().as_vec() * h).length();
            Some((scx_num::fmath::hypot(h, rho + semi), d.length() + semi, *k))
        }
        _ => None,
    };
    let (mut radius, mut size, circle) = reach_of(&c).ok_or_else(refused)?;
    // A circle clipped by a face's extent: its band reaches the face's boundary. Where that
    // is a straight square edge of a plane's face to another plane's (a ball touching a
    // block's face near or on its edge, PF4075, W2-2), the block is moved too on that face:
    // the moved ball crosses the two moved planes in two arcs meeting at the moved edge, one
    // loop, the weld across the edge. Any other clip is refused by name (PF3939): a convex
    // edge at another angle (the arcs' ends miss each other by more than `gap`, PF4147), a
    // curved or concave neighbour, a band past the edge's ends, two edges. A
    // seam that only parts the plane is no such edge (PF8416, below).
    let mut beside = None;
    let mut over_seam = None;
    // The plane's face and box where the pair is a plane and a ball.
    let plane_first = matches!(sa, Surface::Plane(_));
    let flat = matches!(
        (sa, sb),
        (Surface::Plane(_), Surface::Sphere(_)) | (Surface::Sphere(_), Surface::Plane(_))
    )
    .then(|| {
        if plane_first {
            (fa, ua, ops.a)
        } else {
            (fb, ub, ops.b)
        }
    });
    let across = flat.and_then(|(pf, _, body)| edge_beside(body, pf, at, radius));
    // The closed form reads the face's box: a touch in the box and off the face, its circle clear
    // of every edge, is none of this pair's (the far triangle of a side parted by a diagonal).
    if across.is_none()
        && let Some((pf, _, _)) = flat
    {
        let side = if plane_first { Side::A } else { Side::B };
        if off_face(pf, side, at, radius, budget, stop)? {
            return Ok((answer, Welded::No));
        }
    }
    if let (Some((pf, pu, _)), Some(past)) = (flat, across.filter(|x| x.seam)) {
        // A seam that only parts the plane (PF8416): the plane runs on over it and so does the
        // circle, cut where it crosses the seam's line at any angle. The piece that holds the
        // touch welds, with the arc on the other for its half ([`Beside`]); on the seam itself
        // the first piece does.
        // perf: the neighbour pair's closed form, only where the neighbour holds the touch.
        let nb = past.face;
        let stands = (at - past.line.origin()).dot(past.into);
        if stands < 0.0 || (stands == 0.0 && nb.id() < pf.id()) {
            let nu = nb.uv_box().ok_or_else(refused)?;
            let (s, e) = if plane_first {
                ([nb.surface(), sb], [&nu, ub])
            } else {
                ([sa, nb.surface()], [ua, &nu])
            };
            let rims = scx_ssi::analytic::Rims::default();
            let theirs = ops.closed_form(s, e, acc[0], acc[1], rims)?;
            if matches!(&theirs, Closed::Solved(Intersection::Pieces { points, .. })
                if points.iter().any(|p| p.contact == Contact::Tangent))
            {
                return Ok((answer, Welded::No));
            }
        }
        let Some((mp, ep)) = moved(pf, pf.surface(), pu, 2.0 * radius)? else {
            return Err(refused());
        };
        let whole = if plane_first {
            cross([&mp, &mb], [&ep, &eb])?
        } else {
            cross([&ma, &mp], [&ea, &ep])?
        };
        let whole = whole
            .filter(|k| k.span.length() >= FULL_TURN)
            .ok_or_else(refused)?;
        match halves(&whole, &past).ok_or_else(refused)? {
            Halves::Mine => c = whole,
            Halves::Theirs => return Ok((answer, Welded::No)),
            Halves::Both(arcs) => {
                let [mine, theirs] = *arcs;
                beside = Some((nb.id(), theirs));
                over_seam = Some(past.edge);
                c = mine;
            }
        }
        (radius, size, _) = reach_of(&c).ok_or_else(refused)?;
    } else if c.span.length() < FULL_TURN {
        let (Some((pf, pu, _)), Some(past)) = (flat, across) else {
            return Err(refused());
        };
        let (nb, line, span) = (past.face, past.line, past.span);
        let nu = nb.uv_box().ok_or_else(refused)?;
        let (Some((mp, ep)), Some((mn, en))) = (
            moved(pf, pf.surface(), pu, gap)?,
            moved(nb, nb.surface(), &nu, gap)?,
        ) else {
            return Err(refused());
        };
        let (mball, eball) = if plane_first { (&mb, &eb) } else { (&ma, &ea) };
        let with_ball = |s: &Surface, e: &Extent2d| {
            if plane_first {
                cross([s, mball], [e, eball])
            } else {
                cross([mball, s], [eball, e])
            }
        };
        let main = with_ball(&mp, &ep)?;
        let side = with_ball(&mn, &en)?;
        let (main, side) = (main.ok_or_else(refused)?, side.ok_or_else(refused)?);
        if main.span.length() >= FULL_TURN || side.span.length() >= FULL_TURN {
            return Err(refused());
        }
        // The two arcs end where the three moved surfaces meet, at the moved edge: each end
        // of one within `gap` of an end of the other (any other clip of either lies on a box
        // side far past it), and each foot on the edge's line within the edge's span.
        let ends =
            |k: &IntersectionCurve| [k.curve.point(k.span.min()), k.curve.point(k.span.max())];
        let (me, se) = (ends(&main), ends(&side));
        let near = |p: Point3, q: Point3| (p - q).length() <= gap;
        let meet = (near(me[0], se[0]) && near(me[1], se[1]))
            || (near(me[0], se[1]) && near(me[1], se[0]));
        let on_edge = me.iter().all(|&p| {
            let t = (p - line.origin()).dot(line.direction()) / line.direction().length_squared();
            t > span.min() && t < span.max()
        });
        if !meet || !on_edge {
            return Err(refused());
        }
        let (r_main, s_main, _) = reach_of(&main).ok_or_else(refused)?;
        // The side arc is a short piece of a circle about as large as the ball: its own
        // reach, not its circle's.
        let (_, s_side, _) = reach_of(&side).ok_or_else(refused)?;
        let r_side = arc_reach(&side, at).ok_or_else(refused)?;
        radius = r_main.max(r_side);
        size = s_main.max(s_side);
        beside = Some((nb.id(), side));
        c = main;
    }
    // The circle lies on both moved surfaces, and a plane or a ball moved `gap` along its
    // normal is its parallel offset ([`outside`] admits no other kind), every point of which stands exactly `gap` off the face's own surface. So the
    // distance off each face is `gap` within the rounding of the closed form and of the
    // moved frames, at coordinates no larger than `at`'s plus `radius`: a bound, not a
    // measure (PF2785; no sample is taken). Across an edge (PF4075) an arc's ends run past
    // its face's boundary by up to `gap` too (to the moved neighbour), so up to `gap`
    // sqrt 2 off the face itself.
    let inf = at.x.abs().max(at.y.abs()).max(at.z.abs()) + radius;
    let rounding = crate::guard::feet_rounding(faces, Point3::new(inf, inf, inf));
    let stand = if beside.is_some() && over_seam.is_none() {
        gap * core::f64::consts::SQRT_2
    } else {
        gap
    };
    let off = [stand + rounding; 2];
    // The radius's rounding: the circle's placement (its frame and radius, within the
    // closed form's `rounding`) and the 16 or so roundings reading `h`, `rho` and their
    // hypot from them, each relative to a length under `|d| + semi + radius`.
    let radius_rounding = rounding + scx_num::certified::gamma(16) * (size + radius);
    let mut weld = Weld {
        faces: [fa.id(), fb.id()],
        at,
        depth,
        off,
        radius,
        rounding: radius_rounding,
        beside: None,
    };
    // A circle running across a ball's seam within the coincidence of it leaves a sliver of
    // the face between them thinner than that, which the band cannot hold; one passing a
    // ball's pole within the pole zone (the resolution's zone plus the reach, as
    // `faceface`'s `beside_pole` reads it) where the band cannot pass it ([`passes_pole`],
    // PF3970, PF3997). Either way the touch is held, the neck removed ([`Welded::Held`]).
    // perf: per ball face of the pair, one closed-form test per seam edge and per pole
    // vertex (a few products and a square root each), only where a weld is made.
    let pole_zone = res + 2.0 * gap;
    // The allowance the body's check gives a vertex of the circle against the pole's: the
    // zone, or the circle's own record where that is wider (`c.near` below).
    let coincident = res.max(stand + rounding);
    // The pcurve fit's tolerance: an end of a use within it of a ball's axis is taken to the
    // pole (`scx_surface`'s pole stretch fade), so a circle is cut at a pole only where its
    // point nearest the pole stands within it of the ball's axis ([`passes_pole`]).
    let approx = ops.a.resolution().approx().mm();
    let two_balls = matches!((sa, sb), (Surface::Sphere(_), Surface::Sphere(_)));
    if beside.is_none()
        && [(ops.a, fa), (ops.b, fb)].into_iter().any(|(body, f)| {
            (grazes_seam(body, f, &circle, 2.0 * gap)
                && !cut_at_pole(
                    body,
                    f,
                    &circle,
                    (res, 2.0 * gap, pole_zone),
                    radius_rounding,
                ))
                || passes_pole(
                    body,
                    f,
                    &circle,
                    (pole_zone, 2.0 * gap),
                    (approx, coincident, radius_rounding),
                    two_balls,
                )
        })
    {
        return Ok((answer, Welded::Held(weld)));
    }
    c.near = Length::from_mm(stand + rounding);
    c.pcurves = [None, None];
    if let Some((nb, mut side)) = beside {
        side.near = c.near;
        side.pcurves = [None, None];
        let faces = if matches!(sa, Surface::Plane(_)) {
            [nb, fb.id()]
        } else {
            [fa.id(), nb]
        };
        weld.beside = Some(Beside {
            faces,
            curve: side,
            seam: over_seam,
        });
    }
    Ok((
        Intersection::Pieces {
            curves: vec![c],
            points: Vec::new(),
        },
        Welded::Weld(weld),
    ))
}

/// The farthest the circle's piece `k` (over its span) reaches from `at` (PF4075, a weld's
/// side arc): the squared distance from `at` is `c + a cos t + b sin t` along it, greatest
/// at an end or at its turning angle where the span holds that, with the rounding of reading
/// it. `None` for any curve but a circle's.
fn arc_reach(k: &IntersectionCurve, at: Point3) -> Option<f64> {
    let scx_curve::Curve::Circle(c) = &k.curve else {
        return None;
    };
    let frame = c.frame();
    let r = c.radius().mm();
    let d = frame.origin() - at;
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec() * c.sense().sign());
    let (c0, a, b) = (d.dot(d) + r * r, 2.0 * r * d.dot(x), 2.0 * r * d.dot(y));
    let at_t = |t: f64| c0 + a * scx_num::fmath::cos(t) + b * scx_num::fmath::sin(t);
    let mut most = at_t(k.span.min()).max(at_t(k.span.max()));
    let top = scx_num::fmath::atan2(b, a);
    let turn = core::f64::consts::TAU;
    if top + ((k.span.min() - top) / turn).ceil() * turn <= k.span.max() {
        most = most.max(c0 + scx_num::fmath::hypot(a, b));
    }
    // each term's few roundings, relative to the largest of them
    let rounding = scx_num::certified::gamma(16) * (c0 + scx_num::fmath::hypot(a, b));
    Some((most + rounding).max(0.0).sqrt())
}

/// What lies across the edge a weld's circle crosses ([`edge_beside`]).
#[derive(Clone, Copy)]
struct Across<'b> {
    /// The face there, a plane's.
    face: Face<'b>,
    /// The edge.
    edge: EdgeId,
    /// The edge's line, and its parameter span.
    line: scx_curve::Line,
    span: scx_num::extent1d::Extent1d,
    /// The edge only parts the plane: `face` is its other piece.
    seam: bool,
    /// The unit direction in the plane, square to the line, into the face asked about.
    into: Vec3,
}

/// Whether `at` lies outside `face` with every edge farther than `radius` from it.
// perf: one point query per weld of a plane and a ball no edge crosses; the edges' feet only
// where that says outside.
fn off_face(
    face: Face<'_>,
    side: Side,
    at: Point3,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if face_foot(face, side, at, budget, stop)?.side != Some(UvSide::Outside) {
        return Ok(false);
    }
    for u in face.uses() {
        if edge_foot(u.edge(), side, at, radius, budget, stop)?
            .is_some_and(|f| f.distance <= radius)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where a weld's whole circle lies about a seam of its plane ([`halves`]).
enum Halves {
    /// On the face asked about alone.
    Mine,
    /// On the piece past the seam alone.
    Theirs,
    /// On both: the arc on the face, then the arc past the seam.
    Both(Box<[IntersectionCurve; 2]>),
}

/// The circle `k` cut where it crosses the line of the seam `past`, in closed form: with the
/// circle `o + r (x cos t + y sin t)` and `w` the direction into the face, its height over the
/// line is `d + h cos(t - f)`. `None` where a crossing lies off the seam's span (the circle runs
/// on past the seam's end, over another edge), or `k` is no circle.
fn halves(k: &IntersectionCurve, past: &Across<'_>) -> Option<Halves> {
    use scx_num::fmath;
    let scx_curve::Curve::Circle(c) = &k.curve else {
        return None;
    };
    let (frame, r) = (c.frame(), c.radius().mm());
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec() * c.sense().sign());
    let d = (frame.origin() - past.line.origin()).dot(past.into);
    let (a, b) = (r * x.dot(past.into), r * y.dot(past.into));
    let h = fmath::hypot(a, b);
    if d >= h {
        return Some(Halves::Mine);
    }
    if d <= -h {
        return Some(Halves::Theirs);
    }
    let (f, half) = (
        fmath::atan2(b, a),
        fmath::atan2(((h - d) * (h + d)).sqrt(), -d),
    );
    let turn = core::f64::consts::TAU;
    let arc = |from: f64, to: f64| {
        let back = (from / turn).floor() * turn;
        Some(IntersectionCurve {
            span: scx_num::extent1d::Extent1d::new(from - back, to - back)?,
            ..k.clone()
        })
    };
    let (mine, theirs) = (arc(f - half, f + half)?, arc(f + half, f - half + turn)?);
    let dir = past.line.direction();
    let on_seam = [mine.span.min(), mine.span.max()].into_iter().all(|t| {
        let t = (c.point(t) - past.line.origin()).dot(dir) / dir.length_squared();
        t > past.span.min() && t < past.span.max()
    });
    on_seam.then(|| Halves::Both(Box::new([mine, theirs])))
}

/// The face across the one straight edge of the plane face `pf` that a weld's circle about
/// `at`, reaching `radius` from it, crosses (PF4075): a plane's face, the edge convex (the
/// neighbour's outward normal turned away from `pf`'s inside) or a seam that only parts the
/// plane ([`crate::mouth::split_of`], PF8416). `None` where no such edge or more than one lies within `radius` of `at`,
/// or the neighbour is not a plane's or meets `pf` concave.
fn edge_beside<'b>(
    body: &'b scx_brep::Brep,
    pf: Face<'b>,
    at: Point3,
    radius: f64,
) -> Option<Across<'b>> {
    let mut found = None;
    for u in pf.uses() {
        let e = u.edge();
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (scx_curve::Curve::Line(line), interval) = (curve, interval) else {
            // A curved edge within the band: not this case.
            let p = curve.point(interval.min());
            let q = curve.point(interval.max());
            if (p - at).length().min((q - at).length()) <= radius {
                return None;
            }
            continue;
        };
        let dir = line.direction();
        let t = (at - line.origin()).dot(dir) / dir.length_squared();
        let foot = line.origin() + dir * t.clamp(interval.min(), interval.max());
        if (foot - at).length() > radius {
            continue;
        }
        if found.is_some() {
            return None;
        }
        let mut other = e.fins().filter(|f| f.face != pf.id());
        let nb = other.next().map(|f| f.face)?;
        if other.next().is_some() || e.fins().len() != 2 {
            return None;
        }
        found = Some((nb, *line, *interval, e, u.sense()));
    }
    let (nb, line, span, edge, sense) = found?;
    let nb = body.face(nb)?;
    let Surface::Plane(np) = nb.surface() else {
        return None;
    };
    let Surface::Plane(pp) = pf.surface() else {
        return None;
    };
    // A face lies left of its loops' uses, seen from its plane's normal.
    let into = (pp.frame().z().as_vec())
        .cross(line.direction() * sense.sign())
        .normalized()?
        .as_vec();
    let across = |seam| Across {
        face: nb,
        edge: edge.id(),
        line,
        span,
        seam,
        into,
    };
    if crate::mouth::split_of(body, edge, pf).ok()? {
        return Some(across(true));
    }
    // Outward normals: a plane's normal points out of the material where its front is void.
    let out = |f: Face<'_>| {
        if f.shell(FaceSide::Front).region().is_solid() {
            -1.0
        } else {
            1.0
        }
    };
    let n_out = np.frame().z().as_vec() * out(nb);
    // `pf`'s inside from the edge: its uv box's middle, off the edge's line.
    let mid = pf.uv_box()?.mid();
    let inside =
        pp.frame().origin() + pp.frame().x().as_vec() * mid.x + pp.frame().y().as_vec() * mid.y;
    let dir = line.direction();
    let t = (inside - line.origin()).dot(dir) / dir.length_squared();
    let into = inside - (line.origin() + dir * t);
    (n_out.dot(into) < 0.0).then(|| across(false))
}

/// The points a weld over a seam of its plane ([`Beside::seam`]) makes on that seam.
///
/// The circle's two crossings of it, where its arcs end: given, not found again from the arcs' open
/// ends, which a touch on the seam itself would take for its own dip's (a diagonal through the
/// touch on a ball's meridian: an edge of four fins).
///
/// Its crossing of a seam of the ball (a meridian) inside the weld's band. Both edges run within the coincidence of the
/// other's face there, neither crossing it at that place, so stage 2, which places edges on faces,
/// makes no point: the plane's seam lay on the ball across its seam uncut (`pcurve_loop_winds`).
/// Closed form: the line against the meridian's half-plane, proved on the meridian by its foot. A
/// place one of `points` holds already is left to it.
// perf: only where a weld runs over a seam: per seam of the ball one foot, a scan of the points.
pub(crate) fn seams_crossed(
    ops: Operands<'_>,
    points: &[Point],
    welds: &[Weld],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point>, BooleanError> {
    let mut out = Vec::new();
    for w in welds {
        let Some((beside, seam)) = w.beside.as_ref().and_then(|b| Some((b, b.seam?))) else {
            continue;
        };
        // The plane's side: the one whose face differs between the two pairs.
        let plane = if beside.faces[0] == w.faces[0] {
            Side::B
        } else {
            Side::A
        };
        let (ball, ball_face) = match plane {
            Side::A => (Side::B, w.faces[1]),
            Side::B => (Side::A, w.faces[0]),
        };
        let (Some(edge), Some(face)) = (ops.of(plane).edge(seam), ops.of(ball).face(ball_face))
        else {
            continue;
        };
        let (Surface::Sphere(sphere), scx_brep::EdgeShape::Curve { curve, interval }) =
            (face.surface(), edge.shape())
        else {
            continue;
        };
        let scx_curve::Curve::Line(line) = curve else {
            continue;
        };
        let point = |at, gap, t, theirs| {
            let mine = vec![On::Edge { edge: seam, t }];
            let theirs = vec![theirs];
            Point {
                at,
                anchor: None,
                gap,
                on: match plane {
                    Side::A => [mine, theirs],
                    Side::B => [theirs, mine],
                },
                tangent: false,
                banded: false,
                crossed: 0.0,
                inside: Vec::new(),
            }
        };
        let held = |at: Point3, reach: f64| {
            points
                .iter()
                .any(|p| !p.tangent && p.at.distance(at) <= reach + p.gap)
        };
        let mut uses: Vec<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        uses.sort_unstable();
        let meridians: Vec<Edge<'_>> = uses
            .array_windows::<2>()
            .filter(|[a, b]| a == b)
            .filter_map(|[a, _]| ops.of(ball).edge(*a))
            .collect();
        let dir = line.direction();
        let ends = beside.curve.span;
        for end in [ends.min(), ends.max()] {
            let at = beside.curve.curve.point(end);
            let t = (at - line.origin()).dot(dir) / dir.length_squared();
            let off = at.distance(line.origin() + dir * t);
            let theirs = face_foot(face, ball, at, budget, stop)?;
            let reach = ops.coincidence(recorded(edge.accuracy()), face.accuracy());
            if held(at, reach) || off.max(theirs.distance) > reach {
                continue;
            }
            let mut on = On::Face {
                face: face.id(),
                uv: theirs.uv,
            };
            let mut gap = off.max(theirs.distance);
            // Two seams along each other: the end is on both.
            for &meridian in &meridians {
                if let Some(foot) = edge_foot(meridian, ball, at, reach, budget, stop)?
                    && foot.distance <= reach
                {
                    let foot = foot.certified(meridian.id(), ball)?;
                    on = On::Edge {
                        edge: meridian.id(),
                        t: foot.t,
                    };
                    gap = gap.max(foot.distance);
                    break;
                }
            }
            out.push(point(at, gap, t, on));
        }
        let (o, z) = (sphere.frame().origin(), sphere.frame().z().as_vec());
        for &meridian in &meridians {
            let scx_brep::EdgeShape::Curve {
                curve: c,
                interval: span,
            } = meridian.shape()
            else {
                continue;
            };
            let q = c.point(span.mid()) - o;
            let Some(n) = z.cross(q - z * q.dot(z)).normalized() else {
                continue;
            };
            // A line along the half-plane gives no finite `t`, or one off the span.
            let t = n.as_vec().dot(o - line.origin()) / n.as_vec().dot(line.direction());
            if !(t > interval.min() && t < interval.max()) {
                continue;
            }
            let at = line.origin() + line.direction() * t;
            if at.distance(w.at) > w.radius {
                continue;
            }
            let reach = ops.coincidence(recorded(edge.accuracy()), recorded(meridian.accuracy()));
            if points.iter().any(|p| p.at.distance(at) <= reach + p.gap) {
                continue;
            }
            let Some(foot) =
                edge_foot(meridian, ball, at, reach, budget, stop)?.filter(|f| f.distance <= reach)
            else {
                continue;
            };
            let foot = foot.certified(meridian.id(), ball)?;
            let on = On::Edge {
                edge: meridian.id(),
                t: foot.t,
            };
            out.push(point(at, foot.distance, t, on));
        }
    }
    Ok(out)
}

/// Whether the weld's `circle` runs across a seam of `face` (a ball's) and back within
/// `reach` of the seam's half-plane: the piece of the face between the circle's stretch past
/// the seam and the seam is then a sliver no wider than `reach`, which the weld's band
/// cannot hold (PF3421: a ball's seam grazing the weld's circle, `thin_lens`'s
/// `a_weld_grazing_a_seam_...`; it was refused as thinner than the resolution when the band
/// was flooded). Closed form, as [`seam_crossings`]: with the circle `c + U cos t + V sin t`
/// and the seam's half-plane normal `n` through the ball's centre `o`, the circle's signed
/// distance from the plane is `d + a cos t + b sin t` (`a = n.U`, `b = n.V`, `d = n.(c -
/// o)`), between `d - h` and `d + h` (`h = hypot(a, b)`): where `|d| < h` it crosses the plane
/// and its stretch on the far side from `c` reaches `h - |d|` past it, at `t = atan2(b, a)`
/// (or opposite). Only where that farthest point lies on the seam's side of the axis (the
/// seam is a meridian, a half of the plane's trace).
///
/// A circle passing a pole along the seam's meridian (tangent to its plane there, or nearly,
/// without crossing it past the pole zone) is not held by this alone: which side of the
/// plane it lies on is rounding's, and the weld builds the same one solid on either (PF4471;
/// PF3997 review 2's refusal in one operand order was the imprint's, two copies of the pole's
/// vertex, not the side).
///
/// A face of any other kind, or a ball's face with no seam: false. `body` is the face's
/// operand.
fn grazes_seam(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    reach: f64,
) -> bool {
    use scx_num::fmath;
    let Surface::Sphere(sphere) = face.surface() else {
        return false;
    };
    let f = sphere.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let c = circle.frame().origin();
    let u = circle.point(0.0) - c;
    let v = circle.point(0.5 * core::f64::consts::PI) - c;
    seam_mids(body, face).into_iter().any(|mid| {
        let q = mid - o;
        let radial = q - z * q.dot(z);
        let Some(n) = z.cross(radial).normalized() else {
            return false;
        };
        let n = n.as_vec();
        let (a, b, d) = (n.dot(u), n.dot(v), n.dot(c - o));
        let h = fmath::hypot(a, b);
        let crosses = d.abs() < h && h - d.abs() <= reach;
        if !h.is_finite() || !crosses {
            return false;
        }
        // The farthest point past the plane, on the side away from `c`.
        let t = fmath::atan2(b, a) + if d > 0.0 { core::f64::consts::PI } else { 0.0 };
        (circle.point(t) - o).dot(radial) > 0.0
    })
}

/// Whether the weld's `circle` passes within `zone` of a pole of `face` (a ball's) that the
/// face holds (the vertex of a collapsed edge it uses) where the band cannot pass it
/// (PF3970, narrowed by PF3997). With the circle's centre `c`, axis `z` and radius `r`, a
/// point `q` stands `hypot(h, rho - r)` from it (`h = z.(q - c)`, `rho` its distance from
/// the axis): closed form, no sampling. Within the zone the circle is cut at the pole's foot
/// (`faceface`'s `beside_pole`), and each arc reaching the pole is written with its `u`
/// held over the stretch at the pole, as the body's check holds it (`pole_check`; the
/// pcurve fit's pole stretch, PF3997), so the weld builds one clean solid through or beside
/// the pole, the cut's vertex merged with the pole's or not. The band fails only where
/// - the pair is not two balls and the pole lies inside the circle as the ball's centre sees
///   it (nearer the axis than the rim's foot on the pole's sphere, `r R / hypot(k, r)` with
///   `k` the circle's plane's height over the centre, past `rounding`): the cap the weld
///   removes holds the pole within the zone of its rim (a ball on a block's face: the band's
///   flood runs out along the seam, or the loops close wrong, in every frame of the review
///   probe). Two balls build there (PF4085, as the pin builds them);
/// - the circle crosses the face's seam within `zone` of the pole while its cut stands past
///   `coincident` from the pole's vertex (not merged with it): the seam between the pole and
///   the crossing is a stub within the zone, which the band's flood reads past its box,
///   unless the circle reaches the pole inside it along the seam ([`reaches_pole_along_seam`],
///   PF4085: cut at the pole's vertex);
/// - the hold before PF3997 held it (the pole within `coincident` of the circle or inside
///   it, `rho <= r`, or the face's seam crossed anywhere), and
///   - the circle's point nearest the pole (where it is cut) stands from the ball's axis
///     past `approx` (the resolution's approximation tolerance, the pcurve fit's) less
///     `rounding`. Each arc's use is fitted with its end at the cut; an end within the fit's
///     tolerance of the axis is taken to the pole on the meridian it leaves by
///     (`scx_surface`'s pole stretch fade), so the use's end is the pole's vertex with no
///     move and the body's check reads it as it reads any use through the pole. Past the
///     tolerance the end keeps its own `u` and `v` and the writer moves it onto the pole's
///     vertex, widening the use's bound by its spans' box, past the stretch the check holds
///     (PF3997 review 2: a dog-leg read at R 0.5 in the frames moved far from the origin,
///     the end 4.8e-6 to 4.97e-6 off the axis read past the tolerance by the frame's
///     rounding).
///
///   This does not hold a pole inside the circle (past `rounding` inside the rim's foot) that
///   the circle reaches along the seam (PF4085): `faceface` cuts the circle at the pole's
///   vertex and the seam's lying stretch bounds the band. Nor does a circle through the pole
///   along the seam's meridian hold by itself (PF4471: `p` 1 a quarter turn from the seam,
///   which side of the seam's plane it passes on being rounding's): the weld builds the same
///   one solid either way, in both operand orders (the pin keeps a point touch there, the
///   topology the hold returns).
///
///   The circle stands the weld's gap off the ball, so a pole held by neither stands within
///   `hypot(gap, approx)` of it (`res / sqrt 2` at the gap `res / 2`), the reach the review
///   probe built clean in every frame.
///
/// - the pair is two balls (`two_balls`) and the pole lies outside the circle (`rho > r`,
///   not inside the rim's foot), past `coincident` from it but within `zone`, and the circle's point nearest it (where
///   `faceface`'s `pole_points` cuts it, within the body check's pole reach of the pole)
///   stands from the ball's axis past `approx` less `rounding` (PF4218). The fit cannot
///   take that end to the pole, and the check reads the arc's `u` turning there as a
///   dog-leg (`pole_check`; at R 0.5 two balls in every frame, at R 5 and 20 only where its
///   samples miss the turn). The pin (22ba5d37ce) holds every pair of balls overlapping
///   under the resolution at the touch, two solids meeting at the point, and so does this.
///   A ball on a plane is not held so: the pin builds some of those as one solid with a
///   circle, and scx's weld builds them clean (PF4171).
///
/// Otherwise the weld is built. A face of any other kind, or a ball's face with no pole:
/// false. `body` is the face's operand.
fn passes_pole(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    (zone, reach): (f64, f64),
    (approx, coincident, rounding): (f64, f64, f64),
    two_balls: bool,
) -> bool {
    let Surface::Sphere(sphere) = face.surface() else {
        return false;
    };
    let f = circle.frame();
    let (c, z) = (f.origin(), f.z().as_vec());
    let r = circle.radius().mm();
    let (o, axis) = (sphere.frame().origin(), sphere.frame().z().as_vec());
    let k = (c - o).dot(z);
    let near: Vec<NearPole> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .filter_map(|e| body.edge(e))
        .filter(|e| matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .filter_map(|e| body.vertex(e.ends()[0]))
        .filter_map(|v| {
            let q = v.point() - c;
            let h = q.dot(z);
            let rho = (q - z * h).length();
            let d = scx_num::fmath::hypot(h, rho - r);
            // The rim's foot on the pole's sphere about the ball's centre (along the ray
            // from it), its distance from the axis.
            let foot = r * (v.point() - o).length() / scx_num::fmath::hypot(k, r);
            // The circle's point nearest the pole (where `weld_seams` cuts it), its distance
            // from the ball's axis; none where the pole is on the circle's axis.
            let off = if rho > 0.0 {
                let w = c + (q - z * h) * (r / rho) - o;
                (w - axis * w.dot(axis)).length()
            } else {
                f64::INFINITY
            };
            (d <= zone).then_some(NearPole {
                d,
                rho,
                inside: foot - rho,
                off,
                pole: v.point(),
            })
        })
        .collect();
    if near.is_empty() {
        return false;
    }
    let crossings = seam_side_crossings(body, face, sphere, circle);
    // As before PF3997: the pole within the coincidence of the circle, inside it, or the
    // seam crossed anywhere.
    let before = near.iter().any(|n| n.d <= coincident || n.rho <= r)
        || grazes_seam(body, face, circle, f64::INFINITY);
    // PF4085: a pole inside the circle that the circle reaches along the face's seam is one
    // `faceface` cuts the circle at (its `pole_mark_within`): the band passes it as it passes
    // a pole within the cut's reach, and stage 4 reads the piece from the seam crossing to the
    // pole along the seam, whose stretch bounds the band (`classify::welded`). The pin builds
    // these as one solid (nearpole unions at 0.999 and 0.9999 of the weld radius). Between two
    // balls the pole inside the rim's foot no longer holds by itself: the cut at the pole, or
    // within the pcurve fit's tolerance of it, passes it (0.9999: 60 of 60 one solid); a ball
    // on any other face still holds there (the review probe's ball on a block).
    let along = |n: &NearPole| {
        n.inside > rounding && reaches_pole_along_seam(body, face, circle, n.pole, (reach, zone))
    };
    near.iter().any(|n| {
        (!two_balls && n.inside > rounding)
            || (n.d > coincident
                && crossings.iter().any(|x| x.distance(n.pole) <= zone)
                && !along(n))
    }) || (before
        && near.iter().any(|n| n.off + rounding > approx && !along(n)))
        // PF4218: two balls, a pole outside the circle, past its coincidence, whose foot (the
        // cut) stands past the fit's tolerance from the axis. Held at the touch, as the pin
        // holds every such pair (two solids meeting at the point).
        || (two_balls
            && near.iter().any(|n| {
                n.rho > r && n.inside <= rounding && n.d > coincident && n.off + rounding > approx
            }))
}

/// Whether `faceface` cuts the weld's `circle` at a pole of `face` (a ball's) and takes each
/// crossing of the seam as the pole's mark: the pole within the resolution's zone over
/// `sqrt 2` of it (PF3997) with every crossing within `pole_zone` of the circle's point
/// nearest the pole (where `weld_seams` drops a crossing as the pole's), or the pole inside
/// the circle (past `rounding` inside the rim's foot, as [`passes_pole`] reads it) and
/// reached along the face's seam within `pole_zone` ([`reaches_pole_along_seam`], PF4085).
/// Such a circle's crossing of the seam beside the pole is not a sliver, and [`grazes_seam`]
/// is not held for it. A crossing past `pole_zone` from a pole on the circle (PF4471: the
/// circle through the pole a quarter turn from the seam, give or take 1e-3, at R 20) is a
/// cut of its own, and the circle's piece from the pole to it runs within the reach of the
/// seam: the sliver [`grazes_seam`] holds (the band's loops did not close, `Defect(Loops)`).
fn cut_at_pole(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    (res, reach, pole_zone): (f64, f64, f64),
    rounding: f64,
) -> bool {
    let Surface::Sphere(sphere) = face.surface() else {
        return false;
    };
    let f = circle.frame();
    let (c, z) = (f.origin(), f.z().as_vec());
    let r = circle.radius().mm();
    let o = sphere.frame().origin();
    let k = (c - o).dot(z);
    let crossings = seam_side_crossings(body, face, sphere, circle);
    face.loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .filter_map(|e| body.edge(e))
        .filter(|e| matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .filter_map(|e| body.vertex(e.ends()[0]))
        .any(|v| {
            let q = v.point() - c;
            let h = q.dot(z);
            let flat = q - z * h;
            let rho = flat.length();
            let d = scx_num::fmath::hypot(h, rho - r);
            // The circle's point nearest the pole, where `weld_seams` marks it; none where
            // the pole is on the circle's axis.
            let mark = (rho > 0.0).then(|| c + flat * (r / rho));
            // PF4471: a crossing is the pole's mark only within `pole_zone` of it.
            let marked = mark.is_some_and(|m| crossings.iter().all(|x| x.distance(m) <= pole_zone));
            // How far the pole lies inside the rim's foot on its sphere ([`passes_pole`]'s
            // `inside`).
            let inside = r * (v.point() - o).length() / scx_num::fmath::hypot(k, r) - rho;
            (d <= core::f64::consts::FRAC_1_SQRT_2 * res && marked)
                || (d <= pole_zone
                    && inside > rounding
                    && reaches_pole_along_seam(body, face, circle, v.point(), (reach, pole_zone)))
        })
}

/// The points where the weld's `circle` crosses a seam's half-plane of `face` (a ball's), on
/// the seam's side of the axis ([`seam_crossings`] over the whole turn), as
/// [`passes_pole`] reads them.
fn seam_side_crossings(
    body: &scx_brep::Brep,
    face: Face<'_>,
    sphere: &scx_surface::Sphere,
    circle: &scx_curve::Circle,
) -> Vec<Point3> {
    let Some(span) = scx_num::extent1d::Extent1d::new(0.0, core::f64::consts::TAU) else {
        return Vec::new();
    };
    let (o, a) = (sphere.frame().origin(), sphere.frame().z().as_vec());
    seam_mids(body, face)
        .into_iter()
        .filter_map(|mid| {
            let q = mid - o;
            let radial = q - a * q.dot(a);
            let ts = seam_crossings(circle, span, sphere, mid)?;
            Some(
                ts.into_iter()
                    .map(|t| circle.point(t))
                    .filter(|p| (*p - o).dot(radial) > 0.0)
                    .collect::<Vec<_>>(),
            )
        })
        .flatten()
        .collect()
}

/// A pole of the face within the zone of the weld's circle ([`passes_pole`]).
struct NearPole {
    /// Its distance from the circle.
    d: f64,
    /// Its distance from the circle's axis.
    rho: f64,
    /// How far it lies inside the rim's foot on its sphere (negative outside).
    inside: f64,
    /// How far the circle's point nearest it stands from the ball's axis.
    off: f64,
    /// The pole.
    pole: Point3,
}

/// Whether the weld's `circle` reaches `pole` (a pole of `face`, a ball's) along the face's
/// seam (PF4085): it passes the seam's plane by no more than `reach` (crossing it and back,
/// or touching it), and its point farthest past the plane (nearest it, where it does not
/// cross) stands within `zone` of the pole. Closed form, as [`grazes_seam`] reads the plane.
/// Such a circle runs within the reach of the seam's meridian from where it crosses the seam
/// to the pole, so stage 4 reads that piece along the seam (the seam's stretch stands for it,
/// PF3419), and the stretch ends at the pole: `faceface`'s `weld_seams` cuts the circle at
/// the pole's vertex there, as within the resolution's zone over `sqrt 2` of it (PF3997).
/// Cut at its own point nearest the pole instead, the stretch from the crossing ended
/// nowhere on the circle and the weld's sections dangled (nearpole unions at 0.999 of the weld
/// radius, the pole inside the circle 7.4e-6 from it, the seam crossed 3.3e-4 from the pole).
/// A face of any other kind, or a ball's face with no seam: false.
pub(crate) fn reaches_pole_along_seam(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    pole: Point3,
    (reach, zone): (f64, f64),
) -> bool {
    use scx_num::fmath;
    let Surface::Sphere(sphere) = face.surface() else {
        return false;
    };
    let f = sphere.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let c = circle.frame().origin();
    let u = circle.point(0.0) - c;
    let v = circle.point(0.5 * core::f64::consts::PI) - c;
    seam_mids(body, face).into_iter().any(|mid| {
        let q = mid - o;
        let radial = q - z * q.dot(z);
        let Some(n) = z.cross(radial).normalized() else {
            return false;
        };
        let n = n.as_vec();
        let (a, b, d) = (n.dot(u), n.dot(v), n.dot(c - o));
        let h = fmath::hypot(a, b);
        if !h.is_finite() || (h - d.abs()).abs() > reach {
            return false;
        }
        let t = fmath::atan2(b, a) + if d > 0.0 { core::f64::consts::PI } else { 0.0 };
        circle.point(t).distance(pole) <= zone
    })
}

/// The middle of each seam of `face` (an edge both of whose uses are the face's), for the
/// closed forms that read a seam's half-plane from it.
fn seam_mids(body: &scx_brep::Brep, face: Face<'_>) -> Vec<Point3> {
    let mut uses: Vec<EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .collect();
    uses.sort_unstable();
    uses.array_windows::<2>()
        .filter(|[x, y]| x == y)
        .filter_map(|[e, _]| match body.edge(*e)?.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            scx_brep::EdgeShape::Collapsed => None,
        })
        .collect()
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
/// hypot(a, b))`, equal where the circle grazes the plane. Each is returned in `span`, and a root
/// past an arc's span is none. Which half-plane is the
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
    // An arc's (a weld clipped across an edge, PF4075) roots past its span's end miss it.
    Some(
        [into(mid - w), into(mid + w)]
            .into_iter()
            .filter(|&t| t <= span.max())
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_rim_is_within_a_tube_at_equality_and_where_its_distance_overflows() {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let tube = [at(-1.0, 0.0), at(1.0, 0.0)];
        // 2 away, along it and across it
        for rim in [[at(-3.0, 2.0), at(3.0, 2.0)], [at(0.0, 2.0), at(0.0, 5.0)]] {
            for rim in [rim, [rim[1], rim[0]]] {
                let apart = segments_apart(rim, tube);
                assert_eq!(apart, 2.0);
                assert!(within(apart, 2.0) && !within(apart, 2.0_f64.next_down()));
            }
        }
        // two that cross, so long that the numbers overflow: not taken for far ones
        let long = [at(-1e80, 0.0), at(1e80, 0.0)];
        let apart = segments_apart(long, [at(0.0, -1e80), at(0.0, 1e80)]);
        assert!(apart.is_nan() && within(apart, 2.0));
    }
}
