// Written for solidcorex. Apache-2.0.
//! Two quadrics tangent at one point where both are smooth meet in a nodal quartic: the
//! curve crosses itself there (research 73 §4.6), and projecting it from the node makes it
//! rational (`CO6b`, research 74 §82). This module answers the classes the kernel's
//! models build, the last (`PF895`) a torus's section, whose node is the same:
//!
//! - **a sphere and a cylinder** whose axis stands `R - r` from the centre (`R` the
//!   sphere's radius, `r < R` the cylinder's): the cylinder's wall passes through the
//!   centre's far side at `p = c + R u` (`u` the unit vector from the centre towards the
//!   axis), the surfaces are tangent there, and Viviani's curve is the case `R = 2r`;
//! - **two cylinders whose axes cross** (not parallel) a distance `R - r` apart (`r < R`):
//!   the smaller lies inside the larger and touches it at `p`, where the common
//!   perpendicular leaves the larger's axis towards the smaller's. Square axes are the
//!   tangent tee; at any other angle it is the oblique tee, as two rounds of unequal radii
//!   touching one wall meet where their lines of contact cross (row `PF1966`);
//! - **a ring torus and a plane** touching its inner equator (radii `R > r`, the plane along
//!   the axis and `R - r` from it): a spiric section with a node at the touch point, a figure
//!   of eight (Bernoulli's lemniscate at `R = 2r`). A round of `r` about an arc whose wall
//!   runs on smoothly into a flat one meets that flat wall so.
//!
//! **The closed form.** With `Q_a`, `Q_b` the two quadrics, tangent at `p` with
//! `grad Q_a(p) = k grad Q_b(p)`, the pencil member `K = Q_a - k Q_b` is singular at `p`:
//! `K(p + l v) = l^2 K_2(v)`, a cone with its apex at the node. Every point of the curve is
//! `p + l v` with `K_2(v) = 0` and `l = -(grad Q_b(p) . v) / B_2(v)` from `Q_b`
//! (Levin's pencil method; the projection from a singular point, Wang, Goldman and Tu 2002;
//! Dupont, Lazard, Lazard and Petitjean 2008 classify these as the nodal quartics). Each
//! class's cone is circular or elliptic, parametrised by an angle `phi`, so the curve is a
//! trigonometric polynomial of degree two in `phi` over another (the homogeneous form
//! below), passing through `p` where `l = 0`, at two opposite angles:
//!
//! - sphere and cylinder, `d = R - r`, `y = z x u`: `x(phi) = p - 2 r cos(phi) (cos(phi) u +
//!   sin(phi) y + sqrt(d / r) z)`, weight one;
//! - crossing cylinders, the larger's unit axis `a`, the smaller's `b`, `n` from the larger's
//!   axis to the smaller's, `c = n x b`, `k = a . b`, `s = c . a` (`s^2 = 1 - k^2`), `e = R - r`:
//!   from `p`, `Q_a(y) = |y|^2 - (y . a)^2 + 2 R y . n` and `Q_b(y) = |y|^2 - (y . b)^2 + 2 r y .
//!   n`, so the cone is `-e |v|^2 - r (v . a)^2 + R (v . b)^2 = 0`. Cut by `v . b = 1`, `v = b +
//!   u n + w c`, it is the ellipse `e u^2 + G (w - w_0)^2 = r R s^2 / G`, `G = e + r s^2`, `w_0 =
//!   -r k s / G`: `u = A_u cos(phi)`, `w = w_0 + A_w sin(phi)`, `A_u = s sqrt(r R / (e G))`, `A_w =
//!   s sqrt(r R) / G`. Then `l = -2 r u / (u^2 + w^2)` and `x(phi) = p - 2 r u (b + u n + w c) /
//!   (u^2 + w^2)`, whose weight is never zero (`v = b` is off the cone: there it is `r s^2`).
//!   Square axes (`k = 0`, `w_0 = 0`) give the tee's `x(phi) = p - (2 r sqrt(R e) sin(phi)
//!   cos(phi) a + 2 R sqrt(r e) cos(phi) b + 2 R r cos^2(phi) n) / D(phi)`, `D(phi) = e sin^2 + R
//!   cos^2`, up to the common factor and the sense of `c`;
//! - torus and plane, `d = R - r`, `n` the plane's normal, `z` the axis, `x = z x n`, `D(phi) =
//!   d cos^2 + R sin^2`: `x(phi) = p + (2 d sqrt(R r) cos(phi) x + 2 r sqrt(R d) sin(phi)
//!   cos(phi) z) / D(phi)`. With `u` and `v` the offsets from `p` along `x` and `z`, the torus's
//!   equation on the plane is `(u^2 + v^2)^2 = 4 R (r u^2 - d v^2)`, which it satisfies.
//!
//! The node is at `phi = +- pi/2`; each of the two lobes between visits to it is one closed
//! piece of the curve, from the node back to it. With `t = tan(psi/2)`, `psi` the lobe's
//! angle in `[-pi/2, pi/2]`, a lobe is a rational quartic in `t` on `[-1, 1]`; its two
//! Bezier pieces on `[-1, 0]` and `[0, 1]` have positive weights (the whole interval's do
//! not: they vanish at its interior control points), so a lobe is one NURBS of degree four
//! with nine control points before subdivision. A thin tee gets a shorter span at each end
//! (see [`lobe`]). Where a piece's weights are not all certainly positive the pair
//! is [`Closed::General`]; the oblique tee's weight has a `sin(phi)` term, so its two ends,
//! both the node, carry different weights.
//!
//! **Certified, not toleranced.** The class is decided exactly on the input doubles
//! ([`Expansion`]): the axis's squared distance from the centre (or between the axes) equals
//! `(R - r)^2`, and two cylinders' axes cross. An input off the class by any rounding
//! falls through to the next closed form or the general path, which traces it, but for the
//! near pairs below, which state how far. The control
//! points are computed in interval arithmetic ([`Ivl`]); their widths bound how far the
//! rounded curve can stand from the exact one (a rational curve with positive weights is a
//! convex combination of its control points), and a bound past a sixteenth of the tolerance
//! is [`Closed::General`].
//!
//! **A plane near the inner equator.** The general path refuses a crossing node, and the
//! round above never touches its plane to the bit (its radii are sums). Off the touch by a
//! `gap` the section near the node is `v^2 / 2r - u^2 / 2d = gap`, two branches that pass the
//! node at `sqrt(2 r gap - gap^2)` or `sqrt(2 d gap - gap^2)`, whichever side the plane is
//! on; along the rest of the curve they are nearer, by the surfaces' angle. The node is put
//! under the torus's point whose normal is the plane's, so a plane leaning by `tilt` along the
//! axis changes nothing there, and elsewhere stands at most `tilt r` off the upright one (`r`
//! is the curve's height), which is taken twice for the angle. So the section stands within
//! `sqrt(2 max(r, d) gap) + 2 tilt r` of the nodal curve, and that curve is the answer where
//! this, rounded up, is within the tolerance and a [`SMALL`]th of `r` and `d`. Each curve
//! states it ([`IntersectionCurve::near`]), and whatever keeps the curve records it. Any other
//! plane is the next closed form's.
//!
//! **Cylinders near the tee.** Two cylinders whose axes cross `R - r + gap` apart (a
//! model's radii and placements rarely sum to the bit: PF1542's `LShape_I` walls are off by
//! `1.1e-14`, PF1966's rounds by a rounding of their offsets) cross near the node in two
//! branches that pass it, not through it. In the frame of the common perpendicular `n` (the
//! larger's axis `a`, the smaller's `b`, `c = n x b`, `k = a . b`, `s = c . a`), the smaller's
//! point at angle `psi` from the node and `L` along its axis is `(R - r + gap + r cos psi) n +
//! r sin(psi) c + L b` from the foot on `a`, and the larger's equation gives `L = (k s r
//! sin(psi) +- |s| y) / s^2` with `y^2 = R^2 - (R - r + gap + r cos psi)^2`. Moving the smaller
//! by `gap` along `n` puts the pair on the class, whose `y_0^2` (the same at `gap = 0`) is never
//! negative. Write `g = gap`, `v = r (1 - cos psi)`, `z = r sin psi`. Where both sections are
//! real at one angle, match the same sign of the root. The squared displacement is
//! `g^2 + (y - y_0)^2 / s^2 <= 2 R |g| / s^2`: the two arguments of `R^2 - x^2` are in
//! `[-R, R]` and differ by `g`, so the squared roots differ by at most `(2 R - |g|) |g|`.
//!
//! Only for `g > 0` and `v < g` is an angle missing (`|g|` is far below `r` and `R - r`: the
//! bound is within a [`SMALL`]th of both). Match the tee there to the end at `v = g` on the
//! same side of the circle, where `y = 0`. Across `n` the difference is `v`, and
//! `y_0^2 = 2 R v - v^2`. Since `z^2 = v (2 r - v)` increases up to `v = r`,
//! `dz^2 <= 2 r (g - v)`. The other two directions give `dz^2 + (k dz +- y_0)^2 / s^2 =
//! (dz^2 + y_0^2 +- 2 k dz y_0) / s^2`. With `v = g t` the squared displacement is at most
//! `2 g / s^2` times `r (1 - t) + R t + 2 |k| sqrt(r R t (1 - t))`, whose largest value over `t`
//! in `[0, 1]` is the larger eigenvalue of `[[r, k sqrt(r R)], [k sqrt(r R), R]]`. That is at
//! least `R`, so one bound holds at every angle and in both directions, the node included:
//! `near^2 = |g| (R + r + sqrt((R - r)^2 + 4 k^2 r R)) / s^2`. At square axes it is `2 R |g|`.
//!
//! **A sphere and a cylinder near the class** (row `PF10173`: a body turned rounds the axis off
//! by some 2e-12 mm). Off it by `g`, the axis `d' = R - r + g` from the centre, the section passes
//! the node at up to `sqrt(2 R |g|)`: 2e-4 mm at `R = 10000`, past the tolerance, while a little
//! way off it is within a rounding of the lobes. So the two are bounded apart. From the centre,
//! along `u`, `y` and `z`, the wall's point at the angle `psi` from the node is on the sphere
//! where `Z^2 = R^2 - d'^2 - r^2 - 2 d' r cos(psi)`; with the cylinder moved by `g` onto the class
//! `Z_0^2 = 2 d r (1 - cos(psi))`, `d = R - r`, which is never negative. So every point of the
//! section has a point of the lobes at its angle, on its side, and `|Z^2 - Z_0^2| <= e =
//! |d'^2 - d^2| + 2 r |g|`. The two stand within `|g| + e / |Z_0|` of each other.
//!
//! - *Past the height `h`* above and below the node, `|Z_0| >= h`, that is the bound the curves
//!   state ([`IntersectionCurve::near`]), and `h` is where it comes under the tolerance.
//! - *Within it* a point of the lobes stands `|Z_0| sqrt(R / d)` from the node, so the section's
//!   is in the ball of radius `rho = h sqrt(R / d) + |g| + sqrt(e)` about it. There the walls
//!   touch: a point of the cylinder's has `|P|^2 - R^2 = Z^2 - Z_0^2` within `e`, where `Z^2 <=
//!   rho^2` and `Z_0^2 = (d / r) 2 r^2 (1 - cos(psi)) <= (d / r) (rho + |g|)^2`; a point of the
//!   sphere's lies `q <= rho^2 / 2 R` below the node along `u` and its squared distance from the
//!   axis is `r^2 - 2 r (g + q) + (g + q)^2 + Y^2`, `Y^2 <= rho^2`. Both distances are asked
//!   to be within the tolerance. No curve is given there: its error would be past the tolerance, and a caller that adds
//!   what a curve states to what it allows would let an edge that far off pass for one along it.
//!
//! That the walls touch in the ball says nothing of how far the section runs in it: it does run
//! there, up to `rho` long, or two branches of it do. The answer gives the ball ([`NearNode`]), and
//! only a caller that proves no such stretch lies inside both of its faces may take it. The cut is
//! made in the lobe's own angle and its height proved at the stored parameter ([`Cut`]).
//!
//! Where either fails, or the ball is no small part of the radii, the pair is the general
//! path's. This is the one reading of a ball and a cylinder a rounding off touching, and it has
//! two answers, each asked for by name:
//!
//! - A caller that reads where faces cross asks [`near_node`](super::near_node) and gets the
//!   curves out of the ball and the touch.
//! - The Boolean asks for walls a rounding off touching to be read as touching
//!   ([`Places::Rounded`](super::Places::Rounded)), as its edges need curves that end in the
//!   node. It asks so for a common part and a join only: the two faces of a cut lie on one side of
//!   the touch, and read as touching, a gap the stored numbers do hold would be told as a pinch.
//!   It gets the whole lobes. They lie on the sphere, and on the cylinder moved by `g`, so
//!   they stand within `|g|` of both walls: each states that ([`IntersectionCurve::on_surfaces`]),
//!   and not how far the section stands, which is past the tolerance in the ball.
//!
//! **Where the whole section is near.** Let the axis stand `R - r + g` from the centre. Moving
//! the post by `g` along `u` puts the pair on the class. Match the two sections at one angle
//! `psi` about the post from the node, `v = r (1 - cos psi)`. Where both are real the points
//! have one `y`, stand `g` apart along `u`, and both have `x^2 + z^2 = R^2 - y^2` with `|x| <=
//! R`, so `(z - z_0)^2 <= |z^2 - z_0^2| <= (2 R - |g|) |g|`: they stand within `sqrt(2 R |g|)`.
//! Only for `g > 0` is an angle missing, where `v < v_e = g (2 R + g) / (2 (R - r + g))`. Match
//! the class's point there with the section's at `v_e`, whose `z` is 0. Along `u` they differ by
//! at most `max(g, v_e - g) <= g R / (R - r)`; along `y` by at most `sqrt(2 r (v_e - v))`, as `y^2
//! = v (2 r - v)`; and `z_0^2 = 2 (R - r) v`. So the squared distance is at most `g^2 R^2 / (R -
//! r)^2 + max(r / (R - r), 1) (2 R + g) g`, which covers every angle and both directions. Where it is
//! within half the tolerance (an edge's trims need the rest) a common part and a join get the
//! whole lobes, stating it. Any other caller gets them only where `|g|` is within the rounding of
//! `R` itself too (`as_radius`), or as the check
//! ([`Places::Stated`](super::Places::Stated)), and only where what is stated, the curves' own rounding
//! in it, is within half the document's own tolerance, whatever the faces record.
//!
//! **The tee placed far out.** The tee has no such proof. Its opening is a root of the gap, and a
//! place is stored to the last bit of its coordinates only. Where the gap is past [`near_tee`]'s
//! reach and no more than the rounding of the largest coordinate at the touch (`places_rounded`),
//! a Boolean's common part or join gets the class's curve, stating its distance to the two walls
//! alone. This is a convention, not a proof that the walls touch: the
//! allowance goes by the largest coordinate whatever its direction, so where that one is square to
//! the gap it covers gaps the stored numbers do hold.
//!
//! **The touch in a corner.** A cut whose operands lie on unlike sides of the two walls is a common part or a join
//! of what lies beside them, and asks as one. Any other cut does not get that reading, as read as touching a gap would
//! be told as a pinch. That takes two branches of the section that run from the touch into both walls. Where the touch
//! is a corner of the walls one runs there or none, so there such a cut gets the touch too ([`touch_in_a_corner`]).
//! The branches are counted over the whole of either wall, as its body has it: a wall divided through the touch has
//! one branch in each pair of its parts, and the cut is pinched there all the same. The walls as stored cross beside
//! the touch, on `z^2 / r - x^2 / R = 2 g` for axes along `z` and `x`, and not on its two lines. An edge at the
//! corner is cut with the stored wall, so faces that end at both may lie over each other between the two: at no `x`
//! by more than `sqrt(2 r |g|)` along `z`, whichever the sign of `g`, so no point of it is farther than half of that
//! from its rim. Axes that lean divide it by their sine. The corner is read as a touch only where that half is
//! within the tolerance for every pair of the walls' parts ([`Tee::opens_within`]): parts of one wall may be stored
//! some last places apart. Which faces are one wall is told alike from each of them, or not at all ([`one_wall`]).
//!
//! **Clipped and oriented.** Each lobe is cut where it crosses a side of either extent (the
//! roots of a quartic in Bernstein form per piece, [`bernstein_roots`]), and the spans whose
//! middles lie in both extents are kept. A lobe runs along `n_a x n_b`: that product
//! vanishes only at the node, so the lobe's middle decides its direction. The node is an
//! answer point, `Tangent`, so a caller cuts the curves there and makes it a vertex.

use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_curve::Curve;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Closed, Cylinder};

use super::Contact::{Tangent, Transversal};
use super::clip::{Axes, Clip, Part};
use super::coaxial::{Form, Revolution};
use super::{Intersection, IntersectionCurve, NearNode};

/// A vector of intervals.
type V = [Ivl; 3];

/// The coefficients of `sin^2(phi), cos(phi), sin(phi), cos^2(phi), sin(2 phi)` in a lobe's
/// homogeneous point `(N, W)`.
struct Trig {
    n: [V; 5],
    w: [Ivl; 5],
}

/// The pair `ra`, `rb` when it is one of this module's classes (module docs): `None` for any
/// other pair, `General` where the curve's rounding or its crossings with the extents'
/// sides cannot be decided.
pub(super) fn nodal(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (trig, node, stands) = match (ra.form, rb.form) {
        (Form::Sphere { r: big }, Form::Cylinder { r }) => {
            sphere_cylinder(ra, big, rb, r, clip, tol)?
        }
        (Form::Cylinder { r }, Form::Sphere { r: big }) => {
            sphere_cylinder(rb, big, ra, r, clip, tol)?
        }
        (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) if r1 > r2 => {
            return crossing_cylinders(ra, r1, rb, r2, clip, tol);
        }
        (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) if r2 > r1 => {
            return crossing_cylinders(rb, r2, ra, r1, clip, tol);
        }
        _ => return None,
    };
    let got = stands.answer(&trig, node, clip, tol);
    // What is delivered states the curves' own rounding besides, and that sum has the ceiling.
    if matches!(stands, Stands::Within(_))
        && !clip.rounded()
        && let Closed::Solved(Intersection::Pieces { curves, .. }) = &got
        && curves.iter().any(|k| k.near.mm() > clip.ceiling())
    {
        return Some(Closed::General);
    }
    Some(got)
}

/// How far the section of a pair may stand from the class's curve.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stands {
    /// On the class to the bit: nothing is stated.
    Exact,
    /// Within this of the curve, both ways, and that is within the tolerance.
    Within(f64),
    /// Off the class, and read as touching for a caller that asks for that: each surface stands
    /// within this of the curve (module docs), and nothing is said of the section.
    Touching(f64),
}

impl Stands {
    /// [`answer`] with what is stated of its curves.
    fn answer(self, trig: &Trig, node: V, clip: &Clip<'_>, tol: f64) -> Closed<Intersection> {
        let near = match self {
            Self::Exact => 0.0,
            Self::Within(d) | Self::Touching(d) => d,
        };
        let Some(mut found) = answer(trig, node, clip, &[], None, near, tol) else {
            return Closed::General;
        };
        if let (Self::Touching(_), Intersection::Pieces { curves, .. }) = (self, &mut found) {
            for c in curves {
                c.on_surfaces = Some(c.near);
            }
        }
        Closed::Solved(found)
    }
}

/// The largest coordinate of `p`, in size.
pub(super) const fn size_of(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// A sphere and a cylinder whose axis stands near `R - r` from the centre, not on it (module
/// docs, "A sphere and a cylinder near the class"): the exact pair's lobes, cut where they leave a
/// ball about the node, stating how far the section may stand from them, and the node,
/// `Tangent`: the walls touch in the ball. `None` for any other pair, the exact one among them.
pub(super) fn near_sphere_cylinder(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Option<NearNode> {
    let (s, big, c, r) = match (ra.form, rb.form) {
        (Form::Sphere { r: big }, Form::Cylinder { r }) => (ra, big, rb, r),
        (Form::Cylinder { r }, Form::Sphere { r: big }) => (rb, big, ra, r),
        _ => return None,
    };
    if big <= r || !near_the_class(s, big, c, r, tol) {
        return None;
    }
    let (off, zz) = off_the_class(s, big, c, r);
    if off.sign() == 0 {
        return None;
    }
    let touch = Touch::of([big, r], (off.enclosure() / zz.enclosure()).mag(), tol)?;
    let (trig, node) = sphere_cylinder_form(s, big, c, r, false);
    let cut = Cut {
        half: touch.half,
        top: Ivl::from(2.0) * ((Ivl::from(big) - Ivl::from(r)) * Ivl::from(r)).sqrt(),
    };
    let answer = answer(&trig, node, clip, &[], Some(&cut), touch.near, tol)?;
    // The node as stored is off its enclosure's by half the widths at most.
    let stored = node.iter().map(|c| c.hi - c.lo).sum::<f64>();
    Some(NearNode {
        answer,
        touch: point(node),
        within: Length::from_mm((touch.rho + stored) * (1.0 + 1e-12)),
    })
}

/// What a caller that would read a near sphere and cylinder as touching has to know of the walls
/// about the touch ([`super::near_touch`]). `None` for any other pair, the exact one among them.
pub(super) fn near_touch([ra, rb]: [&Revolution; 2], tol: f64) -> Option<super::NearTouch> {
    let (s, big, c, r) = match (ra.form, rb.form) {
        (Form::Sphere { r: big }, Form::Cylinder { r }) => (ra, big, rb, r),
        (Form::Cylinder { r }, Form::Sphere { r: big }) => (rb, big, ra, r),
        _ => return None,
    };
    if big <= r || !near_the_class(s, big, c, r, tol) {
        return None;
    }
    let (off, zz) = off_the_class(s, big, c, r);
    if off.sign() == 0 {
        return None;
    }
    let off = (off.enclosure() / zz.enclosure()).mag();
    let (_, node) = sphere_cylinder_form(s, big, c, r, false);
    let stored = node.iter().map(|c| c.hi - c.lo).sum::<f64>();
    let up = |x: f64| Length::from_mm(x * (1.0 + 1e-12));
    Some(super::NearTouch {
        touch: point(node),
        opening: opening([big, r], off).map(|d| up(d + stored)),
        within: Touch::of([big, r], off, tol).map(|t| up(t.rho + stored)),
    })
}

/// The ball a near sphere and cylinder touch in (module docs, "A sphere and a cylinder near the
/// class").
struct Touch {
    /// How high above and below the node the curve leaves it.
    half: f64,
    /// How far the section may stand from the curve past it.
    near: f64,
    /// The radius of the ball about the node that holds the section the curve leaves out.
    rho: f64,
    /// How far the axis stands off the class.
    gap: f64,
}

impl Touch {
    /// For the radii `[R, r]` and the axis's squared distance from the centre `off` from
    /// `(R - r)^2`: `None` where the section stands past the tolerance outside every ball the
    /// walls are proved to touch in.
    fn of([big, r]: [f64; 2], off: f64, tol: f64) -> Option<Self> {
        let up = |x: Ivl| Ivl::from(x.hi);
        let (bi, ri, two) = (Ivl::from(big), Ivl::from(r), Ivl::from(2.0));
        let (d, off, tl) = (bi - ri, Ivl::from(off), Ivl::from(tol));
        let g = gap(d, off)?;
        let e = up(off + two * ri * g);
        // Under the tolerance with the lobe's own rounding, a sixteenth of it, beside it.
        let half = (e * Ivl::from(1.125) / tl).hi.max(SMALL * tol);
        // The curve's bound holds from below the stored cut and the ball reaches past it ([`Cut`]),
        // so nothing lies between.
        let [low, high] = CUT.map(|f| Ivl::from(half) * Ivl::from(f));
        let near = (g + e / low).hi;
        let rho = up(high * (bi / d).sqrt() + g + e.sqrt());
        // The cylinder's wall from the sphere, then the sphere's from the cylinder.
        let wide = rho + g;
        let from_sphere = (Ivl::from((d / ri).hi.max(1.0)) * wide * wide + e) / bi;
        let sunk = g + rho * rho / (two * bi);
        let from_cylinder = two * sunk + (sunk * sunk + rho * rho) / ri;
        let apart = from_sphere.hi.max(from_cylinder.hi);
        let fits = near + tol / 16.0 <= tol && apart <= tol && rho.hi * SMALL <= d.lo.min(r);
        fits.then_some(Self {
            half,
            near,
            rho: rho.hi,
            gap: g.hi,
        })
    }
}

/// Where the lobes of a sphere and a cylinder leave the node's ball: at the height `half` above and
/// below it, `top` being the lobes' greatest, `2 sqrt(d r)`.
struct Cut {
    half: f64,
    top: Ivl,
}

/// How far below and above `half` a cut may lie: [`Touch::of`] takes the curve's bound from the
/// one and the ball from the other, and [`Cut::at`] proves the stored cut between them.
const CUT: [f64; 2] = [0.999, 1.001];

impl Cut {
    /// The parameter `s` whose span `[-s, s]` of a lobe reparametrised by `rho` ([`lobe`]) lies out
    /// of the ball. `None` where the height at the stored `s` is not proved within [`CUT`] of
    /// `half`.
    ///
    /// The height is read from the exact form, not from the rounded curve: `|Z_0| = top cos(psi) =
    /// top (1 - t^2) / (1 + t^2)`, `t = tan(psi / 2) = rho s / (1 - s + rho s)` for `s >= 0` and the
    /// same mirrored, so it falls all the way from the lobe's middle to either end.
    fn at(&self, rho: f64) -> Option<f64> {
        let c = self.half / self.top.mid();
        if !(c > 0.0 && c < 1.0) {
            return None;
        }
        let t = ((1.0 - c) / (1.0 + c)).sqrt();
        let s = t / (rho * (1.0 - t) + t);
        if !(s > 0.0 && s < 1.0) {
            return None;
        }
        let (one, x) = (Ivl::from(1.0), Ivl::from(s));
        let (rest, run) = (one - x, Ivl::from(rho) * x);
        // `(1 - t^2) / (1 + t^2)` over `t = run / (rest + run)`, `1 - t` never a difference.
        let whole = rest + run;
        let height = self.top * rest * (whole + run) / (whole * whole + run * run);
        let [low, high] = CUT.map(|f| Ivl::from(self.half) * Ivl::from(f));
        (height.lo >= low.hi && height.hi <= high.lo).then_some(s)
    }
}

/// The curves and the node, clipped (module docs), also at the sides `tube`; `None` for
/// `General`. The section stands within `near` of the exact form's curves, out of the node's ball
/// where a `ball` cuts them.
fn answer(
    trig: &Trig,
    node: V,
    clip: &Clip<'_>,
    tube: &[(Vec3, f64)],
    ball: Option<&Cut>,
    near: f64,
    tol: f64,
) -> Option<Intersection> {
    let mut curves = Vec::new();
    for second in [false, true] {
        let (forward, off, rho) = lobe(trig, second, false, tol)?;
        let at = |c: &NurbsCurve<3>, t| c.derivs::<2>(t, Approach::Above).ok();
        let [p, d] = at(&forward, 0.0)?;
        let backwards = clip.backwards(Point3::from(p), Vec3::from(d));
        // Run backwards the lobe is made anew from its other end, with a bound of its own.
        let (curve, off, rho) = if backwards {
            lobe(trig, second, true, tol)?
        } else {
            (forward, off, rho)
        };
        let mut parts = spans(&curve, clip, tube, tol)?;
        if let Some(cut) = ball {
            let s = cut.at(rho)?;
            for [t0, t1] in &mut parts {
                (*t0, *t1) = (t0.max(-s), t1.min(s));
            }
            parts.retain(|[t0, t1]| t0 < t1);
        }
        for [t0, t1] in parts {
            // An exact pair's rounding is not stated, as no closed form's is.
            let near = if near > 0.0 { near + off } else { 0.0 };
            curves.push(IntersectionCurve {
                near: Length::from_mm(near),
                ..IntersectionCurve::new(
                    Curve::Nurbs(Arc::new(curve.clone())),
                    Extent1d::new(t0, t1)?,
                    Transversal,
                )
            });
        }
    }
    let mut points = Vec::new();
    clip.point(point(node), Tangent, &mut points);
    Some(Intersection::pieces(curves, points))
}

/// The spans of `c`'s domain `[-1, 1]` inside both extents, cut at their sides and `tube`'s; `None` when a crossing with a
/// side is not isolated (the curve grazing it).
fn spans(
    c: &NurbsCurve<3>,
    clip: &Clip<'_>,
    tube: &[(Vec3, f64)],
    tol: f64,
) -> Option<Vec<[f64; 2]>> {
    let (Some(wp), Some(w)) = (c.weighted_points(), c.weights()) else {
        return None;
    };
    let mut cuts = vec![-1.0, 1.0];
    for (n, k) in clip.sides().into_iter().chain(tube.iter().copied()) {
        // Each inner knot has multiplicity four, so every span is a Bezier piece.
        for i in c.knot_vector().span_indices() {
            let lo = *c.knots().get(i)?;
            let hi = *c.knots().get(i + 1)?;
            let f: Vec<f64> = wp
                .get(i - 4..=i)?
                .iter()
                .zip(w.get(i - 4..=i)?)
                .map(|(&p, &weight)| n.dot(Vec3::from(p)) + k * weight)
                .collect();
            let roots = bernstein_roots(&f, lo, hi, RootLimits::DEFAULT);
            if !roots.isolated {
                return None;
            }
            cuts.extend(roots.places);
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let at = |t: f64| c.point(t, Approach::Above).ok().map(Point3::from);
    let mut out: Vec<[f64; 2]> = Vec::new();
    for w in cuts.windows(2) {
        let &[t0, t1] = w else { continue };
        if t1 <= t0 || !clip.contains(at(0.5 * (t0 + t1))?) {
            continue;
        }
        match out.last_mut() {
            Some([_, end]) if *end == t0 => *end = t1,
            _ => out.push([t0, t1]),
        }
    }
    // A piece no longer than the tolerance is no curve (its point is the node's or a
    // corner's, answered elsewhere).
    let mut kept = Vec::with_capacity(out.len());
    for [t0, t1] in out {
        let (p0, pm, p1) = (at(t0)?, at(0.5 * (t0 + t1))?, at(t1)?);
        if p0.distance(pm) > tol || p1.distance(pm) > tol || p0.distance(p1) > tol {
            kept.push([t0, t1]);
        }
    }
    Some(kept)
}

/// Quartic Bernstein controls on `[0, 1]` of each [`Trig`] basis function times
/// `(1+t^2)^2`, scaled by six. Substituting `t = tan(phi/2)` gives, in order,
/// `4t^2, 1-t^4, 2t(1+t^2), (1-t^2)^2, 4t(1-t^2)`. A power `t^j` contributes
/// `C(i,j)/C(4,j)` to control i. The first two controls of `sin^2(phi)` and the last two of
/// `cos^2(phi)` vanish exactly, so an end where one of them is 0 takes nothing from the other's
/// coefficient, however large: a weight `A cos^2(phi) + B sin^2(phi)` is never a difference.
/// Forming the ends by cancellation of large interval coefficients can lose the entire rounding
/// budget for nearly equal cylinders, or for a ring torus with a small hole.
const CONTROLS: [[f64; 5]; 5] = [
    [0., 0., 4., 12., 24.],
    [6., 6., 6., 6., 0.],
    [0., 3., 6., 12., 24.],
    [6., 6., 4., 0., 0.],
    [0., 6., 12., 12., 0.],
];

/// The most a lobe's weight at its middle and at its ends may differ by, as a factor, before its
/// halves are reparametrised ([`lobe`]).
const EVEN: f64 = 32.0;

/// Both pieces of a quartic at `t`, sharing their join. Work in homogeneous
/// intervals so de Casteljau's rounding enters the same bound as the input controls.
fn subdivide([a, b, c, d, e]: [[Ivl; 4]; 5], t: f64) -> [[Ivl; 4]; 9] {
    let mix = |mut p: [Ivl; 4], q: [Ivl; 4]| {
        for (x, y) in p.iter_mut().zip(q) {
            *x = x.times_point(1.0 - t) + y.times_point(t);
        }
        p
    };
    let (ab, bc, cd, de) = (mix(a, b), mix(b, c), mix(c, d), mix(d, e));
    let (abc, bcd, cde) = (mix(ab, bc), mix(bc, cd), mix(cd, de));
    let (left, right) = (mix(abc, bcd), mix(bcd, cde));
    [a, ab, abc, left, mix(left, right), right, cde, de, e]
}

/// The lobe through `psi` in `[-pi/2, pi/2]` (`phi = psi`, or `psi + pi` for the
/// `second`), run backwards (`psi` to `-psi`) when `flip`: a NURBS of degree four on
/// `[-1, 1]` (module docs), the rounding bound and the `rho` both halves are reparametrised by. `None` when a weight is not certainly positive or the rounding
/// bound passes `tol / 16`.
fn lobe(trig: &Trig, second: bool, flip: bool, tol: f64) -> Option<(NurbsCurve<3>, f64, f64)> {
    let sign = |k: usize| {
        let odd_order = k == 1 || k == 2;
        let odd_angle = k == 2 || k == 4;
        let mut s = 1.0;
        if second && odd_order {
            s = -s;
        }
        if flip && odd_angle {
            s = -s;
        }
        s
    };
    let bernstein = |odd: f64| -> Option<[[Ivl; 4]; 5]> {
        let mut b = [[Ivl::from(0.0); 4]; 5];
        for (k, row) in CONTROLS.iter().enumerate() {
            let s = sign(k) * if k == 2 || k == 4 { odd } else { 1.0 };
            let &[nx, ny, nz] = trig.n.get(k)?;
            let coef = [nx, ny, nz, *trig.w.get(k)?];
            for (slot, &m) in b.iter_mut().zip(row) {
                if m != 0.0 {
                    let factor = Ivl::from(m * s) / Ivl::from(6.);
                    for (x, c) in slot.iter_mut().zip(coef) {
                        *x = *x + c * factor;
                    }
                }
            }
        }
        Some(b)
    };
    // `[-1, 0]` as `t = -s`, `s` from 1 down to 0, then `[0, 1]`.
    let mut below = bernstein(-1.0)?;
    below.reverse();
    let above = bernstein(1.0)?;
    let mut homogeneous: Vec<[Ivl; 4]> =
        below.iter().chain(above.iter().skip(1)).copied().collect();
    // A thin crescent's weights run from its ends' to the middle's by `R / d`, and the parameter
    // bunches where they are small, so whatever encloses the curve over a part of it reads
    // thousands. Both halves are reparametrised alike (`w_(4+j)` and `w_(4-j)` times `rho^j`, the
    // same curve) until the two weights are of one size; `rho` a power of two rounds nothing.
    // perf: a Boolean of rods 4 and 3.99 took a second for 40 ms.
    let mut halves = 1.0;
    if let (Some(end), Some(middle)) = (homogeneous.first(), homogeneous.get(4)) {
        let (mut q, mut rho) = (middle[3].mid() / end[3].mid(), 1.0);
        while q.is_finite() && q > EVEN {
            (q, rho) = (q / 16.0, rho * 2.0);
        }
        while q > 0.0 && q < 1.0 / EVEN {
            (q, rho) = (q * 16.0, rho * 0.5);
        }
        halves = rho;
        if rho != 1.0 {
            for (i, h) in homogeneous.iter_mut().enumerate() {
                let f = (0..i.abs_diff(4)).fold(1.0, |f, _| f * rho);
                *h = h.map(|c| Ivl::new(c.lo * f, c.hi * f));
            }
        }
    }
    // Both ends are the node. Where the weight has no `sin(phi)` term it is even in the angle
    // there, so the two ends carry one exact weight. The oblique tee's do not: its second
    // piece is reparametrised (`w_(4+j)` times `rho^j`, the same curve, the knot at 0 being of
    // full multiplicity) so that its end weight is the first's within rounding, and the last
    // weight's interval is widened to the first's (below), so `eta` covers the copy.
    let even = trig.w.get(2).is_some_and(|w| w.lo == 0.0 && w.hi == 0.0);
    if !even {
        let ends = homogeneous.first().zip(homogeneous.last());
        let (w0, w8) = ends.map(|(a, b)| (a[3].mid(), b[3].mid()))?;
        let rho = Ivl::from((Ivl::from(w0) / Ivl::from(w8)).sqrt().sqrt().mid());
        let mut f = Ivl::from(1.0);
        for h in homogeneous.iter_mut().skip(5) {
            f = f * rho;
            *h = h.map(|c| c * f);
        }
        let first = homogeneous.first()?[3];
        let last = homogeneous.last_mut()?;
        last[3] = last[3].hull(first);
    }
    let mut knots = vec![-1.0; 5];
    // On a thin tee the first pole past the node stands O(sqrt(R / (R-r)))
    // radii away. Even after reparametrising, a seam crossing can fall entirely
    // between the first two samples of a span, and the pole inflates the box
    // used to check speed. Give each end its own span of width 1/rho. Its
    // first pole is now nearer by another factor of rho on top of the weight
    // ratio 1/rho. Both cuts are dyadic and leave the parameter unchanged.
    if halves > 1.0 {
        let step = 1.0 / halves;
        let left = subdivide(homogeneous.get(..5)?.try_into().ok()?, step);
        let right = subdivide(homogeneous.get(4..)?.try_into().ok()?, 1.0 - step);
        homogeneous = left.into_iter().chain(right.into_iter().skip(1)).collect();
        knots.extend([step - 1.0; 4]);
        knots.extend([0.0; 4]);
        knots.extend([1.0 - step; 4]);
    } else {
        knots.extend([0.0; 4]);
    }
    knots.extend([1.0; 5]);
    let mut points = Vec::with_capacity(homogeneous.len());
    let mut weights = Vec::with_capacity(homogeneous.len());
    let (mut delta, mut eta) = (0.0_f64, 0.0_f64);
    for [x, y, z, w] in homogeneous {
        if !w.is_positive() {
            return None;
        }
        let p = [x / w, y / w, z / w];
        let mid = p.map(Ivl::mid);
        let off = p
            .iter()
            .zip(mid)
            .map(|(c, m)| (*c - Ivl::from(m)).mag())
            .map(|m| m * m)
            .sum::<f64>()
            .sqrt();
        delta = delta.max(off);
        eta = eta.max((w.hi - w.lo) / w.lo);
        points.push(mid);
        weights.push(w.mid());
    }
    let mut diam = 0.0_f64;
    for p in &points {
        for q in &points {
            diam = diam.max(Point3::from(*p).distance(Point3::from(*q)));
        }
    }
    // A convex combination of the points moved by `delta` each, with weights off by a
    // relative `eta` each (moving each share by at most about `2 eta`): with slack.
    let bound = (delta + 3.0 * eta * diam) * (1.0 + 1e-6);
    if bound.is_nan() || bound > tol / 16.0 {
        return None;
    }
    // Both ends are the node, the same exact point with one weight (above): the last is the
    // first's copy, within `delta` and `eta` of it as of its own, so the lobe is closed to the
    // bit.
    if let Some(&first) = points.first()
        && let Some(last) = points.last_mut()
    {
        *last = first;
    }
    if let Some(&first) = weights.first()
        && let Some(last) = weights.last_mut()
    {
        *last = first;
    }
    let curve = NurbsCurve::new(KnotVector::new(4, knots).ok()?, points, Some(weights)).ok()?;
    Some((curve, bound, halves))
}

/// The sphere of radius `big` (`s`'s) against the cylinder of radius `r` (`c`'s), when
/// the axis stands `big - r > 0` from the centre, exactly or near it (module docs, "A sphere and a
/// cylinder near the class"): the lobes' form, the node and how the section stands to them.
fn sphere_cylinder(
    s: &Revolution,
    big: f64,
    c: &Revolution,
    r: f64,
    clip: &Clip<'_>,
    tol: f64,
) -> Option<(Trig, V, Stands)> {
    if Expansion::difference(big, r).sign() <= 0 || !near_the_class(s, big, c, r, tol) {
        return None;
    }
    let (off, zz) = off_the_class(s, big, c, r);
    let exact = off.sign() == 0;
    let stands = if exact {
        Stands::Exact
    } else {
        let off = (off.enclosure() / zz.enclosure()).mag();
        // Half the tolerance: an edge's trims need the rest of it.
        let within = opening([big, r], off).filter(|&d| d <= 0.5 * tol);
        if clip.rounded() {
            match within {
                Some(d) => Stands::Within(d),
                None => Stands::Touching(Touch::of([big, r], off, tol)?.gap),
            }
        } else if clip.stated() || as_radius(big, r, off) {
            // The curves' own rounding is added to it, and the sum held to it, in [`nodal`].
            Stands::Within(within.filter(|&d| d <= clip.ceiling())?)
        } else {
            return None;
        }
    };
    let (trig, node) = sphere_cylinder_form(s, big, c, r, exact);
    Some((trig, node, stands))
}

/// The gap up to which two cylinders that a caller asks to have read as placed ([`super::Places::Rounded`])
/// are read as touching: the rounding of the largest coordinate a point has that is within `r`,
/// the larger radius, of `at` ([`rounding_of_copies`]), `at` on an axis beside the touch.
///
/// This is a rule for reading a touch, not a bound on how far off one the stored places can be.
/// Pairs that touch as designed, placed by one random turn and move up to 1e6 out, stood off by at
/// most 0.12 of it where the axes' origins were within 1.5 of the larger radius, the turned
/// axes' share in that, and by 0.7 with an origin ten radii off beside the world's origin. A wall
/// whose origin is stored farther off yet, or that was moved many times, may be off by more, and is
/// then not read as touching. It is measured at the touch and not from the stored origins, so it
/// does not depend on where along an axis its origin is.
pub(super) fn places_rounded(at: Point3, r: f64) -> f64 {
    rounding_of_copies(size_of(at) + r).mm()
}

/// Whether the axis, its squared distance `off` from `(R - r)^2`, stands off the class by no more
/// than the rounding of the radius `big` itself ([`rounding_of_copies`]), wherever the pair is. So
/// near, the pair is the class for a caller that asks for the walls as stored, a Boolean's cut
/// among them: a cut of such a pair is pinched at the touch however it is built, while from some ten
/// times that gap on a cut may come out clean, in two pieces or in one, and has to stay so.
fn as_radius(big: f64, r: f64, off: f64) -> bool {
    let d = Ivl::from(big) - Ivl::from(r);
    gap(d, Ivl::from(off)).is_some_and(|g| g.hi <= rounding_of_copies(big).mm())
}

/// Whether the axis stands within `tol` of `big - r` from the centre. Most pairs stand far off
/// the class, so this is asked in plain arithmetic before [`off_the_class`].
fn near_the_class(s: &Revolution, big: f64, c: &Revolution, r: f64, tol: f64) -> bool {
    let [x, y, _] = c.axes.local(s.axes.o);
    (fmath::hypot(x, y) - (big - r)).abs() <= tol
}

/// How far the whole section may stand from the lobes, both ways, for the radii `[R, r]` and the
/// axis's squared distance `off` from `(R - r)^2` (module docs, "Where the whole section is
/// near"). `None` where that is no small part of the radii.
fn opening([big, r]: [f64; 2], off: f64) -> Option<f64> {
    let (bi, ri, two) = (Ivl::from(big), Ivl::from(r), Ivl::from(2.0));
    let (d, off) = (bi - ri, Ivl::from(off));
    let g = gap(d, off)?;
    let ratio = Ivl::from((ri / d).hi.max(1.0));
    let across = g * bi / d;
    let far = (ratio * (two * bi + g) * g + across * across).sqrt().hi;
    (far * SMALL <= d.lo.min(r)).then_some(far)
}

/// The most an axis stands off the class whose squared distance is `off` from `d^2`: `|g| = off /
/// (d' + d)`, and `d' >= d - off / d`.
fn gap(d: Ivl, off: Ivl) -> Option<Ivl> {
    let sum = Ivl::from(2.0) * d - off / d;
    sum.is_positive().then(|| Ivl::from((off / sum).hi))
}

/// How far the squared distance of the cylinder's axis `z` from the sphere's centre stands past
/// `(R - r)^2`, times `|z|^2`, and `|z|^2`, both exactly on the input doubles.
pub(super) fn off_the_class(
    s: &Revolution,
    big: f64,
    c: &Revolution,
    r: f64,
) -> (Expansion, Expansion) {
    let (centre, o, z) = (s.axes.o, c.axes.o, c.axes.z);
    // |w|^2 |z|^2 - (w . z)^2 less (R - r)^2 |z|^2, with w = centre - o.
    let w = [
        Expansion::difference(centre.x, o.x),
        Expansion::difference(centre.y, o.y),
        Expansion::difference(centre.z, o.z),
    ];
    let zs = [z.x, z.y, z.z].map(Expansion::of);
    let gap = Expansion::difference(big, r);
    let ww = dot_e(&w, &w);
    let zz = dot_e(&zs, &zs);
    let wz = dot_e(&w, &zs);
    let lhs = ww.mul(&zz).sub(&wz.mul(&wz));
    let rhs = gap.mul(&gap).mul(&zz);
    (lhs.sub(&rhs), zz)
}

/// The lobes' form and the node of the sphere of radius `big` and the cylinder of radius `r`
/// moved square to its axis until that stands `big - r` from the centre, where it stands already
/// if `exact`.
fn sphere_cylinder_form(
    s: &Revolution,
    big: f64,
    c: &Revolution,
    r: f64,
    exact: bool,
) -> (Trig, V) {
    let (centre, o, z) = (s.axes.o, c.axes.o, c.axes.z);
    // The frame, in intervals.
    let (cv, ov, zv) = (ivp(centre), ivp(o), ivv(z));
    let (bi, ri) = (Ivl::from(big), Ivl::from(r));
    let d = bi - ri;
    let zn = dot(zv, zv).sqrt();
    let zh = scale(zv, Ivl::from(1.0) / zn);
    let wv = sub(cv, ov);
    let foot = add(ov, scale(zh, dot(wv, zh)));
    let away = sub(foot, cv);
    // On the class the foot stands `d` away; near it, by the gap more or less.
    let length = if exact { d } else { dot(away, away).sqrt() };
    let u = scale(away, Ivl::from(1.0) / length);
    let y = cross(zh, u);
    let p = add(cv, scale(u, bi));
    let root = (d / ri).sqrt();
    let two = Ivl::from(2.0);
    let neg = |v: V| v.map(|x| x.times_point(-1.0));
    let zero = [Ivl::from(0.0); 3];
    // x - p = -r (1 + cos 2phi) u - r sin 2phi y - 2 r sqrt(d / r) cos phi z.
    let n = [
        p,
        neg(scale(zh, two * ri * root)),
        zero,
        sub(p, scale(u, two * ri)),
        neg(scale(y, ri)),
    ];
    let o = Ivl::from(0.0);
    let w = [Ivl::from(1.0), o, o, Ivl::from(1.0), o];
    (Trig { n, w }, p)
}

/// The ring torus of radii `[big, small]` about `axes` cut by the plane through `p0` normal
/// to `n`, when it touches the inner equator exactly or the curve that it would give stands
/// within `tol` of the section (module docs): `None` for any other plane, `General` as
/// [`nodal`]'s.
pub(super) fn torus_plane(
    axes: &Axes,
    [big, small]: [f64; 2],
    (n, p0): (Vec3, Point3),
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let inner = big - small;
    if inner <= 0.0 {
        return None;
    }
    // Most planes stand far off the class, so it is asked in plain arithmetic first.
    let nz = n.dot(axes.z);
    let s = (n - axes.z * nz).length();
    let rough = (n.dot(p0 - axes.o).abs() - (s * big - small)).abs();
    if !(nz.abs() * small <= tol && rough * inner.max(small) <= tol * tol) {
        return None;
    }
    let one = Ivl::from(1.0);
    let unit = |v: V| scale(v, one / dot(v, v).sqrt());
    let (nv, zv) = (unit(ivv(n)), unit(ivv(axes.z)));
    let (o, bi, ri) = (ivp(axes.o), Ivl::from(big), Ivl::from(small));
    let d = bi - ri;
    let two = Ivl::from(2.0);
    let at = dot(sub(ivp(p0), o), nv);
    // The node, and how far the section may stand from the curve through it.
    let (p, near) = if touches(axes, [big, small], (n, p0)) {
        (add(o, scale(nv, at)), 0.0)
    } else {
        let tilt = Ivl::from(dot(nv, zv).mag());
        let square = (one - tilt * tilt).sqrt();
        let gap = Ivl::from(at.mag()).hull(Ivl::from(at.mig())) - (square * bi - ri);
        let reach = Ivl::from(d.hi.max(small));
        let near = ((two * reach * Ivl::from(gap.mag())).sqrt() + two * tilt * ri).hi;
        // The bound is the node's, where the curve stands farthest off: that holds while the
        // opening is small beside the radii there.
        if !(near <= tol && near * SMALL <= inner.min(small)) {
            return None;
        }
        // The torus's point nearest the plane, where its normal is the plane's, dropped onto it.
        let side = Ivl::from(if at.mid() < 0.0 { -1.0 } else { 1.0 });
        let flat = unit(sub(nv, scale(zv, dot(nv, zv))));
        let out = add(scale(flat, side * bi), scale(nv, at - side * square * bi));
        (add(o, out), near)
    };
    let x = unit(cross(zv, nv));
    let z = cross(nv, x);
    // N = D p + 2 d sqrt(R r) cos phi x + r sqrt(R d) sin 2phi z,
    // D = d cos^2 phi + R sin^2 phi.
    let (none, zero) = ([Ivl::from(0.0); 3], Ivl::from(0.0));
    let trig = Trig {
        n: [
            scale(p, bi),
            scale(x, two * d * (bi * ri).sqrt()),
            none,
            scale(p, d),
            scale(z, ri * (bi * d).sqrt()),
        ],
        w: [bi, zero, zero, d, zero],
    };
    // The curve meets the meridian circles' angle `psi` at the height `r sin psi`, and where
    // `x^2 = (R + r cos psi)^2 - d^2`: of the two, the one it crosses rather than grazes.
    let mut tube = Vec::new();
    for psi in clip.tube().into_iter().flatten() {
        let (sn, cs) = fmath::sin_cos(psi);
        if sn.abs() <= cs.abs() {
            tube.push((axes.z, -axes.z.dot(axes.o.to_vec()) - small * sn));
        } else {
            let rho = big + small * cs;
            let h = ((rho - inner) * (rho + inner)).max(0.0).sqrt();
            let along = Vec3::from(x.map(Ivl::mid));
            let c = along.dot(axes.o.to_vec());
            tube.extend([(along, -c - h), (along, -c + h)]);
        }
    }
    Some(answer(&trig, p, clip, &tube, None, near, tol).map_or(Closed::General, Closed::Solved))
}

/// How many times the opening a ring torus's radii at the node are at least.
const SMALL: f64 = 16.0;

/// Whether the plane through `p0` normal to `n` touches the inner equator exactly: `n` square
/// to the axis and `(n . (p0 - o))^2 = (R - r)^2 |n|^2`, on the input doubles.
fn touches(axes: &Axes, [big, small]: [f64; 2], (n, p0): (Vec3, Point3)) -> bool {
    let ne = [n.x, n.y, n.z].map(Expansion::of);
    let ze = [axes.z.x, axes.z.y, axes.z.z].map(Expansion::of);
    if dot_e(&ne, &ze).sign() != 0 {
        return false;
    }
    let w = [
        Expansion::difference(p0.x, axes.o.x),
        Expansion::difference(p0.y, axes.o.y),
        Expansion::difference(p0.z, axes.o.z),
    ];
    let (at, gap) = (dot_e(&w, &ne), Expansion::difference(big, small));
    let rhs = gap.mul(&gap).mul(&dot_e(&ne, &ne));
    at.mul(&at).sub(&rhs).sign() == 0
}

/// Whether two cylinders are the tangent tee (module docs) on their input doubles: their
/// axes exactly square and exactly `R - r > 0` apart, `R` the larger radius. The class
/// [`intersect`](super::intersect) answers with the nodal quartic, so a caller can decide
/// on it before asking: the pair is that closed form's, certified to a sixteenth of the
/// tolerance, or [`Closed::General`] where its rounding cannot be bounded so; never
/// another closed form or the general path's trace. Either order; the senses do not
/// matter. (The oblique tee is answered the same way, but this asks for square axes.)
#[must_use]
pub fn tangent_tee(a: &Cylinder, b: &Cylinder) -> bool {
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let axis = |c: &Cylinder| (c.frame().origin(), *c.frame().z());
    let square = |[(_, za), (_, zb)]: [(Point3, Vec3); 2]| {
        let ae = [za.x, za.y, za.z].map(Expansion::of);
        let be = [zb.x, zb.y, zb.z].map(Expansion::of);
        dot_e(&ae, &be).sign() == 0
    };
    let axes = if ra > rb {
        ([axis(a), axis(b)], ra, rb)
    } else {
        ([axis(b), axis(a)], rb, ra)
    };
    square(axes.0) && tee(axes.0, axes.1, axes.2).is_some()
}

/// The axes' common normal `a x b` and the triple `(o_b - o_a) . (a x b)`, exactly (its sign
/// says on which side of `a`'s axis `b`'s lies).
pub(super) fn triple([(oa, za), (ob, zb)]: [(Point3, Vec3); 2]) -> ([Expansion; 3], Expansion) {
    let axb = cross_e(
        &[za.x, za.y, za.z].map(Expansion::of),
        &[zb.x, zb.y, zb.z].map(Expansion::of),
    );
    let w = [
        Expansion::difference(ob.x, oa.x),
        Expansion::difference(ob.y, oa.y),
        Expansion::difference(ob.z, oa.z),
    ];
    let t = dot_e(&w, &axb);
    (axb, t)
}

/// `a x b`, exactly.
pub(super) fn cross_e(
    [a0, a1, a2]: &[Expansion; 3],
    [b0, b1, b2]: &[Expansion; 3],
) -> [Expansion; 3] {
    [
        a1.mul(b2).sub(&a2.mul(b1)),
        a2.mul(b0).sub(&a0.mul(b2)),
        a0.mul(b1).sub(&a1.mul(b0)),
    ]
}

/// Whether the axes `[(o_a, z_a), (o_b, z_b)]` of a cylinder of radius `big` and one of
/// radius `r` cross (are not parallel) exactly `big - r > 0` apart, on the input doubles:
/// `(o_b - o_a) . (z_a x z_b)`, `None` off the class.
fn tee(axes: [(Point3, Vec3); 2], big: f64, r: f64) -> Option<Expansion> {
    let gap = Expansion::difference(big, r);
    if gap.sign() <= 0 {
        return None;
    }
    let (axb, t) = triple(axes);
    let cross2 = dot_e(&axb, &axb);
    if cross2.sign() == 0 {
        return None;
    }
    // (w . (a x b))^2 = (R - r)^2 |a x b|^2.
    let lhs = t.mul(&t);
    let rhs = gap.mul(&gap).mul(&cross2);
    (lhs.sub(&rhs).sign() == 0).then_some(t)
}

/// The cylinder of radius `big` (`a`'s) against the smaller one of radius `r` (`b`'s),
/// when their axes cross exactly `R - r` apart ([`tee`]) or near it ([`near_tee`]): the
/// lobes, clipped (`None` for any other pair, `General` as [`nodal`]'s).
fn crossing_cylinders(
    a: &Revolution,
    big: f64,
    b: &Revolution,
    r: f64,
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let axes = [(a.axes.o, a.axes.z), (b.axes.o, b.axes.z)];
    let (triple, stands) = tee_of(axes, [big, r], tol, clip.rounded())?;
    let (trig, p) = crossing_form(axes, big, r, &triple);
    Some(stands.answer(&trig, p, clip, tol))
}

/// The side and the reading of a tee ([`crossing_cylinders`]); `rounded` where walls a rounding off their
/// touch are asked for as touching.
fn tee_of(
    axes: [(Point3, Vec3); 2],
    [big, r]: [f64; 2],
    tol: f64,
    rounded: bool,
) -> Option<(Expansion, Stands)> {
    if let Some(t) = tee(axes, big, r) {
        return Some((t, Stands::Exact));
    }
    if let Some((t, near)) = near_tee(axes, big, r, tol) {
        return Some((t, Stands::Within(near)));
    }
    // perf: a pair not asked about as rounded ends here, as it did.
    if !rounded {
        return None;
    }
    let (t, gap) = stored_tee(axes, [big, r])?;
    Some((t, Stands::Touching(gap)))
}

/// Whether [`nodal`] takes the two cylinders as a tee: their section is two lobes that cross in one node, where
/// the smaller touches the larger from inside. `rounded` as [`tee_of`]'s.
pub(super) fn is_tee([ra, rb]: [&Revolution; 2], tol: f64, rounded: bool) -> bool {
    let (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) = (ra.form, rb.form) else {
        return false;
    };
    let axis = |x: &Revolution| (x.axes.o, x.axes.z);
    let (axes, r) = if r1 > r2 {
        ([axis(ra), axis(rb)], [r1, r2])
    } else {
        ([axis(rb), axis(ra)], [r2, r1])
    };
    tee_of(axes, r, tol, rounded).is_some()
}

/// A cylinder's axis and radius.
fn rod(x: &Revolution) -> Option<((Point3, Vec3), f64)> {
    match x.form {
        Form::Cylinder { r } => Some(((x.axes.o, x.axes.z), r)),
        _ => None,
    }
}

/// Two cylinders in [`tee_of`]'s order, asked about as touching.
struct Tee {
    /// The axes, the larger cylinder's first.
    axes: [(Point3, Vec3); 2],
    /// The radii, in that order.
    r: [f64; 2],
    /// [`tee_of`]'s side.
    triple: Expansion,
    /// How the pair stands to the class.
    stands: Stands,
}

/// The two cylinders as a [`Tee`], `None` where they are none even asked about as touching.
fn as_tee([ra, rb]: [&Revolution; 2], tol: f64) -> Option<Tee> {
    let ((a, r1), (b, r2)) = (rod(ra)?, rod(rb)?);
    let (axes, r) = if r1 > r2 {
        ([a, b], [r1, r2])
    } else {
        ([b, a], [r2, r1])
    };
    let (triple, stands) = tee_of(axes, r, tol, true)?;
    Some(Tee {
        axes,
        r,
        triple,
        stands,
    })
}

impl Tee {
    /// Whether the walls as stored cross no farther from the touch than a corner of them may be read over (module
    /// docs, "The touch in a corner"). Walls that touch as stored, or cross within the tolerance of it, do.
    fn opens_within(&self, tol: f64) -> bool {
        let Stands::Touching(gap) = self.stands else {
            return true;
        };
        let [(_, za), (_, zb)] = self.axes;
        let sine = za.cross(zb).length() / (za.length() * zb.length());
        (2.0 * self.r[1] * gap).sqrt() <= 2.0 * tol * sine
    }
}

/// Whether the two cylinders touch from inside as they were placed ([`stored_tee`]) and not as stored, near enough
/// for a corner of them to be read as touching, by their axes.
pub(super) fn touches_as_placed(on: [&Revolution; 2], tol: f64) -> bool {
    as_tee(on, tol).is_some_and(|t| matches!(t.stands, Stands::Touching(_)) && t.opens_within(tol))
}

/// How far two rods stand from being one cylinder: the most their radii differ, or either's axis is off the other's
/// at `far` from its own origin, the same whichever comes first.
fn rods_apart([((o, z), r), ((p, w), q)]: [((Point3, Vec3), f64); 2], far: f64) -> f64 {
    let off = |(o, z): (Point3, Vec3), at: Point3| {
        let d = at - o;
        (d - z * d.dot(z)).length()
    };
    [far, -far].iter().fold((r - q).abs(), |m, &h| {
        m.max(off((o, z), p + w * h)).max(off((p, w), o + z * h))
    })
}

/// The parts among `parts` of the wall its first one is of, or `None` where they are not told alike from each of them.
/// They are the parts within `tol` of the first, over the length all of `parts` lie in. Each has to be within `tol` of
/// each other too, and no other part of any of them. So the first may be any of them, and the answer is the same.
///
/// `pay` is asked before each look at a part.
// perf: three looks at each part, and only where a part stands between a quarter of `tol` and four times it from the
// first, all of `parts` against each of the wall's.
fn one_wall<'w, 'a, E>(
    parts: &'w [(Revolution, Part<'a>)],
    tol: f64,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<Option<Vec<&'w (Revolution, Part<'a>)>>, E> {
    let Some(first) = parts.first().and_then(|(x, _)| rod(x)) else {
        return Ok(None);
    };
    // A length that holds every part, from the origin of any.
    let (mut least, mut most, mut high) = (first.0.0, first.0.0, 0.0_f64);
    for (x, _) in parts {
        pay()?;
        let o = x.axes.o;
        least = Point3::new(least.x.min(o.x), least.y.min(o.y), least.z.min(o.z));
        most = Point3::new(most.x.max(o.x), most.y.max(o.y), most.z.max(o.z));
        high = x.heights.iter().fold(high, |m, h| m.max(h.abs()));
    }
    let far = high + (most - least).length();
    let apart = |a, x: &Revolution| rod(x).map_or(f64::INFINITY, |b| rods_apart([a, b], far));
    let (mut wall, mut plain) = (Vec::new(), true);
    for part in parts {
        pay()?;
        let off = apart(first, &part.0);
        if off <= tol {
            wall.push(part);
        }
        plain &= off <= 0.25 * tol || off > 4.0 * tol;
    }
    if !plain {
        for own in &wall {
            let Some(own) = rod(&own.0) else {
                return Ok(None);
            };
            for (x, _) in parts {
                pay()?;
                if (apart(own, x) <= tol) != (apart(first, x) <= tol) {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(wall))
}

/// The touch of the first cylinder of either list where the two touch from inside as they were placed
/// ([`touches_as_placed`]) and that is a corner of the walls: over all the parts of either wall that its list holds,
/// no more than one branch of the section runs from the touch into both (module docs, "The touch in a corner").
/// Nothing in it goes by the order of either list, but that the walls are those of the first two: each pair of their
/// parts has to pass the opening's bound, and the touch is the middle of the pairs' own.
///
/// `clip` makes a pair's clip, asking for it as touching. `pay` is asked before each look at a part, at a pair of them
/// and before each section that is solved. Only the look at the first two's axes comes before it, the same few steps
/// for any lists.
// perf: a pair's form is made twice, for its node and again for its section. Kept from the first walk to the second
// they would take 784 bytes a pair, 3 GiB for two walls of 2,048 parts. What is kept grows with the two lists alone.
pub(super) fn touch_in_a_corner<'a, E>(
    walls: [&[(Revolution, Part<'a>)]; 2],
    clip: impl Fn(Part<'a>, Part<'a>) -> Clip<'a>,
    tol: f64,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<Option<Point3>, E> {
    let [Some((first_a, _)), Some((first_b, _))] = walls.map(<[_]>::first) else {
        return Ok(None);
    };
    if !touches_as_placed([first_a, first_b], tol) {
        return Ok(None);
    }
    let [parts_a, parts_b] = walls;
    let Some(wall_a) = one_wall(parts_a, tol, &mut pay)? else {
        return Ok(None);
    };
    let Some(wall_b) = one_wall(parts_b, tol, &mut pay)? else {
        return Ok(None);
    };
    let form = |ra: &Revolution, rb: &Revolution| {
        let tee = as_tee([ra, rb], tol).filter(|t| t.opens_within(tol))?;
        let (trig, p) = crossing_form(tee.axes, tee.r[0], tee.r[1], &tee.triple);
        Some((trig, p, tee.stands))
    };
    let mut span: Option<[Point3; 2]> = None;
    for (ra, _) in &wall_a {
        for (rb, _) in &wall_b {
            pay()?;
            // A part stored a little off its wall may be no such touch: then nothing is told of the walls.
            let Some((_, p, _)) = form(ra, rb) else {
                return Ok(None);
            };
            let q = point(p);
            let [l, m] = span.unwrap_or([q; 2]);
            span = Some([
                Point3::new(l.x.min(q.x), l.y.min(q.y), l.z.min(q.z)),
                Point3::new(m.x.max(q.x), m.y.max(q.y), m.z.max(q.z)),
            ]);
        }
    }
    let Some([least, most]) = span.filter(|[l, m]| l.distance(*m) <= tol) else {
        return Ok(None);
    };
    let node = least + (most - least) * 0.5;
    let (mut held, mut branches) = (false, 0);
    for (ra, pa) in &wall_a {
        for (rb, pb) in &wall_b {
            pay()?;
            let Some((trig, p, stands)) = form(ra, rb) else {
                return Ok(None);
            };
            let (curves, points) = match stands.answer(&trig, p, &clip(*pa, *pb), tol) {
                Closed::Solved(Intersection::Pieces { curves, points }) => (curves, points),
                Closed::Solved(Intersection::Empty) => continue,
                _ => return Ok(None),
            };
            // Counted against its own node, and against the walls' where the two are not one to the bit.
            let own = point(p);
            branches += (curves.iter())
                .flat_map(|c| [c.span.min(), c.span.max()].map(|t| c.curve.point(t)))
                .filter(|q| q.distance(own) <= tol || q.distance(node) <= tol)
                .count();
            held |= !points.is_empty();
            if branches > 1 {
                return Ok(None);
            }
        }
    }
    Ok(held.then_some(node))
}

/// The lobes' form and the node of the tee of radii `big` and `r` on `axes`, `triple` the sign of
/// its side (module docs).
fn crossing_form(axes: [(Point3, Vec3); 2], big: f64, r: f64, triple: &Expansion) -> (Trig, V) {
    let [(oa, za), (ob, zb)] = axes;
    let one = Ivl::from(1.0);
    let unit = |v: V| scale(v, one / dot(v, v).sqrt());
    let (ah, bh) = (unit(ivv(za)), unit(ivv(zb)));
    let wv = sub(ivp(ob), ivp(oa));
    let side = if triple.sign() > 0 { 1.0 } else { -1.0 };
    let n = unit(cross(ah, bh)).map(|x| x.times_point(side));
    // The foot of the common perpendicular on `a`'s axis, the node `R` along it.
    let k = dot(ah, bh);
    let along = (dot(wv, ah) - dot(wv, bh) * k) / (one - k * k);
    let p = add(add(ivp(oa), scale(ah, along)), scale(n, Ivl::from(big)));
    // The cone from the node cut by `v . b = 1`: `u = A_u cos phi`, `w = w_0 + A_w sin phi`
    // along `n` and `c` (module docs).
    let c = cross(n, bh);
    let s = dot(c, ah);
    let s2 = s * s;
    let (bi, ri) = (Ivl::from(big), Ivl::from(r));
    let e = bi - ri;
    let g = e + ri * s2;
    let w0 = Ivl::from(0.0) - ri * k * s / g;
    let rrs = ri * bi * s2;
    let au2 = rrs / (e * g);
    let aw2 = rrs / (g * g);
    let (au, aw) = (au2.sqrt(), aw2.sqrt());
    let two = Ivl::from(2.0);
    // W = u^2 + w^2, over `sin^2, cos, sin, cos^2, sin 2phi`.
    let z = Ivl::from(0.0);
    let w02 = w0.square();
    let w = [aw2 + w02, z, two * w0 * aw, au2 + w02, z];
    // N = W p - 2 r u (b + u n + w c).
    let neg = |v: V| v.map(|x| x.times_point(-1.0));
    let ru2 = two * ri * au2;
    let n_ = [
        scale(p, w[0]),
        neg(scale(add(bh, scale(c, w0)), two * ri * au)),
        scale(p, w[2]),
        sub(scale(p, w[3]), scale(n, ru2)),
        neg(scale(c, ri * au * aw)),
    ];
    (Trig { n: n_, w }, p)
}

/// Two cylinders whose axes cross `R - r + gap` apart, `gap` no more than [`places_rounded`], whose
/// opening is past the tolerance ([`near_tee`]'s are not; module docs, "The tee placed far out"):
/// `Some((triple, |gap|))`, the most the smaller stands from the tee's curve. `None` for any other
/// pair, or where the opening, at most `sqrt(2 (R + r) |gap|) / |s|`, is no longer
/// small beside `r` and `R - r`.
fn stored_tee(axes: [(Point3, Vec3); 2], [big, r]: [f64; 2]) -> Option<(Expansion, f64)> {
    let inner = big - r;
    if inner <= 0.0 {
        return None;
    }
    let [(oa, za), (ob, zb)] = axes;
    // Plain arithmetic first, as in `near_tee`.
    let normal = za.cross(zb);
    let sine = normal.length() / (za.length() * zb.length());
    let apart = (ob - oa).dot(normal).abs() / normal.length();
    // Where the larger's axis passes the smaller's.
    let along = (ob - oa).cross(zb).dot(normal) / normal.dot(normal);
    let rounded = places_rounded(oa + za * along, big);
    let opening = (2.0 * (big + r) * rounded).sqrt() / sine;
    let close = (apart - inner).abs() <= 2.0 * rounded && opening * SMALL <= inner.min(r);
    if !close {
        return None;
    }
    let (axb, triple) = triple(axes);
    let cross2 = dot_e(&axb, &axb);
    if triple.sign() == 0 || cross2.sign() == 0 {
        return None;
    }
    // The distance once, from exact products: at a small angle a rounded normal would move it.
    let (t, c2) = (triple.enclosure(), cross2.enclosure());
    let gap = (Ivl::from(t.mag()).hull(Ivl::from(t.mig())) / c2.sqrt()
        - (Ivl::from(big) - Ivl::from(r)))
    .mag();
    (gap <= rounded).then_some((triple, gap))
}

/// Two cylinders whose axes cross `R - r + gap` apart, `gap` not zero (the tee on the input
/// doubles is [`tee`]'s): the tee's curve, made with the smaller cylinder moved by `gap`
/// along the common perpendicular, stands within `near` of the section (module docs,
/// "Cylinders near the tee"). `Some((triple, near))` where a coarser bound, which chooses the
/// path, and `near`, both rounded up, are within the tolerance and a [`SMALL`]th of `r` and
/// `R - r`; `None` otherwise (the general path's).
fn near_tee(axes: [(Point3, Vec3); 2], big: f64, r: f64, tol: f64) -> Option<(Expansion, f64)> {
    let inner = big - r;
    if inner <= 0.0 {
        return None;
    }
    let [(oa, za), (ob, zb)] = axes;
    // Most pairs stand far off the class, so it is asked in plain arithmetic first: the
    // opening is at least `sqrt(2 R |gap|)`.
    let (ua, ub) = (za / za.length(), zb / zb.length());
    let normal = ua.cross(ub);
    let w = ob - oa;
    let rough_gap = (w.dot(normal).abs() / normal.length() - inner).abs();
    let close = rough_gap * big <= tol * tol;
    if !close {
        return None;
    }
    let (axb, triple) = triple(axes);
    if triple.sign() == 0 || dot_e(&axb, &axb).sign() == 0 {
        return None;
    }
    let (av, bv, wv) = (ivv(za), ivv(zb), sub(ivp(ob), ivp(oa)));
    let cr = cross(av, bv);
    let cr2 = dot(cr, cr);
    // Which pairs this closed form takes is asked with a coarser bound than the one stated
    // below, on purpose: the opening plus the way round the missing arc, both at their
    // largest. Asked with the stated bound, more pairs would come here, and each would get a
    // node where the general path resolves two branches that pass each other; faces that
    // build on those branches were lost so (nearly equal rods, PR #622).
    let projection = dot(wv, cr);
    let dist = Ivl::from(projection.mag()) / cr2.sqrt();
    let (bi, ri) = (Ivl::from(big), Ivl::from(r));
    let gap = Ivl::from((dist - bi + ri).mag());
    // `|s|` and `|k|`: the sine and cosine of the axes' angle.
    let ab2 = dot(av, av) * dot(bv, bv);
    let sn = Ivl::from((cr2 / ab2).sqrt().mig());
    let cs = Ivl::from((dot(av, bv) / ab2.sqrt()).mag());
    let two = Ivl::from(2.0);
    let screen = (gap
        + ((two * bi + gap) * gap).sqrt() / sn
        + (Ivl::from(5.0) * ri * gap).sqrt() * (Ivl::from(1.0) + cs / sn))
        .hi;
    let fits = |d: f64| d.is_finite() && d <= tol && d * SMALL <= inner.min(r);
    if !fits(screen) {
        return None;
    }
    // How far the section may stand off, stated. The distance may be below `R - r`, where the
    // projection's lower end gives the larger gap, so both ends are kept.
    let dist = Ivl::from(projection.mig()).hull(Ivl::from(projection.mag())) / cr2.sqrt();
    let gap = Ivl::from((dist - bi + ri).mag());
    let four = Ivl::from(4.0);
    let spread = ((bi - ri) * (bi - ri) + four * cs * cs * bi * ri).sqrt();
    let near = ((gap * (bi + ri + spread)).sqrt() / sn).hi;
    fits(near).then_some((triple, near))
}

pub(super) fn dot_e(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0.mul(b0).add(&a1.mul(b1)).add(&a2.mul(b2))
}

fn ivp(p: Point3) -> V {
    [p.x, p.y, p.z].map(Ivl::from)
}

fn ivv(v: Vec3) -> V {
    [v.x, v.y, v.z].map(Ivl::from)
}

fn point(v: V) -> Point3 {
    let [x, y, z] = v.map(Ivl::mid);
    Point3::new(x, y, z)
}

fn add([a0, a1, a2]: V, [b0, b1, b2]: V) -> V {
    [a0 + b0, a1 + b1, a2 + b2]
}

fn sub([a0, a1, a2]: V, [b0, b1, b2]: V) -> V {
    [a0 - b0, a1 - b1, a2 - b2]
}

fn scale(a: V, k: Ivl) -> V {
    a.map(|x| x * k)
}

fn dot([a0, a1, a2]: V, [b0, b1, b2]: V) -> Ivl {
    a0 * b0 + a1 * b1 + a2 * b2
}

fn cross([a0, a1, a2]: V, [b0, b1, b2]: V) -> V {
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod placed_tests;
