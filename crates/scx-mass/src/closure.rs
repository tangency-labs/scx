// Written for solidcorex. Apache-2.0.
//! Gap closure for a use with a recorded accuracy (research 72 §14.17; the pin's #16735).
//!
//! A pcurve recorded with an accuracy runs within that bound of its edge's curve, not on
//! it, so two faces of an edge leave a gap between them and the divergence theorem's fields
//! leak through it, to first order in the bound and differently for each origin. The face is
//! closed onto the edges instead, so the faces share the edges' curves and the vertices
//! exactly and bound one closed surface:
//!
//! - along each such use, a **strip**: the ruled surface from the pcurve's image `P(t)` to
//!   the edge's curve `E(t)` at the same `t`. A use's pcurve runs over the edge's own
//!   interval, so `t` is the correspondence the record states and no nearest-point search
//!   is made (the pin marches a grid of nearest points because its trims have no such
//!   promise);
//! - at each corner of the loop next to such a use, a **fan** over the polygon `P_end`,
//!   `E_end`, the vertex, `E_start`, `P_start`, from its centroid.
//!
//! The volume terms take the flux of their integrands through both. The area terms take the
//! part of each that lies in the face (PF7143): its area vector along the face's own normal at
//! the pcurve's image, positive past the face's boundary and negative inside it. So a face's
//! area is that of its surface up to its edges, however far inside or outside them its trims
//! run. The pin closes the volume alone (#16735) and states no error. The area's error states:
//!
//! - the turn of the normal across the gap, by the largest curvature over the strip, enclosed over
//!   a box proved to hold it, and never more than the strip's whole width (a cone's apex, a tight
//!   net: [`area_off`]; there it is an estimate, [`crate::Mass::area_owed`]), along the longer of the edge and the pcurve's image, each at most its
//!   enclosed speed long between two of its knots. The width is the recorded gap, or, where that
//!   states more than is asked or a sample is seen past it, the gap searched for and proved
//!   ([`crate::face`]). A sample never narrows it;
//! - the whole of each corner's fan, however its strips overlap there.
//!
//! The records are what the bodies' makers wrote. One that is not proved (a sampled body's), or that a
//! sample contradicts, is no bound, and neither then is an error that rests on it:
//! [`crate::Mass::gaps_proved`] says so.
//!
//! How far the edge itself stands off the face's surface is stated beside the error
//! ([`crate::Mass::area_edges`]): the area is up to the edges as stored.
//!
//! An edge with a recorded accuracy on any of its uses, or on itself, is closed on all of them
//! ([`crate::face::closing`]), an exact one by a strip of no width; an edge with none gets
//! nothing.
//!
//! The strip is integrated along `t` by the face's own step control (a tenth of the
//! accuracy, its estimate in the face's error); both are polynomial of degree 4 across the
//! ruling and so taken there by the 3-point Gauss rule, exactly. What the closure cannot
//! count is the tube between the recorded surface and the closed one, `pi tol^2 L` for a
//! use of length `L` and bound `tol`, and a ball `4/3 pi tol^3` at a corner: each is added
//! to the error by the divergence of each integrand over that volume ([`model_error`]).
//! Where the strip or the corner is found wider than the records say (a use off by more than
//! any of its edge's bounds), that width is taken for `tol`, so the gap shows in the error.

use std::borrow::Cow;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::consts::GAUSS_LEGENDRE_3;
use scx_num::eft::two_sum_error;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::{Affine, square_range};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::patch::Jet;
use scx_surface::trace_refit::image_speed;
use scx_surface::{Cone, Cylinder, Definition, Plane, Sphere, Surface, Torus};

use crate::breaks::in_span;
use crate::face::{
    EVAL_ROUNDINGS, NetRead, POINT_ROUNDINGS, StripPlace, Terms, abs3, derivative_error_at,
};
use crate::integrand::{FIRST_MONOMIAL, MONOMIALS, Set};
use crate::kronrod::{Fail, MAX_COMPONENTS};
use crate::rounding::{gamma, larger};

/// The face's unit normal (the natural one's way) from its partials, or `None` where they
/// span no plane: there a gap has no part known to lie in the face.
pub(crate) fn facing(su: Vec3, sv: Vec3) -> Option<Vec3> {
    let n = su.cross(sv);
    let len = n.length();
    (len > 0.0 && len.is_finite()).then(|| n * (1.0 / len))
}

/// What a surface's partials enclosed over a uv box say of it there ([`metric_over`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Metric {
    /// An upper bound of the normal curvature in size.
    bend: f64,
    /// A path in the surface over the box is at least this long per unit of `u`, and of `v`: the
    /// part of a partial across the other one, at its least.
    least: [f64; 2],
    /// A path in the surface over the box is at most this long per unit of its length in uv.
    speed: f64,
    /// The most the normal turns, in all, at the lines in the box where it may jump, which `bend`
    /// says nothing of: infinite where that is not bounded.
    jump: f64,
    /// The most the point itself steps at such lines (an offset of a surface whose normal jumps).
    step: f64,
}

/// [`Metric`] of `surface` over the box `uv`, enclosed. The curvature is the second form's
/// entries over the first's, both read along unit partials, the first's smallest value
/// `1 - |cos|` of the angle between them. `None` where the box is not enclosed or the partials
/// may fold or vanish in it (a cone's apex, a sphere's pole, a tight net's wide box).
///
/// The partials are enclosed piece by piece and hulled, so they hold no turn of the normal
/// between two pieces. Where a knot, a cut or a joint in the box leaves the first partials free to
/// step ([`Procedural::smoothness`], a net's own multiplicities), that turn is bounded from a net's
/// control points ([`normal_jump`]: an arc written as a net has such knots and does not turn at
/// them) and is infinite on any other surface.
///
/// [`Procedural::smoothness`]: scx_surface::Procedural::smoothness
// perf: a net's control points beside each full knot in the box (row PF7143)
pub(crate) fn metric_over(surface: &Surface, uv: Extent2d) -> Option<Metric> {
    if let Surface::Procedural(p) = surface
        && let Definition::Offset(o) = p.definition()
    {
        // an offset's curvatures are its base's, `k / (1 - d k)`, on the base's parameters, and its
        // partials the base's times `1 - d k` for some `k` within the bend either way; its place
        // then scales all of it
        let scale = similar_scale(o.place())?;
        let (lo, hi) = (uv.min(), uv.max());
        let [fu, fv] = o.flip();
        let along = |flip: bool, a: f64, b: f64| if flip { (-b, -a) } else { (a, b) };
        let ((u0, u1), (v0, v1)) = (along(fu, lo.x, hi.x), along(fv, lo.y, hi.y));
        let base = metric_over(o.base(), Extent2d::from_bounds(u0, v0, u1, v1)?)?;
        let far = o.distance().mm().abs();
        let turn = base.bend * far;
        let left = 1.0 - turn;
        let grown = 1.0 + turn;
        let [lu, lv] = base.least;
        let up = scale * (1.0 + 1e-11);
        let down = scale * (1.0 - 1e-11);
        return (left > 0.0).then(|| Metric {
            bend: base.bend / left / down,
            least: [lu * left * down, lv * left * down],
            speed: base.speed * grown * up,
            jump: base.jump,
            // the normal's tip is no farther than the turn
            step: if base.jump > 0.0 {
                (base.step + far * base.jump) * up
            } else {
                base.step * up
            },
        });
    }
    let own;
    let read = match surface {
        Surface::Procedural(p) => match p.exact_shared_net() {
            Some(net) => {
                own = Surface::Nurbs(std::sync::Arc::clone(net));
                &own
            }
            None => surface,
        },
        _ => surface,
    };
    let j = match read {
        // the Taylor form of each knot piece: looser over a wide box than the Bernstein form of
        // `Surface::jet_over`, as tight over a narrow one, and a small part of its cost
        Surface::Nurbs(n) => net_jet(n, uv)?,
        // a sweep, a drafted wall: read from its definition
        Surface::Procedural(p) => read
            .swept_jet_over(uv)
            .or_else(|| p.defining_jet_over(uv))?,
        _ => read.swept_jet_over(uv)?,
    };
    let n = j.normal();
    let size = |v: Vec3<Ivl>| v.dot(v).sqrt();
    let (su, sv, sn) = (size(j.su), size(j.sv), size(n));
    let (a, b, least) = (su.lo, sv.lo, sn.lo);
    // a size's enclosure may end below zero, rounded outward: nothing is divided by it
    if !(a > 0.0 && b > 0.0 && least > 0.0) {
        return None;
    }
    let across = 1.0 - (j.su.dot(j.sv)).mag() / (a * b);
    let turn = |s: Vec3<Ivl>, by: f64| s.dot(n).mag() / (least * by);
    let bend = (turn(j.suu, a * a) + 2.0 * turn(j.suv, a * b) + turn(j.svv, b * b)) / across;
    // the few plain operations above round by far less than this
    let bend = bend * (1.0 + 1e-12);
    let jump = match read {
        Surface::Nurbs(n) => normal_jump(n, uv, [su.hi, sv.hi], least),
        // a blend is read as its net
        Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_)) => {
            normal_jump(p.net(), uv, [su.hi, sv.hi], least)
        }
        Surface::Procedural(p) if may_fold(p, uv) => f64::INFINITY,
        _ => 0.0,
    };
    (across > 0.0 && bend.is_finite()).then(|| Metric {
        bend,
        least: [least / sv.hi, least / su.hi],
        speed: fmath::hypot(su.hi, sv.hi) * (1.0 + 1e-12),
        jump,
        step: 0.0,
    })
}

/// Whether a line where the first partials of `p` may step runs inside `uv`. A screw's stations of one
/// width are among [`Procedural::smoothness`]'s lines for the rounding of its rate of turn; that rate
/// is a factor of one partial and turns no normal, so along a sweep's path its kinks are read
/// instead ([`Procedural::kinks_inside`]).
///
/// [`Procedural::smoothness`]: scx_surface::Procedural::smoothness
/// [`Procedural::kinks_inside`]: scx_surface::Procedural::kinks_inside
fn may_fold(p: &scx_surface::Procedural, uv: Extent2d) -> bool {
    let (lo, hi) = (uv.min(), uv.max());
    let lines = p.smoothness(uv);
    let steps = |axis, a: f64, b: f64| {
        let on = lines.lines(axis);
        on.iter().any(|&(t, order)| a < t && t < b && order < 1)
    };
    let along = match p.definition() {
        Definition::Sweep(_) => !p.kinks_inside(ParamAxis::U, lo.x, hi.x).is_empty(),
        _ => steps(ParamAxis::U, lo.x, hi.x),
    };
    along || steps(ParamAxis::V, lo.y, hi.y)
}

/// The scale of a similarity, a mirror among them; `None` for any other map.
fn similar_scale(a: &Affine) -> Option<f64> {
    // the squares are taken where they fit: two infinite or two vanished ones would compare equal
    let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
    let by = square_range(&axes);
    let [x, y, z] = axes.map(|v| v * by);
    let k = x.length();
    let near = |v: f64, to: f64| (v - to).abs() <= 1e-12 * k * k;
    let square = near(y.dot(y), k * k) && near(z.dot(z), k * k);
    let right = near(x.dot(y), 0.0) && near(y.dot(z), 0.0) && near(z.dot(x), 0.0);
    (k > 0.0 && square && right).then_some(k / by)
}

/// The most the normal of `n` turns, added up over the knot lines strictly inside `uv` where its
/// first partials may step: those of a knot as many times as the degree, and a closed net's cuts.
/// `most` bounds the length of each partial over the box and `least` its normal's from below.
/// Infinite where a turn is not bounded, or may be more than half a radian.
///
/// Across such a line the partial along it is one vector `T`, and the partial across it is `L` on one side
/// and `R` on the other. The normals are `L x T` and `R x T`, so for any `k > 0` the second is
/// `(R - k L) x T` off a positive multiple of the first, and their angle's sine at most
/// `|R - k L| |T|` over the second's length. In homogeneous coordinates `L` and `R` are combinations of
/// the rows of control points beside the line, and a multiple `m` of the line's own row moves neither
/// (it is the point's own direction). So `R - k L - m P`, control point by control point, bounds the
/// difference by its largest, whatever `k` and `m`; they are read off one control point.
fn normal_jump(n: &NurbsSurface<3>, uv: Extent2d, most: [f64; 2], least: f64) -> f64 {
    let (lo, hi) = (uv.min(), uv.max());
    let [most_u, most_v] = most;
    let mut sum = 0.0;
    for (axis, a, b, along) in [
        (ParamAxis::U, lo.x, hi.x, most_v),
        (ParamAxis::V, lo.y, hi.y, most_u),
    ] {
        let p = n.degree(axis);
        let Some(lines) = n.knot_lines(axis, a, b) else {
            return f64::INFINITY;
        };
        for k in lines.filter(|k| k.times >= p) {
            let Some(step) = partial_step(n, axis, k.own) else {
                return f64::INFINITY;
            };
            let sine = step * along / least;
            // `asin x <= 1.05 x` up to a half
            if sine.is_nan() || sine > 0.47 {
                return f64::INFINITY;
            }
            sum += 1.05 * sine;
        }
    }
    sum
}

/// The most the partial across the full knot `knot` of `axis` is off a positive multiple of itself on
/// the other side of it, along the whole line ([`normal_jump`]); `None` where it is not bounded.
fn partial_step(n: &NurbsSurface<3>, axis: ParamAxis, knot: f64) -> Option<f64> {
    let knots = n.knots(axis);
    let p = n.degree(axis);
    let (rows, lines) = match axis {
        ParamAxis::U => (n.points().nrows(), n.points().ncols()),
        ParamAxis::V => (n.points().ncols(), n.points().nrows()),
    };
    // the knot's first place, and as many after it as it is repeated
    let first = knots.partition_point(|&t| t < knot);
    let times = knots.partition_point(|&t| t <= knot) - first;
    let last = rows.checked_sub(1)?;
    // the rows on the line, read from below and from above, and the spans beside it
    let (below, above, before, after) = if first + times == knots.len() {
        // a closed net's cut: its last row and its first
        let start = *knots.first()?;
        let clamped = |x: f64| knots.iter().filter(|&&t| t == x).count() == p + 1;
        if !(clamped(start) && clamped(knot)) {
            return None;
        }
        (
            last,
            0,
            *knots.get(first.checked_sub(1)?)?,
            *knots.get(p + 1)? - start,
        )
    } else {
        let at = first.checked_sub(1)?;
        if times != p {
            return None;
        }
        (at, at, *knots.get(at)?, *knots.get(first + p)? - knot)
    };
    let before = knot - before;
    if !(before > 0.0 && after > 0.0) {
        return None;
    }
    let at = |row: usize, line: usize| -> Option<([f64; 3], f64)> {
        let (i, j) = match axis {
            ParamAxis::U => (row, line),
            ParamAxis::V => (line, row),
        };
        let w = match n.weights() {
            Some(w) => *w.get(i, j)?,
            None => 1.0,
        };
        Some((*n.points().get(i, j)?, w))
    };
    let vec = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let centre = vec(at(below, lines / 2)?.0);
    // each control point beside the line, its two differences and its own, in homogeneous
    // coordinates about `centre`, and the size their rounding goes by
    let mut read = Vec::with_capacity(lines);
    let (mut reach, mut lightest) = (0.0_f64, f64::INFINITY);
    for j in 0..lines {
        let hom = |row: usize| at(row, j).map(|(x, w)| ((vec(x) - centre) * w, w));
        let (p0, p1) = (hom(below.checked_sub(1)?)?, hom(below)?);
        let (q1, q2) = (hom(above)?, hom(above + 1)?);
        let (x1, y1) = (vec(at(below, j)?.0), vec(at(above, j)?.0));
        let size = x1.length().max(centre.length()) + (x1 - centre).length();
        // the two rows of a cut are one line of points and weights, to rounding
        if (x1 - y1).length() > 8.0 * f64::EPSILON * size
            || (p1.1 - q1.1).abs() > 8.0 * f64::EPSILON * p1.1
        {
            return None;
        }
        let l = ((p1.0 - p0.0) * (1.0 / before), (p1.1 - p0.1) / before);
        let r = ((q2.0 - q1.0) * (1.0 / after), (q2.1 - q1.1) / after);
        let heavy = p0.1.max(p1.1).max(q2.1);
        let rounding = 32.0 * f64::EPSILON * heavy * size * (1.0 / before + 1.0 / after);
        reach = reach.max((x1 - centre).length());
        lightest = lightest.min(p1.1);
        read.push((l, r, p1, rounding));
    }
    if lightest <= 0.0 || lightest.is_nan() {
        return None;
    }
    // the partial across the line at a control point's own place, were the line that point
    let own = |d: (Vec3, f64), p: (Vec3, f64)| (d.0 - p.0 * (d.1 / p.1)) * (1.0 / p.1);
    let (l, r, p1, _) = *read.iter().max_by(|x, y| {
        let long = |(l, _, p1, _): &(_, _, _, f64)| own(*l, *p1).length();
        long(x).total_cmp(&long(y))
    })?;
    let (dl, dr) = (own(l, p1), own(r, p1));
    let k = dl.dot(dr) / dl.dot(dl);
    if !(k > 0.0 && k.is_finite()) {
        return None;
    }
    let m = (r.1 - k * l.1) / p1.1;
    let mut most = 0.0_f64;
    for (l, r, p1, rounding) in read {
        let x = r.0 - l.0 * k - p1.0 * m;
        let w = r.1 - k * l.1 - m * p1.1;
        let off = x.length() + reach * w.abs() + rounding * (1.0 + k);
        most = most.max(off / p1.1);
    }
    most.is_finite().then_some(most * (1.0 + 1e-12))
}

/// A net's point and partials to order 2 over `uv`, enclosed; `None` where a weight may vanish.
fn net_jet(n: &NurbsSurface<3>, uv: Extent2d) -> Option<Jet> {
    let (lo, hi) = (uv.min(), uv.max());
    let over = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
    let j = n.partials_over_copies::<2>(over, About::Middle).ok()?;
    let at = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet {
        p: at(0, 0)?,
        su: at(1, 0)?,
        sv: at(0, 1)?,
        suu: at(2, 0)?,
        suv: at(1, 1)?,
        svv: at(0, 2)?,
    })
}

/// How far a strip `width` long reaches in `u` and in `v`, by the partials at the middle of the trim's
/// box `uv`, twice over: a first guess of the box it is in, which [`area_off`] proves or corrects.
fn reach_at(surface: &Surface, uv: Extent2d, width: f64) -> Option<[f64; 2]> {
    let j = surface.jet::<1>(uv.mid(), [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let n = su.cross(sv).length();
    let pad = |across: Vec3| 2.0 * width * across.length() / n;
    Some([pad(sv), pad(su)])
}

/// The box `uv` grown by at least `pad` in `u` and in `v`, inside the ends of the surface's domain and
/// across its cuts. Each side is rounded outward: far out a pad may be less than half the spacing of
/// the parameters there, and the side would stay where it was.
fn grown(surface: &Surface, uv: Extent2d, [u, v]: [f64; 2]) -> Option<Extent2d> {
    let (lo, hi) = (uv.min(), uv.max());
    (u.is_finite() && v.is_finite())
        .then(|| {
            let (below, above) = (
                |x: f64, by: f64| (x - by).next_down(),
                |x: f64, by: f64| (x + by).next_up(),
            );
            Extent2d::from_bounds(
                below(lo.x, u),
                below(lo.y, v),
                above(hi.x, u),
                above(hi.y, v),
            )
        })
        .flatten()
        .map(|uv| crate::enclose::within_ends(surface, uv))
}

/// The most any curve on `surface` bends along its normal, anywhere on it: of a sphere, a cylinder, and a
/// torus that does not reach its own axis, whose partials say nothing where they vanish.
fn bend_anywhere(surface: &Surface) -> Option<f64> {
    let bend = match surface {
        Surface::Sphere(s) => 1.0 / s.radius().mm(),
        Surface::Cylinder(c) => 1.0 / c.radius().mm(),
        Surface::Torus(t) => {
            let (far, tube) = (t.major().mm(), t.minor().mm());
            // round the axis it bends by at most one over its least distance from it
            let inner = (far - tube) * (1.0 - 1e-12);
            if inner <= 0.0 {
                return None;
            }
            (1.0 / tube).max(1.0 / inner)
        }
        _ => return None,
    };
    (bend.is_finite() && bend > 0.0).then_some(bend)
}

/// What [`area_off`] states.
#[derive(Clone, Copy, Debug)]
pub(crate) struct StripRead {
    /// What the closed area may be off by, per unit length.
    pub(crate) off: f64,
    /// The most a path in the box runs per unit of its length in uv; `None` where not enclosed.
    pub(crate) speed: Option<f64>,
    /// Whether `off` is a bound: the surface is proved to turn by half a radian at most
    /// wherever the strip can reach. Else `off` is the strip's whole width, an estimate.
    pub(crate) covered: bool,
}

impl StripRead {
    /// The whole of a strip `width` wide, where the surface beside it is not proved flat enough.
    pub(crate) const fn whole(width: f64, speed: Option<f64>) -> Self {
        Self {
            off: width,
            speed,
            covered: false,
        }
    }
}

/// What the closed area may be off by, per unit length along a gap at most `width` wide beside the
/// trim's uv box `uv` on `surface`, and the most a path there runs per unit of its length in uv (`None` where not enclosed).
///
/// Let the gap be `d = s + h`, `s` in the surface and `h` along its normal, so
/// `|s| |h| <= width^2 / 2`. The strip's area vector is read along the normal at the pcurve.
/// Across `s` the normal turns by `bend |s|`: the step `h` then shows by `bend |s| |h|`, and
/// half that again by the edge's own turn along the strip; `s` itself is short only in the
/// third order. Together `0.75 bend width^2`, rounded up to `bend width^2` for the third
/// order.
///
/// `s` is a path: the foot, on the surface, of a point that runs straight from the pcurve's image
/// to the edge. The point is never farther than `width` from its foot, so where the surface bends by
/// at most `bend` the foot runs at most `1 / (1 - bend width)` times as fast as the point, and in
/// all at most `width / (1 - bend width)`: that stands for one `width` above. The bend is known
/// only in the box it is enclosed over, and the foot starts inside it, so it stays there if it
/// would have to run farther than that to a side; the least a path covers per unit of `u` and of
/// `v`, over the whole box, says how far a side is. Where a side may be nearer, or the bend is not
/// enclosed, or the normal may turn by half a radian, the gap's whole width is stated, and it is **no
/// bound** ([`StripRead::covered`]): a surface folded over in the gap has any area there.
///
/// Where the normal may also turn at once, at a full knot, by `jump` in all ([`Metric::jump`]), the
/// step `h` shows by that much more, half that again by the edge's own turn, and `s` is short by
/// half the turn's square: under `2 jump` of the width together, `jump` being half a radian at most. The foot may
/// then leap from one side of the line to the other, by at most twice the turn of the width. Where the surface
/// itself steps there, that is added to both.
///
/// A side at the end of the surface's domain is no nearer for that: past its end there is no
/// surface, and a face's area there is, by definition, the strip's own along the normal where the
/// foot leaves, which is a point of the box as any other.
pub(crate) fn area_off(surface: &Surface, uv: Extent2d, width: f64) -> StripRead {
    if let Some(bend) = bend_anywhere(surface) {
        // a whole smooth surface with no side to run past: the bend holds wherever the foot is, a
        // sphere's pole among it
        let turn = bend * width * (1.0 + 1e-12);
        return if turn <= 0.5 {
            StripRead {
                off: turn * width / (1.0 - turn),
                speed: None,
                covered: true,
            }
        } else {
            StripRead::whole(width, None)
        };
    }
    let Some(mut pad) = reach_at(surface, uv, width) else {
        return StripRead::whole(width, None);
    };
    let mut speed = None;
    // a first box that ends within the strip's reach is laid out once more, by what it showed
    for _ in 0..2 {
        let Some(m) = grown(surface, uv, pad).and_then(|uv| metric_over(surface, uv)) else {
            break;
        };
        speed = Some(m.speed);
        let turn = m.bend * width;
        let all = turn + m.jump;
        if all > 0.5 || all.is_nan() {
            break;
        }
        let run = width * (1.0 + 2.0 * m.jump) / (1.0 - turn) + m.step;
        if pad
            .iter()
            .zip(&m.least)
            .all(|(pad, least)| pad * least > run)
        {
            return StripRead {
                off: (m.bend * width + 2.0 * m.jump) * run + m.step,
                speed,
                covered: true,
            };
        }
        pad = m.least.map(|least| 1.5 * run / least);
    }
    StripRead::whole(width, speed)
}

/// The least [`area_off`] can state for any box about `uv`: its bound with the partials at that one
/// point, all of `width` where they span no plane. It decides only what work is worth doing.
pub(crate) fn least_off(surface: &Surface, uv: Point2, width: f64) -> f64 {
    let j = surface.jet::<2>(uv, [Approach::Above; 2]);
    let d = |i, k| j.get(i, k);
    let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) =
        (d(1, 0), d(0, 1), d(2, 0), d(1, 1), d(0, 2))
    else {
        return width;
    };
    let (Some(n), a, b) = (facing(su, sv), su.length(), sv.length()) else {
        return width;
    };
    let across = 1.0 - su.dot(sv).abs() / (a * b);
    let turn = |s: Vec3, by: f64| s.dot(n).abs() / by;
    let bend = (turn(suu, a * a) + 2.0 * turn(suv, a * b) + turn(svv, b * b)) / across;
    if bend * width <= 0.5 {
        bend * width * width
    } else {
        width
    }
}

/// The most a path in the surface over the box `uv` runs per unit of its length in uv: read from
/// a net's control points, not from its enclosed jet. `None` where that is not bounded.
pub(crate) fn speed_over(surface: &Surface, uv: Extent2d) -> Option<f64> {
    let uv = crate::enclose::within_ends(surface, uv);
    let sides = [[uv.min().x, uv.max().x], [uv.min().y, uv.max().y]];
    let size = |v: Vec3<Ivl>| v.dot(v).sqrt().hi;
    let both = |su: f64, sv: f64| fmath::hypot(su, sv) * (1.0 + 1e-12);
    match surface {
        Surface::Nurbs(_) => image_speed(surface, sides),
        Surface::Procedural(p) => match p.exact_shared_net() {
            Some(net) => image_speed(&Surface::Nurbs(std::sync::Arc::clone(net)), sides),
            None => metric_over(surface, uv).map(|m| m.speed),
        },
        _ => (surface.jet1_over(uv)).map(|j| both(size(j.su), size(j.sv))),
    }
}

/// The most `edge` runs per unit of its parameter over `[a, b]`; infinite where that is not
/// enclosed.
pub(crate) fn speed_of(edge: &Curve, a: f64, b: f64) -> f64 {
    let most = match edge {
        Curve::Line(l) => l.direction().length(),
        Curve::Circle(c) => c.radius().mm(),
        Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
        _ => {
            let [d] = edge.enclose_jet_over(a, b).d;
            d.dot(d).sqrt().hi
        }
    };
    if most.is_finite() {
        most * (1.0 + 1e-12)
    } else {
        f64::INFINITY
    }
}

/// Adds `off`, an area at most `reach` from the reference, to the area terms' errors.
pub(crate) fn area_error(set: Set, off: f64, reach: f64, error: &mut [f64]) {
    for (i, e) in error.iter_mut().enumerate().take(set.area_terms()) {
        *e += if i == 0 { off } else { off * reach };
    }
}

/// A use's edge, for the strip along it.
#[derive(Clone, Copy)]
pub(crate) struct Strip<'a> {
    /// The edge's curve.
    pub(crate) edge: &'a Curve,
    /// The largest bound recorded on the edge and its uses, in millimetres.
    pub(crate) tol: f64,
    /// Whether `tol` is a bound: every record it is the largest of is a proved one.
    pub(crate) proved: bool,
    /// The vertex the use starts at, and the one it ends at, in the loop's direction.
    pub(crate) start: Point3,
    pub(crate) end: Point3,
    /// What the edge's point is summed from, per axis ([`EdgeTerms`]).
    pub(crate) terms: EdgeTerms,
}

/// What a 3-D edge curve's point is summed from: per axis the terms' size and `gamma` of
/// their roundings. Its point rounds at that size however close it runs to the face's
/// image, so the strip between them, a few roundings wide where the two are close, is
/// noise at that size and halving cannot resolve it (88 `PF99`).
#[derive(Clone, Copy)]
pub(crate) struct EdgeTerms {
    size: Vec3,
    rounds: f64,
    /// A conic's largest semi-axis, which its derivative is summed from; a NURBS curve's
    /// derivative is bounded from its polygon instead ([`EdgeRail::slope`]).
    turn: f64,
}

impl EdgeTerms {
    /// The length of [`Self::rounding`] at `e`.
    pub(crate) fn noise(self, e: Point3) -> f64 {
        self.rounding(e).length()
    }

    /// A NURBS curve: a convex combination of its control points, the largest per axis,
    /// with its de Boor steps' roundings (two products and a sum each) and a rational
    /// one's division, as a net's ([`Terms`]). A conic: its centre plus its largest
    /// semi-axis, with a curved analytic surface's point roundings. A line or an open
    /// conic: the larger of its origin and the point, whose difference the rest is.
    pub(crate) fn of(curve: &Curve) -> Self {
        let curved = |o: Point3, r: f64| Self {
            size: Vec3::new(o.x.abs() + r, o.y.abs() + r, o.z.abs() + r),
            rounds: gamma(POINT_ROUNDINGS),
            turn: r,
        };
        match curve {
            Curve::Nurbs(c) => {
                let size = c
                    .points()
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |m: Vec3, p| {
                        let [x, y, z]: [f64; 3] = *p;
                        Vec3::new(m.x.max(x.abs()), m.y.max(y.abs()), m.z.max(z.abs()))
                    });
                let rounds = u32::try_from(3 * c.degree() + 4).unwrap_or(u32::MAX);
                Self {
                    size,
                    rounds: gamma(rounds),
                    turn: 0.0,
                }
            }
            Curve::Circle(c) => curved(c.frame().origin(), c.radius().mm()),
            Curve::Ellipse(e) => curved(e.frame().origin(), e.semi_x().mm().max(e.semi_y().mm())),
            Curve::Line(l) => curved(l.origin(), 0.0),
            Curve::Parabola(c) => curved(c.frame().origin(), 0.0),
            Curve::Hyperbola(c) => curved(c.frame().origin(), 0.0),
            _ => curved(ORIGIN, 0.0),
        }
    }

    /// Per axis, the rounding of the point `e`.
    fn rounding(self, e: Point3) -> Vec3 {
        let s = self.size;
        Vec3::new(s.x.max(e.x.abs()), s.y.max(e.y.abs()), s.z.max(e.z.abs())) * self.rounds
    }
}

/// `x` less `reference`, and per axis the exact rounding of the subtraction.
fn less(x: Vec3, reference: Vec3) -> (Vec3, Vec3) {
    let y = x - reference;
    let off = Vec3::new(
        two_sum_error(x.x, -reference.x, y.x),
        two_sum_error(x.y, -reference.y, y.y),
        two_sum_error(x.z, -reference.z, y.z),
    );
    (y, abs3(off))
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// `frame` with its origin less `reference`, its axes to the bit, and what the origin rounded
/// by.
fn frame_about(frame: &Frame, reference: Vec3) -> Option<(Frame, Vec3)> {
    let (o, off) = less(frame.origin() - ORIGIN, reference);
    let moved = Frame::from_axes(ORIGIN + o, frame.x().as_vec(), frame.z().as_vec());
    Some((moved.ok()?, off))
}

/// `surface` moved by `-reference`, for the closure of a face far from the origin, and how far
/// the move rounded its points per axis; `None` for a kind that is not moved here (a net is by
/// [`crate::face`]'s own local frame).
///
/// A strip is as wide as the pcurve stands off its edge, often a few roundings. In the world
/// both rails round at the body's distance from the origin, 2e-9 at 1e7, so the strip is that
/// rounding and not the gap: along a rod's rims, 63 mm at a lever of 10, 5e-7 mm3 (PF7347).
/// The two frames' origins are less the reference first, once each and with no rounding for
/// frames near the body, and the rails then round at the body's size, as at the origin. Only
/// the origin changes: the axes and the sizes are the surface's own, to the bit.
pub(crate) fn surface_about(surface: &Surface, reference: Vec3) -> Option<(Surface, Vec3)> {
    let at = |frame: &Frame| frame_about(frame, reference);
    Some(match surface {
        Surface::Plane(k) => {
            let (frame, off) = at(k.frame())?;
            (Plane::new(frame).into(), off)
        }
        Surface::Cylinder(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = Cylinder::new(frame, k.radius(), k.sense()).ok()?;
            (moved.into(), off)
        }
        Surface::Cone(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = Cone::new(frame, k.radius(), k.half_angle(), k.sense()).ok()?;
            (moved.into(), off)
        }
        Surface::Sphere(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = Sphere::new(frame, k.radius(), k.sense()).ok()?;
            (moved.into(), off)
        }
        Surface::Torus(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = if k.pole().is_some() {
                Torus::horn(frame, k.major(), k.sense())
            } else {
                Torus::new(frame, k.major(), k.minor(), k.sense())
            };
            (moved.ok()?.into(), off)
        }
        _ => return None,
    })
}

/// An edge's curve moved by `-reference` on the same parameter, as [`surface_about`]; `None`
/// for an open conic.
fn edge_about(edge: &Curve, reference: Vec3) -> Option<(Curve, Vec3)> {
    Some(match edge {
        Curve::Line(l) => {
            let (o, off) = less(l.origin() - ORIGIN, reference);
            (Line::new(ORIGIN + o, l.direction()).ok()?.into(), off)
        }
        Curve::Circle(c) => {
            let (frame, off) = frame_about(c.frame(), reference)?;
            (Circle::new(frame, c.radius(), c.sense()).ok()?.into(), off)
        }
        Curve::Ellipse(e) => {
            let (frame, off) = frame_about(e.frame(), reference)?;
            let moved = Ellipse::new(frame, e.semi_x(), e.semi_y(), e.sense()).ok()?;
            (moved.into(), off)
        }
        Curve::Nurbs(c) => {
            // its stored numerators moved, not its points ([`NurbsCurve::less`])
            let (moved, off) = c.less(reference.to_array()).ok()?;
            if !off.is_finite() {
                return None;
            }
            (moved.into(), Vec3::new(off, off, off))
        }
        _ => return None,
    })
}

/// A face's surface as the closure reads it: in the world, or moved to the face's reference.
pub(crate) struct FaceRail<'a> {
    /// The surface read, and the reference still to be subtracted from its points.
    surface: &'a Surface,
    reference: Vec3,
    /// How far the move rounded its points per axis.
    off: Vec3,
    /// What the face's own surface rounds at, in the world, where the reference is `whole`.
    world: Terms,
    whole: Vec3,
    /// The net read, for its derivatives' errors on the span each place is read on.
    net: Option<NetRead<'a>>,
    /// The largest coordinate of that net's control points; zero with none, a procedural fit's too, whose
    /// points nothing has gone over yet and nobody paid for.
    size: f64,
}

/// How far apart, of the net's size, a strip's sample and its place on a line it stands a rounding off
/// may be for the line to be read for it: a few roundings of a point where the parameters' base is far
/// above their range. What the two readings differ by is stated ([`strip_at`]).
const MOVED: f64 = 1.0 / (1_u64 << 42) as f64;

impl<'a> FaceRail<'a> {
    /// The face's `own` surface with the reference `whole`, read as `read`: a moved surface,
    /// what it still has to be moved by, and how far its move rounded.
    pub(crate) fn of(
        own: &'a Surface,
        whole: Vec3,
        read: Option<(&'a Surface, Vec3, Vec3)>,
    ) -> Self {
        let world = Terms::of(own);
        let (surface, reference, off) = read.unwrap_or((own, whole, Vec3::new(0.0, 0.0, 0.0)));
        // (a net's move rounds alike on every axis)
        let net = NetRead::on(surface, off.x);
        let size = net.as_ref().map_or(0.0, NetRead::size);
        Self {
            surface,
            reference,
            off,
            world,
            whole,
            net,
            size,
        }
    }

    /// The place on the lines its `places` name that a sample may be read at for its own, or `None`.
    ///
    /// A sample past its cell's line by a rounding of the parameter may be, where the surface's point on
    /// the line is the sample's own to [`MOVED`]: heavy weights or a tiny span make any distance of the
    /// same rounding. The normal and the partials there may still be others, which is what a crease is.
    // perf: two points for each axis of a sample that left its cell, none for another
    pub(crate) fn on_line(&self, [u, v]: [StripPlace; 2]) -> Option<Point2> {
        let own = Point2::new(u.x, v.x);
        let mut at = None;
        for axis in [ParamAxis::U, ParamAxis::V] {
            let from = at.unwrap_or(own);
            let to = match axis {
                ParamAxis::U => u.line.map(|x| Point2::new(x, from.y)),
                ParamAxis::V => v.line.map(|y| Point2::new(from.x, y)),
            };
            let Some(to) = to else { continue };
            let by = abs3(self.surface.point(to) - self.surface.point(own));
            if [by.x, by.y, by.z].iter().all(|&d| d <= MOVED * self.size) {
                at = Some(to);
            }
        }
        at
    }

    /// The point at `uv` about the face's reference, and per axis how far it is from the exact
    /// one, `uv` itself off by up to `duv`.
    ///
    /// The exact point lies in the box of the surface over every place `uv` may be
    /// ([`Surface::box_over_whole_arcs`]), so it is no farther off than that box's far side. The partials
    /// at `uv` would not say it: over a knot, a hair's breadth away, they are another span's.
    pub(crate) fn point(&self, uv: Point2, duv: f64) -> Result<(Vec3, Vec3), Fail> {
        let s = self.surface.point(uv);
        let (lo, hi) = (|x: f64| (x - duv).next_down(), |x: f64| (x + duv).next_up());
        let held = Extent2d::from_bounds(lo(uv.x), lo(uv.y), hi(uv.x), hi(uv.y))
            .and_then(|uv| self.surface.box_over_whole_arcs(uv))
            .ok_or(Fail::NotFinite)?;
        let (min, max) = (held.min(), held.max());
        let far = |x: f64, lo: f64, hi: f64| (x - lo).max(hi - x).max(0.0).next_up();
        let at = Vec3::new(
            far(s.x, min.x, max.x),
            far(s.y, min.y, max.y),
            far(s.z, min.z, max.z),
        );
        let (p, sub) = less(s - ORIGIN, self.reference);
        Ok((p, at + self.off + sub))
    }
}

/// A use's edge as the closure reads it, as [`FaceRail`].
pub(crate) struct EdgeRail<'a> {
    edge: Cow<'a, Curve>,
    reference: Vec3,
    terms: EdgeTerms,
    off: Vec3,
    world: EdgeTerms,
    whole: Vec3,
}

impl<'a> EdgeRail<'a> {
    /// `strip`'s edge about `reference`: moved to it where `near` asks and its kind can be,
    /// otherwise read in the world.
    pub(crate) fn of(strip: &Strip<'a>, reference: Vec3, near: bool) -> Self {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (world, whole) = (strip.terms, reference);
        match near.then(|| edge_about(strip.edge, reference)).flatten() {
            Some((moved, off)) => Self {
                terms: EdgeTerms::of(&moved),
                edge: Cow::Owned(moved),
                reference: zero,
                off,
                world,
                whole,
            },
            None => Self {
                terms: world,
                edge: Cow::Borrowed(strip.edge),
                reference,
                off: zero,
                world,
                whole,
            },
        }
    }

    /// The edge itself, for what reads its spans ([`narrow`](crate::narrow)).
    pub(crate) fn curve(&self) -> &Curve {
        &self.edge
    }

    /// The same rail along `edge`, a piece of its curve.
    pub(crate) fn along(&self, edge: Curve) -> EdgeRail<'static> {
        EdgeRail {
            edge: Cow::Owned(edge),
            reference: self.reference,
            terms: self.terms,
            off: self.off,
            world: self.world,
            whole: self.whole,
        }
    }

    /// The point at `t` about the face's reference, and per axis how far it is from the exact
    /// one.
    pub(crate) fn point(&self, t: f64) -> (Vec3, Vec3) {
        let e = self.edge.point(t);
        let (p, sub) = less(e - ORIGIN, self.reference);
        (p, self.terms.rounding(e) + self.off + sub)
    }

    /// How far the derivative `d` read at `t` is from the exact one, on every axis: a conic's
    /// rounding at its size, its axes and radii moved to the bit; a NURBS curve's over the span
    /// it is read on, its move in it.
    fn slope(&self, t: f64, d: Vec3) -> f64 {
        match &*self.edge {
            Curve::Nurbs(c) => derivative_error_at(c, t, self.off.x),
            _ => self.terms.rounds * self.terms.turn.max(d.length()),
        }
    }
}

/// A vertex about the face's reference, as [`EdgeRail::point`].
pub(crate) fn vertex_about(vertex: Point3, reference: Vec3) -> (Vec3, Vec3) {
    less(vertex - ORIGIN, reference)
}

/// `weight` times the terms of `set` at `x` (about the reference) with area vector `n`,
/// added to `out`: the volume terms' flux, and the area terms' over the part of `n` along
/// the face's unit normal `facing` (none where the face has none).
fn add(set: Set, facing: Option<Vec3>, x: Vec3, n: Vec3, weight: f64, out: &mut [f64]) {
    if let Some(facing) = facing {
        let area = weight * n.dot(facing);
        for (o, m) in out
            .iter_mut()
            .zip([1.0, x.x, x.y, x.z])
            .take(set.area_terms())
        {
            *o += area * m;
        }
    }
    if set == Set::Area {
        return;
    }
    let len = set.len();
    let mut at = [0.0; MAX_COMPONENTS];
    set.eval(x, n, at.get_mut(..len).unwrap_or_default());
    for (o, a) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
        *o += weight * a;
    }
}

/// The ruled patch `X = (1 - w) a + w c` of rails `a(t)`, `c(t)` with derivatives `da`, `dc`,
/// at one `t`, its area vector `X_t x X_w`, over `w` in `[0, 1]`, times `weight`.
pub(crate) fn ruled(
    set: Set,
    facing: Option<Vec3>,
    (a, da): (Vec3, Vec3),
    (c, dc): (Vec3, Vec3),
    weight: f64,
    out: &mut [f64],
) {
    let xw = c - a;
    for (node, wg) in GAUSS_LEGENDRE_3 {
        let w = 0.5 + 0.5 * node;
        let x = a * (1.0 - w) + c * w;
        let xt = da * (1.0 - w) + dc * w;
        add(set, facing, x, xt.cross(xw), 0.5 * wg * weight, out);
    }
}

/// The rounding of [`ruled`]'s value, into `out`, its rails' points each off by up to `d` per
/// axis and their derivatives by up to `slope` (both rails together): each node's point by up to
/// `d`, and the area vector `X_t x X_w` of vectors off by `slope` and `d` by
/// `|X_t| d + slope |X_w| + slope d` with the cross product's own, moved through each component
/// at the far end of the move ([`Set::rounding`]). Where the rails run a few roundings apart the
/// ruling is mostly rounding, and so is the value; and over a short span of a rail its derivative
/// may be, which the strip's width then multiplies.
pub(crate) fn ruled_rounding(
    set: Set,
    facing: Option<Vec3>,
    (a, da): (Vec3, Vec3),
    (c, dc): (Vec3, Vec3),
    (d, slope): (Vec3, Vec3),
    out: &mut [f64],
) {
    let len = set.len();
    let xw = c - a;
    let slope = slope + (abs3(da) + abs3(dc)) * gamma(3);
    for (node, wg) in GAUSS_LEGENDRE_3 {
        let w = 0.5 + 0.5 * node;
        let x = a * (1.0 - w) + c * w;
        let xt = da * (1.0 - w) + dc * w;
        let dn = cross_sizes(xt, d)
            + cross_sizes(slope, xw)
            + cross_sizes(slope, d)
            + cross_sizes(xt, xw) * gamma(2);
        let n = xt.cross(xw);
        if let Some(facing) = facing {
            // the unit normal rounds too, within the evaluation's roundings of the product
            let size = n.length() * gamma(EVAL_ROUNDINGS);
            let area = dn.dot(abs3(facing)) + size;
            let most = abs3(x) + d;
            let terms = [(0.0, 1.0), (d.x, most.x), (d.y, most.y), (d.z, most.z)];
            for (o, (dx, x)) in out.iter_mut().zip(terms).take(set.area_terms()) {
                *o += 0.5 * wg * (area * x + n.length() * dx);
            }
        }
        if set == Set::Area {
            continue;
        }
        let mut at = [0.0; MAX_COMPONENTS];
        let mut along = [0.0; MAX_COMPONENTS];
        set.rounding(
            (abs3(x) + d, abs3(n) + dn),
            (d, dn),
            Vec3::new(0.0, 0.0, 0.0),
            gamma(EVAL_ROUNDINGS),
            at.get_mut(..len).unwrap_or_default(),
            along.get_mut(..len).unwrap_or_default(),
        );
        for (o, r) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
            *o += 0.5 * wg * r;
        }
    }
}

/// The strip's integrand at `t`, into `out`, as [`strip_from`] reads it at the sample's `places`.
///
/// A sample a rounding past a crease inside the face is read twice: on the line from its window's own
/// side ([`FaceRail::on_line`]), as its neighbours are, which is the value; and where it is. The two may
/// have another normal, so another area for the same gap and another part of the gap in the face. What
/// they differ by, each component, is kept in `apart` where it is the most so far; the `rounding` is the
/// sample's own reading's; and of the two widths and of the two distances off the surface the larger is
/// returned.
// perf: a second reading for a sample that left its cell alone
pub(crate) fn strip_at(
    set: Set,
    rails: (&FaceRail<'_>, &EdgeRail<'_>),
    sign: f64,
    (places, duv): ([StripPlace; 2], Vec2),
    t: f64,
    (out, apart): (&mut [f64], &mut [f64]),
    rounding: Option<&mut [f64]>,
) -> Result<(f64, f64), Fail> {
    let [u, v] = places;
    let (own, sides) = (Point2::new(u.x, v.x), [u.side, v.side]);
    let Some(line) = rails.0.on_line(places) else {
        return strip_from(set, rails, sign, (own, sides, duv), t, out, rounding);
    };
    let mut there = [0.0; MAX_COMPONENTS];
    let there = there.get_mut(..out.len()).unwrap_or_default();
    let (wide, off) = strip_from(set, rails, sign, (own, sides, duv), t, there, rounding)?;
    let on = strip_from(set, rails, sign, (line, sides, duv), t, out, None)?;
    for ((most, a), b) in apart.iter_mut().zip(there.iter()).zip(out.iter()) {
        *most = larger((a - b).abs().next_up(), *most);
    }
    Ok((larger(on.0, wide), larger(on.1, off)))
}

/// The strip's integrand at `t`, into `out`: minus the flux through the ruled patch from the
/// face's image at `uv`, read from `sides`, to the edge at `t`, taken along the loop (`duv` the pcurve's
/// derivative and `sign` the use's, in the loop's direction). Minus, because the patch lies
/// beyond the face's boundary, on the side its normal does not point to.
///
/// With `rounding`, also the value's rounding from the two points' and the two derivatives'
/// ([`ruled_rounding`]) and the reference's subtraction. The points' is stated for the rails in
/// the world whichever way they are read, their moves' roundings added: the world's rounding is
/// the floor of what a far face's closure claims. Where a net's rail is read past the net's end,
/// its point's rounding and its move's are the grown ones, if larger. The derivatives' is that of the rails as read,
/// each over the span it is read on, from the side it is read from, and its move with it; the pcurve's own rounding is not in it.
///
/// Returns the strip's width there, which the records promise is within its `tol`, and how
/// far of it the edge stands off the surface, along the normal (all of it where there is none).
fn strip_from(
    set: Set,
    (face, edge): (&FaceRail<'_>, &EdgeRail<'_>),
    sign: f64,
    (uv, sides, duv): (Point2, [Approach; 2], Vec2),
    t: f64,
    out: &mut [f64],
    rounding: Option<&mut [f64]>,
) -> Result<(f64, f64), Fail> {
    let (u, from) = in_span(face.surface, ParamAxis::U, uv.x, sides[0]);
    let (v, up) = in_span(face.surface, ParamAxis::V, uv.y, sides[1]);
    let (uv, sides) = (Point2::new(u, v), [from, up]);
    let j = face.surface.jet::<1>(uv, sides);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(Fail::NotFinite);
    };
    let e = edge.edge.jet::<1>(t, Approach::Above);
    let [de] = e.d;
    let (p, dp) = (j.point() - face.reference, su * duv.x + sv * duv.y);
    let c = (e.point - ORIGIN) - edge.reference;
    let facing = facing(su, sv);
    ruled(set, facing, (p, dp), (c, de * sign), -1.0, out);
    if let Some(r) = rounding {
        let s = j.point() + (face.whole - face.reference);
        let (world, own) = face.world.rounding(s, su, sv);
        let world = world + face.off;
        // perf: the span's gap is found per sample, on a net's rail and on a NURBS edge
        let (at, slopes) = match &face.net {
            Some(n) => {
                // past the net's end its roundings and its move grow, the world's do not
                let (read, slopes) = n.at(uv, sides).rounding(j.point(), su, sv);
                let most = |a: f64, b: f64| if a >= b { a } else { b };
                let at = Vec3::new(
                    most(world.x, read.x),
                    most(world.y, read.y),
                    most(world.z, read.z),
                );
                (at, slopes)
            }
            None => (world, own),
        };
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (eu, ev) = slopes.unwrap_or((zero, zero));
        let slope = |e: Vec3, s: Vec3, d: f64| (e + abs3(s) * gamma(2)) * d.abs();
        let turn = edge.slope(t, de);
        let slope = slope(eu, su, duv.x) + slope(ev, sv, duv.y) + Vec3::new(turn, turn, turn);
        let on = edge.world.rounding(e.point + (edge.whole - edge.reference));
        let d = at + on + edge.off + (abs3(p) + abs3(c)) * gamma(1);
        ruled_rounding(set, facing, (p, dp), (c, de * sign), (d, slope), r);
    }
    let wide = (c - p).length();
    Ok((wide, facing.map_or(wide, |n| (c - p).dot(n).abs())))
}

/// The corner fan over `points` (about the reference): the polygon's triangles from its
/// centroid, each a ruled patch, closing the surface between two uses' strips. Added into
/// `out`; the area terms along the face's normal `facing` at the corner. [`fan_rounding`] states
/// the volume terms' error.
///
/// Returns the triangles' area, taken positive each: more than the area terms can be off by there.
pub(crate) fn fan(set: Set, facing: Option<Vec3>, points: &[Vec3], out: &mut [f64]) -> f64 {
    let mut size = 0.0;
    if points.is_empty() {
        return size;
    }
    let sum = points.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p);
    let centre = sum * (1.0 / points.len() as f64);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    for (i, &p) in points.iter().enumerate() {
        let q = points
            .get(i + 1)
            .or_else(|| points.first())
            .copied()
            .unwrap_or(p);
        let side = q - p;
        size += 0.5 * (p - centre).cross(side).length();
        for (node, wg) in GAUSS_LEGENDRE_3 {
            let t = 0.5 + 0.5 * node;
            // The ruled patch's area vector is minus the polygon's right-hand one.
            let rail = (p + side * t, side);
            ruled(set, facing, (centre, zero), rail, -0.5 * wg, out);
        }
    }
    size
}

/// `a x b` with every product taken absolutely.
pub(crate) fn cross_sizes(a: Vec3, b: Vec3) -> Vec3 {
    let (a, b) = (abs3(a), abs3(b));
    Vec3::new(
        a.y * b.z + a.z * b.y,
        a.z * b.x + a.x * b.z,
        a.x * b.y + a.y * b.x,
    )
}

/// How far [`fan`]'s value may be from the fan of the exact points, into `out`: each of
/// `points` off by up to its `off` per axis.
///
/// The fan is polynomial in its points and taken exactly by its nodes, so the two differ by no
/// more than the nodes' integrands do. At a node the point `x` moves by its corners' errors
/// (the lever's), and the area vector `a x b` of vectors off by `A` and `B` by
/// `|a| B + |b| A + A B`: the last term is kept, for a corner's sides can be shorter than its
/// points' roundings. A component's change over such a move is at most its derivative at the
/// far end of it, every term taken absolutely, so it is read there. A side of the polygon with
/// no length still states its two ends' errors, which cost no more than a rounding squared.
pub(crate) fn fan_rounding(set: Set, points: &[Vec3], off: &[Vec3], out: &mut [f64]) {
    let count = u32::try_from(points.len()).unwrap_or(u32::MAX);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let mean = |of: &[Vec3]| of.iter().fold(zero, |a, &p| a + abs3(p)) * (1.0 / f64::from(count));
    let centre = points.iter().fold(zero, |a, &p| a + p) * (1.0 / f64::from(count));
    let centre_off = mean(off) + mean(points) * gamma(count.saturating_add(1));
    // the values' own evaluation, and the sum over every node of every side
    let rounds = gamma(
        EVAL_ROUNDINGS
            .saturating_add(count.saturating_mul(9))
            .saturating_add(4),
    );
    let len = set.len();
    let next = |i: usize| (i + 1) % points.len();
    for (i, (&p, &dp)) in points.iter().zip(off).enumerate() {
        let (Some(&q), Some(&dq)) = (points.get(next(i)), off.get(next(i))) else {
            continue;
        };
        let side = q - p;
        let side_off = dp + dq + abs3(side) * gamma(1);
        for (node, along) in GAUSS_LEGENDRE_3 {
            let t = 0.5 + 0.5 * node;
            let c = p + side * t;
            let c_off = dp * (1.0 - t) + dq * t + (abs3(p) + abs3(side)) * gamma(3);
            let xw = c - centre;
            let xw_off = centre_off + c_off + abs3(xw) * gamma(1);
            for (node, across) in GAUSS_LEGENDRE_3 {
                let w = 0.5 + 0.5 * node;
                let x = centre * (1.0 - w) + c * w;
                let sizes = abs3(centre) * (1.0 - w) + abs3(c) * w;
                let x_off = centre_off * (1.0 - w) + c_off * w + sizes * gamma(3);
                let (xt, xt_off) = (side * w, side_off * w + abs3(side) * (w * gamma(2)));
                let n = xt.cross(xw);
                let n_off = cross_sizes(xt, xw_off)
                    + cross_sizes(xw, xt_off)
                    + cross_sizes(xt_off, xw_off)
                    + cross_sizes(xt, xw) * gamma(2);
                let mut at = [0.0; MAX_COMPONENTS];
                let mut slide = [0.0; MAX_COMPONENTS];
                set.rounding(
                    (abs3(x) + x_off, abs3(n) + n_off),
                    (x_off, n_off),
                    zero,
                    rounds,
                    at.get_mut(..len).unwrap_or_default(),
                    slide.get_mut(..len).unwrap_or_default(),
                );
                for (o, r) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
                    *o += 0.25 * along * across * r;
                }
            }
        }
    }
}

/// The error the closure adds for a volume `volume` at distance at most `reach` from the
/// reference: the divergence theorem over that volume, per component, of `x^a y^b z^c n_z`'s
/// field `(0, 0, x^a y^b z^c)`, whose divergence is `c x^a y^b z^(c-1)`.
pub(crate) fn model_error(set: Set, volume: f64, reach: f64, error: &mut [f64]) {
    let len = set.len();
    for (i, e) in error
        .iter_mut()
        .enumerate()
        .take(len)
        .skip(set.volume_start())
    {
        let m = match set {
            Set::Volume => [0, 0, i as u8],
            _ => MONOMIALS
                .get(i.saturating_sub(FIRST_MONOMIAL))
                .copied()
                .unwrap_or([0, 0, 0]),
        };
        let c = f64::from(m[2]);
        if c > 0.0 {
            let degree = i32::from(m[0] + m[1] + m[2]) - 1;
            *e += c * fmath::powi(reach, degree) * volume;
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    /// The scale of a placement is told at any size, also where the squares do not fit.
    #[test]
    fn a_placements_scale_is_read_at_any_size() {
        use scx_num::vector3d::{Point3, Vec3};
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74).unwrap();
        let [x, y, z] = [turn.x_axis(), turn.y_axis(), turn.z_axis()];
        for k in [
            1e-300, 1e-170, 1e-162, 1e-3, 1.0, 1e6, 1e153, 1e154, 1e160, 1e300,
        ] {
            let map = |s: f64| Affine::from_axes(x * k, y * (s * k), z * k, Point3::ORIGIN);
            let got = similar_scale(&map(1.0)).unwrap();
            assert!((got / k - 1.0).abs() < 1e-15, "{k:e}: {got:e}");
            assert_eq!(similar_scale(&map(1.5)), None, "{k:e}");
        }
    }

    use scx_num::domain::ParamDomain;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;
    use scx_surface::Sphere;

    use super::*;

    /// A box about a sphere's pole, where one partial vanishes, is given no bend; one beside it
    /// is given at least the sphere's own, and none is ever below it: a normal's size enclosed
    /// from a hair below zero once made the stated error -1e293 (row PF7143).
    #[test]
    fn a_bend_is_never_below_the_surfaces_own() {
        let at = Frame::new(Point3::new(3.0, -7.0, 11.0), Vec3::Y, Vec3::X);
        let ball = Sphere::new(at.unwrap(), Length::from_mm(2.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let ParamDomain::Bounded(v) = ball.domain().v else {
            panic!("a ball's v runs from pole to pole")
        };
        let (lo, hi) = (v.min(), v.max());
        for k in 0..=40 {
            let grow = 0.1 * fmath::powi(0.25, k);
            for (from, to) in [(lo, lo + grow), (hi - grow, hi)] {
                let over = metric_over(&ball, Extent2d::from_bounds(0.0, from, grow, to).unwrap());
                assert!(over.is_none(), "at the pole, {grow}");
            }
            let mid = f64::midpoint(lo, hi);
            let beside = Extent2d::from_bounds(0.0, mid, grow, mid + grow).unwrap();
            let bend = metric_over(&ball, beside).map_or(f64::INFINITY, |m| m.bend);
            assert!(bend.is_finite() || grow > 1e-2, "{grow}: not enclosed");
            assert!(bend >= 0.5, "{grow}: {bend}");
            // a hair off the pole: whatever the enclosure gives, never less than the ball's
            let near = Extent2d::from_bounds(0.0, lo + grow, grow, lo + 2.0 * grow).unwrap();
            let bend = metric_over(&ball, near).map_or(f64::INFINITY, |m| m.bend);
            assert!(bend >= 0.5, "off the pole by {grow}");
        }
    }

    /// Row PF7143 (t2 1230K): an extruded spline `S(u, v) = (u, f(v), z(v))` whose speed `f'` falls
    /// from 1 at the trim `v = 0` to 0.2 at `0.4 w` and stays there, flat to `v = 2.1 w` and bent
    /// up past it. A box two steps wide by the partials at the trim ends in the flat part, at
    /// 0.58 `w`; the point at `v = 3 w` is nearer the trim than `w` and stands on the bend.
    /// The closed area there is off by the bend's own length, so a strip `w` wide states it.
    #[test]
    fn a_bend_past_a_slowing_spline_is_charged() {
        let w = 0.1;
        let rise = 0.2 * w / (0.81 * w * w);
        // the blossoms of `f` and `z` at each control point's two knots
        let rows = [
            (0.0, 0.0),
            (0.2 * w, 0.0),
            (0.41 * w, 0.0),
            (0.77 * w, 0.0),
            (0.96 * w, rise * 1.9 * w * 1.9 * w),
        ];
        let points = (0..2)
            .flat_map(|i| rows.map(|(y, z)| [f64::from(i), y, z]))
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = [0.0, 0.0, 0.0, 0.4 * w, 2.1 * w, 4.0 * w, 4.0 * w, 4.0 * w];
        let v = KnotVector::new(2, v.to_vec()).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(2, 5, points).unwrap(), None).unwrap();
        let surface = Surface::Nurbs(std::sync::Arc::new(net));
        let at = |v: f64| surface.point(Point2::new(0.5, v));
        let far = at(3.0 * w);
        assert!((far.y - 0.76 * w).abs() < 1e-12 && (far.z - 0.2 * w).abs() < 1e-12);
        assert!((far - at(0.0)).length() < w);
        // the surface's length from the trim to there, against what is seen along the trim's normal
        let steps = 1000;
        let v = |i: i32| 3.0 * w * f64::from(i) / f64::from(steps);
        let along: f64 = (0..steps).map(|i| (at(v(i + 1)) - at(v(i))).length()).sum();
        let missed = along - far.y;
        assert!(missed > 0.01 * w, "{missed:e}");
        let trim = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.0).unwrap();
        let off = area_off(&surface, trim, w).off;
        assert!(off >= missed, "stated {off:e}, off by {missed:e}");
        // so narrow a strip that it ends before the surface has slowed is on the flat
        let off = area_off(&surface, trim, 0.02 * w).off;
        assert!(off < 1e-12, "{off:e}");
    }

    /// Row PF7143 (t2 1253T): a sheet flat up to `v = a` and turned up by 45 degrees past it, a knot of its
    /// degree there and none of its pieces bent. The strip read along the trim's normal gives `2 a` a unit of
    /// length, the sheet up to the edge `(1 + sqrt 2) a`: the first is stated short by no less.
    /// So it is on a closed sheet whose cut is the fold.
    #[test]
    fn a_fold_at_a_full_knot_is_charged() {
        let w = 0.1;
        let a = 0.25 * w;
        let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
        let sheet = |v: &[f64], rows: &[[f64; 2]]| {
            let points = (0..2)
                .flat_map(|i| rows.iter().map(move |&[y, z]| [f64::from(i), y, z]))
                .collect();
            let net = Net::new(2, rows.len(), points).unwrap();
            NurbsSurface::new(knots(&[0.0, 0.0, 1.0, 1.0]), knots(v), net, None).unwrap()
        };
        let open = sheet(
            &[-1.0, -1.0, a, 1.0, 1.0],
            &[[-1.0, 0.0], [a, 0.0], [1.0, 1.0 - a]],
        );
        let trim = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.0).unwrap();
        let missed = (std::f64::consts::SQRT_2 - 1.0) * a;
        let gap = fmath::hypot(2.0 * a, a);
        assert!(gap < w);
        let surface = Surface::Nurbs(std::sync::Arc::new(open));
        for width in [w, gap] {
            let StripRead {
                off,
                speed,
                covered,
            } = area_off(&surface, trim, width);
            // the strip may reach the fold, and turns by more than half a radian there
            assert!(!covered);
            assert!(off >= missed, "stated {off:e}, off by {missed:e}");
            assert!(speed.is_some());
        }
        // a strip that ends before the fold is on the flat
        assert!(area_off(&surface, trim, 0.4 * a).off < 1e-12);
        // a triangle's walls, closed, the cut at a corner
        let round = sheet(
            &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
            &[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, 0.0]],
        );
        let round = round.with_period(ParamAxis::V).unwrap();
        let round = Surface::Nurbs(std::sync::Arc::new(round));
        for at in [-a, 3.0 - a, a] {
            let trim = Extent2d::from_bounds(0.0, at, 1.0, at).unwrap();
            assert!(area_off(&round, trim, w).off >= w, "{at}");
        }
    }

    /// The walls of a triangle with a corner at its cut, one unit high, `v` from `base`: closed along `v`.
    fn triangle_from(base: f64) -> Surface {
        let rows = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, 0.0]];
        let points = (0..2)
            .flat_map(|i| rows.iter().map(move |&[y, z]| [f64::from(i), y, z]))
            .collect();
        let knots = |k: Vec<f64>| KnotVector::new(1, k).unwrap();
        let v = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0].map(|k| base + k).to_vec();
        let u = knots(vec![0.0, 0.0, 1.0, 1.0]);
        let net = NurbsSurface::new(u, knots(v), Net::new(2, 4, points).unwrap(), None).unwrap();
        Surface::Nurbs(std::sync::Arc::new(net.with_period(ParamAxis::V).unwrap()))
    }

    /// Row PF7143 (t2 1270V): the same walls from `2^37 + 1`, where parameters lie `s = 2^-15` apart. A trim on
    /// the cut has its edge `w = s / 8` off on the flat across the corner, `w` of surface the strip does not
    /// show. Its pad, `2 w`, is less than half of `s`: the box reaches past the cut all the same. So it
    /// does from a place either side of the cut, for an edge a corner away.
    #[test]
    fn a_strip_s_reach_is_read_past_a_cut_it_lies_on() {
        let (base, s) = (fmath::powi(2.0, 37) + 1.0, fmath::powi(2.0, -15));
        assert_eq!(base.next_up() - base, s);
        let round = triangle_from(base);
        let read = |at: f64, w: f64| {
            let trim = Extent2d::from_bounds(0.0, at, 1.0, at).unwrap();
            area_off(&round, trim, w)
        };
        let w = s / 8.0;
        for at in [base, base + 3.0] {
            let got = read(at, w);
            assert!(!got.covered && got.off >= w, "{at}: {got:?}");
        }
        for at in [base - s, base + s, base + 3.0 - s, base + 3.0 + s] {
            let got = read(at, 1.5 * s);
            assert!(!got.covered && got.off >= s, "{at}: {got:?}");
        }
        // away from the corners it is on one flat
        let got = read(base + 0.5, w);
        assert!(got.covered && got.off < 1e-3 * w, "{got:?}");
    }

    /// Row PF7143 (t2 1268W): the triangle's walls with their knots far out, `v` from `2^23`, where the
    /// rounding of a cut is 8e-6. A trim `a = 2^-20` past the cut has its edge a corner back, `sqrt 2 a`
    /// off, and the two flats between are `a` longer than the strip shows. The strip's reach runs `7 a`
    /// past the cut, inside that rounding: it is read there all the same.
    #[test]
    fn a_strip_s_reach_is_read_past_a_cut_far_out() {
        let (base, a) = (fmath::powi(2.0, 23), fmath::powi(2.0, -20));
        let round = triangle_from(base);
        let width = 4.0 * a;
        for at in [base + a, base + 3.0 - a] {
            let trim = Extent2d::from_bounds(0.0, at, 1.0, at).unwrap();
            let read = area_off(&round, trim, width);
            assert!(!read.covered && read.off >= a, "{at}: {read:?}");
        }
        // away from the corners it is on one flat
        let trim = Extent2d::from_bounds(0.0, base + 0.5, 1.0, base + 0.5).unwrap();
        let read = area_off(&round, trim, width);
        assert!(read.covered && read.off < 1e-12, "{read:?}");
    }

    /// Row PF7143 (t2 1260K): a trim that runs into a sphere's pole has a bound there, where the partials
    /// span no plane, and so has a torus' whole; a gap as wide as a sphere has none.
    #[test]
    fn a_strip_at_a_pole_is_covered() {
        let mm = Length::from_mm;
        let ball = Sphere::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let pole = Extent2d::from_bounds(0.0, 0.2, 0.0, 0.25).unwrap();
        for w in [1e-3, 0.1, 1.0] {
            let read = area_off(&ball, pole, w);
            let least = w * w / 5.0;
            assert!(
                read.covered && read.off >= least && read.off < 1.5 * least,
                "{read:?}"
            );
        }
        assert!(!area_off(&ball, pole, 5.0).covered);
        let ring = |far: f64| {
            let t = Torus::new(Frame::WORLD, mm(far), mm(2.0), Sense::Forward).unwrap();
            area_off(&Surface::Torus(t), pole, 0.1)
        };
        // the inner equator bends by 1 / 0.5 round the axis
        let read = ring(2.5);
        assert!(read.covered && read.off >= 0.1 * 0.1 / 0.5, "{read:?}");
    }

    /// Row PF7143: a circle's quarters as a net meet at knots of the degree and in one normal, whatever
    /// their weights' scale and their knots' spacing: no turn is charged there. One quarter's end leant by
    /// `lean` is charged that, and no more than a few times it.
    #[test]
    fn arcs_that_meet_in_one_normal_are_not_charged_a_fold() {
        let r = 10.0;
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let tube = |lean: f64, heavier: f64| {
            let row = [
                ([r, 0.0], 1.0),
                ([r, r], half),
                ([0.0, r], 1.0),
                ([-r, r - lean * r], half * heavier),
                ([-r, 0.0], heavier * heavier),
            ];
            let points = row
                .iter()
                .flat_map(|&([x, y], _)| [[x, y, 0.0], [x, y, 5.0]]);
            let weights = row.iter().flat_map(|&(_, w)| [w; 2]).collect();
            let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.5, 1.5, 1.5];
            let net = NurbsSurface::new(
                KnotVector::new(2, u.to_vec()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, points.collect()).unwrap(),
                Some(Net::new(5, 2, weights).unwrap()),
            )
            .unwrap();
            Surface::Nurbs(std::sync::Arc::new(net))
        };
        let over = Extent2d::from_bounds(0.95, 0.4, 1.05, 0.6).unwrap();
        for heavier in [1.0, 2.0] {
            let jump = metric_over(&tube(0.0, heavier), over).unwrap().jump;
            assert!(jump < 1e-12, "{heavier}: {jump:e}");
            for lean in [1e-6, 1e-3, 0.1] {
                let jump = metric_over(&tube(lean, heavier), over).unwrap().jump;
                let turn = fmath::atan(lean);
                assert!(
                    jump >= turn && jump < 4.0 * turn,
                    "{heavier}, {lean:e}: {jump:e}"
                );
            }
        }
    }

    /// Row PF7143: a screw's wall is one smooth surface across its stations, and is charged no fold there;
    /// the corner of a bent generator is one.
    #[test]
    fn a_screw_s_stations_are_no_fold() {
        let turn = Extent1d::new(0.0, 6.0).unwrap();
        let res = scx_num::Resolution::DEFAULT;
        let screw = scx_surface::Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res).unwrap();
        let [_, station, _, ..] = *screw.stations() else {
            panic!("one span")
        };
        let bent = vec![[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 0.0, 1.0]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let bent = Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(knots, bent, None).unwrap(),
        ));
        let own = Extent1d::new(0.0, 1.0).unwrap();
        let wall = scx_surface::Sweep::new(&bent, own, screw).unwrap();
        let wall = Surface::Procedural(std::sync::Arc::new(
            scx_surface::Procedural::new(wall).unwrap(),
        ));
        let jump = |v0: f64, v1: f64| {
            let uv = Extent2d::from_bounds(station - 1e-3, v0, station + 1e-3, v1).unwrap();
            // none where the normals either side span no cone: all of the width is charged there too
            metric_over(&wall, uv).map_or(f64::INFINITY, |m| m.jump)
        };
        assert_eq!(jump(0.2, 0.21), 0.0);
        assert_eq!(jump(0.499, 0.501), f64::INFINITY);
    }

    /// Row PF7143: an offset run against its base's `v`, and one scaled, is read on the base's own side
    /// of it, where it bends, and at its own size.
    #[test]
    fn an_offset_reversed_or_scaled_is_read_where_its_base_is() {
        let cone = Cone::new(Frame::WORLD, Length::from_mm(1.0), 0.7, Sense::Forward);
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
        let (mut b, stop) = (
            scx_num::budget::Budget::unlimited(),
            scx_num::budget::Stop::new(),
        );
        let base = Surface::Cone(cone.unwrap());
        let by = Length::from_mm(0.1);
        let o = scx_surface::Offset::new(base, by, over, 1e-3, &mut b, &stop).unwrap();
        let there = Surface::Procedural(std::sync::Arc::new(
            scx_surface::Procedural::new(o).unwrap(),
        ));
        let w = 1e-2;
        let at = |v: f64| Extent2d::from_bounds(-0.01, v, 0.01, v).unwrap();
        let near = |x: f64, y: f64| (x - y).abs() <= 1e-9 * y;
        let narrow = area_off(&there, at(1.0), w).off;
        let wide = area_off(&there, at(9.0), w).off;
        assert!(narrow > 2.0 * wide && narrow < w, "{narrow:e}, {wide:e}");
        let (back, _) = there.reversed(ParamAxis::V);
        let read = area_off(&back, at(-1.0), w).off;
        assert!(near(read, narrow), "{read:e}, {narrow:e}");
        // three times the size: as the first at a third of the width, three times over
        let grown = Affine::uniform_scaling(Point3::ORIGIN, 3.0).unwrap();
        let (grown, _) = there.transformed(&grown).unwrap();
        let read = area_off(&grown, at(1.0), 3.0 * w).off;
        assert!(near(read, 3.0 * narrow), "{read:e}, {narrow:e}");
    }

    /// Row PF7143 (t2 1230K): an edge that runs almost a whole loop in one short span between knots
    /// is as long as that, whatever chords its ends and middles make.
    #[test]
    fn an_edge_that_bows_between_chords_pays_its_length() {
        let line = |a: f64, b: f64, i: u32| [a + (b - a) * f64::from(i) / 3.0, 0.0, 0.0];
        let mut points: Vec<[f64; 3]> = (0..4).map(|i| line(0.0, 1.0, i)).collect();
        points.extend([[11.0, 10.0, 0.0], [-9.0, 10.0, 0.0]]);
        points.extend((0..4).map(|i| line(1.1, 2.0, i)));
        let mut knots = vec![0.0; 4];
        for (t, n) in [(0.501, 3), (0.511, 3), (1.0, 4)] {
            knots.extend(std::iter::repeat_n(t, n));
        }
        let knots = KnotVector::new(3, knots).unwrap();
        let curve = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let long = |n: i32| -> f64 {
            let at = |i: i32| curve.point(f64::from(i) / f64::from(n));
            (0..n).map(|i| (at(i + 1) - at(i)).length()).sum()
        };
        let truth = long(20_000);
        assert!(long(16) < 0.2 * truth, "{} {truth}", long(16));
        let ends = [0.0, 0.501, 0.511, 1.0];
        let stated: f64 = (ends.windows(2))
            .map(|w| speed_of(&curve, w[0], w[1]) * (w[1] - w[0]))
            .sum();
        assert!(stated >= truth && stated < 4.0 * truth, "{stated} {truth}");
    }
}
