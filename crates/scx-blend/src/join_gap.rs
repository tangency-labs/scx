// Written for solidcorex. Apache-2.0.
//! Whether two blends that run on into each other at a vertex, with one sharp side edge
//! between their other faces, share one section there (a Join) or turn (row `PF1613`; the
//! pin's `blend_corner::classify`, its `side_edges_tangent`, and `blend_corner::join_gap`,
//! #13911, with #16627's first-order bound `join_within_xsect_tolerance_deg`).
//!
//! **The rule** (the pin's `side_edges_tangent`): the side edge's faces are tangent along it
//! within the solvers' tangency tolerance (10 degrees, `IsTangentSector` at its five sample
//! parameters) and, at the vertex, within the join angle. The join angle is the angle below
//! which the shared section stands within the body's intersection tolerance of the second
//! blend: [`behind_deg`] (#16627, first order) unless the over-side model below holds, where
//! it is the tangency tolerance (the gap is of second order there, [`overlap_gap`]).
//! Two planar walls never join ([`planar_walls`]). Past the turn at which their sections part, a plane
//! chamfer and a cone one never do either, and two cone ones only over ([`exact_pair`], row
//! `PF12270`): each has an exact mitre.
//!
//! **The gap.** A Join ends both blends on the first blend's section, in the plane through
//! the vertex `v` square to its edge. On the face the two blends share, that section's foot is
//! `F = v + R1 b1` (`b1` the first edge's binormal into the face, `R1` the blend's reach along
//! it, its offset off the wall). Let `t2` be the second edge's direction leaving `v` and
//! `beta` the angle the edges make in the face (`cos beta = -t1 . t2`).
//! - **Behind** (`b1 . t2 < 0`): `F` lies `R1 sin beta` before the second blend's end, a first
//!   order gap: #16627's `2 size tan(a / 2)`, [`behind_deg`].
//! - **Over** (`b1 . t2 >= 0`, proved either way round): `F` lies over the second blend, whose
//!   rail crosses the section's line on the face at `v + lambda b1`; the gap `|R1 - lambda|` is
//!   at most [`overlap_gap`]: with equal reaches and straight edges `R (sec beta - 1)`, second
//!   order (at the 3.4e-3 degrees of #13911, `1.8e-9 R`).
//!
//! **The bound** (PROVEN under the model, the pin's module docs, carried here): in the shared
//! plane, with `x` along `t2` and `y` along `b2`, the second rail leaves `(0, R2)` along `x`
//! with curvature at most `kr = K2 / (1 - R2 K2)` ([`rail_curvature`], `K2` bounding the
//! edge's curvature next to `v`). While `kr x <= 1/2` it stands within [`sagitta`]`(kr, x)`
//! of `y = R2`. Over `0 <= x <= X = 2 R tan beta` (`tan beta <= 1/2`) the rail crosses the
//! section's line `lambda (sin beta, cos beta)` where `lambda cos beta = R2 + d`, `|d| <=
//! w` (`w` the sagitta plus the rail's shift off the edge's offset), so `|R1 - lambda| <=
//! |R1 - R2 / cos beta| + sec beta w`; both orders of the blends are taken. The edge's
//! curvature bound is needed over `1.05 X / (1 - R K)` of edge next to `v` ([`EdgeBend`]).
//!
//! **The model** (verified here): the ring is three edges, the two blended ones and the
//! side edge, which is the two walls' common edge. The shared face is a plane of unit normal
//! `n`, and each blend's other face is a wall ruled along `n`, tilted by at most `delta`
//! ([`ruling_tilt`], at most the pin's [`MAX_TILT`]). A tilted wall stands within `h tan
//! delta` of the upright one at depth `h <= oA + oB`, taken twice: the rail's shift `e = 2
//! (oA + oB) tan delta`. On the walls both sections' feet lie on the walls' common ruling
//! through `v`, `|oA1 - oA2|` apart, each wall's shift added twice (the second joint vertex).
//!
//! **Offsets** are the blend's own, fixed along the edge: a round's radius on both faces and
//! a chamfer held as offsets ([`Size::at_wedge`]'s `Offsets`). The pin also takes chamfers
//! whose two offsets are fixed once from setbacks at preparation (its `session::two_offsets`).
//! scx fixes those at the chain's measured wedge ([`crate::chain::measure_chain`],
//! [`crate::wedge::unfold`]), which is not known before the links are made. For an equal
//! chamfer that wedge is always one read on a link of its chain, every link asked the same
//! size and section (the plan's links), so it lies within the proved narrowest and widest
//! wedges along every edge asked that size ([`Spans`]); its offsets `d tan(a / 2)` grow with
//! the wedge `a`, so they lie between the offsets at those two ends. The reach is taken as
//! their middle, the half spread added to its bound and to the offset off the shared face
//! ([`chamfer_offsets`]). Chamfers of two distances or of a distance and an angle (offsets
//! not monotone in the wedge, and moved where they fold) still take the first-order bound.
//!
//! **Rounding** ([`scx_num::certified`]): unit vectors carry `unit_error`, the angle's cosine
//! and sine their certified dot and cross bounds, every bend term is rounded up from upper
//! bounds, and the gap is compared with the budget by [`Bounded::at_most`]. The jets
//! themselves (curve derivatives, face normals as evaluated) are taken as given, as in the
//! pin.
//!
//! **Budget.** The pin's intersection tolerance is twice its zone tolerance; scx's check
//! allows an edge's end `re + rv` off its vertex (`scx_check::gaps`: each at least the zone),
//! so the budget is twice the body's zone, less #16627's margin for the check's own rounding.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{
    Bounded, above, cross_length, dot, gamma, unit, unit_error, unit_error_of,
};
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::Definition;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::chain::{Reading, TANGENCY_TOL, curve_of, read};
use crate::flat::Halt;
use crate::plan::BlendAsk;
use crate::{Size, TraceError};

/// The largest tilt (a sine) of a wall's rulings from the shared plane's normal the over-side
/// bound takes: the pin's `join_gap::MAX_TILT`, a conservative cap chosen there, not derived
/// (the shift argument holds for any tilt below a quarter turn). Walls tilted further take
/// the first-order bound.
pub(crate) const MAX_TILT: f64 = 1e-9;

/// The pin's `IsTangentSector` sample parameters, as fractions of the edge's interval.
pub(crate) const SAMPLES: [f64; 5] = [0.34, 0.78, 0.55, 0.12, 0.93];

/// A bound on an edge's curvature next to the corner's vertex, and a lower bound on the
/// length of edge from the vertex it holds over (the pin's `EdgeBend`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct EdgeBend {
    /// At least the edge's curvature over [`Self::arc`] from the vertex.
    pub(crate) curvature: f64,
    /// At most the length of edge, from the vertex, the bound holds over.
    pub(crate) arc: f64,
}

/// `x` rounded up past `n` roundings, for a non-negative `x`.
fn up(x: f64, n: usize) -> f64 {
    x * (1.0 + gamma(n))
}

/// At least `num / den^2`, for a non-negative `num` and a positive `den` (the pin's
/// `over_square`): the square, the quotient and the multiplication in [`up`] are three
/// roundings. The square is never rounded up on its own, as that takes the quotient below the
/// exact one. Infinite where the square or the quotient leaves the normal doubles, where a
/// rounding is not relative; 0 only for `num` 0.
fn over_square(num: f64, den: f64) -> f64 {
    if num == 0.0 && den > 0.0 {
        return 0.0;
    }
    let square = den * den;
    let quotient = num / square;
    if square.is_normal() && quotient.is_normal() {
        up(quotient, 3)
    } else {
        f64::INFINITY
    }
}

/// The angle (radians) below which two blends of offsets up to `size` may share one section
/// within `xsect_tol` with the section behind the second blend (#16627, the pin's
/// `join_within_xsect_tolerance_deg`): `2 atan(budget / (2 size))`, the budget shrunk by
/// `16 eps` relative and `8 eps size` absolute for the check's rounding; never above
/// `tangency`; `tangency` for a size that is not a positive length; 0 where the budget is not
/// a positive length or an input is not finite.
#[must_use]
pub(crate) fn behind(size: f64, xsect_tol: f64, tangency: f64) -> f64 {
    if !(size.is_finite() && xsect_tol.is_finite() && xsect_tol > 0.0) {
        return 0.0;
    }
    if size <= 0.0 {
        return tangency;
    }
    let eps = f64::EPSILON;
    let budget = xsect_tol * (1.0 - 16.0 * eps) - 8.0 * eps * size;
    if budget > 0.0 {
        (2.0 * fmath::atan(budget / (2.0 * size))).min(tangency)
    } else {
        0.0
    }
}

/// [`behind`] in degrees, as the pin states it.
#[cfg(test)]
fn behind_deg(size: f64, xsect_tol: f64, tangency_deg: f64) -> f64 {
    behind(size, xsect_tol, tangency_deg.to_radians()).to_degrees()
}

/// At least the curvature of a rail offset `reach` in the plane from an edge of curvature at
/// most `curvature`: `curvature / (1 - reach curvature)`, rounded up; `None` where `reach
/// curvature >= 1` or an input is not finite and non-negative (the pin's `rail_curvature`).
#[must_use]
pub(crate) fn rail_curvature(curvature: f64, reach: f64) -> Option<f64> {
    if !(curvature.is_finite() && reach.is_finite() && curvature >= 0.0 && reach >= 0.0) {
        return None;
    }
    let rk = up(reach * curvature, 1);
    if !above(1.0, rk) {
        return None;
    }
    let lower = (1.0 - rk) * (1.0 - gamma(2));
    Some(up(curvature / lower, 1))
}

/// At least how far a plane curve of curvature at most `curvature` stands off its tangent at
/// abscissa `x`: `k x^2 / (1 + sqrt(1 - k^2 x^2))`, rounded up; `None` past `k x = 1/2` or for
/// an input not finite and non-negative (the pin's `sagitta`).
#[must_use]
pub(crate) fn sagitta(curvature: f64, x: f64) -> Option<f64> {
    if !(curvature.is_finite() && x.is_finite() && curvature >= 0.0 && x >= 0.0) {
        return None;
    }
    let kx = up(curvature * x, 1);
    if kx.is_nan() || kx > 0.5 {
        return None;
    }
    let num = up(kx * x, 1);
    let den = (1.0 + (1.0 - up(kx * kx, 1)).sqrt()) * (1.0 - gamma(5));
    Some(up(num / den, 1))
}

/// The bound on the gap where the shared section lies over the second blend (module docs;
/// the pin's `overlap_gap`): the larger `|R_i - R_j / cos beta|` plus `sec beta` times the
/// larger [`sagitta`] over `X = 2 R tan beta`, certified for its own rounding, each reach's
/// bound (the rail's shift) carried in. `None` where `cos beta` or a reach is not proved
/// positive, `tan beta > 1/2`, a curvature or sagitta is refused, the band exceeds the larger
/// reach, or an edge's bound holds over less than `1.05 X / (1 - R K)`.
#[must_use]
pub(crate) fn overlap_gap(
    reaches: [Bounded; 2],
    cos_beta: Bounded,
    sin_beta: Bounded,
    bends: [EdgeBend; 2],
) -> Option<Bounded> {
    let given = [reaches[0], reaches[1], cos_beta, sin_beta];
    if !given
        .iter()
        .all(|x| x.value.is_finite() && x.bound.is_finite() && x.bound >= 0.0)
    {
        return None;
    }
    let [r1, r2] = reaches;
    if !(r1.value - r1.bound > 0.0 && r2.value - r2.bound > 0.0 && sin_beta.value >= 0.0) {
        return None;
    }
    let cos_lo = cos_beta.value - cos_beta.bound;
    if !above(cos_lo, 0.0) {
        return None;
    }
    let quotient = |r: Bounded| {
        let q = r.value / cos_beta.value;
        (
            q,
            up((r.bound + q * cos_beta.bound) / cos_lo, 3) + gamma(1) * q,
        )
    };
    let (q1, e1) = quotient(r1);
    let (q2, e2) = quotient(r2);
    let a12 = (r1.value - q2).abs();
    let a21 = (r2.value - q1).abs();
    let apart = a12.max(a21);
    let apart_bound =
        up(r1.bound + e2 + gamma(1) * a12, 2).max(up(r2.bound + e1 + gamma(1) * a21, 2));
    let reach_up = up((r1.value + r1.bound).max(r2.value + r2.bound), 1);
    let tan_up = up((sin_beta.value + sin_beta.bound) / cos_lo, 2);
    if tan_up.is_nan() || tan_up > 0.5 {
        return None;
    }
    let x = up(2.0 * reach_up * tan_up, 2);
    let mut sag = 0.0_f64;
    for (bend, r) in bends.iter().zip([r1, r2]) {
        let r_up = up(r.value + r.bound, 1);
        let kr = rail_curvature(bend.curvature, r_up)?;
        sag = sag.max(sagitta(kr, x)?);
        let shrink = (1.0 - up(r_up * bend.curvature, 1)) * (1.0 - gamma(2));
        if !(shrink > 0.0 && bend.arc >= up(1.05 * x / shrink, 3)) {
            return None;
        }
    }
    let band = up(sag + r1.bound.max(r2.bound), 1);
    if band.is_nan() || band > reach_up {
        return None;
    }
    let bend = up(up(1.0 / cos_lo, 1) * sag, 1);
    let value = apart + bend;
    let bound = apart_bound * (1.0 + gamma(1)) + gamma(1) * value;
    value.is_finite().then_some(Bounded { value, bound })
}

/// A polynomial NURBS curve's curvature bound over its knot span at `param` (on the side
/// toward the edge's interior) and that span's far end (the pin's `spline_curvature`):
/// `max |C''| / min |C'|^2`, `max |C''|` at most the largest second-hodograph point and
/// `|C'| >= min (Q_i . u)` for the first-hodograph points `Q_i` and the unit tangent `u` at
/// the vertex. `None` for a rational curve (weights not all exactly 1), degree 0, a span not
/// found, or a tangent along which a hodograph point does not lead.
fn spline_curvature(
    c: &NurbsCurve<3>,
    param: f64,
    at_start: bool,
    tangent: Vec3,
) -> Option<(f64, f64)> {
    let p = c.degree();
    if p == 0 {
        return None;
    }
    if c.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
        return None;
    }
    let knots = c.knots();
    let points = c.points();
    let last = points.len().checked_sub(1)?;
    let j = if at_start {
        knots.iter().rposition(|&t| t <= param).map(|j| j.min(last))
    } else {
        knots.iter().rposition(|&t| t < param)
    }?;
    let (&lo, &hi) = (knots.get(j)?, knots.get(j + 1)?);
    let inside = if at_start {
        lo <= param && param < hi
    } else {
        lo < param && param <= hi
    };
    if !(inside && j >= p && j <= last) {
        return None;
    }
    let point = |i: usize| points.get(i).map(|&[x, y, z]| Vec3::new(x, y, z));
    let knot = |i: usize| knots.get(i).copied();
    #[allow(clippy::cast_precision_loss)]
    let pf = p as f64;
    let mut hodo = Vec::with_capacity(p);
    for i in (j - p)..j {
        let (a, b, t0, t1) = (point(i)?, point(i + 1)?, knot(i + 1)?, knot(i + p + 1)?);
        let dt = t1 - t0;
        if !above(dt, 0.0) {
            return None;
        }
        let q = (b - a) * (pf / dt);
        hodo.push((q, gamma(4) * 2.0 * q.length()));
    }
    let u_len = 1.0 + 2.0 * unit_error();
    let mut lead = f64::INFINITY;
    for &(q, e) in &hodo {
        let along = q.dot(tangent) - (e * u_len + gamma(3) * q.length() * u_len);
        lead = lead.min(along);
    }
    let lead = lead * (1.0 - gamma(2)) / u_len;
    if !above(lead, 0.0) {
        return None;
    }
    let mut most = 0.0_f64;
    for (n, w) in hodo.windows(2).enumerate() {
        let i = j - p + n;
        let (&[(qa, ea), (qb, eb)], t0, t1) = (w, knot(i + 2)?, knot(i + p + 1)?) else {
            return None;
        };
        let dt = t1 - t0;
        if !above(dt, 0.0) {
            return None;
        }
        let scale = (pf - 1.0) / dt;
        let r = (qb - qa) * scale;
        let e = up(
            scale * (ea + eb + gamma(1) * (qa.length() + qb.length()) * 2.0),
            3,
        ) + gamma(4) * 2.0 * r.length();
        most = most.max(up(r.length(), 5) + e);
    }
    let far = if at_start { hi } else { lo };
    Some((over_square(most, lead), far))
}

/// The edge curve's [`EdgeBend`] next to its end at `param` (`at_start`: the interval's low
/// end) within `[lo, hi]` (the pin's `edge_bend`): a line 0, a circle `1 / r`, an ellipse
/// `a / b^2`, a polynomial NURBS curve [`spline_curvature`]; `None` for any other kind. The
/// length it holds over is the chord to the span's far end (a chord is never longer than its
/// arc), less its rounding: the pin's certified length lower bound, by the simplest proof.
fn edge_bend(
    curve: &Curve,
    [lo, hi]: [f64; 2],
    param: f64,
    at_start: bool,
    tangent: Vec3,
) -> Option<EdgeBend> {
    let other = if at_start { hi } else { lo };
    let (curvature, far) = match curve {
        Curve::Line(_) => (0.0, other),
        Curve::Circle(c) => {
            let r = c.radius().mm().abs();
            if !above(r, 0.0) {
                return None;
            }
            (up(1.0 / r, 1), other)
        }
        Curve::Ellipse(e) => {
            let (a, b) = (e.semi_x().mm().abs(), e.semi_y().mm().abs());
            let (big, small) = (a.max(b), a.min(b));
            if !above(small, 0.0) {
                return None;
            }
            (over_square(big, small), other)
        }
        Curve::Nurbs(c) => {
            let (k, end) = spline_curvature(c, param, at_start, tangent)?;
            (
                k,
                if at_start {
                    end.min(other)
                } else {
                    end.max(other)
                },
            )
        }
        _ => return None,
    };
    if !curvature.is_finite() {
        return None;
    }
    let chord = (curve.point(far) - curve.point(param)).length();
    let arc = chord * (1.0 - gamma(6))
        - 2.0
            * f64::EPSILON
            * curve
                .point(param)
                .to_vec()
                .length()
                .max(curve.point(far).to_vec().length());
    Some(EdgeBend { curvature, arc })
}

/// The largest tilt (a sine, rounded up) of a wall's rulings from `normal`, where the wall is
/// ruled along it (the pin's `ruling_tilt`): a plane holding `normal`, a cylinder or an
/// extrusion along it, a NURBS net of degree 1 across with two points per rung, each rung's
/// points of one weight and every rung proved to point the same way along `normal`. `None`
/// otherwise or past [`MAX_TILT`]. Unlike the pin's surfaces, scx's analytic and procedural
/// kinds evaluate from their definitions, never from a net, so only the definition is read.
fn ruling_tilt(surface: &Surface, normal: Vec3) -> Option<f64> {
    let ue = unit_error();
    let along = |v: Vec3| unit(v).map(|u| cross_length(u, normal, ue, ue));
    let tilt = match surface {
        Surface::Plane(p) => {
            let d = dot(p.frame().z().as_vec(), normal, ue, ue);
            d.value.abs() + d.bound
        }
        Surface::Cylinder(c) => {
            let s = along(c.frame().z().as_vec())?;
            s.value + s.bound
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => {
                let s = along(e.along())?;
                s.value + s.bound
            }
            _ => return None,
        },
        Surface::Nurbs(n) => net_tilt(n, normal)?,
        _ => return None,
    };
    let tilt = up(tilt, 1);
    (tilt <= MAX_TILT).then_some(tilt)
}

/// The tilt of a NURBS net's rungs from `normal` ([`ruling_tilt`]): a net linear across v
/// (two points per row) is read row by row, else one linear across u column by column.
fn net_tilt(net: &scx_nurbs_surface::NurbsSurface<3>, normal: Vec3) -> Option<f64> {
    use scx_nurbs_surface::ParamAxis;
    let pts = net.points();
    let w = net.weights();
    let weight = |i: usize, j: usize| w.map_or(Some(1.0), |w| w.get(i, j).copied());
    let rung = |a: (usize, usize), b: (usize, usize)| -> Option<(Vec3, Vec3, f64, f64)> {
        let (&[ax, ay, az], &[bx, by, bz]) = (pts.get(a.0, a.1)?, pts.get(b.0, b.1)?);
        Some((
            Vec3::new(ax, ay, az),
            Vec3::new(bx, by, bz),
            weight(a.0, a.1)?,
            weight(b.0, b.1)?,
        ))
    };
    let (rows, cols) = (pts.nrows(), pts.ncols());
    if cols == 2
        && net.degree(ParamAxis::V) == 1
        && let Some(t) = rungs_tilt((0..rows).map(|i| rung((i, 0), (i, 1))), normal)
    {
        return Some(t);
    }
    if rows == 2 && net.degree(ParamAxis::U) == 1 {
        return rungs_tilt((0..cols).map(|j| rung((0, j), (1, j))), normal);
    }
    None
}

/// The tilt of rungs from `normal` where each rung's points share a weight and every rung
/// is proved to point the same way along it, at most [`MAX_TILT`] (the pin's `rungs_tilt`).
fn rungs_tilt(
    rungs: impl Iterator<Item = Option<(Vec3, Vec3, f64, f64)>>,
    normal: Vec3,
) -> Option<f64> {
    let ue = unit_error();
    let mut tilt = 0.0_f64;
    let mut side = 0.0_f64;
    let mut seen = 0usize;
    for r in rungs {
        let (a, b, wa, wb) = r?;
        seen += 1;
        if !(wa == wb && above(wa, 0.0)) {
            return None;
        }
        let d = b - a;
        let length = d.length();
        let du = unit(d)?;
        let ed = unit_error_of(gamma(1) * up(length, 5), length);
        let along = dot(du, normal, ed, ue);
        let this = if along.value - along.bound > 0.0 {
            1.0
        } else if along.value + along.bound < 0.0 {
            -1.0
        } else {
            return None;
        };
        if side != 0.0 && this != side {
            return None;
        }
        side = this;
        let sine = cross_length(du, normal, ed, ue);
        tilt = tilt.max(sine.value + sine.bound);
    }
    let tilt = up(tilt, 1);
    (seen > 0 && tilt <= MAX_TILT).then_some(tilt)
}

/// One blend's geometry at the vertex on the shared plane (the pin's `AtVertex`).
#[derive(Clone, Copy, Debug)]
struct AtVertex {
    /// The edge's unit direction leaving the vertex.
    out: Vec3,
    /// The edge's unit binormal into the shared face there.
    binormal: Vec3,
    /// The reach along the shared face (the offset off the wall), with the rail's shift.
    reach: Bounded,
    /// The offset off the shared face, with how far the chain's measured wedge may move it
    /// ([`chamfer_offsets`]; none for offsets fixed whatever the wedge).
    down: Bounded,
    /// The rail's shift off the edge's offset by the wall's tilt (module docs).
    shift: f64,
    /// The blend's other face, the wall.
    wall: FaceId,
    /// The edge's curvature bound next to the vertex.
    bend: EdgeBend,
}

/// The parameter of edge `e`'s end at `v` and whether it is the interval's low end.
pub(crate) fn end_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
) -> Result<(f64, bool, [f64; 2]), TraceError> {
    let (_, [lo, hi]) = curve_of(body, e)?;
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let at_start = edge.start().id() == v;
    Ok((if at_start { lo } else { hi }, at_start, [lo, hi]))
}

/// The blend of `e`'s offsets off its faces in fin order with how far each may stand from
/// them: exact where they are fixed along the edge whatever the wedge (a radius, a chamfer
/// held as offsets), an equal chamfer's within its size's wedge span `span`
/// ([`chamfer_offsets`]); `None` otherwise (module docs).
fn offsets(
    ask: &BlendAsk,
    e: EdgeId,
    faces: [FaceId; 2],
    wedge: f64,
    span: Option<[f64; 2]>,
) -> Option<([f64; 2], f64)> {
    match ask.size {
        Size::Radius(_) | Size::Chamfer(crate::size::Chamfer::Offsets { .. }) => ask
            .size
            .at_wedge(e, faces, wedge, ask.section)
            .ok()
            .map(|w| (w.offsets, 0.0)),
        Size::Chamfer(crate::size::Chamfer::Equal(_)) => {
            chamfer_offsets(ask, e, faces, span?).map(|r| ([r.value; 2], r.bound))
        }
        _ => None,
    }
}

/// An equal chamfer's offset (the same off both faces, `d tan(a / 2)` at wedge `a`) at
/// whatever wedge in `[lo, hi]` its chain is measured at: the middle of its offsets at the
/// two ends, bounded by their half spread and the rounding of each (the half angle's and the
/// tangent's, within an ulp each in `fmath`, taken as `gamma(8)` relative). The offset grows
/// with the wedge, so the two ends bound it. `None` where it does not convert at an end.
fn chamfer_offsets(
    ask: &BlendAsk,
    e: EdgeId,
    faces: [FaceId; 2],
    [lo, hi]: [f64; 2],
) -> Option<Bounded> {
    let at = |w: f64| {
        ask.size
            .at_wedge(e, faces, w, ask.section)
            .ok()
            .map(|x| x.offsets[0])
    };
    let (r_lo, r_hi) = (at(lo)?, at(hi)?);
    if !(r_lo.is_finite() && r_hi.is_finite() && 0.0 < r_lo && r_lo <= r_hi) {
        return None;
    }
    let value = 0.5 * (r_lo + r_hi);
    let bound = up(0.5 * (r_hi - r_lo) + gamma(8) * r_hi, 2);
    Some(Bounded { value, bound })
}

/// The rounding of an angle `w` read from two unit vectors, as [`crate::chain::measure_chain`]
/// allows: a [`Spans`] end is moved out by it.
fn room(w: f64) -> f64 {
    64.0 * f64::EPSILON / fmath::sin(w)
}

/// The wedges an equal chamfer's chain may be measured at, per asked size and section
/// (module docs): the least of the proved narrowest wedges and the most of the proved widest
/// along every asked edge of that size and section ([`crate::wedge::narrowest_wedge`],
/// [`crate::wedge::widest_wedge`]), each moved out by the rounding of an angle read from two
/// unit vectors (as [`crate::chain::measure_chain`] allows), found once per size when a join
/// first asks for it.
pub(crate) struct Spans<'a> {
    asks: &'a [BlendAsk],
    ask_of: &'a BTreeMap<EdgeId, usize>,
    /// Each size's span by its first ask's index; `None` where an edge's wedge is not bounded.
    found: Vec<(usize, Option<[f64; 2]>)>,
}

impl<'a> Spans<'a> {
    /// No span found yet for `asks`, asked of the edges in `ask_of`.
    pub(crate) fn new(asks: &'a [BlendAsk], ask_of: &'a BTreeMap<EdgeId, usize>) -> Self {
        Self {
            asks,
            ask_of,
            found: Vec::new(),
        }
    }

    /// The span of `ask`'s size and section, of an equal chamfer only; `None` for any other
    /// size, or where an edge's wedge is not bounded.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop; the edges' readings'.
    fn of(
        &mut self,
        body: &Brep,
        ask: &BlendAsk,
        budget: &mut Budget,
    ) -> Result<Option<[f64; 2]>, TraceError> {
        let Size::Chamfer(crate::size::Chamfer::Equal(d)) = ask.size else {
            return Ok(None);
        };
        let same = |a: &BlendAsk| a.size == ask.size && a.section == ask.section;
        let Some(first) = self.asks.iter().position(same) else {
            return Ok(None);
        };
        if let Some(&(_, span)) = self.found.iter().find(|(i, _)| *i == first) {
            return Ok(span);
        }
        let d = d.mm();
        let edges: Vec<EdgeId> = self
            .ask_of
            .iter()
            .filter(|(_, i)| self.asks.get(**i).is_some_and(same))
            .map(|(&e, _)| e)
            .collect();
        // the precision each edge's search takes: the edge's accuracy over twice the size
        let mut gaps = Vec::with_capacity(edges.len());
        for &e in &edges {
            let Some(edge) = body.edge(e) else {
                return Err(TraceError::NoEdge { edge: e });
            };
            gaps.push(crate::chain::accuracy(body, edge) / (2.0 * d));
        }
        let unbounded = |x: TraceError| match x {
            TraceError::Exhausted(_) | TraceError::Stopped => Err(x),
            _ => Ok(()),
        };
        // the widest wedges first: their bounds, and the widest proved at a single parameter
        let (mut hi, mut seen_hi) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut bounded = true;
        for (&e, &gap) in edges.iter().zip(&gaps) {
            match crate::wedge::widest_wedge_seen(body, e, gap, &|_| false, budget) {
                Ok(w) => {
                    hi = hi.max(w.bound);
                    seen_hi = seen_hi.max(w.seen);
                }
                Err(x) => {
                    unbounded(x)?;
                    bounded = false;
                    break;
                }
            }
        }
        // perf: the narrowest wedges' search stops once the wedges proved at single
        // parameters already set the offsets `d tan(a / 2)` more than twice the body's
        // intersection tolerance apart (the half spread over it, rounding allowed), with the
        // bound so far kept clear of the span's own test below: every over-side join then
        // fails its walls' test on the spread alone (`over_side`: `room` is at most that
        // tolerance, and the wall gap holds both spreads), as with the bound found to the
        // gap, and `reach_at` reads only the span's upper end. A wedge with an inner
        // extreme (a hole's rim over a round) otherwise halves to `MAX_PIECES` on its box
        // enclosures, which narrow only with the piece (row PF6217).
        let tol = 2.0 * body.resolution().zone().mm();
        let enough = |w: crate::wedge::WedgeEnd| {
            let offset = |a: f64| d * fmath::tan(0.5 * a);
            let (r_hi, r_lo) = (offset(seen_hi), offset(w.seen));
            let spread = 0.5 * (r_hi - r_lo) - gamma(8) * r_hi;
            spread > tol && w.bound - room(w.bound) > 0.0
        };
        let mut lo = f64::INFINITY;
        if bounded {
            for (&e, &gap) in edges.iter().zip(&gaps) {
                match crate::wedge::narrowest_wedge(body, e, gap, &enough, budget) {
                    Ok(w) => lo = lo.min(w.bound),
                    Err(x) => {
                        unbounded(x)?;
                        bounded = false;
                        break;
                    }
                }
            }
        }
        let span = (bounded && lo.is_finite() && hi.is_finite()).then_some([lo, hi]);
        // the rounding of an angle read from two unit vectors, as `measure_chain` allows
        let span = span.and_then(|[lo, hi]| {
            let (lo, hi) = (lo - room(lo), (hi + room(hi)).min(core::f64::consts::PI));
            (lo > 0.0 && lo <= hi).then_some([lo, hi])
        });
        self.found.push((first, span));
        Ok(span)
    }
}

/// [`AtVertex`] of blended edge `e` (asked by `ask`) on `shared`, the plane of unit normal
/// `normal`, read as `r` at its end `v`; `None` where the model does not hold.
#[allow(clippy::too_many_arguments)]
fn at_vertex(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    ask: &BlendAsk,
    span: Option<[f64; 2]>,
    shared: FaceId,
    normal: Vec3,
    r: &Reading,
) -> Result<Option<AtVertex>, TraceError> {
    let (param, at_start, ends) = end_at(body, e, v)?;
    let (curve, _) = curve_of(body, e)?;
    let d1 = curve
        .jet::<1>(
            param,
            if at_start {
                Approach::Above
            } else {
                Approach::Below
            },
        )
        .d[0];
    let Some(tangent) = unit(d1) else {
        return Ok(None);
    };
    let out = if at_start { tangent } else { -tangent };
    let Some(k) = r.faces.iter().position(|&f| f == shared) else {
        return Ok(None);
    };
    let (Some(&binormal), Some(&wall)) = (r.into.get(k), r.faces.get(1 - k)) else {
        return Ok(None);
    };
    let wedge = fmath::acos(r.into[0].dot(r.into[1]).clamp(-1.0, 1.0));
    let Some((offsets, spread)) = offsets(ask, e, r.faces, wedge, span) else {
        return Ok(None);
    };
    let (Some(&o_shared), Some(&o_wall)) = (offsets.get(k), offsets.get(1 - k)) else {
        return Ok(None);
    };
    let Some(face) = body.face(wall) else {
        return Ok(None);
    };
    let Some(tilt) = ruling_tilt(face.surface(), normal) else {
        return Ok(None);
    };
    let (o_shared, o_wall) = (o_shared.abs(), o_wall.abs());
    let shift = up(
        2.0 * (up(o_shared + spread, 1) + up(o_wall + spread, 1)) * tilt / (1.0 - tilt),
        4,
    );
    if !(o_shared.is_finite() && o_wall.is_finite() && shift.is_finite()) {
        return Ok(None);
    }
    let Some(bend) = edge_bend(curve, ends, param, at_start, tangent) else {
        return Ok(None);
    };
    Ok(Some(AtVertex {
        out,
        binormal,
        reach: Bounded {
            value: o_wall,
            bound: up(shift + spread, 1),
        },
        down: Bounded {
            value: o_shared,
            bound: spread,
        },
        shift,
        wall,
        bend,
    }))
}

/// Whether the over-side model holds at `v` and proves both joint vertices' gaps within the
/// budget (the pin's `join_tolerance_deg` answering the tangency tolerance): the two blended
/// edges `blended` share one plane, both other faces are walls ruled along its normal, the
/// side edge `side` is the walls' common edge, and the shared section lies over the other
/// blend either way round.
#[allow(clippy::too_many_arguments)]
fn over_side(
    body: &Brep,
    v: VertexId,
    blended: [(EdgeId, &BlendAsk); 2],
    side: EdgeId,
    xsect_tol: f64,
    spans: &mut Spans<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let [(a, ask_a), (b, ask_b)] = blended;
    let ra = read(body, a, end_at(body, a, v)?.0, budget, stop)?;
    let rb = read(body, b, end_at(body, b, v)?.0, budget, stop)?;
    let shared: Vec<FaceId> = ra
        .faces
        .iter()
        .copied()
        .filter(|f| rb.faces.contains(f))
        .collect();
    let &[shared] = shared.as_slice() else {
        return Ok(false);
    };
    let Some(Surface::Plane(plane)) = body.face(shared).map(scx_brep::Face::surface) else {
        return Ok(false);
    };
    let normal = plane.frame().z().as_vec();
    let (span_a, span_b) = (
        spans.of(body, ask_a, budget)?,
        spans.of(body, ask_b, budget)?,
    );
    let (Some(one), Some(two)) = (
        at_vertex(body, a, v, ask_a, span_a, shared, normal, &ra)?,
        at_vertex(body, b, v, ask_b, span_b, shared, normal, &rb)?,
    ) else {
        return Ok(false);
    };
    if one.wall == two.wall {
        return Ok(false);
    }
    let edge = body.edge(side).ok_or(TraceError::NoEdge { edge: side })?;
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    if !(faces == [one.wall, two.wall] || faces == [two.wall, one.wall]) {
        return Ok(false);
    }
    let ue = unit_error();
    let over = |x: Bounded| x.value - x.bound >= 0.0;
    if !(over(dot(one.binormal, two.out, ue, ue)) && over(dot(two.binormal, one.out, ue, ue))) {
        return Ok(false);
    }
    let along = dot(one.out, two.out, ue, ue);
    let cos_beta = Bounded {
        value: -along.value,
        bound: along.bound,
    };
    let sin_beta = cross_length(one.out, two.out, ue, ue);
    let Some(gap) = overlap_gap(
        [one.reach, two.reach],
        cos_beta,
        sin_beta,
        [one.bend, two.bend],
    ) else {
        return Ok(false);
    };
    let eps = f64::EPSILON;
    let reach = (one.reach.value + one.reach.bound).max(two.reach.value + two.reach.bound);
    let room = xsect_tol * (1.0 - 16.0 * eps) - 8.0 * eps * reach;
    let walls = up(
        (one.down.value - two.down.value).abs()
            + one.down.bound
            + two.down.bound
            + 2.0 * (one.shift + two.shift),
        3,
    );
    let wall_gap = Bounded {
        value: walls,
        bound: gamma(4) * walls,
    };
    Ok(gap.at_most(room).is_yes() && wall_gap.at_most(room).is_yes())
}

/// Whether edge `side`'s two faces meet tangentially, running on into each other, within
/// `angle` (radians) where read as `r`: its binormals point against each other and each is
/// square to the other face's normal within `angle` (the pin's `IsTangentSector` test at one
/// sample, and `check_tangential_edgeuse_at_vertex`, whose normals agree there).
fn tangent_within(r: &Reading, angle: f64) -> bool {
    let [n0, n1] = r.n;
    let [b0, b1] = r.into;
    let most = fmath::sin(angle);
    b0.dot(b1) <= 0.0 && b1.dot(n0).abs() <= most && b0.dot(n1).abs() <= most
}

/// How a joint is joined across its sharp side edge ([`joins_across`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Across {
    /// The over-side model holds: the shared section lies over the second blend, which its
    /// rails cross within their run (the gap is of second order, [`overlap_gap`]).
    Over,
    /// Within #16627's first-order angle ([`behind`]): the shared section may stand behind
    /// the other blend's end, by at most the body's intersection tolerance, so the blend that
    /// does not own it (`crate::trace`: the one the side edge does not lean toward) runs on past its vertex to reach it (the pin solves its ball on the section's
    /// plane on its supports continued).
    Behind,
}

/// How the two blends of `blended` (each with its ask), running on into each other at `v`
/// with the one sharp side edge `side` between their other faces, share one section there
/// (a Join), or `None` where they turn (module docs; the pin's `side_edges_tangent` with
/// `join_tolerance_deg`): `side`'s faces are tangent along it within the tangency tolerance at
/// the pin's five samples, and at `v` within the join angle, the tangency tolerance where the
/// over-side model holds ([`Across::Over`]), else #16627's first-order bound
/// ([`Across::Behind`]).
///
/// # Errors
///
/// The readings' [`TraceError`] causes (a spent budget, a stop, an edge that does not read).
pub(crate) fn joins_across(
    body: &Brep,
    v: VertexId,
    blended: [(EdgeId, &BlendAsk); 2],
    side: EdgeId,
    spans: &mut Spans<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Across>, TraceError> {
    if planar_walls(body, side)? {
        // two planar walls meet on a straight side edge: the planar mitre exists, and the
        // exact turn is the more concretely correct result (12-07 ruling, option (c)); the
        // Join applies only where the walls rule it out (a curved wall, a window rim)
        return Ok(None);
    }
    let (_, [lo, hi]) = curve_of(body, side)?;
    if body
        .edge(side)
        .is_some_and(|e| e.start().id() == e.end().id())
    {
        // a closed side edge: the pin reads no vertex angle there; scx's links skip it
        return Ok(None);
    }
    for s in SAMPLES {
        let r = read(body, side, lo + s * (hi - lo), budget, stop)?;
        if !tangent_within(&r, TANGENCY_TOL) {
            return Ok(None);
        }
    }
    let (t, _, _) = end_at(body, side, v)?;
    let at_v = read(body, side, t, budget, stop)?;
    if !tangent_within(&at_v, TANGENCY_TOL) {
        return Ok(None);
    }
    let size = blended
        .iter()
        .map(|(_, a)| a.size.scale().mm())
        .fold(0.0_f64, f64::max);
    // chamfers in closed form meet in an exact curve (row `PF12270`): they are parted past the angle
    // at which one's section stands off the other's by the approximation tolerance
    let own = behind(size, body.resolution().approx().mm(), TANGENCY_TOL);
    let parted = if tangent_within(&at_v, own) {
        None
    } else {
        exact_pair(body, blended, side)
    };
    if parted == Some(ExactPair::PlaneAndCone) {
        return Ok(None);
    }
    let xsect_tol = 2.0 * body.resolution().zone().mm();
    // the join angle: the tangency tolerance where the over-side model proves the gap, else
    // #16627's first-order bound (the pin's `join_tolerance_deg`, the model tried first)
    if over_side(body, v, blended, side, xsect_tol, spans, budget, stop)? {
        return Ok(Some(Across::Over));
    }
    // two cones' common conic lies past both rails' ends there: a turn runs them on to it
    if parted.is_some() {
        return Ok(None);
    }
    let angle = behind(size, xsect_tol, TANGENCY_TOL);
    if !tangent_within(&at_v, angle) {
        return Ok(None);
    }
    if opens_past(body, &at_v, (v, blended), side, [lo, hi], budget, stop)? {
        return Ok(None);
    }
    // the gap is made where the section's feet are, not at `v` (row PF3165): the side
    // faces' angle there bounds it as the angle at `v` does under the walls' model
    Ok(
        feet_within(body, v, blended, side, [lo, hi], angle, budget, stop)?
            .then_some(Across::Behind),
    )
}

/// Whether `side` opens up from `v` under a round of `blended` so that it can end neither on one
/// section with the other there nor roll over `side` (row `PF12088`, the crease of a tapered
/// block's chamfer):
///
/// - at `v` its ball swings over `side` within the body's zone, and where its section at `v` meets
///   `side` by more, past which no joint's rail crosses a crease ([`crate::trace`], row `PF7802`).
///   Walls that keep their angle along `side`, however it leans to the section (row `PF4403`),
///   share the section [`feet_within`] bounds;
/// - its foot on its wall stands off `side` by more than the body's intersection tolerance, so that
///   the shared section ends beside the edge the other round's rail ends on.
///
/// The joint turns. Radii alone: another size states no ball. A foot that cannot be placed says
/// nothing, as in [`feet_within`].
///
/// # Errors
///
/// As [`feet_within`].
fn opens_past(
    body: &Brep,
    at_v: &Reading,
    (v, blended): (VertexId, [(EdgeId, &BlendAsk); 2]),
    side: EdgeId,
    over: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (curve, _) = curve_of(body, side)?;
    let res = body.resolution();
    let swings = |r: &Reading, radius: f64| {
        let [m, n] = r.n;
        radius * fmath::atan2(m.cross(n).length(), m.dot(n)) > res.zone().mm()
    };
    // both sizes before either foot: the answer is the same with the two in the other order
    let mut radii = [0.0; 2];
    for (radius, (_, ask)) in radii.iter_mut().zip(blended) {
        let (Size::Radius(r), Section::Circle) = (&ask.size, ask.section) else {
            return Ok(false);
        };
        *radius = r.mm();
    }
    for ((e, ask), radius) in blended.into_iter().zip(radii) {
        if swings(at_v, radius) {
            continue;
        }
        let Some((foot, t)) = foot_on_side(body, v, (e, ask), side, over, budget, stop)? else {
            continue;
        };
        if (curve.point(t) - foot).length() <= res.xsect().mm() {
            continue;
        }
        if swings(&read(body, side, t, budget, stop)?, radius) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `side`'s two faces are tangent within `angle` (radians) where each blend of
/// `blended`'s section at `v` meets `side` (row `PF3165`): at the point of `side`, over its
/// interval `over`, nearest the blend's foot on its wall, `v` stepped by the blend's setback
/// on that wall along the edge's binormal into it ([`Size::at_wedge`] at the edge's wedge at
/// `v`). #16627's first-order gap, `2 size tan(a / 2)`, is made between the two blends'
/// feet, so `a` is the side faces' angle there. Under the walls' model (each wall ruled
/// along the shared face's normal) that angle is the one at `v`; a side edge whose faces run
/// tangent at `v` and open along it (hell.sc F21's rib V89, 6.6e-8 rad at `v`, 6.2e-3 rad
/// at the feet 2.4 mm along it) is not within the bound, and the joint turns. A foot that
/// cannot be placed (no wall of the blend on `side`, a size that gives no setback at the
/// edge, a side edge that does not invert) is read at `v` alone, as before this row. That is
/// decided once, from the geometry, before any trace; not a retry.
///
/// # Errors
///
/// The readings' [`TraceError`] causes; a spent budget or a stop in the side edge's
/// inversion.
#[allow(clippy::too_many_arguments)]
fn feet_within(
    body: &Brep,
    v: VertexId,
    blended: [(EdgeId, &BlendAsk); 2],
    side: EdgeId,
    over: [f64; 2],
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    for blend in blended {
        let Some((_, t)) = foot_on_side(body, v, blend, side, over, budget, stop)? else {
            continue;
        };
        if !tangent_within(&read(body, side, t, budget, stop)?, angle) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The foot of the blend `(e, ask)`'s section at `v` on its wall beside `side`, and the parameter of
/// the point of `side` nearest it over the interval `over`; `None` where it cannot be placed
/// ([`feet_within`]).
///
/// # Errors
///
/// As [`feet_within`].
fn foot_on_side(
    body: &Brep,
    v: VertexId,
    (e, ask): (EdgeId, &BlendAsk),
    side: EdgeId,
    over: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, f64)>, TraceError> {
    let Some(domain) = scx_num::extent1d::Extent1d::new(over[0], over[1]) else {
        // no interval to invert over: the reading at `v` stands
        return Ok(None);
    };
    let edge = body.edge(side).ok_or(TraceError::NoEdge { edge: side })?;
    let r = read(body, e, end_at(body, e, v)?.0, budget, stop)?;
    let on_side = |f: &FaceId| edge.fins().any(|x| x.face == *f);
    let Some(k) = r.faces.iter().position(on_side) else {
        return Ok(None);
    };
    let wedge = fmath::acos(r.into[0].dot(r.into[1]).clamp(-1.0, 1.0));
    let Ok(at) = ask.size.at_wedge(e, r.faces, wedge, ask.section) else {
        return Ok(None);
    };
    let (Some(&back), Some(&into)) = (at.setbacks.get(k), r.into.get(k)) else {
        return Ok(None);
    };
    let foot = r.p + into * back;
    let (curve, _) = curve_of(body, side)?;
    match curve.invert_within(foot, Some(&domain), budget, stop) {
        Ok(x) => Ok(Some((foot, x.foot().at))),
        Err(scx_curve::CurveError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => Err(TraceError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Two chamfers whose faces are exact, and meet in a conic exact on both ([`exact_pair`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ExactPair {
    /// One's section is no curve of the other's face: a ruling of the cone is no line of the plane,
    /// nor the other way round. They never share it.
    PlaneAndCone,
    /// They join on their common conic ([`crate::cone_join`], row `PF1982`) where it lies over both.
    TwoCones,
}

/// Which exact chamfers the blends of `blended` make, by their supports (row `PF12270`): the face
/// they share a plane, and the walls either side of `side` planes or cylinders square to it. `None`
/// for any others. Decided up front from the faces' surfaces, as [`planar_walls`]. It chooses the
/// route, and certifies nothing: the walls are square within [`MAX_TILT`], and the turn's curve is
/// held to both faces where it is made.
fn exact_pair(body: &Brep, blended: [(EdgeId, &BlendAsk); 2], side: EdgeId) -> Option<ExactPair> {
    let chamfers = blended
        .iter()
        .all(|(_, a)| matches!(a.size, Size::Chamfer(_)));
    let faces = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect())
    };
    let [(a, _), (b, _)] = blended;
    let (walls, on_a, on_b) = (faces(side), faces(a), faces(b));
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let shared = on_a
        .iter()
        .find(|f| on_b.contains(f) && !walls.contains(f))?;
    let Surface::Plane(top) = surface(*shared)? else {
        return None;
    };
    let &[a, b] = walls.as_slice() else {
        return None;
    };
    if !chamfers {
        return None;
    }
    let up = top.frame().z().as_vec();
    pair_of([surface(a)?, surface(b)?], |wall| {
        ruling_tilt(wall, up).is_some()
    })
}

/// Which exact chamfers stand off a shared plane on `walls`, each `square` to it: by the walls' kinds
/// first, so that a net is told from them without its rungs being read.
fn pair_of(walls: [&Surface; 2], square: impl Fn(&Surface) -> bool) -> Option<ExactPair> {
    let pair = match walls {
        [Surface::Plane(_), Surface::Cylinder(_)] | [Surface::Cylinder(_), Surface::Plane(_)] => {
            ExactPair::PlaneAndCone
        }
        [Surface::Cylinder(_), Surface::Cylinder(_)] => ExactPair::TwoCones,
        _ => return None,
    };
    walls.into_iter().all(square).then_some(pair)
}

/// Whether the two faces of `side` are both planes, so the blends turn on their exact planar
/// mitre and never Join across it (12-07 `PF1613` ruling, option (c)). Decided up front from
/// the faces' surfaces, before any reading: never a fallback after a failed turn.
///
/// # Errors
///
/// [`TraceError::NoEdge`] or [`TraceError::NotTwoFaces`] where `side` does not have two
/// faces.
fn planar_walls(body: &Brep, side: EdgeId) -> Result<bool, TraceError> {
    let edge = body.edge(side).ok_or(TraceError::NoEdge { edge: side })?;
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = match fins.as_slice() {
        [a, b] if a.face != b.face => [*a, *b],
        _ => return Err(TraceError::NotTwoFaces { edge: side }),
    };
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    Ok(plane(f0.face) && plane(f1.face))
}

/// Whether the two faces of `side` are both flat: planes, or NURBS surfaces proved within
/// the approximation tolerance of a plane over the face ([`crate::flat::proved_plane`], the
/// pin's `is_planar`; the certificate's bound holds its own rounding), so an exact plane
/// stored as a net is one. Decided from the surfaces, not their kind, for
/// [`crate::chain::unseen_at`]: its rounds keep their exact planar mitre (12-07 `PF1613`
/// ruling, option (c)) where the walls are flat however they are stored.
///
/// # Errors
///
/// [`TraceError::NoEdge`] or [`TraceError::NotTwoFaces`] where `side` does not have two
/// faces; a spent budget or a stop.
pub(crate) fn flat_walls(
    body: &Brep,
    side: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let edge = body.edge(side).ok_or(TraceError::NoEdge { edge: side })?;
    let fins: Vec<_> = edge.fins().collect();
    let faces = match fins.as_slice() {
        [a, b] if a.face != b.face => [a.face, b.face],
        _ => return Err(TraceError::NotTwoFaces { edge: side }),
    };
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(false);
    };
    for f in faces {
        match crate::flat::proved_plane(body, f, acc, budget, stop) {
            Ok(Some(_)) => {}
            Ok(None) => return Ok(false),
            Err(Halt::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(Halt::Stopped) => return Err(TraceError::Stopped),
        }
    }
    Ok(true)
}

/// How far the sections of the blends of `blended` at `v` reach from it, for
/// [`crate::chain::unseen_at`]: for each blended edge, read at its end `v` at the wedge there,
/// `hypot(setback, offset) + offset` with the largest setback and offset, the first the most
/// distance from `v` of the ball's centre and of every section point (the arc or chord lies
/// within its feet's setbacks), the second for the contact moving with the turned normal.
/// The offsets are the real ones ([`offsets`]: a radius's and a chamfer held as offsets' at
/// the wedge, an equal chamfer's within its chain's wedge span), never the size's scale alone:
/// an acute wedge's round reaches `r cot(a / 2)`. `None` where a size gives none (a law, a
/// chord width, a chamfer by distances or by an angle, whose setbacks move with the chain's
/// measured wedge), or an equal chamfer's span is not bounded.
///
/// # Errors
///
/// The readings' [`TraceError`] causes (a spent budget, a stop, an edge that does not read).
pub(crate) fn reach_at(
    body: &Brep,
    v: VertexId,
    blended: &[(EdgeId, &BlendAsk)],
    spans: &mut Spans<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let mut most = 0.0_f64;
    for &(e, ask) in blended {
        let (t, _, _) = end_at(body, e, v)?;
        let r = read(body, e, t, budget, stop)?;
        let wedge = fmath::acos(r.into[0].dot(r.into[1]).clamp(-1.0, 1.0));
        let span = spans.of(body, ask, budget)?;
        let Some((offs, spread)) = offsets(ask, e, r.faces, wedge, span) else {
            return Ok(None);
        };
        let setback = match ask.size {
            // an equal chamfer's feet stand its distance back whatever the wedge
            Size::Chamfer(crate::size::Chamfer::Equal(d)) => d.mm(),
            _ => match ask.size.at_wedge(e, r.faces, wedge, ask.section) {
                Ok(w) => w.setbacks[0].abs().max(w.setbacks[1].abs()),
                Err(_) => return Ok(None),
            },
        };
        let offset = up(offs[0].abs().max(offs[1].abs()) + spread, 1);
        let reach = up(fmath::hypot(setback, offset) + offset, 3);
        if !reach.is_finite() {
            return Ok(None);
        }
        most = most.max(reach);
    }
    Ok((most > 0.0).then_some(most))
}

/// The asks of the two blended edges, where both have one.
pub(crate) fn asked<'a>(
    pair: [EdgeId; 2],
    asks: &'a [BlendAsk],
    ask_of: &BTreeMap<EdgeId, usize>,
) -> Option<[(EdgeId, &'a BlendAsk); 2]> {
    let get = |e: EdgeId| ask_of.get(&e).and_then(|&i| asks.get(i)).map(|a| (e, a));
    Some([get(pair[0])?, get(pair[1])?])
}

#[cfg(test)]
mod tests;
