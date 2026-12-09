// Written for solidcorex. Apache-2.0.
//! A shell's sign from a certified extreme point (SD13; ruled 12-09, "SD13 next" (1)).
//!
//! A closed curved sheet (a whole NURBS torus splitting a box) leaves [`super::supported`]
//! no planar face and [`super::by_component`] a mirrored pair, so its sign was measured, the
//! certified volume enclosure costing about nine tenths of the split. Here it is read off one
//! point instead, where one is certified:
//!
//! - **The point.** A control point `P*` of a NURBS face `F` that the surface passes through:
//!   at a knot of multiplicity exactly the degree strictly inside the domain, both ways, only
//!   that point's basis function is 1 there, so `S(u*, v*) = P*` exactly.
//! - **Extreme along an axis `n`.** With positive weights the surface lies in the convex hull
//!   of its Euclidean control points `P_i = H_i / w_i` (`H_i` the homogeneous points), so in
//!   `n . x <= U` for `U` the largest of their interval levels' upper ends. `P*`'s level is at
//!   least its interval's lower end `L`; the rule asks `U - L <= slack` (the body's resolution
//!   across, as [`super::supported`] grants a plane: a net's points level in exact arithmetic
//!   are apart by the rounding of their weights). Every other face of the shell must reach no
//!   higher than `L - slack`: a NURBS face by its control points, another by its box. So the
//!   shell lies in `n . x <= U`, within the resolution of `P*`'s level, and only `F` comes near.
//! - **Its normal.** At a knot of multiplicity `p` the partial along a direction, from either
//!   side, is a positive multiple of the difference to the neighbouring control point of that
//!   row or column (`S_u(u*+) = p w_+ / (dU w*) (P_+ - P*)`, and `(P* - P_-)` from below), so
//!   each of the four pieces meeting at `P*` has its normal `S_u x S_v` along `n` with the sign
//!   of `s_u s_v ((P_su - P*) x (P_sv - P*)) . n` for the sides `s_u, s_v`. Each is decided
//!   exactly; all four must agree and none be zero (no fold, no pole there).
//! - **The sign.** `(u*, v*)` must lie inside `F`'s region (away from its boundary), so near
//!   `P*` the shell is `F` alone. The ray from `P*` along `n` then leaves the shell at once and
//!   never meets it again: the side of `F` it leaves by, the side the normal points to when its
//!   sign along `n` is positive, faces the unbounded part of the shell's complement (the ray's
//!   first `U - L`, within the resolution of `P*`, is read as `P*` itself). A shell
//!   on `F`'s back (its region behind the natural normal) then encloses its region, positive;
//!   on the front, negative. This is the rule [`super::supported`] applies to a supporting
//!   plane, with a point of tangency for the plane.
//!
//! Nothing is sampled: the levels are enclosures and the normals' signs exact, so the rule
//! only turns an undecided shell into a decided one, and the volume enclosure stays the
//! fallback wherever no axis gives such a point (a face whose extremes all lie on its seams
//! or edges, a maximum attained only by control points not passed through, a neighbouring
//! face as high).

use std::cmp::Ordering;

use scx_brep::{Brep, Face, FaceSide, ShellId, UvSide};
use scx_mass::Sign;
use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::defect;
use crate::error::BooleanError;

/// The sign of `shell` read off a certified extreme point of one of its NURBS faces along an
/// axis (see the module doc); `None` where no axis gives one. One unit of `budget` per control
/// point read, per face and axis.
pub(crate) fn extreme(
    body: &Brep,
    shell: ShellId,
    budget: &mut Budget,
) -> Result<Option<Sign>, BooleanError> {
    let sh = body.shell(shell).ok_or_else(defect)?;
    // Each face with its weight in the shell: +1 used from its back, -1 from its front, 0 both.
    let mut faces: Vec<(Face<'_>, i32)> = Vec::new();
    for (f, side) in sh.faces() {
        let w = match side {
            FaceSide::Back => 1,
            FaceSide::Front => -1,
        };
        match faces.iter_mut().find(|(g, _)| g.id() == f.id()) {
            Some((_, v)) => *v += w,
            None => faces.push((f, w)),
        }
    }
    let slack = body.resolution().xsect().mm();
    for axis in 0..3 {
        for up in [true, false] {
            let n = Dir { axis, up };
            for (k, &(f, w)) in faces.iter().enumerate() {
                if w == 0 {
                    continue;
                }
                let Surface::Nurbs(net) = f.surface() else {
                    continue;
                };
                let Some(top) = Net::of(net, f) else { continue };
                budget.charge(top.len() as u64)?;
                let Some((star, normal)) = top.extreme(n, f, slack) else {
                    continue;
                };
                // Every other face lies more than `slack` below the point.
                let level = top.level(n, star).lo - slack;
                let mut below = true;
                for (j, &(g, _)) in faces.iter().enumerate() {
                    if j == k {
                        continue;
                    }
                    let reach = match g.surface() {
                        Surface::Nurbs(m) => {
                            Net::of(m, g).map(|other| (other.len(), other.reach(n)))
                        }
                        _ => None,
                    };
                    below = match reach {
                        Some((len, r)) => {
                            budget.charge(len as u64)?;
                            r < level
                        }
                        None => g.bounding_box().is_some_and(|b| n.box_reach(b) < level),
                    };
                    if !below {
                        break;
                    }
                }
                if !below {
                    continue;
                }
                // The normal leaves the shell's half-space where `normal` is positive: the
                // region behind it is bounded there.
                let bounded = (w > 0) == (normal > 0);
                return Ok(Some(if bounded {
                    Sign::Positive
                } else {
                    Sign::Negative
                }));
            }
        }
    }
    Ok(None)
}

/// An axis direction: `+e_axis` or `-e_axis`.
#[derive(Clone, Copy, Debug)]
struct Dir {
    axis: usize,
    up: bool,
}

impl Dir {
    /// How far a box reaches along the direction.
    fn box_reach(self, b: scx_num::extent3d::Extent3d) -> f64 {
        let (lo, hi) = (b.min().to_vec().to_array(), b.max().to_vec().to_array());
        if self.up {
            hi.get(self.axis).copied().unwrap_or(f64::INFINITY)
        } else {
            lo.get(self.axis).map_or(f64::INFINITY, |&x| -x)
        }
    }

    /// The direction's sign, `1` or `-1`.
    const fn sign(self) -> i32 {
        if self.up { 1 } else { -1 }
    }
}

/// A NURBS face's control net read for the rule: homogeneous points and positive weights.
struct Net<'s> {
    surface: &'s NurbsSurface<3>,
    rows: usize,
    cols: usize,
}

impl<'s> Net<'s> {
    /// The net of `face`'s surface where its hull holds the face: every weight positive, and
    /// the face's uv box inside the knots' domain along each direction without a period (past
    /// it the end pieces run on, outside the hull). `None` otherwise.
    fn of(surface: &'s NurbsSurface<3>, face: Face<'_>) -> Option<Self> {
        if let Some(w) = surface.weights()
            && !w.points().iter().all(|&w| w > 0.0)
        {
            return None;
        }
        let uv = face.uv_box()?;
        let dom = surface.domain();
        for (axis, (have, want)) in [
            (ParamAxis::U, (dom.x_interval(), uv.x_interval())),
            (ParamAxis::V, (dom.y_interval(), uv.y_interval())),
        ] {
            if surface.period(axis).is_none()
                && !(want.min() >= have.min() && want.max() <= have.max())
            {
                return None;
            }
        }
        let p = surface.points();
        Some(Self {
            surface,
            rows: p.nrows(),
            cols: p.ncols(),
        })
    }

    const fn len(&self) -> usize {
        self.rows * self.cols
    }

    /// The homogeneous point `(H, w)` at `(i, j)`: the control point and 1 for a polynomial
    /// net.
    fn at(&self, i: usize, j: usize) -> Option<([f64; 3], f64)> {
        match (self.surface.weighted_points(), self.surface.weights()) {
            (Some(h), Some(w)) => Some((*h.get(i, j)?, *w.get(i, j)?)),
            _ => Some((*self.surface.points().get(i, j)?, 1.0)),
        }
    }

    /// `n . H` at `(i, j)`, exactly (a coordinate, signed).
    fn along(&self, n: Dir, i: usize, j: usize) -> Option<(f64, f64)> {
        let (h, w) = self.at(i, j)?;
        let x = *h.get(n.axis)?;
        Some((if n.up { x } else { -x }, w))
    }

    /// An interval holding `n . P` at `(i, j)`.
    fn level(&self, n: Dir, (i, j): (usize, usize)) -> Ivl {
        self.along(n, i, j)
            .map_or(Ivl::new(f64::INFINITY, f64::INFINITY), |(x, w)| {
                Ivl::from(x) / Ivl::from(w)
            })
    }

    /// How far the control points reach along `n`: the surface reaches no further.
    fn reach(&self, n: Dir) -> f64 {
        let mut hi = f64::NEG_INFINITY;
        for i in 0..self.rows {
            for j in 0..self.cols {
                hi = hi.max(self.level(n, (i, j)).hi);
            }
        }
        hi
    }

    /// A control point the surface passes through inside `face`'s region, with every control
    /// point reaching at most `slack` above it along `n`, and the sign (`1` or `-1`) of the
    /// normal along `n` there, where the four pieces' normals agree.
    fn extreme(&self, n: Dir, face: Face<'_>, slack: f64) -> Option<((usize, usize), i32)> {
        let top = self.reach(n);
        let us = passed(self.surface, ParamAxis::U);
        let vs = passed(self.surface, ParamAxis::V);
        for &(i, u) in &us {
            for &(j, v) in &vs {
                let star = (i, j);
                // A NaN level is no point: only a comparable one at the top passes.
                let lo = self.level(n, star).lo;
                if !matches!(
                    lo.partial_cmp(&(top - slack)),
                    Some(Ordering::Greater | Ordering::Equal)
                ) {
                    continue;
                }
                let Some(normal) = self.normal_sign(n, star) else {
                    continue;
                };
                if inside(face, self.surface, Point2::new(u, v)) {
                    return Some((star, normal));
                }
            }
        }
        None
    }

    /// The sign along `n` of the normal `S_u x S_v` of each of the four pieces meeting at the
    /// passed-through point `star`, where all four agree and none is zero.
    fn normal_sign(&self, n: Dir, (i, j): (usize, usize)) -> Option<i32> {
        let (hs, ws) = self.at(i, j)?;
        // `w* H_x - w_x H*`: a positive multiple (`w* w_x`) of `P_x - P*`, exactly.
        let toward = |a: usize, b: usize| -> Option<[Expansion; 3]> {
            let (h, w) = self.at(a, b)?;
            let c = |k: usize| -> Option<Expansion> {
                let (x, y) = (*h.get(k)?, *hs.get(k)?);
                Some(
                    Expansion::of(ws)
                        .mul(&Expansion::of(x))
                        .sub(&Expansion::of(w).mul(&Expansion::of(y))),
                )
            };
            Some([c(0)?, c(1)?, c(2)?])
        };
        let (k1, k2) = ((n.axis + 1) % 3, (n.axis + 2) % 3);
        let mut sign = None;
        for su in [1i32, -1] {
            for sv in [1i32, -1] {
                let a = toward(i.checked_add_signed(su as isize)?, j)?;
                let b = toward(i, j.checked_add_signed(sv as isize)?)?;
                // `(a x b)` along the axis: `a_k1 b_k2 - a_k2 b_k1`.
                let (a1, a2, b1, b2) = (a.get(k1)?, a.get(k2)?, b.get(k1)?, b.get(k2)?);
                let s = a1.mul(b2).sub(&a2.mul(b1)).sign() * su * sv * n.sign();
                if s == 0 || sign.is_some_and(|t| t != s) {
                    return None;
                }
                sign = Some(s);
            }
        }
        sign
    }
}

/// The control point indices along `axis` that the surface passes through, with their
/// parameter: a knot of multiplicity exactly the degree strictly inside the domain (the knots
/// `t[i + 1] = ... = t[i + p]` give point `i`).
fn passed(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<(usize, f64)> {
    let kv = s.knot_vector(axis);
    let (t, p) = (kv.knots(), kv.degree());
    let (lo, hi) = kv.ends();
    let mut out = Vec::new();
    if p == 0 {
        return out;
    }
    for i in 1..t.len().saturating_sub(p + 1) {
        let (Some(&before), Some(&first), Some(&last), Some(&after)) =
            (t.get(i), t.get(i + 1), t.get(i + p), t.get(i + p + 1))
        else {
            continue;
        };
        if first == last && before < first && last < after && lo < first && first < hi {
            out.push((i, first));
        }
    }
    out
}

/// Whether `uv` (moved by whole periods into the face's uv box where its surface has one) lies
/// inside `face`'s region, away from its boundary.
fn inside(face: Face<'_>, s: &NurbsSurface<3>, uv: Point2) -> bool {
    let Some(bx) = face.uv_box() else {
        return false;
    };
    let shift = |x: f64, axis: ParamAxis, lo: f64| match s.period(axis) {
        Some(t) if t > 0.0 => x + ((lo - x) / t).ceil() * t,
        _ => x,
    };
    let q = Point2::new(
        shift(uv.x, ParamAxis::U, bx.x_interval().min()),
        shift(uv.y, ParamAxis::V, bx.y_interval().min()),
    );
    face.contains_uv(q) == Some(UvSide::Inside)
}
