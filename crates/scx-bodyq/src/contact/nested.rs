// Written for solidcorex. Apache-2.0.
//! Which faces of a pin and of the plate round its bore come nearest at an edge alone (issue 521).
//!
//! A pin that leans a little in its bore keeps nearly one distance all along the walls and all round both rims, so
//! cells of the walls, and of the wall and the plate's faces beside the rims, part only once they are smaller than the
//! gap: tens of thousands of pairs. The nearest points are on a rim, and what is proved here leaves such faces to
//! their edges.
//!
//! Let `p` inside a face `F` and `q` inside a face `G` (or on a seam, over which a point moves as freely) be nearest
//! to each other. Either they are apart, and the line through them is square to both faces, or they are one point
//! common to both.
//!
//! **A cylinder face in another.** `F` and `G` lie on cylinders about the axes `A` and `B` with radii `R > r`; `h` is
//! the distance between the two lines, and `rho(p)` that of a point `p` from `B`.
//!
//! 1. Where `p` and `q` are apart, the line through them meets both axes at a right angle. The feet on the axes are
//!    `h` apart along it, and `|p - q|` is the difference of `+-R` and `h +- r`: at least `R - r - h` where that is
//!    above 0.
//! 2. Let `R - r - h > 0`, and `d(a, B) < R cos(A, B)` for every point `a` of `A` beside `F`. Then where `F` meets
//!    `G`, an edge of one of them meets the other. Say none does. A point common to both is no tangency, whose normal
//!    would meet both axes as in 1, so the common points form a closed curve `C` inside both faces. Let `n` be the unit
//!    square to both axes from `A` toward `B`. On the ruling of `A`'s cylinder at `-n`, `rho >= R + h > r`, so `C` does
//!    not cross it and bounds a disc on that cylinder. `rho` is `r` round the disc, so somewhere in it `rho` has a
//!    least or a greatest that is not `r`: its normal there meets `B` at a right angle, which is at `+n` over the
//!    nearest points of the axes, or `rho` is 0 there. The first has `rho = R - h > r`, and `rho` only grows along its
//!    ruling, which `C` then never crosses, so it is not in the disc. So `B` pierces `A`'s cylinder in the disc, at a
//!    height that `C`, and so `F`, reaches on both sides. The foot `a` of that point on `A` is beside `F`, and its
//!    distance from `B` is at least `R cos(A, B)`, against the condition.
//!
//! So such faces come nearer than `R - r - h` only at an edge of one of them. Parallel axes are no other case: 1 holds
//! with `h` their distance, and the cylinders do not meet.
//!
//! **A plane face round a cylinder.** `F` lies on a plane and `G` on a cylinder whose axis does not lie along it. No
//! line is square to both, so `p` and `q` are not apart. The plane cuts the whole cylinder in one ellipse, so where `F`
//! meets `G` and no edge of either meets the other, both hold all of it. One point of the ellipse outside one of the
//! faces shows that they do not: so the two come nearest at an edge, whatever the distance.
//!
//! With both faces' edges in the search, what is proved bounds any two of their cells.

use std::collections::BTreeMap;

use scx_brep::{Face, FaceId, UvSide};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use super::{ROUND, exact, heights, radii, scale};

/// The answers of [`inner_gap`], one for each two faces a search meets, the first body's face first.
#[derive(Default)]
pub(super) struct Nested(BTreeMap<(FaceId, FaceId), f64>);

impl Nested {
    /// [`inner_gap`] of `f` and `g`, worked out once; 0 where nothing is proved.
    pub(super) fn inner_gap(&mut self, f: Face<'_>, g: Face<'_>) -> f64 {
        *self
            .0
            .entry((f.id(), g.id()))
            .or_insert_with(|| inner_gap(f, g).unwrap_or(0.0))
    }
}

/// A line: a point on it and its unit direction.
#[derive(Clone, Copy)]
struct Axis {
    o: Point3,
    d: Vec3,
}

impl Axis {
    /// How far the point of this line at height `t` lies from the line `b`, enclosed.
    fn off(self, t: f64, b: Self) -> Ivl {
        let w = exact(self.o.to_vec()) - exact(b.o.to_vec()) + exact(self.d) * Ivl::from(t);
        // the axes are unit to a few ulps
        w.cross(exact(b.d)).norm() * radii(1.0)
    }

    /// The height on this line nearest the line `b`, held to `over`: its middle for parallel lines. Any height will do
    /// for a bound, so it is not enclosed.
    fn nearest(self, b: Self, over: Ivl) -> f64 {
        let m = self.d.cross(b.d);
        let t = (b.o - self.o).cross(b.d).dot(m) / m.dot(m);
        if t.is_finite() {
            t.clamp(over.lo, over.hi)
        } else {
            over.mid()
        }
    }
}

/// A proved lower bound on the distance between a point inside `f` and one inside `g` that are nearest to each other,
/// infinite where there are none (module docs). `None` where nothing is proved.
fn inner_gap(f: Face<'_>, g: Face<'_>) -> Option<f64> {
    match (f.surface(), g.surface()) {
        (Surface::Cylinder(s), Surface::Cylinder(t)) => {
            if s.radius() >= t.radius() {
                in_bore((f, s), t)
            } else {
                in_bore((g, t), s)
            }
        }
        (Surface::Plane(s), Surface::Cylinder(t)) => round_wall((f, s), (g, t)),
        (Surface::Cylinder(s), Surface::Plane(t)) => round_wall((g, t), (f, s)),
        _ => None,
    }
}

/// The axis of `c`.
fn axis(c: &Cylinder) -> Axis {
    Axis {
        o: c.frame().origin(),
        d: c.frame().z().as_vec(),
    }
}

/// [`inner_gap`] of the face `f` on the cylinder `s` and a face on the cylinder `t`, no wider.
fn in_bore((f, s): (Face<'_>, &Cylinder), t: &Cylinder) -> Option<f64> {
    let (a, b) = (axis(s), axis(t));
    let (wide, thin) = (s.radius().mm(), t.radius().mm());
    let bx = f.bounding_box()?;
    let beside = heights(&bx, a.o, a.d);
    if !beside.is_finite() {
        return None;
    }
    // the distance from a line is convex along another, so greatest at an end
    let most = a.off(beside.lo, b).hi.max(a.off(beside.hi, b).hi);
    let cos = exact(a.d).dot(exact(b.d)).mig() * (1.0 - ROUND);
    if most.is_nan() || most >= radii(wide).lo * cos * (1.0 - ROUND) {
        return None;
    }
    // no point of the one line is nearer the other than the lines are
    let h = a.off(a.nearest(b, beside), b).hi;
    let gap = (radii(wide) - radii(thin) - Ivl::from(h)).lo;
    let round = ROUND * (scale(&bx) + a.o.to_vec().max_dimension() + wide);
    let gap = gap * (1.0 - ROUND) - round;
    (gap > 0.0).then_some(gap)
}

/// [`inner_gap`] of the face `f` on the plane `s` and the face `g` on the cylinder `t`: infinite where a point of the
/// ellipse the plane cuts from the cylinder is proved outside one of them.
fn round_wall((f, s): (Face<'_>, &Plane), (g, t): (Face<'_>, &Cylinder)) -> Option<f64> {
    let (at, b) = (s.frame(), axis(t));
    let n = at.z().as_vec();
    let lean = n.dot(b.d);
    // (an axis along the plane to rounding cuts it nowhere, or in lines)
    if lean.abs() <= ROUND.sqrt() {
        return None;
    }
    let r = t.radius().mm();
    let wall = g.bounding_box()?;
    let (x, y) = (t.frame().x().as_vec(), t.frame().y().as_vec());
    [x, y, -x, -y].into_iter().find_map(|u| {
        let foot = b.o + u * r;
        let along = (at.origin() - foot).dot(n) / lean;
        let p = foot + b.d * along;
        // how far `p` may lie from the ellipse: its height is rounded, and leans over
        let size = b.o.to_vec().max_dimension() + at.origin().to_vec().max_dimension() + r;
        let pad = ROUND * (size + along.abs()) / (lean * lean);
        let d = p - at.origin();
        let (u, v) = (d.dot(at.x().as_vec()), d.dot(at.y().as_vec()));
        let over = Extent2d::from_bounds(u - pad, v - pad, u + pad, v + pad)?;
        let out = !wall.contains_point(p, pad) || f.side_of_cell(over) == Some(UvSide::Outside);
        out.then_some(f64::INFINITY)
    })
}
