// Written for solidcorex. Apache-2.0.
//! PF7597: films on a cone or a torus.
//!
//! Proof. Let `S` be the surface the film is read on and `K` the lump left out, no higher than
//! `band` off it. From a point of `K` take the segment to the nearest point of `S`. It ends in `K`
//! on the shared region, or leaves `K` through a wall before. So the nearest points of all of `K`
//! lie on the shared region or are those of the walls' parts within the band. Where `S` bends by no
//! more than `k` either way and `x = band k < 1`, that step takes an area within the band to one at
//! most `(1 - x)^-2` times it, and the points over an area fill at most `(1 + x)^2` of it for
//! each unit of height ([`growth`]). Nothing is asked of where the nearest point is not one: those
//! points of `K` fill nothing. The points beside a cone's apex, where no `k` is, are counted whole.
//!
//! `S` is always the surface the shared region's area was read on.
//!
//! A wall's part within the band is found by cutting its uv box where the film can be ([`near`]).
//! A net has no surface past its trim, so what a net runs on by is not known: a film on `S` beside
//! one is bounded by all of `S` in the box.
//!
//! A net has no area here: what is read on one is an estimate ([`super`]).

use core::f64::consts::PI;

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::{clear, stretch};

/// How far from its axis a cone's bend is read, in bands (its inverse), and no tolerance: the bound holds for any under one.
const BENT: f64 = 1.0 / 64.0;

/// The cells a side of a uv box is first cut into, how often those near the film are cut again, and
/// how many are cut at most: bounds on the work, not tolerances.
const CELLS: usize = 8;
const ROUNDS: usize = 6;
const MOST: usize = 256;

/// The uv box of all of the surface `wall` that can lie in the box `all`; `None` for a net, which
/// has no surface past its trim.
fn all_of(wall: &Surface, all: &Extent3d) -> Option<Extent2d> {
    match wall {
        Surface::Plane(p) => {
            let (o, f) = (p.frame().origin(), p.frame());
            let slack = gamma(16) * (Vec3::new(o.x, o.y, o.z).length() + super::size_of(all));
            let [u, v] = [f.x(), f.y()].map(|x| all.span_along(o, x.as_vec()));
            Extent2d::from_bounds(u[0] - slack, v[0] - slack, u[1] + slack, v[1] + slack)
        }
        Surface::Cylinder(w) => {
            let [lo, hi] = stretch(w.frame(), all);
            Extent2d::from_bounds(0.0, lo, 2.0 * PI * w.radius().mm() * (1.0 + gamma(4)), hi)
        }
        Surface::Cone(w) => {
            let [lo, hi] = stretch(w.frame(), all);
            Extent2d::from_bounds(0.0, lo, 1.0, hi)
        }
        Surface::Torus(_) | Surface::Sphere(_) => Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0),
        _ => None,
    }
}

/// An upper bound on the area of what of all of the surface `wall`, whatever its trim, lies in the
/// box `all` and within `band` of `on`; `None` where none is known.
///
/// perf: up to [`ROUNDS`] times `4 MOST` boxes of the wall and a distance of each, and a normal box
/// for each cell left.
pub(super) fn near(on: &Surface, wall: &Surface, all: &Extent3d, band: f64) -> Option<f64> {
    // Whether a cell can hold any of it: `None` where it has no box.
    let kept = |uv: Extent2d| {
        let x = wall.box_over(uv)?;
        // The film is in `all`, grown by the band it was grown by already.
        Some(!clear(on, &x, band) && !x.are_disjoint(all, 2.0 * band))
    };
    let cut_near = |uv: Extent2d, n: usize, out: &mut Vec<Extent2d>| {
        for cell in cut(uv, n) {
            let cell = cell?;
            if kept(cell)? {
                out.push(cell);
            }
        }
        Some(())
    };
    let mut cells = Vec::new();
    cut_near(all_of(wall, all)?, CELLS, &mut cells)?;
    for _ in 0..ROUNDS {
        if cells.len() > MOST {
            break;
        }
        let mut finer = Vec::with_capacity(4 * cells.len());
        for &uv in &cells {
            cut_near(uv, 2, &mut finer)?;
        }
        cells = finer;
    }
    let sum = cells
        .iter()
        .map(|&uv| crate::removed::area_over(wall, uv))
        .sum::<f64>();
    Some(sum * (1.0 + gamma(cells.len() + 2)))
}

/// The most either principal curvature of `on` over `uv` can be times `band`, and the volume of
/// what no such number bounds (module docs): what is within `band` of a cone's apex and its side
/// near it. `None` for a net.
fn bends(on: &Surface, band: f64) -> Option<(f64, f64)> {
    let (bend, whole) = match on {
        Surface::Plane(_) => (0.0, 0.0),
        Surface::Cylinder(c) => (1.0 / c.radius().mm(), 0.0),
        Surface::Sphere(s) => (1.0 / s.radius().mm(), 0.0),
        Surface::Cone(c) => {
            // A cone bends by its half-angle's cosine over the distance from its axis. Its side out
            // to `r`, the most that grows by, and the ball about its apex.
            let (sin, _) = scx_num::fmath::sin_cos(c.half_angle());
            let r = band / BENT;
            let side = PI * r * (r + 2.0 * band) / sin.abs();
            (
                BENT / band,
                2.0 * band * side + 4.0 * PI * band * band * band,
            )
        }
        Surface::Torus(t) => {
            let (major, minor) = (t.major().mm(), t.minor().mm());
            (1.0 / minor.min(major - minor), 0.0)
        }
        _ => return None,
    };
    let x = bend * band * (1.0 + gamma(8));
    x.is_finite().then_some((x, whole * (1.0 + gamma(16))))
}

/// The most a lump within `band` of `on`, no net, fills for each unit of the area it lies over,
/// whichever of its two sides that is read on, and of height; and the volume of what no such number
/// bounds (module docs). `None` where `on` bends too much for the band.
pub(super) fn growth(on: &Surface, band: f64) -> Option<(f64, f64)> {
    let (x, whole) = bends(on, band)?;
    let one = (1.0 + x) / (1.0 - x);
    (x < 1.0).then(|| (one * one * (1.0 + gamma(8)), whole))
}

/// `uv` cut into `n` by `n` cells that share their computed sides.
pub(super) fn cut(uv: Extent2d, n: usize) -> impl Iterator<Item = Option<Extent2d>> {
    #[expect(clippy::cast_precision_loss, reason = "a small count")]
    let at = move |lo: f64, hi: f64, i: usize| {
        if i == n {
            hi
        } else {
            lo + (hi - lo) * (i as f64) / (n as f64)
        }
    };
    let (lo, hi) = (uv.min(), uv.max());
    (0..n * n).map(move |k| {
        let (i, j) = (k / n, k % n);
        Extent2d::from_corners(
            Point2::new(at(lo.x, hi.x, i), at(lo.y, hi.y, j)),
            Point2::new(at(lo.x, hi.x, i + 1), at(lo.y, hi.y, j + 1)),
        )
    })
}

#[cfg(test)]
mod tests;
