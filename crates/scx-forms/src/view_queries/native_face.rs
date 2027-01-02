// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/eval/forms_view_queries/native_face.rs`
// and its `prepare`, `trim`, `enclosure` and `screen` modules (pin ba1011fe0d, #26471), which
// have no upstream.
// Changes: the pin's outward `Interval` is `scx_num::interval::Ivl` with its one-ulp
// operations (the same widening; a product with an exact 1 is not widened); its `&mut usize`
// work is a `Budget`, charged the pin's amounts; its string errors are `FormsError::Invalid`
// with the pin's words; homogeneous points are `[f64; 4]`; the surface is a [`NativeSurface`]
// (a plane's raw affine chart or a NURBS net), not the pin's `SurfaceEval`; the exact sign of
// a difference of products is `scx_num::expansion::Expansion`'s.
//! Exact region proofs on a retained native face: the face's surface as rational Bézier
//! tiles with outward coefficient enclosures, its trims restricted to their edge intervals
//! as rational Bézier pieces in uv, and the connectors that close a trim loop at a shared
//! vertex, each with the band of uv and world space its vertex tolerance leaves uncertain.
//!
//! [`FaceBuilder`] prepares the face (from a body: `scx_bodyq::native_face::prepare`);
//! [`PreparedFace::takes`] decides a box or lasso selection and
//! [`PreparedFace::group_has_visible`] whether a visible material point lies inside one, over
//! the screen predicates of [`Region`] and [`RegionBoundary`].

mod bernstein;
mod enclosure;
mod prepare;
mod screen;
mod trim;
mod visibility;

#[cfg(test)]
mod tests;

use scx_num::budget::Budget;
use scx_num::interval::Ivl;

use crate::curves::charge;
use crate::error::{FormsError, Result, invalid};

pub use prepare::{FaceBuilder, NativeSurface, TensorNet};
pub use screen::{
    Region, RegionBoundary, contains, project_hull, segment_touches_box, visibility_outside,
};
pub use trim::{TrimEndpoint, TrimPiece, restrict_trim};

/// The most coefficients of a surface, trim or extraction (the pin's `MAX_CONTROLS`).
pub const MAX_CONTROLS: usize = 16_384;
/// The highest degree of a surface or trim (the pin's `MAX_DEGREE`).
pub const MAX_DEGREE: usize = 32;
/// The most halvings of a join's connector proof (the pin's `MAX_DEPTH`).
pub const MAX_DEPTH: usize = 28;

const OP: &str = "view_queries::native_face";

/// An outward enclosure of a homogeneous point `[w x, w y, w z, w]`.
pub type Control = [Ivl; 4];

/// A nominal homogeneous point `[w x, w y, w z, w]`.
pub type Homogeneous = [f64; 4];

fn bad(why: &'static str) -> FormsError {
    invalid(OP, why)
}

fn spend(budget: &mut Budget, work: usize) -> Result<()> {
    charge(budget, work)
}

/// `f` applied to the matching entries of `a` and `b`.
fn zip<A: Copy, B: Copy, C: Copy + Default, const N: usize>(
    a: [A; N],
    b: [B; N],
    f: impl Fn(A, B) -> C,
) -> [C; N] {
    let mut out = [C::default(); N];
    for ((o, x), y) in out.iter_mut().zip(a).zip(b) {
        *o = f(x, y);
    }
    out
}

/// Interval helpers with the pin's rounding (`cad_geom::interval::Interval`).
mod ivl {
    use scx_num::interval::Ivl;

    pub(super) const ZERO: Ivl = Ivl::new(0.0, 0.0);
    pub(super) const UNIT: Ivl = Ivl::new(0.0, 1.0);

    pub(super) const fn at(x: f64) -> Ivl {
        Ivl::new(x, x)
    }

    /// The overlap, when there is one.
    pub(super) fn intersect(a: Ivl, b: Ivl) -> Option<Ivl> {
        let out = Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi));
        (out.lo <= out.hi).then_some(out)
    }

    /// The positive square root of a non-negative finite interval, else the whole line.
    pub(super) fn sqrt(x: Ivl) -> Ivl {
        if !x.is_finite() || x.lo < 0.0 {
            Ivl::whole()
        } else {
            Ivl::new(x.lo.sqrt().next_down().max(0.0), x.hi.sqrt().next_up())
        }
    }

    /// `x * factor`, exact for a factor of 1 or -1.
    pub(super) fn scale(x: Ivl, factor: f64) -> Ivl {
        if factor == -1.0 {
            Ivl::new(-x.hi, -x.lo)
        } else {
            x.mul_ulp(at(factor))
        }
    }
}

/// Whether two boxes (left, bottom, right, top) are strictly apart.
fn disjoint(a: [f64; 4], b: [f64; 4]) -> bool {
    a[2] < b[0] || a[3] < b[1] || a[0] > b[2] || a[1] > b[3]
}

fn enclosed_control(point: &Homogeneous) -> Control {
    point.map(ivl::at)
}

fn valid_controls(controls: &[Homogeneous]) -> bool {
    !controls.is_empty()
        && controls.len() <= MAX_CONTROLS
        && controls
            .iter()
            .all(|point| point.iter().all(|v| v.is_finite()) && point[3] >= f64::MIN_POSITIVE)
}

/// One rational Bézier patch of a face's surface, over `uv` of the surface's parameters.
#[derive(Clone, Debug)]
pub struct Tile {
    /// The degrees in u and v.
    pub degree: [usize; 2],
    /// The parameter box, `[[u0, u1], [v0, v1]]`.
    pub uv: [[f64; 2]; 2],
    /// The nominal homogeneous controls, u fastest.
    pub controls: Vec<Homogeneous>,
    /// The controls' outward enclosures, `None` where every nominal control is exact.
    pub enclosed: Option<Vec<Control>>,
}

impl Tile {
    /// `None` where every nominal control is its own enclosure.
    fn restriction(points: &[Homogeneous], bounds: Vec<Control>) -> Result<Option<Vec<Control>>> {
        if points.len() != bounds.len()
            || bounds
                .iter()
                .any(|p| p.iter().any(|x| !x.is_finite()) || p[3].lo <= 0.)
        {
            return Err(bad("unresolved native Form coefficient enclosure"));
        }
        let exact = points
            .iter()
            .zip(&bounds)
            .all(|(p, b)| p.iter().zip(b).all(|(x, b)| *x == b.lo && *x == b.hi));
        Ok((!exact).then_some(bounds))
    }

    /// The enclosure of the `index`th control.
    #[must_use]
    pub fn bounded_control(&self, index: usize) -> Option<Control> {
        self.enclosed
            .as_ref()
            .and_then(|bounds| bounds.get(index))
            .copied()
            .or_else(|| self.controls.get(index).map(enclosed_control))
    }
}

/// The uncertainty a connector leaves: every uv a point of the vertex's tolerance ball can
/// have, and the ball's world box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JoinBand {
    /// The uv box, `[[u0, u1], [v0, v1]]`.
    pub uv: [[f64; 2]; 2],
    /// The world box, `[[x0, x1], [y0, y1], [z0, z1]]`.
    pub world: [[f64; 2]; 3],
}

/// A face's retained exact trims, uncertainty bands and rational surface patches.
#[derive(Clone, Debug)]
pub struct PreparedFace {
    /// The face's index in its body.
    pub native_face: usize,
    tiles: Vec<Tile>,
    /// The trims' Bézier pieces in uv (homogeneous `[w u, w v, 0, w]`), then the connectors.
    trims: Vec<Vec<Homogeneous>>,
    /// The enclosures of the trims whose nominal controls are not exact, by trim index.
    trim_bounds: std::collections::BTreeMap<usize, Vec<Control>>,
    /// A connector closes independently rounded parameter ends; it is never an exact
    /// boundary witness inside its band.
    joins: Vec<JoinBand>,
}

impl PreparedFace {
    /// The surface's Bézier tiles.
    #[must_use]
    pub fn tiles(&self) -> &[Tile] {
        &self.tiles
    }

    /// The trims' Bézier pieces and connectors in uv, in loop order.
    #[must_use]
    pub fn trims(&self) -> &[Vec<Homogeneous>] {
        &self.trims
    }

    /// The enclosure of trim `index`, `None` where its nominal controls are exact.
    #[must_use]
    pub fn trim_bounds(&self, index: usize) -> Option<&[Control]> {
        self.trim_bounds.get(&index).map(Vec::as_slice)
    }

    /// The connectors' uncertainty bands.
    #[must_use]
    pub fn joins(&self) -> &[JoinBand] {
        &self.joins
    }
}
