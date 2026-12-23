// Written for solidcorex. Apache-2.0.
//! The truth references the geometry layers are validated against (docs/01-architecture.md
//! §9.2, docs/02-testing.md §2-5; design note docs/research/59-truth-references.md).
//! A dev-dependency only, never published (layers.txt `[testkit]`).
//!
//! Everything here works on plain data (`f64` arrays, knots and weights as slices) and
//! depends on no geometry type, so a library and its reference never share a bug.
//!
//! - [`exact`], [`rat`]: exact integers and rationals, with a correctly rounded `f64`.
//! - [`nurbs`]: exact B-spline and NURBS curves and surfaces: evaluation with any
//!   derivatives by two independent methods (de Boor and the basis-function sum), knot
//!   insertion, degree elevation and splitting.
//! - [`dd`]: double-double arithmetic and elementary functions.
//! - [`mp`]: correctly rounded elementary functions, by interval arithmetic at any
//!   precision (Ziv's strategy), for the hardest-to-round inputs.
//! - [`analytic`]: lines, circles, ellipses, planes, cylinders, cones, spheres and tori in
//!   double-double (exact for the rational cases), with closest points.
//! - [`quadric`]: the analytic surfaces as exact implicit equations, an exact on-surface
//!   decision for rational surfaces, and the NURB-to-STEP uv map in closed form.
//! - [`bound`]: certified enclosures, intervals of rationals rounded outward.
//! - [`poly`]: rational polynomials with their real roots isolated with certainty, with
//!   their multiplicities.
//! - [`project`]: every stationary point of the distance to an ellipse, a torus and a cone,
//!   certified, with the certified nearest.
//! - [`curve_surface`]: certified intersections of a line, circle or ellipse with a plane,
//!   cylinder, cone, sphere or torus (research 63 T2).
//! - [`ssi`]: analytic surface-surface sections in closed form, with certified samples
//!   (research 63 T5).
//! - [`csg`]: a CSG membership oracle (`In`, `Out` or a sound `Band`, by interval
//!   enclosure) for placed primitives, line-and-arc extrusions and Boolean trees of them,
//!   with seeded points on purpose (research 72 T10).
//! - [`sample`]: seeded generators of well- and ill-conditioned inputs.
//! - [`topology`]: body structure invariants, Euler-Poincaré and the pole and seam rules
//!   as predicates on plain incidence data and uv samples (research 63 T7).
//! - [`solid`]: closed-form volumes, areas and moments of the step-4 recipes: the primitives,
//!   a cap, a torus sector, a plate with holes, a gear, line-and-arc extrusions (research 72 T9).
//! - [`profile`]: line-and-arc 2-D loop fixtures (closed, open by a hair, touching, crossing,
//!   nested, reversed) with the verdict a region builder must give (research 72 T11).
//! - [`mesh`]: a triangle mesh's invariants (closed, manifold, oriented, no degenerate or folded
//!   triangles) and its volume gap against a reference (research 72 T13).
//! - [`ball_sweep`]: the union of a rolling-ball round's balls by dense sampling, and the
//!   plane of a ball's characteristic circle (row `PF2614`).
//! - [`recipe`]: the step-4 test cases as data: constructors and Booleans with their expected
//!   outcome (built, `Refused`, `Unsupported`), closed-form volume and area, hand-stated topology
//!   and lineage (research 72 T12).
//! - [`corpus`]: the STEP corpus's manifest and the `references.tsv` generator, volumes from
//!   each part's closed-form truth file (research 74 §14).
//! - `bodies` (feature `bodies`): seeded valid and broken B-rep bodies, the one module that
//!   builds library types (`scx-brep`'s `Draft`), with an independent structure oracle.
//! - `relations` (feature `relations`): result relations (equivariance under moves, mirrors
//!   and scalings, order, idempotence, cut then join, offset to first order, round trips,
//!   split then stitch, jitter), judged by measure and checker within the bodies' recorded
//!   accuracy (research 74 MR1).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod analytic;
pub mod ball_sweep;
#[cfg(feature = "bodies")]
pub mod bodies;
pub mod bound;
pub mod corpus;
pub mod csg;
pub mod curve_surface;
pub mod data;
pub mod dd;
pub mod dxf;
pub mod exact;
pub mod mesh;
pub mod mp;
pub mod nurbs;
pub mod poly;
pub mod profile;
pub mod project;
pub mod quadric;
pub mod rat;
pub mod recipe;
#[cfg(feature = "relations")]
pub mod relations;
pub mod sample;
pub mod solid;
pub mod ssi;
pub mod ssi_truth;
pub mod tight_corner;
pub mod topology;

pub use rat::Rat;

/// The partial derivatives `d^(i+j) / du^i dv^j` of a surface at a point, for `i + j` up
/// to an order.
#[derive(Clone, Debug, PartialEq)]
pub struct Partials<T> {
    /// `rows[i][j]`, `j <= order - i`.
    rows: Vec<Vec<T>>,
}

impl<T> Partials<T> {
    /// From `rows[i][j]` for `d^(i+j) / du^i dv^j`.
    pub(crate) fn new(rows: Vec<Vec<T>>) -> Partials<T> {
        Partials { rows }
    }

    /// The highest order held.
    pub fn order(&self) -> usize {
        self.rows.len().saturating_sub(1)
    }

    /// `d^(i+j) / du^i dv^j`; `None` past the order.
    pub fn get(&self, i: usize, j: usize) -> Option<&T> {
        self.rows.get(i)?.get(j)
    }

    /// Each partial with its `(i, j)`, `i` major.
    pub fn iter(&self) -> impl Iterator<Item = ((usize, usize), &T)> {
        self.rows
            .iter()
            .enumerate()
            .flat_map(|(i, r)| r.iter().enumerate().map(move |(j, t)| ((i, j), t)))
    }

    /// Each partial mapped.
    pub fn map<U>(&self, mut f: impl FnMut(&T) -> U) -> Partials<U> {
        Partials {
            rows: self
                .rows
                .iter()
                .map(|r| r.iter().map(&mut f).collect())
                .collect(),
        }
    }
}
