// Written for solidcorex. Apache-2.0.
//! The order-2 fill of a setback corner between planes (PF901 group 16; the pin's
//! `blend_setback.rs`, `fill_hole_with` at order 2 to its rounds and faces).
//!
//! **What it is.** `n` rounds end at their setbacks on `n` planes round a vertex. The fill is
//! `2n` one-span patches: a *setback patch* per round, degree 5 from its end section (`u = 0`)
//! to the interior (`u = 1`), and an *interior part* per face, the pieces of one polynomial map
//! `F` of a regular n-gon into space. It is one fill for every mix of convexity: what is
//! certified of its curvature is the caller's, by the `shape` it passes.
//!
//! **G2 by construction.** A setback patch's first three rows are its round's own
//! (homogeneous) position, first and second derivative along the round at its end, so patch and
//! round have one second-order jet there; along a straight edge between planes the round is its
//! section moved along the edge, the second derivative zero. Its last three are `F`'s along the
//! n-gon's side: the value and the first two derivatives along a field that runs, linear in the
//! side's parameter, from the next side's line to the one before's. The interior parts are `F`
//! itself. So rounds, setback patches and interior meet with equal second-order jets, whatever
//! `F` is.
//!
//! **G2 to the faces.** The first three and the last three columns of every setback patch lie
//! on the two faces' planes: the rounds' rows do already, and for `F`'s rows it is a linear
//! condition on `F`'s coefficients ([`scx_num::dense::affine_solutions`]). Where three columns
//! lie on a plane the patch's value, slope and second derivative across its side stay on it.
//!
//! **The rest is fair.** Of the maps that meet the conditions the fill is the one of least
//! bending energy `sum of the integrals of R_uu^2 + 2 R_uv^2 + R_vv^2` over the patches, by
//! eight Gauss points each way. The weights do not depend on `F`, so the energy's terms are one
//! linear operator of `F`'s coefficients, the same for x, y and z: it is reduced to its triangle
//! once ([`scx_num::dense::triangular_factor`]) and the least squares solved over that.
//!
//! **No fold.** Every patch's normal is proved regular and to one side of its round's, whatever
//! the convexity ([`saddle`]); else the corner is refused.
//!
//! **Degrees.** `F` has the least degree from 5 to 9 whose conditions can be met and whose
//! patches' control nets do not turn back (the body check's own test, [`net_turns_back`]),
//! and that has the shape the caller asks where one does: at a corner of one convexity, bent
//! one way ([`certify`]); where no degree is, the least that builds.

use scx_algo::bernstein::{Bernstein2, Bernstein3};
use scx_num::budget::{Budget, PRODUCTS_A_UNIT, Stop};
use scx_num::certified::above;
use scx_num::dense::{AffineSolutions, affine_solutions, least_squares, triangular_factor};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::qp::{DenseRows, QpError, QpOutcome, dual_qp_until};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::net_turns_back;

use scx_make::PatchError;

use crate::fill::{FillError, defect};

pub(crate) mod affine;
pub(crate) mod certify;
pub(crate) mod curved;
pub(crate) mod graph;
pub(crate) mod mvs;
mod saddle;
pub(crate) mod sector;
mod sheet;

pub(crate) use saddle::clear_of_faces;
pub(crate) use sheet::{FillSheet, sheet};

/// The setback patches' degree from their round to the interior: twice the order and one.
const ACROSS: usize = 5;
/// The greatest degree of the interior map tried.
const MOST: usize = 9;
/// The eight Gauss points on `[0, 1]` and their weights: `on_unit(GAUSS_LEGENDRE_8)` but for the
/// last node, the nearest double here and one step off there. Kept apart because the Boolean builds
/// or refuses a fill between rounds of unlike radii by that step (`low_corner`'s
/// `tops_of_two_radii_at_an_upright_are_not_kept_whichever_is_wider`).
pub(crate) const GAUSS: [(f64, f64); 8] = [
    (0.019_855_071_751_231_856, 0.050_614_268_145_188_13),
    (0.101_666_761_293_186_64, 0.111_190_517_226_687_24),
    (0.237_233_795_041_835_5, 0.156_853_322_938_943_63),
    (0.408_282_678_752_175_1, 0.181_341_891_689_181),
    (0.591_717_321_247_824_9, 0.181_341_891_689_181),
    (0.762_766_204_958_164_5, 0.156_853_322_938_943_63),
    (0.898_333_238_706_813_4, 0.111_190_517_226_687_24),
    (0.980_144_928_248_768_1, 0.050_614_268_145_188_13),
];

/// Why a fill is not made between planes ([`FillError::Planar`]); the pin's `CornerStep`s.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlanarFillRefusal {
    /// No interior map was found up to degree 9 that meets the setback patches' conditions.
    NoInteriorMap,
    /// Every map up to degree 9 that does leaves a patch whose control net turns back.
    NetTurnsBack,
    /// The fill may fold: its normal is not proved regular and to one side of its rounds'.
    MayFold,
    /// A setback patch does not meet the interior.
    MissesInterior,
    /// The fill is not proved inside its faces, or off the kept part of one between a convex
    /// and a concave round.
    ReachesFace,
    /// The faces' planes meet in no one point.
    NoCommonPoint,
    /// The corner's rounds are of both convexities.
    MixedConvexity,
    /// Two rounds' rails on a face run parallel.
    RailsParallel,
    /// Two rounds' rails on a face cross behind their ends.
    RailsCrossBehind,
    /// The fill's base points coincide.
    BasePointsCoincide,
    /// Two sides of the fill's base polygon run parallel at a corner.
    BaseSidesParallel,
    /// The graph fill, of degree 9, is not certified to bend one way.
    NotCertified,
    /// The minimum-variation fill the caller asked for
    /// ([`Order2Fill::MinimumVariation`](crate::Order2Fill::MinimumVariation)) has no interior map
    /// of degree 6 to 9 that meets the setback patches' conditions.
    ///
    /// Of this and the next four, each a check in its order, a corner is refused with the last
    /// that one of the degrees came to; the others fail at it or before.
    MinimumVariationNoInteriorMap,
    /// The minimum-variation fill may fold, as [`PlanarFillRefusal::MayFold`].
    MinimumVariationMayFold,
    /// The minimum-variation fill has a patch whose control net turns back.
    MinimumVariationNetTurnsBack,
    /// The minimum-variation fill is not certified to bend one way at a corner of one convexity.
    MinimumVariationNotCertified,
    /// The minimum-variation fill is not proved clear of the faces, as
    /// [`PlanarFillRefusal::ReachesFace`].
    MinimumVariationReachesFace,
    /// A round's end section is off the faces it runs between (the pin's "a round does not
    /// meet its faces at its end").
    RoundOffFaces,
}

impl PlanarFillRefusal {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::NoInteriorMap => "setback_fill_no_interior_map",
            Self::NetTurnsBack => "setback_fill_net_turns_back",
            Self::MayFold => "setback_fill_may_fold",
            Self::MissesInterior => "setback_fill_misses_interior",
            Self::ReachesFace => "setback_fill_reaches_face",
            Self::NoCommonPoint => "setback_fill_no_common_point",
            Self::MixedConvexity => "setback_fill_mixed_convexity",
            Self::RailsParallel => "setback_fill_rails_parallel",
            Self::RailsCrossBehind => "setback_fill_rails_cross_behind",
            Self::BasePointsCoincide => "setback_fill_base_points_coincide",
            Self::BaseSidesParallel => "setback_fill_base_sides_parallel",
            Self::NotCertified => "setback_fill_not_certified",
            Self::MinimumVariationNoInteriorMap => "setback_fill_minimum_variation_no_interior_map",
            Self::MinimumVariationMayFold => "setback_fill_minimum_variation_may_fold",
            Self::MinimumVariationNetTurnsBack => "setback_fill_minimum_variation_net_turns_back",
            Self::MinimumVariationNotCertified => "setback_fill_minimum_variation_not_certified",
            Self::MinimumVariationReachesFace => "setback_fill_minimum_variation_reaches_face",
            Self::RoundOffFaces => "setback_fill_round_off_faces",
        }
    }
}

impl core::fmt::Display for PlanarFillRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NoInteriorMap => {
                "no interior map was found up to degree 9 that meets the setback patches' conditions"
            }
            Self::NetTurnsBack => {
                "every fill up to degree 9 has a patch whose control net turns back"
            }
            Self::MayFold => {
                "the fill's normal is not proved regular and to one side of its rounds'"
            }
            Self::MissesInterior => "a setback patch does not meet the interior",
            Self::ReachesFace => "the fill is not proved off the faces it must keep clear of",
            Self::NoCommonPoint => "the faces' planes meet in no one point",
            Self::MixedConvexity => "the corner's rounds are of both convexities",
            Self::RailsParallel => "two rounds' rails on a face run parallel",
            Self::RailsCrossBehind => "two rounds' rails on a face cross behind their ends",
            Self::BasePointsCoincide => "the fill's base points coincide",
            Self::BaseSidesParallel => {
                "two sides of the fill's base polygon run parallel at a corner"
            }
            Self::NotCertified => "the fill of the corner of degree 9 is not found to bend one way",
            Self::MinimumVariationNoInteriorMap => {
                "no minimum-variation fill of degree 6, 7, 8 or 9 meets the setback patches' \
                 conditions"
            }
            Self::MinimumVariationMayFold => {
                "no minimum-variation fill of degree 6, 7, 8 or 9 passes every check; at best its \
                 normal is not proved regular and to one side of its rounds'"
            }
            Self::MinimumVariationNetTurnsBack => {
                "no minimum-variation fill of degree 6, 7, 8 or 9 passes every check; at best a \
                 patch's control net turns back"
            }
            Self::MinimumVariationNotCertified => {
                "no minimum-variation fill of degree 6, 7, 8 or 9 passes every check; at best it is \
                 not found to bend one way"
            }
            Self::MinimumVariationReachesFace => {
                "no minimum-variation fill of degree 6, 7, 8 or 9 passes every check; at best it is \
                 not proved off the faces it must keep clear of"
            }
            Self::RoundOffFaces => "a round's end section is off the faces it runs between",
        })
    }
}

/// A face's plane at the corner: a point and the unit normal out of the material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct FacePlane {
    pub point: Point3,
    pub normal: Vec3,
}

impl FacePlane {
    /// The signed distance of `p`, positive out of the material.
    pub(crate) fn distance(&self, p: Point3) -> f64 {
        (p - self.point).dot(self.normal)
    }
}

/// A round ending at the corner, and the face before it in the cycle of rounds and faces.
#[derive(Debug, Clone)]
pub(crate) struct FillSide {
    /// The round's end section, a one-span Bezier's homogeneous points `(w P, w)`, from `face`
    /// to the next side's face; one point where a sharp edge ends in the fill, a round of
    /// radius 0 (row `PF8521`).
    pub section: Vec<[f64; 4]>,
    /// The unit direction along the round's edge into the corner.
    pub toward: Vec3,
    /// The face the section starts on.
    pub face: FacePlane,
}

/// A one-span patch's homogeneous net: `(p + 1)(q + 1)` points `(w P, w)`, `u` the first index.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct HomNet {
    pub p: usize,
    pub q: usize,
    pub pts: Vec<[f64; 4]>,
}

impl HomNet {
    /// `w S` and `w`.
    pub(crate) fn polynomials(&self) -> Result<(Bernstein3, Bernstein2), FillError> {
        let part = |c: usize| {
            let c = self.pts.iter().filter_map(|h| h.get(c).copied()).collect();
            Bernstein2::new(self.p, self.q, c).map_err(algebra)
        };
        Ok((Bernstein3::new(part(0)?, part(1)?, part(2)?), part(3)?))
    }

    /// The point and the first derivatives along `u` and `v`.
    pub(crate) fn first(&self, u: f64, v: f64) -> Result<(Point3, Vec3, Vec3), FillError> {
        let (x, w) = self.polynomials()?;
        let weight = w.eval(u, v);
        let p = x.eval(u, v) / weight;
        let along = |x: Bernstein3, w: Bernstein2| (x.eval(u, v) - p * w.eval(u, v)) / weight;
        Ok((
            Point3::ORIGIN + p,
            along(x.deriv_u(), w.deriv_u()),
            along(x.deriv_v(), w.deriv_v()),
        ))
    }

    /// The patch over the unit square.
    pub(crate) fn surface(&self) -> Result<NurbsSurface<3>, FillError> {
        let knots = |degree: usize| {
            let mut k = vec![0.0; degree + 1];
            k.resize(2 * (degree + 1), 1.0);
            KnotVector::new(degree, k).map_err(|_| defect("a fill patch's knots"))
        };
        let net = |values: Vec<[f64; 3]>| Net::new(self.p + 1, self.q + 1, values);
        let net_fault = |_| defect("a fill patch's net");
        let points = net(self.pts.iter().map(|&[x, y, z, _]| [x, y, z]).collect());
        let points = points.map_err(net_fault)?;
        let weights: Vec<f64> = self.pts.iter().map(|&[.., w]| w).collect();
        let (u, v) = (knots(self.p)?, knots(self.q)?);
        if weights.iter().all(|&w| w == 1.0) {
            return NurbsSurface::new(u, v, points, None).map_err(net_fault);
        }
        let weights = Net::new(self.p + 1, self.q + 1, weights).map_err(net_fault)?;
        NurbsSurface::from_homogeneous(u, v, points, weights).map_err(net_fault)
    }

    /// Moves the homogeneous net by `+by`.
    pub(super) fn shift(&mut self, by: Vec3) {
        for h in &mut self.pts {
            h[0] += h[3] * by.x;
            h[1] += h[3] * by.y;
            h[2] += h[3] * by.z;
        }
    }
}

/// The fill ([`planar_fill`]): the setback patches in the sides' order, then the interior
/// parts, part `m` at face `m`.
#[derive(Debug, Clone)]
pub(crate) struct PlanarFill {
    pub nets: Vec<HomNet>,
    pub surfaces: Vec<NurbsSurface<3>>,
    /// The interior map's degree.
    #[cfg_attr(not(test), allow(dead_code))] // read by the tests
    pub degree: usize,
    /// Whether the nets have the shape the corner asked for; where no degree has it, the first
    /// that builds is taken without it.
    pub shaped: bool,
}

/// Whether a degree's nets have the shape a corner asks, within the work ([`planar_fill`]).
pub(crate) type Shape<'a> = dyn FnMut(&[HomNet], &mut Work<'_>) -> Result<bool, FillError> + 'a;

/// The limits a fill works within.
pub(crate) struct Work<'a> {
    pub budget: &'a mut Budget,
    pub stop: &'a Stop,
}

impl Work<'_> {
    /// One unit of work.
    pub(crate) fn unit(&mut self) -> Result<(), FillError> {
        self.stop.check().map_err(|_| PatchError::Stopped)?;
        self.budget.charge(1).map_err(PatchError::Exhausted)?;
        Ok(())
    }

    /// The `count` products that a fill's set-up is about to make, one unit for each
    /// [`PRODUCTS_A_UNIT`] of them and for what is left, as its programme pays
    /// ([`dual_qp_until`]).
    pub(crate) fn products(&mut self, count: u64) -> Result<(), FillError> {
        self.stop.check().map_err(|_| PatchError::Stopped)?;
        self.budget
            .charge(count.div_ceil(PRODUCTS_A_UNIT))
            .map_err(PatchError::Exhausted)?;
        Ok(())
    }
}

/// The product of `sizes` as a count of products.
pub(crate) fn count_of(sizes: &[usize]) -> u64 {
    sizes
        .iter()
        .fold(1, |n, &size| n.saturating_mul(size as u64))
}

/// The products of solving `rows` equations in `columns` unknowns, by elimination
/// ([`affine_solutions`]: a search and a reduction of the table for each pivot) or by reflections
/// ([`least_squares`], [`triangular_factor`]: each column twice over the table).
pub(crate) fn solving(rows: usize, columns: usize) -> u64 {
    count_of(&[2, rows, columns, rows.min(columns)])
}

/// A fault of the polynomials' algebra: degrees and sizes are this module's own.
pub(crate) fn algebra(_: scx_num::NumError) -> FillError {
    defect("a fill patch's polynomials")
}

/// Why a fill's programme gave no outcome: the caller's budget or stop, or its dimensions or a
/// table read past its end, which are this module's own.
pub(crate) fn programme(why: QpError) -> FillError {
    match why {
        QpError::Stopped => PatchError::Stopped.into(),
        QpError::Exhausted(x) => PatchError::Exhausted(x).into(),
        QpError::Dimensions | QpError::Defect => defect("the fill's programme"),
    }
}

/// The order-2 fill of the rounds and planes of `sides`, in their cycle (module docs), within
/// `tolerance`. `shape` says whether a degree's nets have the shape the corner asks, within
/// `work`: the least
/// degree that builds and has it is taken; where none up to 9 has it, the least that builds,
/// [`PlanarFill::shaped`] false (the pin's degree preference, `fill_hole_with` with its
/// certificate and then without it, #13775, in one pass). Each degree is one unit of `work`, and
/// its programme what that charges ([`dual_qp_until`]).
///
/// # Errors
///
/// [`FillError::Planar`] where no map is found, or one is that may fold before any degree has
/// built; [`FillError::Patch`] for the limits, and a defect for fewer than three sides or a
/// section that does not meet its planes to order 2.
pub(crate) fn planar_fill(
    sides: &[FillSide],
    tolerance: f64,
    shape: &mut Shape<'_>,
    work: &mut Work<'_>,
) -> Result<PlanarFill, FillError> {
    if sides.len() < 3 {
        return Err(defect("a fill of fewer than three rounds"));
    }
    let rows = round_rows(sides, tolerance)?;
    let ngon = Polygon::new(sides.len());
    let mut turned_back = false;
    // the least degree that built without the shape asked
    let mut built: Option<PlanarFill> = None;
    for degree in ACROSS..=MOST {
        work.unit()?;
        let maps = maps(&rows, &ngon, degree)?;
        let Some(nets) = fair(sides, &maps, tolerance, work)? else {
            continue;
        };
        // a degree past one that built is tried only for its shape: a refusal of its own
        // leaves the one that built
        let refused = |why| built.clone().ok_or(FillError::Planar(why));
        if !saddle::faces_one_way(sides, &nets, work)? {
            return refused(PlanarFillRefusal::MayFold);
        }
        let (setbacks, interior) = nets.split_at(sides.len());
        for (patch, part) in setbacks.iter().zip(interior) {
            let gap = patch.first(1.0, 0.25)?.0 - part.first(1.0, 0.5)?.0;
            if !above(tolerance, gap.length()) {
                return refused(PlanarFillRefusal::MissesInterior);
            }
        }
        let surfaces: Vec<_> = nets.iter().map(HomNet::surface).collect::<Result<_, _>>()?;
        if surfaces.iter().any(net_turns_back) {
            turned_back = true;
            continue;
        }
        let shaped = shape(&nets, work)?;
        let fill = PlanarFill {
            nets,
            surfaces,
            degree,
            shaped,
        };
        if shaped {
            return Ok(fill);
        }
        built.get_or_insert(fill);
    }
    built.ok_or(FillError::Planar(if turned_back {
        PlanarFillRefusal::NetTurnsBack
    } else {
        PlanarFillRefusal::NoInteriorMap
    }))
}

/// Each side with the plane its section ends on, the next side's.
pub(super) fn with_next(sides: &[FillSide]) -> impl Iterator<Item = (&FillSide, [FacePlane; 2])> {
    let next = sides.iter().cycle().skip(1);
    sides.iter().zip(next).map(|(s, n)| (s, [s.face, n.face]))
}

/// Moves each side's section and face plane into coordinates about `origin`.
pub(super) fn shift_sides(sides: &[FillSide], origin: Point3) -> Vec<FillSide> {
    sides
        .iter()
        .map(|s| FillSide {
            section: s
                .section
                .iter()
                .map(|&[x, y, z, w]| [x - w * origin.x, y - w * origin.y, z - w * origin.z, w])
                .collect(),
            toward: s.toward,
            face: FacePlane {
                point: Point3::ORIGIN + (s.face.point - origin),
                normal: s.face.normal,
            },
        })
        .collect()
}

/// A rail end's point, unit direction and speed, from column `col` of the section rows.
pub(super) fn rail_end(
    h0: &[[f64; 4]],
    h1: &[[f64; 4]],
    col: usize,
) -> Result<(Point3, Vec3, f64), FillError> {
    let (&a, &b) = (
        h0.get(col).ok_or(defect("a section's end"))?,
        h1.get(col).ok_or(defect("a section's end"))?,
    );
    let p = Point3::new(a[0] / a[3], a[1] / a[3], a[2] / a[3]);
    let d = Vec3::new(
        (b[0] - p.x * b[3]) / a[3],
        (b[1] - p.y * b[3]) / a[3],
        (b[2] - p.z * b[3]) / a[3],
    );
    let dir = d.normalized().ok_or(defect("a rail's direction"))?.as_vec();
    Ok((p, dir, d.length()))
}

/// The vertices of the canonical regular `n`-gon on the unit circle.
#[allow(clippy::cast_precision_loss)] // the count of a corner's rounds
pub(super) fn regular_ngon(n: usize) -> Vec<[f64; 2]> {
    (0..n)
        .map(|m| {
            let (sin, cos) = fmath::sin_cos(core::f64::consts::TAU * m as f64 / n as f64);
            [cos, sin]
        })
        .collect()
}

/// Each central patch's quad on the polygon `verts`: its vertex, the middle of the side
/// to the next vertex and the middle of the side to the previous one.
#[allow(clippy::type_complexity)]
pub(super) fn central_quads(
    verts: &[[f64; 2]],
) -> Result<Vec<([f64; 2], [f64; 2], [f64; 2])>, FillError> {
    let n = verts.len();
    let at = |i: usize| verts.get(i).copied().ok_or(defect("a base point"));
    (0..n)
        .map(|qi| {
            let vq = at(qi)?;
            let vnext = at((qi + 1) % n)?;
            let vprev = at((qi + n - 1) % n)?;
            let mq = [0.5 * (vq[0] + vnext[0]), 0.5 * (vq[1] + vnext[1])];
            let mp = [0.5 * (vq[0] + vprev[0]), 0.5 * (vq[1] + vprev[1])];
            Ok((vq, mq, mp))
        })
        .collect()
}

/// The bilinear coordinate polynomials `(sx, sy)` of the quad `(0, mp, mq, vq)`.
pub(super) fn bilinear_quad(
    mp: [f64; 2],
    mq: [f64; 2],
    vq: [f64; 2],
) -> Result<(Bernstein2, Bernstein2), FillError> {
    let bilinear = |c: [f64; 4]| Bernstein2::new(1, 1, c.to_vec()).map_err(algebra);
    Ok((
        bilinear([0.0, mp[0], mq[0], vq[0]])?,
        bilinear([0.0, mp[1], mq[1], vq[1]])?,
    ))
}

/// Each component of `row` multiplied by `scale` along `v` and elevated to degree `qv`.
pub(super) fn scaled_row(
    row: &[[f64; 4]],
    scale: &Bernstein2,
    qv: usize,
) -> Result<Vec<[f64; 4]>, FillError> {
    let q = row.len().saturating_sub(1);
    let mut out = vec![[0.0; 4]; qv + 1];
    for c in 0..4 {
        let part: Vec<f64> = row
            .iter()
            .map(|h| h.get(c).copied().ok_or(defect("a homogeneous point")))
            .collect::<Result<_, _>>()?;
        let s = Bernstein2::new(0, q, part)
            .and_then(|s| s.mul(scale))
            .and_then(|s| s.elevate(0, qv))
            .map_err(algebra)?;
        for (slot, &val) in out.iter_mut().zip(s.coefficients()) {
            if let Some(dst) = slot.get_mut(c) {
                *dst = val;
            }
        }
    }
    Ok(out)
}

/// `origin + sum_k weights[k] * directions[k]` in the directions' order.
pub(super) fn combine(mut origin: Vec<f64>, directions: &[Vec<f64>], weights: &[f64]) -> Vec<f64> {
    for (dir, &t) in directions.iter().zip(weights) {
        for (x, &d) in origin.iter_mut().zip(dir) {
            *x += d * t;
        }
    }
    origin
}

/// The first three rows of each setback patch: its round's position and derivatives along its
/// edge at the end section, at the speed that gives the patch its spoke's (from the section's
/// middle to the middle of them all). The pin's speed: half of it left saddles in a box
/// corner's setback patches.
fn round_rows(sides: &[FillSide], tolerance: f64) -> Result<Vec<[Vec<[f64; 4]>; 3]>, FillError> {
    let middles = sides
        .iter()
        .map(|s| {
            let section = HomNet {
                p: 0,
                q: s.section.len().saturating_sub(1),
                pts: s.section.clone(),
            };
            Ok(section.first(0.0, 0.5)?.0 - Point3::ORIGIN)
        })
        .collect::<Result<Vec<Vec3>, FillError>>()?;
    #[allow(clippy::cast_precision_loss)] // the count of a corner's rounds
    let centre = middles.iter().fold(Vec3::ZERO, |a, &m| a + m) / sides.len() as f64;
    let rails = rails(sides)?;
    let n = sides.len();
    let rail = |m: usize, e: usize| {
        let r = rails.get(m % n).and_then(|r| r.get(e)).copied();
        r.ok_or(defect("a rail of the fill"))
    };
    let mut out = Vec::with_capacity(n);
    for (m, ((side, planes), &middle)) in with_next(sides).zip(&middles).enumerate() {
        let spoke = (middle - centre).length();
        // the room along a rail before it meets its face's other rail (none where it does not
        // ahead)
        let room = |own: Rail, other: Rail| {
            let (height, fall) = (other.height(own.point), -side.toward.dot(other.wall));
            if own.convex_with(&other) && fall > 0.0 {
                height / fall
            } else {
                f64::INFINITY
            }
        };
        let ends = [
            spoke.min(room(rail(m, 0)?, rail(m + n - 1, 1)?)),
            spoke.min(room(rail(m, 1)?, rail(m + 1, 0)?)),
        ];
        let speed = ends[0].min(ends[1]);
        let step = side.toward * (speed / 5.0);
        let moved = |times: f64| -> Vec<[f64; 4]> {
            let d = step * times;
            let row = side.section.iter();
            row.map(|&[x, y, z, w]| [x + d.x * w, y + d.y * w, z + d.z * w, w])
                .collect()
        };
        // the homogeneous derivatives are (w d, 0) and 0, so each row is the section moved on
        let rows = [moved(0.0), moved(1.0), moved(2.0)];
        for row in &rows {
            for (columns, plane) in [
                (row.iter().take(3).collect::<Vec<_>>(), planes[0]),
                (row.iter().rev().take(3).collect(), planes[1]),
            ] {
                let on = |&&[x, y, z, w]: &&[f64; 4]| {
                    w > 0.0 && plane.distance(Point3::new(x / w, y / w, z / w)).abs() <= tolerance
                };
                if columns.len() < 3 || !columns.iter().all(on) {
                    return Err(defect("a round that does not meet its faces to order 2"));
                }
            }
        }
        out.push(rows);
    }
    Ok(out)
}

/// The interior map's domain, the regular n-gon.
struct Polygon {
    corners: Vec<Point2>,
    /// At each corner, the sum of its two sides' unit directions.
    fields: Vec<Vec2>,
}

impl Polygon {
    fn new(n: usize) -> Self {
        let corners: Vec<Point2> = regular_ngon(n)
            .into_iter()
            .map(|[x, y]| Point2::new(x, y))
            .collect();
        let unit = |a: Point2, b: Point2| (b - a) / (b - a).length();
        let fields = corners
            .iter()
            .enumerate()
            .filter_map(|(m, &b)| {
                let before = *corners.get((m + n - 1) % n)?;
                let after = *corners.get((m + 1) % n)?;
                Some(unit(b, after) + unit(before, b))
            })
            .collect();
        Self { corners, fields }
    }
}

/// A patch as an affine map of the interior map's coefficients: the net at all zero, and what
/// each monomial's coefficient adds to a coordinate, the same for x, y and z. The weights are
/// the fixed net's.
struct PatchMap {
    fixed: HomNet,
    adds: Vec<Vec<f64>>,
}

/// Every patch's map at the interior map's degree `d` (over the monomials [`monomials`]): the
/// setback patches, then the interior parts.
fn maps(rows: &[[Vec<[f64; 4]>; 3]], ngon: &Polygon, d: usize) -> Result<Vec<PatchMap>, FillError> {
    let n = rows.len();
    let corner = |m: usize| {
        let b = ngon.corners.get(m % n).copied();
        b.ok_or(defect("a corner of the fill's domain"))
    };
    let field = |m: usize| {
        let s = ngon.fields.get(m % n).copied();
        s.ok_or(defect("a field of the fill's domain"))
    };
    let mut out = Vec::with_capacity(2 * n);
    for (m, rows) in rows.iter().enumerate() {
        let [b0, b1] = [corner(m)?, corner(m + 1)?];
        let [s0, s1] = [field(m)?, field(m + 1)?];
        let q = rows.first().map_or(0, |r| r.len().saturating_sub(1)).max(d);
        let mut pts = Vec::with_capacity((ACROSS + 1) * (q + 1));
        for row in rows {
            pts.extend(raised(row, q)?);
        }
        pts.resize((ACROSS + 1) * (q + 1), [0.0, 0.0, 0.0, 1.0]);
        out.push(PatchMap {
            fixed: HomNet { p: ACROSS, q, pts },
            adds: edge_adds(
                [line([b0.x, b1.x])?, line([b0.y, b1.y])?],
                [line([s0.x, -s1.x])?, line([s0.y, -s1.y])?],
                d,
                q,
            )?,
        });
    }
    for m in 0..n {
        let (before, here, after) = (corner(m + n - 1)?, corner(m)?, corner(m + 1)?);
        let middle = |a: Point2, b: Point2| Point2::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5);
        let (low, high) = (middle(here, before), middle(here, after));
        let (sx, sy) = bilinear_quad([low.x, low.y], [high.x, high.y], [here.x, here.y])?;
        let (x, y) = (powers(&sx, d)?, powers(&sy, d)?);
        let adds = monomials(d).map(|(a, b)| {
            let f = product(&x, &y, a, b)?.elevate(d, d).map_err(algebra)?;
            Ok(f.coefficients().to_vec())
        });
        out.push(PatchMap {
            fixed: HomNet {
                p: d,
                q: d,
                pts: vec![[0.0, 0.0, 0.0, 1.0]; (d + 1) * (d + 1)],
            },
            adds: adds.collect::<Result<_, FillError>>()?,
        });
    }
    Ok(out)
}

/// The exponents of `x^a y^b` of degree at most `d`.
pub(crate) fn monomials(d: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..=d).flat_map(|t| (0..=t).rev().map(move |a| (a, t - a)))
}

/// The line from `ends[0]` at 0 to `ends[1]` at 1, along `v`.
pub(crate) fn line(ends: [f64; 2]) -> Result<Bernstein2, FillError> {
    Bernstein2::new(0, 1, ends.to_vec()).map_err(algebra)
}

/// `f^0` to `f^d`.
pub(crate) fn powers(f: &Bernstein2, d: usize) -> Result<Vec<Bernstein2>, FillError> {
    let mut out = vec![Bernstein2::constant(1.0)];
    for _ in 0..d {
        let next = out.last().ok_or(defect("a power"))?.mul(f);
        out.push(next.map_err(algebra)?);
    }
    Ok(out)
}

/// `x^a y^b` of two polynomials by their powers.
pub(crate) fn product(
    x: &[Bernstein2],
    y: &[Bernstein2],
    a: usize,
    b: usize,
) -> Result<Bernstein2, FillError> {
    let (Some(x), Some(y)) = (x.get(a), y.get(b)) else {
        return Err(defect("a monomial's power"));
    };
    x.mul(y).map_err(algebra)
}

/// What each monomial adds to a setback patch's net, of degree `q` along the side: nothing to
/// the round's rows, and to the last three the rows that give the patch at `u = 1` the
/// monomial's value, its derivative against the field `[dx, dy]` and its second one along it,
/// on the domain's side `[x, y]`.
#[allow(clippy::cast_precision_loss)] // a monomial's exponents, at most 9
fn edge_adds(
    [x, y]: [Bernstein2; 2],
    [dx, dy]: [Bernstein2; 2],
    d: usize,
    q: usize,
) -> Result<Vec<Vec<f64>>, FillError> {
    let (px, py) = (powers(&x, d)?, powers(&y, d)?);
    let [xx, xy, yy] = [dx.mul(&dx), dx.mul(&dy), dy.mul(&dy)];
    let (xx, xy, yy) = (
        xx.map_err(algebra)?,
        xy.map_err(algebra)?,
        yy.map_err(algebra)?,
    );
    let mut out = Vec::new();
    for (a, b) in monomials(d) {
        let (fa, fb) = (a as f64, b as f64);
        // a term's coefficient, the powers left, and the field's part
        let sum = |terms: &[(f64, usize, usize, &Bernstein2)]| -> Result<Bernstein2, FillError> {
            let mut s = Bernstein2::constant(0.0);
            for &(c, da, db, along) in terms {
                if let (Some(a), Some(b)) = (a.checked_sub(da), b.checked_sub(db)) {
                    let t = product(&px, &py, a, b)?.mul(along).map_err(algebra)?;
                    s = s.add_scaled(&t, c).map_err(algebra)?;
                }
            }
            s.elevate(0, q).map_err(algebra)
        };
        let value = sum(&[(1.0, 0, 0, &Bernstein2::constant(1.0))])?;
        let first = sum(&[(fa, 1, 0, &dx), (fb, 0, 1, &dy)])?;
        let second = sum(&[
            (fa * (fa - 1.0), 2, 0, &xx),
            (2.0 * fa * fb, 1, 1, &xy),
            (fb * (fb - 1.0), 0, 2, &yy),
        ])?;
        let mut add = vec![0.0; 3 * (q + 1)];
        for (slope, turn) in [(0.4, 0.05), (0.2, 0.0), (0.0, 0.0)] {
            let rows = value.coefficients().iter().zip(first.coefficients());
            let rows = rows.zip(second.coefficients());
            add.extend(rows.map(|((v, f), s)| v + slope * f + turn * s));
        }
        out.push(add);
    }
    Ok(out)
}

/// A homogeneous Bezier curve raised to degree `q`; a point stays one exactly.
fn raised(row: &[[f64; 4]], q: usize) -> Result<Vec<[f64; 4]>, FillError> {
    if let &[point] = row {
        return Ok(vec![point; q + 1]);
    }
    let net = HomNet {
        p: 0,
        q: row.len().saturating_sub(1),
        pts: row.to_vec(),
    };
    let (x, w) = net.polynomials()?;
    let up = |f: &Bernstein2| f.elevate(0, q).map_err(algebra);
    let (x, y, z, w) = (up(&x.x)?, up(&x.y)?, up(&x.z)?, up(&w)?);
    let columns = x.coefficients().iter().zip(y.coefficients());
    let columns = columns.zip(z.coefficients()).zip(w.coefficients());
    Ok(columns.map(|(((&x, &y), &z), &w)| [x, y, z, w]).collect())
}

/// The nets of the map of least bending energy whose patches' columns lie on the faces
/// (module docs); `None` where the conditions cannot be met, or leave nothing free.
fn fair(
    sides: &[FillSide],
    maps: &[PatchMap],
    tolerance: f64,
    work: &mut Work<'_>,
) -> Result<Option<Vec<HomNet>>, FillError> {
    let solve = |_| defect("the fill's equations");
    let count = maps.first().map_or(0, |m| m.adds.len());
    // the conditions: the coefficients are x's, then y's, then z's
    let (mut a, mut rhs) = (Vec::new(), Vec::new());
    for ((_, planes), map) in with_next(sides).zip(maps) {
        let [low, high] = planes;
        for (i, h) in column_places(map.fixed.q) {
            let plane = if h { high } else { low };
            for n in plane.normal.to_array() {
                a.extend(map.adds.iter().map(|add| n * add.get(i).unwrap_or(&0.0)));
            }
            rhs.push(plane.normal.dot(plane.point - Point3::ORIGIN));
        }
    }
    let size = rhs.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    work.products(solving(rhs.len(), 3 * count))?;
    let a = Matrix::from_row_major(rhs.len(), 3 * count, a).map_err(solve)?;
    let Some(AffineSolutions { origin, directions }) =
        affine_solutions(&a, &rhs, 1e-9 * (1.0 + size))
    else {
        return Ok(None);
    };
    if directions.is_empty() {
        return Ok(None);
    }
    let triangle = energy(maps, count, work)?;
    let k = directions.len();
    // the triangle's `count + 3` rows over each direction and the origin, for each coordinate;
    // then at most 12 rows on the walls for each side, and the least squares
    let wide = count + 3;
    work.products(
        count_of(&[3, wide, k + 1, count])
            .saturating_add(count_of(&[12, sides.len(), k + 1, 3, count]))
            .saturating_add(solving(3 * wide, k)),
    )?;
    let (mut m, mut r) = (Vec::new(), Vec::new());
    for c in 0..3 {
        let part =
            |x: &[f64]| -> Vec<f64> { x.iter().skip(c * count).take(count).copied().collect() };
        let origin = part(&origin);
        let directions: Vec<_> = directions.iter().map(|d| part(d)).collect();
        let dot = |row: &[f64], x: &[f64]| row.iter().zip(x).map(|(a, b)| a * b).sum::<f64>();
        for row in triangle.as_slice().chunks(count + 3) {
            m.extend(directions.iter().map(|d| dot(row, d)));
            r.push(-(dot(row, &origin) + row.get(count + c).unwrap_or(&0.0)));
        }
    }
    let (c, b) = wall_rows(sides, maps, count, &origin, &directions)?;
    let m = Matrix::from_row_major(r.len(), k, m).map_err(solve)?;
    let Some(least) = least_squares(&m, &r, 1e-12) else {
        return Ok(None);
    };
    // the least energy with the sides on the wall side of their rails (PF2073): where the
    // least of all meets the rows it is the answer (the programme's own start); else the
    // programme's, `|M t - r|^2` as `1/2 t' G t + g' t` with `G = M'M` and `g = -M'r`
    let met = c.chunks(k.max(1)).zip(&b).all(|(row, &b)| {
        let at: f64 = row.iter().zip(&least).map(|(a, t)| a * t).sum();
        at - b >= -graph::QP_TOL * (1.0 + b.abs())
    });
    let free = if met {
        least
    } else {
        work.products(count_of(&[r.len(), k, k + 1]))?;
        let (mut gm, mut g) = (vec![0.0; k * k], vec![0.0; k]);
        for (row, rr) in m.as_slice().chunks(k).zip(&r) {
            for ((gi, gmi), &ri) in g.iter_mut().zip(gm.chunks_mut(k)).zip(row) {
                *gi -= ri * rr;
                for (gij, &rj) in gmi.iter_mut().zip(row) {
                    *gij += ri * rj;
                }
            }
        }
        let gm = Matrix::from_row_major(k, k, gm).map_err(solve)?;
        let c = Matrix::from_row_major(b.len(), k, c).map_err(solve)?;
        let rows = DenseRows::new(&c, &b).ok_or(defect("the fill's wall rows"))?;
        match dual_qp_until(&gm, &g, &rows, graph::QP_TOL, work.budget, work.stop)
            .map_err(programme)?
            .outcome
        {
            QpOutcome::Solved(t) => t,
            QpOutcome::Infeasible { .. } | QpOutcome::NotDefinite => return Ok(None),
        }
    };
    let x = combine(origin, &directions, &free);
    let nets: Vec<HomNet> = maps.iter().map(|m| at(m, &x, count)).collect();
    let met = with_next(sides).zip(&nets).all(|((_, planes), net)| {
        column_places(net.q).all(|(i, h)| {
            let (Some(&[x, y, z, w]), [low, high]) = (net.pts.get(i), planes) else {
                return false;
            };
            let plane = if h { high } else { low };
            let off = Vec3::new(x, y, z) - (plane.point - Point3::ORIGIN) * w;
            off.dot(plane.normal).abs() <= 1e-3 * tolerance
        })
    });
    Ok(met.then_some(nets))
}

/// A round's rail on a face: a point of it, and the unit direction in the face across it
/// away from the round (toward the face's kept part).
#[derive(Debug, Clone, Copy)]
struct Rail {
    point: Point3,
    wall: Vec3,
}

impl Rail {
    /// How far `p` lies on the wall side of the rail's line.
    fn height(&self, p: Point3) -> f64 {
        (p - self.point).dot(self.wall)
    }

    /// Whether this rail and `other`, on one face, bound a convex corner of what the face
    /// keeps: each one's end on the other's wall side. On a reflex corner the face keeps either
    /// side's wall, not both, so neither rail bounds the fill there.
    fn convex_with(&self, other: &Rail) -> bool {
        other.height(self.point) > 0.0 && self.height(other.point) > 0.0
    }
}

/// Each side's rails: on its own face (its section's first column) and on the next side's
/// (its last). A rail runs along `toward`; the section leaves it toward the round's edge, so
/// the wall is the other way across it, in the face.
fn rails(sides: &[FillSide]) -> Result<Vec<[Rail; 2]>, FillError> {
    let euclid = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    sides
        .iter()
        .map(|s| {
            let toward = s.toward;
            let end = |cols: &mut dyn Iterator<Item = &[f64; 4]>| -> Result<Rail, FillError> {
                let on = cols.next().ok_or(defect("a section's column"))?;
                let point = euclid(on);
                // the section's next column off the rail, across it
                let off = cols
                    .map(|h| euclid(h) - point)
                    .map(|d| d - toward * d.dot(toward))
                    .find(|d| d.length() > 0.0)
                    .ok_or(defect("a section along its rail"))?;
                Ok(Rail {
                    point,
                    wall: -(off / off.length()),
                })
            };
            Ok([
                end(&mut s.section.iter())?,
                end(&mut s.section.iter().rev())?,
            ])
        })
        .collect()
}

/// The rows `C t >= b` over the free directions `t` (from `origin`) that keep every setback
/// patch's side columns from `F`, its last three rows' first and last points, on the wall side
/// of both rails on their face (PF2073): a rational patch with positive weights lies in the hull
/// of its net, so its side, on the face, stays clear of the rails' lines.
fn wall_rows(
    sides: &[FillSide],
    maps: &[PatchMap],
    count: usize,
    origin: &[f64],
    directions: &[Vec<f64>],
) -> Result<(Vec<f64>, Vec<f64>), FillError> {
    let rails = rails(sides)?;
    let n = sides.len();
    let rail = |m: usize, e: usize| rails.get(m % n).and_then(|r| r.get(e)).copied();
    let (mut c, mut b) = (Vec::new(), Vec::new());
    for (m, map) in maps.iter().take(n).enumerate() {
        let q = map.fixed.q;
        // on the side's own face: its rail there and the side before's; on the next: its own
        // and the next side's
        let low = [rail(m, 0), rail(m + n - 1, 1)];
        let high = [rail(m, 1), rail(m + 1, 0)];
        for i in ACROSS - 2..=ACROSS {
            for (column, walls) in [(0, low), (q, high)] {
                let at = i * (q + 1) + column;
                let h = map
                    .fixed
                    .pts
                    .get(at)
                    .ok_or(defect("a setback patch's net"))?;
                let [a, z] = walls.map(|r| r.ok_or(defect("a rail of the fill")));
                let (a, z) = (a?, z?);
                if !a.convex_with(&z) {
                    continue;
                }
                for r in [a, z] {
                    let wall = r.wall.to_array();
                    let add = |k: usize| map.adds.get(k).and_then(|a| a.get(at)).copied();
                    // the height's homogeneous part at `x`: sum over c of wall_c times the
                    // coordinate
                    let part = |x: &[f64]| -> f64 {
                        let mut s = 0.0;
                        for (cw, &w) in wall.iter().enumerate() {
                            for k in 0..count {
                                let xk = x.get(cw * count + k).copied().unwrap_or(0.0);
                                s += w * add(k).unwrap_or(0.0) * xk;
                            }
                        }
                        s
                    };
                    let fixed = wall.iter().zip(h).map(|(w, x)| w * x).sum::<f64>();
                    c.extend(directions.iter().map(|d| part(d)));
                    let base = r.wall.dot(r.point - Point3::ORIGIN);
                    b.push(h[3] * base - fixed - part(origin));
                }
            }
        }
    }
    Ok((c, b))
}

/// The places in a setback patch's net, of degree `q` along its side, that the conditions put
/// on a face: in its last three rows, the first three columns on the first (`false`), the last
/// three on the second.
fn column_places(q: usize) -> impl Iterator<Item = (usize, bool)> {
    (ACROSS - 2..=ACROSS).flat_map(move |i| {
        (0..3).flat_map(move |c| {
            let row = i * (q + 1);
            [(row + c, false), (row + q - c, true)]
        })
    })
}

/// A patch's net at the interior map's coefficients `x`.
fn at(map: &PatchMap, x: &[f64], count: usize) -> HomNet {
    let mut net = map.fixed.clone();
    for (c, x) in x.chunks(count).take(3).enumerate() {
        for (add, &x) in map.adds.iter().zip(x) {
            for (h, a) in net.pts.iter_mut().zip(add) {
                if let Some(h) = h.get_mut(c) {
                    *h += x * a;
                }
            }
        }
    }
    net
}

/// The bending energy's triangle: of a coordinate's coefficients, then the fixed nets' x, y and
/// z parts, each a column, so the energy of a coordinate is the squared length of the triangle
/// times them.
fn energy(maps: &[PatchMap], count: usize, work: &mut Work<'_>) -> Result<Matrix, FillError> {
    let mut rows = Vec::new();
    let places = GAUSS.len() * GAUSS.len();
    for map in maps {
        // six sums over the net for each column at each place
        work.products(count_of(&[6, places, map.fixed.pts.len(), count + 4]))?;
        let part = |c: usize| -> Vec<f64> {
            let h = map.fixed.pts.iter();
            h.map(|h| h.get(c).copied().unwrap_or(0.0)).collect()
        };
        let weights = part(3);
        let fixed = [part(0), part(1), part(2)];
        let columns: Vec<&[f64]> = map.adds.iter().chain(&fixed).map(Vec::as_slice).collect();
        for (u, wu) in GAUSS {
            let bu = basis(map.fixed.p, u);
            for (v, wv) in GAUSS {
                let bv = basis(map.fixed.q, v);
                let jets = Jets::new(&bu, &bv, &weights);
                let scale = (wu * wv).sqrt();
                let seconds: Vec<[f64; 3]> = columns.iter().map(|c| jets.second(c)).collect();
                for (k, s) in [scale, core::f64::consts::SQRT_2 * scale, scale]
                    .into_iter()
                    .enumerate()
                {
                    rows.extend(seconds.iter().map(|x| s * x.get(k).unwrap_or(&0.0)));
                }
            }
        }
    }
    let columns = count + 3;
    work.products(solving(rows.len() / columns, columns))?;
    let a = Matrix::from_row_major(rows.len() / columns, columns, rows)
        .map_err(|_| defect("the fill's bending energy"))?;
    triangular_factor(&a).ok_or(defect("the fill's bending energy"))
}

/// The Bernstein basis of degree `p` at `t` and its first two derivatives.
#[allow(clippy::cast_precision_loss)] // a patch's degree
pub(crate) fn basis(p: usize, t: f64) -> [Vec<f64>; 3] {
    // from degree d - 1 to d: a basis by t and 1 - t, a derivative by 1 and -1 times d
    let up = |b: &[f64], low: f64, high: f64| -> Vec<f64> {
        let left = core::iter::once(&0.0).chain(b);
        let here = b.iter().chain(core::iter::once(&0.0));
        left.zip(here).map(|(l, h)| high * l + low * h).collect()
    };
    let mut lower = [vec![], vec![], vec![1.0]];
    for _ in 0..p {
        let next = up(&lower[2], 1.0 - t, t);
        lower.rotate_left(1);
        lower[2] = next;
    }
    let d = p as f64;
    let first = if p >= 1 {
        up(&lower[1], -d, d)
    } else {
        vec![0.0; p + 1]
    };
    let second = if p >= 2 {
        up(&up(&lower[0], -1.0, 1.0), -d * (d - 1.0), d * (d - 1.0))
    } else {
        vec![0.0; p + 1]
    };
    let [.., value] = lower;
    [value, first, second]
}

/// A rational patch's second derivatives at a point as linear functions of one homogeneous
/// coordinate's net.
pub(crate) struct Jets {
    /// The products of the bases per control point: value, `u`, `v`, `uu`, `uv`, `vv`.
    bases: Vec<[f64; 6]>,
    /// The weight's value and derivatives.
    w: [f64; 6],
}

impl Jets {
    pub(crate) fn new(
        [u0, u1, u2]: &[Vec<f64>; 3],
        [v0, v1, v2]: &[Vec<f64>; 3],
        weights: &[f64],
    ) -> Self {
        let mut bases = Vec::with_capacity(u0.len() * v0.len());
        for ((u0, u1), u2) in u0.iter().zip(u1).zip(u2) {
            for ((v0, v1), v2) in v0.iter().zip(v1).zip(v2) {
                bases.push([u0 * v0, u1 * v0, u0 * v1, u2 * v0, u1 * v1, u0 * v2]);
            }
        }
        let w = sums(&bases, weights);
        Self { bases, w }
    }

    /// `R_uu`, `R_uv`, `R_vv` of the coordinate.
    pub(crate) fn second(&self, net: &[f64]) -> [f64; 3] {
        let [h, hu, hv, huu, huv, hvv] = sums(&self.bases, net);
        let [w, wu, wv, wuu, wuv, wvv] = self.w;
        let r = h / w;
        let ru = (hu - r * wu) / w;
        let rv = (hv - r * wv) / w;
        [
            (huu - 2.0 * ru * wu - r * wuu) / w,
            (huv - ru * wv - rv * wu - r * wuv) / w,
            (hvv - 2.0 * rv * wv - r * wvv) / w,
        ]
    }
}

fn sums(bases: &[[f64; 6]], net: &[f64]) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (b, x) in bases.iter().zip(net) {
        for (s, b) in out.iter_mut().zip(b) {
            *s += b * x;
        }
    }
    out
}

#[cfg(test)]
mod tests;
