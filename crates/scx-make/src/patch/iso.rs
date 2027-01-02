// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft geom `fill_iso.rs` (`iso_fill`: its one-patch, centre and ring
// layouts), the pin's general fill (pin 303f928276), which has no upstream.
// Changes: the sides are worked as `coons` works them (`looped`: exact forms in homogeneous
// coordinates, standard form, made compatible exactly), each patch's start is the shared
// Coons net, the rows' coefficients are `scx_forms::fill::basis::TensorBasis`'s and the
// normal equations `scx_num::ordered_solve::Normal`, the pin's (banded for one patch, the
// block solver for several); stations come from the caller's
// [`MatchedStationsFn`](super::StationsFn) at fractions of each side, each located on its
// side by its point; the result is a sheet of one face per patch with each side's distance
// certified (`span_bound`), as [`coons`](super::coons) and [`n_sided`](super::n_sided)
// give; the energy's integrals are `basis_jet`'s exact Gauss products. A side of several
// edges is joined in standard form (end weights 1) where the pin's `corner_scales` rescales
// the weights (a piece cut inside an arc's span has its knots moved off the pin's, row
// PF4900), and its sheet edges are cut at the joints on the sheet (`by_edge`) where the
// pin's `on_side` reads a station's edge.
//! The isoparametric fill through points (row PF1799), the pin's general fill
//! (`fill_iso::iso_fill`): tensor patches whose boundary rows are the sides exactly, their
//! insides least squares. The layout is chosen from the loop before any fill, as the pin's:
//!
//! - **One** ([`IsoLayout::One`]): four sides each starting at a corner (the loop turns by
//!   more than [`IsoSpec::corner_turn`] there): one patch on the unit square, side 0 along
//!   `v = 0`, 1 up `u = 1`, 2 back along `v = 1`, 3 down `u = 0`. Three sides each starting
//!   at a corner have no side 3: `u = 0` collapses to the loop's first corner (a pole, as a
//!   three-sided tensor patch must have; its face's edge there is collapsed).
//! - **Centre** ([`IsoLayout::Centre`]): five or more sides each starting at a corner: `N`
//!   patches about a centre. Each side is split at its middle `M_k`, a spoke runs from each
//!   middle to the centre `C` (the mean of the middles), and patch `k` has the corners
//!   `V_k, M_k, C, M_(k-1)`: the first half of side `k` along `v = 0`, spoke `k` up `u = 1`,
//!   spoke `k - 1` back along `v = 1`, the second half of side `k - 1` down `u = 0`. Spoke
//!   `k`'s space is the one patch `k` runs in along v and patch `k + 1` along u.
//! - **Ring** ([`IsoLayout::Ring`]): four sides with fewer than three corners among their
//!   vertices (a tube's end, given in four pieces): no corner of a patch where the loop runs
//!   straight on. Ring patch `k` has side `k` along `v = 0`, spoke `r_(k+1)` (from `P_(k+1)` to
//!   the inner corner `Q_(k+1)`) up `u = 1`, the inner side `i_k` (from `Q_k` to `Q_(k+1)`)
//!   back along `v = 1`, spoke `r_k` down `u = 0`; the inner patch has the corners
//!   `Q_0 ... Q_3` and `i_k` as its side `k`. `Q_k` starts half way from `P_k` to the
//!   centre. One space runs along the loop and the inner sides (holding each side and its
//!   reversal), one along the spokes.
//! - **Sides of several edges** (the pin's `loop_sides`): with three or more corners, a side
//!   runs from corner to corner, its edges in turn; each edge takes the share of the side's
//!   parameter its control polygon's length gives, the edges raised to one degree and joined
//!   at knots of that multiplicity (the pin's `side_curve`). Stations are spread on each
//!   edge's share of the side's (`ceil(count * share)`, at least two, the pin's
//!   `pieces_between`); the sheet's edges along the side are cut at the joints, so each edge
//!   given has its own border edges. A patch that creases across a knot (a crown
//!   moving the control points either side of a joint apart, or a side's own C0 knot, a
//!   rational arc's double knot) is refused ([`PatchUnsupported::Creased`], test 4 of the
//!   surface check on every patch, crowned or not), as the pin's stitch refuses its result
//!   (row PF1911).
//!
//! - **The start**: each patch the bilinearly blended Coons patch of its sides
//!   ([`super::coons`]'s net), spokes and inner sides starting straight, at degree at least
//!   two with points (a degree-one patch refined stays bilinear and follows no point) and at
//!   least one more than the continuity asked.
//! - **The inside**: with the loop's rows held, the other control points (each patch's
//!   inside, the spokes', the inner corners', each once) minimise, by least squares, the
//!   misfit to the conditions plus a vanishing multiple of the patches' fairing energy (the
//!   thin plate `S_uu^2 + 2 S_uv^2 + S_vv^2` plus, asked order `n >= 2`, the energy of order
//!   `n + 1`, each scaled to unit trace; its weight `scx_forms::fill::guide_regularization`,
//!   the pin's). G1 at a station: `n . c' = 0` for the cross derivative `c'` into the patch (`n`
//!   the face's normal there), and the weak rows `w . c' = s`, `t . c' = a` in its tangent
//!   plane (`w` the leave direction, `t = n x w`) holding the Coons start's own cross
//!   derivative turned into that plane, weighed [`HERMITE_WEIGHT`]. Within [`CLASH_SHARE`] of
//!   a corner whose two faces' tangent planes no one surface meets (a box's walls), a station
//!   is not held to the angle tolerance and its rows fade in over the next share by a
//!   smoothstep (the pin's `corner_orders`, `Asked`). Across a patch's own C0 knot lines
//!   (a side's break, a circle's quarter joint) the derivatives either side are held in the
//!   ratio of the crossing sides' speeds. Across each spoke (a curve two patches share) the
//!   two patches' derivatives away from it are opposed up to the linear gluing of a G1 join
//!   at an `N`-valent point (C. Loop, J. Peters, J. Hahn): `D_a + beta(t) D_b = alpha(t) L`,
//!   `alpha = 2 cos(2 pi / N) t` towards the centre (`N = 3` at a ring's inner corner), at a
//!   ring spoke's foot what the loop's two sides there ask ([`foot_gluing`]); where they crease
//!   out of the opening the first [`CLASH_SHARE`] of the spoke is not joined. G2 to G4 at a
//!   station whose face across gives its height jet ([`Jet`], row PF1848): the patch's
//!   linkage curve across the side (its partials of orders 2 ..= n into the patch, read on
//!   the frame `t = n x w`, `w`) holds the face's jet, each order `k` linearised about the
//!   last solution (the pin's `linkage_rows`), weighed by the span across to the power
//!   `k - 1` and faded in near a corner as G1 is, the order a corner allows read from the
//!   two faces' jets there (the pin's `corner_agreement`). Each point is a position row at
//!   its nearest point of the last solution, fitted again (Hoschek's parameter
//!   correction): [`ROUNDS`] rounds, or [`ROUNDS_PER_ORDER`] per order asked from G2.
//! - **Refinement**: the spans along u (or v) are halved while the normals at the stations of
//!   the sides running that way miss the faces' (or each other's across a spoke, clear of the
//!   inner corners) by more than the angle tolerance beyond the edge's own lean out of the
//!   face's tangent plane, or (from G2) a jump of order `k` measured clear of the corners
//!   ([`CORNER_SHARE`]) turns the normal by more than the angle tolerance over half the
//!   loop's size; both ways while a point is missed or a patch folds, and always
//!   both ways where patches share spaces (a uniform grid's middles added to every space);
//!   up to [`MAX_ISO_SPANS`] spans and [`MAX_BANDED_POINTS`] free points. A fill that then
//!   still misses the angle or a point, or folds, is refused ([`PatchUnsupported::IsoShort`]).
//!
//! **Work**: one unit a refinement, and one for each
//! [`PRODUCTS_A_UNIT`](scx_num::budget::PRODUCTS_A_UNIT) products of its equations: the fairing
//! energies, the normal equations of each round and their solve. They are charged by their sizes
//! before they are made, row by row, and the stop is asked with each charge.
//!
//! The boundary is exact by construction; each side's distance from its patches is certified
//! as the Coons patch's. The station angles decide refinement only: the joins of the faces
//! placed are proved on the result by the caller.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{
    Document, Draft, EdgeId, FaceId, FaceRecord, LoopRecord, RegionId, ShellRecord, VertexId,
    VertexRecord,
};
use scx_forms::fill::basis::{TensorBasis, Term};
use scx_forms::fill::linkage::{Jet, MAX_CONTINUITY};
use scx_num::binomial::binomial;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::ordered_solve::{Normal, SolveError};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{Ended, FitAim, FitError, fit_within};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::coons::{self as shared, Rows};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Flaw;
use scx_surface::certificate::SpanBound;

use super::coons::pair;
use super::matched::{Station as SideStation, StationsFn};
use super::n_sided::{edge_use, iso_edge};
use super::{
    ArcForm, H, MAX_FILL_POINTS, MatchedAcross, PatchError, PatchRefusal, PatchSide,
    PatchUnsupported, Pay, Side, defect, from_net, held, looped_paid, products, side_bound, target,
    unit,
};
use crate::Made;
use crate::error::{Defect, MakeError};
use crate::face::{Bound, face};

/// Most spans of the fill's space each way (the pin's `MAX_ISO_SPANS`).
pub const MAX_ISO_SPANS: usize = 64;
/// The least crown a fill takes (the pin's `fill::MIN_CROWN`).
pub const MIN_CROWN: f64 = -0.9;
/// The greatest crown a fill takes (the pin's `fill::MAX_CROWN`).
pub const MAX_CROWN: f64 = 3.0;
/// Most free control points one solve takes (the pin's `MAX_BANDED_POINTS`).
pub const MAX_BANDED_POINTS: usize = 6000;
/// Stations per span of a side (the pin's).
const STATIONS_PER_SPAN: usize = 6;
/// Stations per control point of a row (the pin's).
const STATIONS_PER_POINT: usize = 3;
/// Fewest stations on a side (the pin's).
const MIN_STATIONS: usize = 12;
/// The weak rows' weight against the G1 row (the pin's `HERMITE_WEIGHT`).
const HERMITE_WEIGHT: f64 = 0.05;
/// Rounds of solving with points, each relocating them (the pin's `ROUNDS`).
const ROUNDS: usize = 3;
/// Rounds of relinearising the rows of order two and up (and relocating the points) per
/// order asked above one: each order's right-hand side reads the lower derivatives of the
/// last solution (the pin's `ROUNDS_PER_ORDER`).
const ROUNDS_PER_ORDER: usize = 2;
/// The share of a side, from either of its corners, whose stations' jumps of order two and
/// up are not measured: at a corner the two sides' conditions meet and overdetermine the
/// fill (the pin's `CORNER_SHARE`).
const CORNER_SHARE: f64 = 0.1;
/// The share of a side near a clashing corner whose stations are not held, and over which
/// the rows fade back in (the pin's `CLASH_SHARE`); also the share of a spoke near an inner
/// corner whose angle is not held.
const CLASH_SHARE: f64 = 0.15;
/// The points a side the rim's plan is read at ([`rim_plan`]).
const PLAN_SAMPLES: usize = 8;
/// The fold check's grid (the pin's `FOLD_SAMPLES`).
const FOLD_SAMPLES: usize = 24;
/// The grid [`past_rim`] reads each patch on.
const PAST_SAMPLES: usize = 8;
/// The point search's first grid (the pin's `nearest` grid).
const NEAREST_GRID: usize = 24;
/// Six-point Gauss-Legendre nodes and weights on `[-1, 1]` (the pin's `GAUSS6`), to 15 digits: up to
/// 13 units in the last place off `scx_num::consts::GAUSS_LEGENDRE_6`. Kept apart because rounding
/// chooses the net where a ring's equations are nearly singular, and other digits choose another
/// (`scx-repair`'s `rims_of_one_or_two_arcs_read_their_edges_held_form`, its snow rim).
const GAUSS6: [(f64, f64); 6] = [
    (-0.932_469_514_203_152, 0.171_324_492_379_170),
    (-0.661_209_386_466_265, 0.360_761_573_048_139),
    (-0.238_619_186_083_197, 0.467_913_934_572_691),
    (0.238_619_186_083_197, 0.467_913_934_572_691),
    (0.661_209_386_466_265, 0.360_761_573_048_139),
    (0.932_469_514_203_152, 0.171_324_492_379_170),
];

/// What [`iso_fill`] is asked for besides its sides.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsoSpec<'a> {
    /// How far a point may be from the fill.
    pub tol: f64,
    /// How far (radians) the fill's normal may turn from a G1 face's at a station held.
    pub angle_tol: f64,
    /// How far (radians) the loop may turn at a vertex for it not to be a corner (the pin's
    /// `IsoSpec::corner_turn`).
    pub corner_turn: f64,
    /// Points the fill passes through, at most [`MAX_FILL_POINTS`].
    pub points: &'a [Point3],
    /// How full the middle is made: its inside control points moved out along the fill's
    /// normals by `crown` times the loop's size (the pin's `IsoSpec::crown`; 0 none). The
    /// caller keeps it in the pin's range, [`MIN_CROWN`] ..= [`MAX_CROWN`].
    pub crown: f64,
    /// The form a circle side is read in: [`ArcForm::Held`] where each side is a whole arc
    /// edge of a body (the pin's kernel fill reads the edge's held form),
    /// [`ArcForm::Pieces`] where the sides are pieces of a body's edges (that held form
    /// cut), else [`ArcForm::Exact`] (the pin's geometry-level fill, given `forms::curve`).
    pub arcs: ArcForm<'a>,
    /// A loop of fewer than three corners: the sides the ring's four start at, in the order
    /// given ([`ring_breaks`](super::ring_breaks), the loop's edges cut there); `None` where each
    /// side given is one of the four.
    pub ring: Option<[usize; 4]>,
}

/// How an isoparametric fill lays its patches (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IsoLayout {
    /// One patch on four sides, or on three about a pole (its side `u = 0` collapsed to the
    /// loop's first corner, the pin's three-sided patch).
    One,
    /// `N` patches about a centre, one per side.
    Centre,
    /// Four patches round the loop and one inside them.
    Ring,
}

impl IsoLayout {
    /// The layout of a loop whose edges start at a corner where `corners` says (the pin's
    /// choice in `iso_fill`), `None` where there is none here: with three or more corners
    /// the sides run from corner to corner (of one edge or several), one patch on three or
    /// four, patches about a centre on five or more; with fewer, a ring, on four edges or on
    /// four stretches of the loop starting at the edges `ring` ([`IsoSpec::ring`]).
    #[must_use]
    pub fn of(corners: &[bool], ring: Option<[usize; 4]>) -> Option<IsoLayout> {
        let in_order = |r: [usize; 4]| {
            let next = r.iter().cycle().skip(1);
            let back = r.iter().zip(next).filter(|(a, b)| b <= a).count();
            r.iter().all(|k| *k < corners.len()) && back == 1
        };
        match (corners.len(), corners.iter().filter(|c| **c).count()) {
            (_, 3 | 4) => Some(IsoLayout::One),
            (_, c) if c >= 5 => Some(IsoLayout::Centre),
            (4, _) if ring.is_none() => Some(IsoLayout::Ring),
            _ if ring.is_some_and(in_order) => Some(IsoLayout::Ring),
            _ => None,
        }
    }
}

/// What an isoparametric fill achieved at its stations and points (sampled: the joins are
/// proved by the caller on the faces placed; the points' distances are upper bounds, each a
/// point of the surface).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct IsoAchieved {
    /// The largest angle (radians) between the fill's normal and a G1 face's (or, across a
    /// spoke, between the two patches') at a station held to the tolerance: not those near a
    /// corner whose faces clash, nor on the freed part of a spoke from a crease of the rim
    /// ([`iso_fill`]).
    pub normal_deviation: f64,
    /// As `normal_deviation`, at every station.
    pub normal_deviation_all: f64,
    /// The largest angle by which a held station misses beyond the edge's own lean out of
    /// the face's tangent plane: what the angle tolerance holds.
    pub normal_excess: f64,
    /// The farthest point from the fill (0 with none).
    pub point_deviation: f64,
    /// `jumps[k]`, k = 2 ..= 4: the largest jump, clear of the loop's corners, of the k-th
    /// derivative of the linkage curves' height above the face across, per unit length of
    /// their foot (`(n . c^(k) - target) / |x_1|^k`, 1/length^(k-1)), at the stations asked
    /// order k or more: the normal curvature (k = 2), its rate of change (3) and that rate's
    /// (4). Zero below 2 (the pin's `Achieved::jumps`).
    pub jumps: [f64; MAX_CONTINUITY + 1],
}

/// An isoparametric fill's faces, its sides' certified distances and what it achieved.
#[derive(Debug, Clone, PartialEq)]
pub struct IsoFaces {
    /// One face per patch: the patch's for [`IsoLayout::One`]; patch `k` beside side `k`'s
    /// start for [`IsoLayout::Centre`]; the four ring patches, then the inner one, for
    /// [`IsoLayout::Ring`].
    pub faces: Vec<FaceId>,
    /// For each side in the order given, its edges in the sheet, from its start the loop's
    /// way: one, or for [`IsoLayout::Centre`] its two halves.
    pub borders: Vec<Vec<EdgeId>>,
    /// For each side in the order given, the proved bound of the distance between the curve
    /// and the patches' sides it is.
    pub sides: Vec<SpanBound>,
    /// The layout taken.
    pub layout: IsoLayout,
    /// What the fill achieved.
    pub achieved: IsoAchieved,
    /// Spans each way (of every space, where patches share them).
    pub spans: [usize; 2],
}

/// The pin's general fill of the loop `sides` (module docs): a sheet on them, through
/// `spec.points`, G1 to the face at each station `stations(k, ts)` gives with an `across`
/// (G0 where none). `stations(k, ts)` samples side `k` at the fractions `ts` of it, run the
/// loop's way from where side `k - 1` ends; each station is placed on the side by its point.
///
/// The patches join G1 across the curves they share, with one exception: at a ring's corner
/// between two faces that clash, and at one with no face on a side where the rim creases (by
/// more than `spec.tol`, or than its points' rounding where neither a point nor a face is asked)
/// out of every plane the shared curve could leave in, the first 0.15 of
/// that curve from the rim is left free. The angle there is not held to
/// `spec.angle_tol` and is no part of [`IsoAchieved::normal_deviation`];
/// [`IsoAchieved::normal_deviation_all`] has it.
///
/// # Errors
///
/// [`PatchRefusal::MatchSpec`] for a tolerance not a positive number;
/// [`PatchRefusal::MatchPoints`] for more than [`MAX_FILL_POINTS`] points or one not finite;
/// [`PatchRefusal::Neighbour`] for a side whose stations are not as many as asked or not
/// finite; [`PatchUnsupported::IsoLayout`] for a loop with no layout here;
/// [`PatchUnsupported::IsoShort`] where no space up to [`MAX_ISO_SPANS`] spans meets the
/// angle, the points and unfolded patches; [`PatchUnsupported::IsoStrays`] where a sample of
/// a ring with no face across and no point, read before any crown, stands past its rim (a
/// ring that passes is not proved to stay within it); [`PatchUnsupported::IsoRimCorner`] at a ring's corner
/// between walls standing up from it; [`PatchUnsupported::IsoSingular`] where a space's
/// solve is singular or not finite, or, through points, would be near it: a freed crease on
/// a rim with a side of several edges; as [`super::coons`] for the sides; what
/// `stations` returns; [`PatchError::Exhausted`] and [`PatchError::Stopped`].
pub fn iso_fill(
    sides: &[PatchSide],
    stations: &mut StationsFn<'_>,
    spec: &IsoSpec<'_>,
    cx: &mut Cx<'_>,
) -> Result<Made<IsoFaces>, PatchError> {
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = iso_within(sides, stations, spec, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`iso_fill`] under the caller's `budget`.
fn iso_within(
    sides: &[PatchSide],
    stations: &mut StationsFn<'_>,
    spec: &IsoSpec<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<IsoFaces>, PatchError> {
    let positive = |x: f64| x.is_finite() && x > 0.0;
    if !(positive(spec.tol)
        && positive(spec.angle_tol)
        && spec.corner_turn.is_finite()
        && spec.corner_turn >= 0.0)
    {
        return Err(PatchError::Refused(PatchRefusal::MatchSpec));
    }
    if spec.points.len() > MAX_FILL_POINTS
        || spec
            .points
            .iter()
            .any(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
    {
        return Err(PatchError::Refused(PatchRefusal::MatchPoints {
            given: spec.points.len(),
        }));
    }
    let stop = cx.stop;
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    // Everything up to the first space reads each side a fixed number of times.
    let mut pay = |units: usize| {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(units as u64).map_err(PatchError::Exhausted)
    };
    let work = looped_paid(sides, zone, spec.arcs, false, &mut pay)?;
    let n = work.len();
    // The layout, from the loop alone (the pin's `loop_sides`): a corner where side k starts
    // is a turn of more than the corner turn.
    let turn = fmath::cos(spec.corner_turn);
    let mut corner = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(a), Some(b)) = (work.get((k + n - 1) % n), work.get(k)) else {
            return Err(defect("a corner's sides"));
        };
        pay(1)?;
        let (d0, d1) = (on_work(a, 1.0)?.1, on_work(b, 0.0)?.1);
        let is_corner = match (d0.normalized(), d1.normalized()) {
            (Some(x), Some(y)) => x.as_vec().dot(y.as_vec()) < turn,
            _ => true,
        };
        corner.push(is_corner);
    }
    let Some(layout) = IsoLayout::of(&corner, spec.ring) else {
        return Err(PatchError::Unsupported(PatchUnsupported::IsoLayout {
            sides: n,
            corners: corner.iter().filter(|c| **c).count(),
        }));
    };
    // The highest continuity asked, from each side's middle (a side's continuity is one
    // along it): G1 with a face across, the jet's order with one.
    let mut order = 0usize;
    for k in 0..n {
        pay(1)?;
        if let Some(Some(a)) = read(stations, k, &[0.5])?.first().map(|s| s.1) {
            order = order.max(asked(&a));
        }
    }
    // The layout's sides: from corner to corner, of one edge or several.
    pay(n)?;
    let mut shares = loop_sides(&work, &corner, spec.ring);
    // A ring asked for its rim alone.
    let plain = layout == IsoLayout::Ring && order == 0 && spec.points.is_empty();
    if plain {
        // Each halving from an eighth to the finest reads every edge once.
        pay(4 * n)?;
        for side in &mut shares {
            on_breaks(side);
        }
    }
    let lw = shares
        .iter()
        .map(|side| {
            pay(side.len())?;
            side_curve(&work, side)
        })
        .collect::<Result<Vec<_>, _>>()?;
    // perf: one certified fit for each side of a ring (row PF7479); the solve it spares has
    // up to three times the spans.
    let lw = if layout == IsoLayout::Ring {
        lw.into_iter()
            .map(|side| evened(side, (EVEN_SHARE * spec.tol).min(0.5 * zone), budget, stop))
            .collect::<Result<Vec<_>, _>>()?
    } else {
        lw
    };
    let degree = (order + 1).max(if spec.points.is_empty() { 1 } else { 2 });
    // The loop's size: the diagonal of its sides' control points' box (the pin's).
    let size = loop_size(&work);
    // The corners' agreement, read at the sides' ends: a side's first edge's start and its
    // last edge's end.
    let (corners, faces) = {
        let mut ends = |k: usize, ts: &[f64]| -> Result<Vec<SideStation>, PatchError> {
            let chain = shares.get(k).ok_or(defect("a side's edges"))?;
            let mut out = Vec::with_capacity(ts.len());
            for &t in ts {
                let (sh, x) = if t <= 0.0 {
                    (chain.first(), 0.0)
                } else if t >= 1.0 {
                    (chain.last(), 1.0)
                } else {
                    return Err(defect("a side's end"));
                };
                let sh = sh.ok_or(defect("a side's edge"))?;
                out.extend(stations(sh.edge, &[x])?);
            }
            Ok(out)
        };
        corner_orders(&lw, &mut ends, size, spec.angle_tol)?
    };
    // With no face across, a ring freed at a crease lies over its rim's plan.
    let plan = if layout == IsoLayout::Ring && order == 0 {
        rim_plan(&lw, budget, stop)?
    } else {
        None
    };
    let mut extra: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
    let mut spans = [1usize; 2];
    loop {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(1).map_err(PatchError::Exhausted)?;
        let quilt = Quilt::new(layout, &lw, &extra, degree, spec, &faces)?;
        let shared = !quilt.seams.is_empty();
        let freed = quilt.seams.iter().any(|s| s.crease);
        // A side of several edges has a full knot at each joint, wherever that falls, and a freed
        // crease asks for spans of an eighth: beside a joint they leave a sliver, whose energy
        // sets the scale of the whole fairing. The solve is singular then, or it passes for
        // regular with an answer that rounding chose, and rolls over or bulges on a clean body.
        // Its answers cannot be told apart, so none is given (row PF11841).
        if freed && order == 0 && !spec.points.is_empty() && shares.iter().any(|s| s.len() > 1) {
            return Err(PatchError::Unsupported(PatchUnsupported::IsoSingular));
        }
        let mut pay = |units: usize| {
            stop.check().map_err(|_| PatchError::Stopped)?;
            budget.charge(units as u64).map_err(PatchError::Exhausted)
        };
        let at = placed(
            sides, &work, &lw, &shares, &quilt, stations, &corners, &mut pay,
        )?;
        let fewest = |d: usize| {
            quilt
                .patches
                .iter()
                .filter_map(|p| p.counts.get(d).copied())
                .min()
                .unwrap_or(0)
        };
        let creased = quilt.crease_reaches_the_seam();
        let cramped = [fewest(0), fewest(1)].map(|c| c < 2 * (order + 1) || creased);
        if cramped.iter().any(|c| *c) && refinable(spans, cramped, shared, quilt.unknowns) {
            halve(&mut extra, &mut spans, &quilt, cramped);
            continue;
        }
        let mut meter = scx_num::budget::Meter::new(budget, stop);
        let (quilt, achieved, along) = solve(quilt, &at, spec, &mut |n| meter.charge(n))?;
        let folded = quilt.patches.iter().any(folds)
            || ((freed || plain) && plan.is_some_and(|up| turned_over(&quilt, up, spec.angle_tol)));
        let mut wanted = along.missing(order, size, spec.angle_tol);
        if folded || achieved.point_deviation > spec.tol {
            wanted = [true; 2];
        }
        // The tangent plane, the points and unfolded patches are what a fill must have; the
        // orders above G1 are held as tightly as the finest space allows, and reported.
        let must = !folded
            && achieved.point_deviation <= spec.tol
            && along.angle.iter().all(|a| *a <= spec.angle_tol);
        let refine = refinable(spans, wanted, shared, quilt.unknowns);
        if !wanted.iter().any(|w| *w) || (must && !refine) {
            // A ring with no face across and no point has nothing to pull it off its rim. Read
            // before the crown, which does.
            if plain {
                let past = past_rim(&quilt, &lw, budget, stop)?;
                if past > spec.tol.max(spec.angle_tol * size) {
                    return Err(PatchError::Unsupported(PatchUnsupported::IsoStrays {
                        past,
                    }));
                }
            }
            let (quilt, achieved) = if spec.crown == 0.0 {
                (quilt, achieved)
            } else {
                let quilt = crowned(quilt, &at, spec.crown, size)?;
                let located: Vec<_> = spec.points.iter().map(|p| nearest(&quilt, *p)).collect();
                let count = spoke_count(&quilt);
                let (achieved, _) = measure(&quilt, &at, spec.points, &located, count)?;
                if achieved.point_deviation > spec.tol {
                    return Err(PatchError::Refused(PatchRefusal::CrownMissesPoints {
                        points: achieved.point_deviation,
                    }));
                }
                (quilt, achieved)
            };
            return finished(
                &quilt, &work, &lw, &shares, achieved, spans, cx, budget, stop,
            );
        }
        if !refine {
            return Err(PatchError::Unsupported(PatchUnsupported::IsoShort {
                angle: achieved.normal_excess,
                points: achieved.point_deviation,
                folded,
            }));
        }
        halve(&mut extra, &mut spans, &quilt, wanted);
    }
}

/// The sheet on the finished quilt and its sides' certified distances, each given side's
/// (`work`, one edge of the loop) on the patches of the layout's side (`sides`) it lies on.
#[expect(
    clippy::too_many_arguments,
    reason = "the fill's parts, each read once"
)]
fn finished(
    quilt: &Quilt,
    work: &[Side],
    sides: &[Side],
    shares: &[Vec<Share>],
    achieved: IsoAchieved,
    spans: [usize; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<IsoFaces>, PatchError> {
    let surfaces = quilt
        .patches
        .iter()
        .map(Patch::surface)
        .collect::<Result<Vec<_>, _>>()?;
    // The pin's stitch refuses a sheet whose surface creases across a knot (its check's test
    // 4, "a G1 or C0 discontinuity across a knot value", row PF1911): a crown moving the
    // control points either side of a joint apart, or of a side's own C0 knot (a rational
    // arc's double knot).
    // perf: test 4 on every patch, instructions per G1 patch_edges before and after: the split
    // box top (its joint a full knot, read) 1.4920e8 and 1.4909e8, the split hexagon 4.7243e8
    // and 4.7244e8, the box top and the cylinder end ring (no full knot) +1.4e3 and +8.0e3:
    // within the runs' noise.
    let mut read_smooth = false;
    for s in &surfaces {
        match scx_surface::crease(s) {
            Some(Flaw::Crease { axis, knot }) => {
                return Err(PatchError::Unsupported(PatchUnsupported::Creased {
                    axis,
                    knot,
                }));
            }
            Some(_) => return Err(defect("test 4's flaw")),
            None => read_smooth |= has_full_knot(s),
        }
    }
    if read_smooth {
        // Owed::SurfaceHealth: read smooth by test 4's samples, as the pin's
        // CalculateContinuities reads it.
        cx.scratch.owe(Owed::SurfaceHealth, None);
    }
    let accuracy = target(*cx.doc)?;
    let surface = |k: usize| surfaces.get(k).ok_or(defect("a patch's surface"));
    let n = sides.len();
    // Each edge's distance from the patches it runs beside: the worst of its pieces'.
    let mut bounds: Vec<Option<SpanBound>> = vec![None; work.len()];
    for (k, chain) in shares.iter().enumerate() {
        for run in side_runs(quilt, n, k)? {
            for sh in chain {
                let (lo, hi) = (sh.at[0].max(run.range[0]), sh.at[1].min(run.range[1]));
                if lo >= hi {
                    continue;
                }
                let edge = work.get(sh.edge).ok_or(defect("a side's edge"))?;
                let bound = side_bound(
                    surface(run.patch)?,
                    edge,
                    [sh.on_edge(lo), sh.on_edge(hi)],
                    [run.uv_at(lo), run.uv_at(hi)],
                    accuracy,
                    budget,
                    stop,
                )?;
                let slot = bounds.get_mut(sh.edge).ok_or(defect("an edge's bound"))?;
                *slot = Some(slot.map_or(bound, |b| super::worse(b, bound)));
            }
        }
    }
    let bounds = bounds
        .into_iter()
        .map(|b| b.ok_or(defect("an edge on no patch")))
        .collect::<Result<Vec<_>, _>>()?;
    let (body, faces, borders) = match quilt.layout {
        IsoLayout::One => {
            let surface = surfaces
                .into_iter()
                .next()
                .ok_or(defect("one patch's surface"))?;
            let domain = surface.domain();
            let made = face(&held(surface), &Bound::Box(domain), cx)?;
            let borders = one_borders(&made.body, sides)?;
            (made.body, vec![made.faces], borders)
        }
        IsoLayout::Ring => ring_sheet(&surfaces, *cx.doc)?,
        IsoLayout::Centre => centre_sheet(&surfaces, *cx.doc)?,
    };
    let (body, borders) = by_edge(body, &borders, quilt, sides, shares, *cx.doc)?;
    Ok(Made {
        body,
        faces: IsoFaces {
            faces,
            borders,
            sides: bounds,
            layout: quilt.layout,
            achieved,
            spans,
        },
    })
}

/// The sheet's border edges by given side (one edge of the loop), from the edges by side of
/// the layout (`borders`, each run's in turn): a side of several edges has its sheet edges
/// cut where its edges meet ([`Draft::split_edge`], on the sheet edge's own curve at its
/// point nearest the joint), each piece the given side's it lies along.
fn by_edge(
    body: scx_brep::Brep,
    borders: &[Vec<EdgeId>],
    quilt: &Quilt,
    sides: &[Side],
    shares: &[Vec<Share>],
    doc: Document,
) -> Result<(scx_brep::Brep, Vec<Vec<EdgeId>>), PatchError> {
    let count = shares.iter().map(Vec::len).sum::<usize>();
    if shares.iter().all(|c| c.len() == 1) {
        // Each side one edge: the side's edges are the edge's, in the given order.
        let mut out = vec![Vec::new(); count];
        for (chain, edges) in shares.iter().zip(borders) {
            for sh in chain {
                out.get_mut(sh.edge)
                    .ok_or(defect("an edge's borders"))?
                    .clone_from(edges);
            }
        }
        return Ok((body, out));
    }
    let n = sides.len();
    let mut draft = body.edit();
    // Each sheet edge of the layout's sides with the range of the side it runs, in turn.
    let mut pieces: Vec<Vec<(EdgeId, [f64; 2])>> = Vec::with_capacity(n);
    for (k, (chain, edges)) in shares.iter().zip(borders).enumerate() {
        let side = sides.get(k).ok_or(defect("a side"))?;
        let runs = side_runs(quilt, n, k)?;
        if runs.len() != edges.len() {
            return Err(defect("a side's runs and edges"));
        }
        let mut cut = Vec::new();
        for (run, &e) in runs.iter().zip(edges) {
            let [lo, hi] = run.range;
            let joints: Vec<f64> = chain
                .iter()
                .map(|sh| sh.at[1])
                .filter(|g| lo < *g && *g < hi)
                .collect();
            if joints.is_empty() {
                cut.push((e, [lo, hi]));
                continue;
            }
            let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
                draft.edge(e).and_then(|g| g.shape().cloned())
            else {
                return Err(defect("a side's sheet edge"));
            };
            let given = PatchSide::new(curve, interval);
            let start = on_work(side, lo)?.0;
            let forward = given.curve.point(interval.min()).distance(start)
                <= given.curve.point(interval.max()).distance(start);
            let mut ts = Vec::with_capacity(joints.len());
            for &g in &joints {
                let f = fraction(&given, forward, on_work(side, g)?.0, (g - lo) / (hi - lo));
                ts.push(interval.min() + (interval.max() - interval.min()) * f);
            }
            ts.sort_by(f64::total_cmp);
            let mut along = Vec::with_capacity(ts.len() + 1);
            let mut at = e;
            for t in ts {
                along.push(at);
                at = draft
                    .split_edge(at, t)
                    .map_err(|_| defect("a side's sheet edge cut at a joint"))?
                    .1;
            }
            along.push(at);
            if !forward {
                along.reverse();
            }
            let ends: Vec<f64> = core::iter::once(lo)
                .chain(joints.iter().copied())
                .chain(core::iter::once(hi))
                .collect();
            for (x, w) in along.into_iter().zip(ends.windows(2)) {
                let [a, b] = w else {
                    return Err(defect("a piece's ends"));
                };
                cut.push((x, [*a, *b]));
            }
        }
        pieces.push(cut);
    }
    let body = finish_sheet(draft, doc)?;
    let mut out = vec![Vec::new(); count];
    for (chain, cut) in shares.iter().zip(&pieces) {
        for sh in chain {
            let mine = cut
                .iter()
                .filter(|(_, [a, b])| {
                    let m = 0.5 * (a + b);
                    sh.at[0] < m && m < sh.at[1]
                })
                .map(|(e, _)| *e);
            out.get_mut(sh.edge)
                .ok_or(defect("an edge's borders"))?
                .extend(mine);
        }
    }
    Ok((body, out))
}

/// One patch's face's edges by side: the edge whose ends are side `k`'s corners.
fn one_borders(body: &scx_brep::Brep, work: &[Side]) -> Result<Vec<Vec<EdgeId>>, PatchError> {
    let mut out = Vec::with_capacity(work.len());
    for side in work {
        let [a, b] = [0.0, 1.0].map(|s| on_work(side, s).map(|x| x.0));
        let (a, b) = (a?, b?);
        let near = |v: VertexId, q: Point3| {
            body.vertex(v)
                .is_some_and(|x| x.point().distance(q) <= 1e-9 * (1.0 + q.to_vec().length()))
        };
        let found = body
            .edges()
            .find(|e| {
                let [p, q] = e.ends();
                (near(p, a) && near(q, b)) || (near(p, b) && near(q, a))
            })
            .ok_or(defect("a side's edge"))?;
        out.push(vec![found.id()]);
    }
    Ok(out)
}

/// A new draft with its one shell, and a vertex adder.
fn sheet_draft() -> Result<(Draft, scx_brep::ShellId), PatchError> {
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    Ok((draft, shell))
}

fn vertex(draft: &mut Draft, p: Point3) -> Result<VertexId, PatchError> {
    Ok(draft
        .add_vertex(VertexRecord::new(p))
        .map_err(MakeError::from)?)
}

fn corner_of(s: &NurbsSurface<3>, uv: [f64; 2]) -> Result<Point3, PatchError> {
    let side = uv.map(|x| {
        if x >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    });
    let [x, y, z] = s.point(uv, side).map_err(PatchError::Surface)?;
    Ok(Point3::new(x, y, z))
}

fn finish_sheet(draft: Draft, doc: Document) -> Result<scx_brep::Brep, PatchError> {
    match draft.finish(&doc) {
        Ok((body, _)) => Ok(body),
        Err(un) => Err(MakeError::Defect(Defect::Finish(un.cause)).into()),
    }
}

/// A sheet's body, its faces and each side's edges in it.
type SheetParts = (scx_brep::Brep, Vec<FaceId>, Vec<Vec<EdgeId>>);

/// The ring's sheet (module docs): ring patch `k`'s face bounded by side `k`, spoke
/// `r_(k+1)`, inner side `i_k` and spoke `r_k`; the inner face by `i_0 ... i_3`.
fn ring_sheet(surfaces: &[NurbsSurface<3>], doc: Document) -> Result<SheetParts, PatchError> {
    let (mut draft, shell) = sheet_draft()?;
    let s = |k: usize| surfaces.get(k % 4).ok_or(defect("a ring patch"));
    let mut ps = Vec::with_capacity(4);
    let mut qs = Vec::with_capacity(4);
    for k in 0..4 {
        ps.push(vertex(&mut draft, corner_of(s(k)?, [0.0, 0.0])?)?);
        qs.push(vertex(&mut draft, corner_of(s(k)?, [0.0, 1.0])?)?);
    }
    let at = |v: &[VertexId], k: usize| v.get(k % 4).copied().ok_or(defect("a ring vertex"));
    let (mut loop_edges, mut spokes, mut inner) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..4 {
        let this = s(k)?;
        loop_edges.push(iso_edge(
            &mut draft,
            this,
            ParamAxis::V,
            0.0,
            [at(&ps, k)?, at(&ps, k + 1)?],
        )?);
        spokes.push(iso_edge(
            &mut draft,
            this,
            ParamAxis::U,
            0.0,
            [at(&ps, k)?, at(&qs, k)?],
        )?);
        inner.push(iso_edge(
            &mut draft,
            this,
            ParamAxis::V,
            1.0,
            [at(&qs, k)?, at(&qs, k + 1)?],
        )?);
    }
    let e = |v: &[EdgeId], k: usize| v.get(k % 4).copied().ok_or(defect("a ring edge"));
    let mut faces = Vec::with_capacity(5);
    for k in 0..4 {
        let uses = vec![
            edge_use(e(&loop_edges, k)?, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
            edge_use(e(&spokes, k + 1)?, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
            edge_use(e(&inner, k)?, Sense::Reversed, [0.0, 1.0], [1.0, 0.0])?,
            edge_use(e(&spokes, k)?, Sense::Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let record = FaceRecord::new(
            held(s(k)?.clone()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        );
        faces.push(draft.add_face(record).map_err(MakeError::from)?);
    }
    // The inner patch: `i_k` is its side k, run Q_k to Q_(k+1) as the loop runs.
    let middle = surfaces.get(4).ok_or(defect("the inner patch"))?;
    let uses = vec![
        edge_use(e(&inner, 0)?, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
        edge_use(e(&inner, 1)?, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
        edge_use(e(&inner, 2)?, Sense::Forward, [1.0, 1.0], [-1.0, 0.0])?,
        edge_use(e(&inner, 3)?, Sense::Forward, [0.0, 1.0], [0.0, -1.0])?,
    ];
    let record = FaceRecord::new(
        held(middle.clone()),
        [shell, shell],
        vec![LoopRecord::new(uses)],
    );
    faces.push(draft.add_face(record).map_err(MakeError::from)?);
    let body = finish_sheet(draft, doc)?;
    Ok((
        body,
        faces,
        loop_edges.into_iter().map(|x| vec![x]).collect(),
    ))
}

/// The centre layout's sheet (module docs): patch `k`'s face bounded by the first half of
/// side `k`, spoke `k`, spoke `k - 1` and the second half of side `k - 1`.
fn centre_sheet(surfaces: &[NurbsSurface<3>], doc: Document) -> Result<SheetParts, PatchError> {
    let n = surfaces.len();
    let (mut draft, shell) = sheet_draft()?;
    let s = |k: usize| {
        surfaces
            .get(k % n)
            .ok_or(defect("a patch about the centre"))
    };
    let c = vertex(&mut draft, corner_of(s(0)?, [1.0, 1.0])?)?;
    let mut vs = Vec::with_capacity(n);
    let mut ms = Vec::with_capacity(n);
    for k in 0..n {
        vs.push(vertex(&mut draft, corner_of(s(k)?, [0.0, 0.0])?)?);
        ms.push(vertex(&mut draft, corner_of(s(k)?, [1.0, 0.0])?)?);
    }
    let at = |v: &[VertexId], k: usize| v.get(k % n).copied().ok_or(defect("a vertex"));
    let (mut first, mut second, mut spokes) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..n {
        first.push(iso_edge(
            &mut draft,
            s(k)?,
            ParamAxis::V,
            0.0,
            [at(&vs, k)?, at(&ms, k)?],
        )?);
        // Side k's second half is patch k + 1's u = 0 side, from V_(k+1) up to M_k.
        second.push(iso_edge(
            &mut draft,
            s(k + 1)?,
            ParamAxis::U,
            0.0,
            [at(&vs, k + 1)?, at(&ms, k)?],
        )?);
        spokes.push(iso_edge(
            &mut draft,
            s(k)?,
            ParamAxis::U,
            1.0,
            [at(&ms, k)?, c],
        )?);
    }
    let e = |v: &[EdgeId], k: usize| v.get(k % n).copied().ok_or(defect("an edge"));
    let mut faces = Vec::with_capacity(n);
    for k in 0..n {
        let prev = k + n - 1;
        let uses = vec![
            edge_use(e(&first, k)?, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
            edge_use(e(&spokes, k)?, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
            edge_use(e(&spokes, prev)?, Sense::Reversed, [0.0, 1.0], [1.0, 0.0])?,
            edge_use(e(&second, prev)?, Sense::Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let record = FaceRecord::new(
            held(s(k)?.clone()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        );
        faces.push(draft.add_face(record).map_err(MakeError::from)?);
    }
    let body = finish_sheet(draft, doc)?;
    let borders = (0..n)
        .map(|k| Ok(vec![e(&first, k)?, e(&second, k)?]))
        .collect::<Result<_, PatchError>>()?;
    Ok((body, faces, borders))
}

/// Side `k`'s stations at `ts`: each one's point and face across, refused where not as many
/// as asked or not finite.
fn read(
    stations: &mut StationsFn<'_>,
    k: usize,
    ts: &[f64],
) -> Result<Vec<(Point3, Option<MatchedAcross>)>, PatchError> {
    let got = stations(k, ts)?;
    let finite = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    if got.len() != ts.len()
        || got.iter().any(|s| {
            !finite(s.point.to_vec())
                || s.across.is_some_and(|a| {
                    !(finite(a.leave)
                        && finite(a.normal)
                        && a.jet.is_none_or(|j| {
                            (2..=MAX_CONTINUITY).contains(&j.order) && j.is_finite()
                        }))
                })
        })
    {
        return Err(PatchError::Refused(PatchRefusal::Neighbour(k)));
    }
    Ok(got.into_iter().map(|s| (s.point, s.across)).collect())
}

/// A loop edge's share of a side of the layout (the pin's `SidePiece`): edge `edge` (a given
/// side) over the side's working parameters `at`, its own working parameter running from 0
/// to 1 over them.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Share {
    edge: usize,
    at: [f64; 2],
}

impl Share {
    /// The edge's working parameter at the side's `g`.
    fn on_edge(&self, g: f64) -> f64 {
        let [a, b] = self.at;
        if g <= a {
            0.0
        } else if g >= b {
            1.0
        } else {
            (g - a) / (b - a)
        }
    }
}

/// A ring side's edges with their joints on the breaks its refinement makes: each at the nearest
/// multiple of an eighth, or of the first finer half that keeps them apart; left where they are
/// when the finest does not. A joint is a full knot of the side, and a break beside it leaves a
/// sliver of a span. A sliver's bending energy, the cube of how much shorter it is, then sets the
/// scale of the whole fairing, and the solve is singular or has an answer that rounding chose
/// (rows PF11841 and PF12183). The side is the same curve wherever its joints stand; only its
/// speed on an edge changes.
fn on_breaks(side: &mut [Share]) {
    let mut cells = 8.0;
    while cells <= MAX_ISO_SPANS as f64 {
        let on = |x: f64| (x * cells).round() / cells;
        if side.iter().all(|sh| on(sh.at[0]) < on(sh.at[1])) {
            for sh in side {
                sh.at = sh.at.map(on);
            }
            return;
        }
        cells *= 2.0;
    }
}

/// The layout's sides from the loop's edges (the pin's `loop_sides`): where three or more
/// edges start at a corner (`corner[k]`), each side runs from a corner to the next, its edges
/// laid on it in turn by their control polygons' lengths (any positive measure keeps the
/// side exact; this keeps its speed near the edges' own); else the four stretches starting at
/// the edges `ring`, laid so too, or each edge a side.
fn loop_sides(work: &[Side], corner: &[bool], ring: Option<[usize; 4]>) -> Vec<Vec<Share>> {
    let n = work.len();
    let mut corners: Vec<usize> = (0..n)
        .filter(|k| corner.get(*k).copied().unwrap_or(true))
        .collect();
    if corners.len() < 3 {
        corners = ring.map_or_else(|| (0..n).collect(), |r| r.to_vec());
    }
    let length = |k: usize| {
        work.get(k)
            .map_or(0.0, |s| {
                s.rail
                    .points()
                    .windows(2)
                    .map(|w| match w {
                        [a, b] => Point3::from_array(*a).distance(Point3::from_array(*b)),
                        _ => 0.0,
                    })
                    .sum::<f64>()
            })
            .max(f64::MIN_POSITIVE)
    };
    let mut sides = Vec::with_capacity(corners.len());
    for (c, &first) in corners.iter().enumerate() {
        let next = corners
            .get((c + 1) % corners.len())
            .copied()
            .unwrap_or(first);
        let count = (next + n - first - 1) % n + 1;
        let chain: Vec<usize> = (0..count).map(|i| (first + i) % n).collect();
        let total: f64 = chain.iter().map(|k| length(*k)).sum();
        let mut from = 0.0;
        let mut side = Vec::with_capacity(chain.len());
        for (i, &edge) in chain.iter().enumerate() {
            let to = if i + 1 == chain.len() {
                1.0
            } else {
                from + length(edge) / total
            };
            side.push(Share {
                edge,
                at: [from, to],
            });
            from = to;
        }
        sides.push(side);
    }
    sides
}

/// A side of the layout as one working curve on `[0, 1]` (the pin's `side_curve`): its
/// edges' working curves (each in standard form, its ends' weights 1) each raised to the
/// highest degree among them and laid on its share, joined at knots of full multiplicity.
/// A side of one edge is that edge's.
fn side_curve(work: &[Side], side: &[Share]) -> Result<Side, PatchError> {
    if let [one] = side {
        return work.get(one.edge).cloned().ok_or(defect("a side's edge"));
    }
    let mut parts = Vec::with_capacity(side.len());
    for sh in side {
        parts.push(&work.get(sh.edge).ok_or(defect("a side's edge"))?.work);
    }
    let q = parts.iter().map(|c| c.degree()).max().unwrap_or(1);
    let mut knots = vec![0.0; q + 1];
    let mut points: Vec<H> = Vec::new();
    for (i, (part, sh)) in parts.iter().zip(side).enumerate() {
        let raised = if part.degree() < q {
            part.elevate(q - part.degree())
                .map_err(PatchError::Compatible)?
        } else {
            (*part).clone()
        };
        let [a, b] = sh.at;
        let ks = raised.knots();
        let interior = ks
            .iter()
            .skip(q + 1)
            .take(ks.len().saturating_sub(2 * (q + 1)));
        knots.extend(interior.map(|x| a + (b - a) * x));
        // The joint's point is the previous piece's last.
        points.extend(raised.points().iter().skip(usize::from(i > 0)).copied());
        let last = i + 1 == side.len();
        knots.extend(core::iter::repeat_n(
            if last { 1.0 } else { b },
            if last { q + 1 } else { q },
        ));
    }
    let kv = KnotVector::new(q, knots).map_err(PatchError::Compatible)?;
    let work = NurbsCurve::new(kv.clone(), points.clone(), None).map_err(PatchError::Compatible)?;
    let rational = points.iter().any(|h| h[3] != 1.0);
    let (xyz, weights): (Vec<[f64; 3]>, Vec<f64>) = points
        .iter()
        .map(|h| ([h[0] / h[3], h[1] / h[3], h[2] / h[3]], h[3]))
        .unzip();
    let rail =
        NurbsCurve::new(kv, xyz, rational.then_some(weights)).map_err(PatchError::Compatible)?;
    Ok(Side {
        rail,
        work,
        rho: 1.0,
        turned: false,
    })
}

/// The most a ring side's working curve may stand off the side, as a share of the fill's
/// tolerance, and at most half the zone: the rest is the certificate's, which reads the patch
/// against the edge itself. The fill's tolerance grows with the body, and past half the zone the
/// edge has no pcurve on the patch as near it as a fitted use is held.
const EVEN_SHARE: f64 = 0.1;

/// The most breaks a ring side has that is left as it is where a fit halves only its stored
/// knots, not its breaks. It chooses the working curve and nothing else. Measured on 585 rims:
/// the raw sides the fill folded on or had no answer for had 26 breaks and more in at least one
/// side, and rims with 19 or 20 to a side are filled as they are.
const FEW_BREAKS: usize = 24;

/// A ring side with its working curve on few, even knots, where that at least halves its breaks,
/// or, past [`FEW_BREAKS`], its knots as they are stored (a trace's are double or triple, the
/// fit's single): the C2 cubic `within` ([`EVEN_SHARE`]) of it at every parameter
/// ([`fit_within`], certified), through its ends along its tangents, its knots found by halving,
/// so on the grid the fill's own spans are halved on. Decided from the side alone, before
/// anything is solved.
///
/// A trace's own knots are where its proof's spans ended: about eighty to a side of a rim cut
/// under Prove, some a thousandth of a side apart. Carried into the patch each is a span of it,
/// and the fill folds or its equations cannot be solved, by where the rim's vertex happens to
/// stand (row PF7479). The rule is the same whichever mode the rim was cut in. A side no such
/// fit reaches (a kink inside it) stays as it is, and a rational one.
fn evened(side: Side, within: f64, budget: &mut Budget, stop: &Stop) -> Result<Side, PatchError> {
    let c = &side.work;
    // The breaks, and the knots stored at them.
    let count = |k: &KnotVector| {
        k.interior_breakpoints()
            .fold((0_usize, 0_usize), |(n, all), (_, m)| (n + 1, all + m))
    };
    let (breaks, knots) = count(c.knot_vector());
    if breaks < 2 || c.points().iter().any(|h| h[3] != 1.0) {
        return Ok(side);
    }
    let points = c.points().iter().map(|h| [h[0], h[1], h[2]]).collect();
    let source = NurbsCurve::<3>::new(c.knot_vector().clone(), points, None)
        .map_err(PatchError::Compatible)?;
    let (d0, d1) = (on_work(&side, 0.0)?.1, on_work(&side, 1.0)?.1);
    let aim = FitAim {
        within,
        degree: 3,
        start: Some(d0.to_array()),
        end: Some(d1.to_array()),
    };
    let fitted = match fit_within(&source, &aim, budget, stop) {
        Ok(f) if f.ended == Ended::Within => f.curve,
        Err(FitError::Exhausted(e)) => return Err(PatchError::Exhausted(e)),
        Err(FitError::Stopped(_)) => return Err(PatchError::Stopped),
        _ => return Ok(side),
    };
    let (few, held) = count(fitted.knot_vector());
    if 2 * few > breaks && (breaks <= FEW_BREAKS || 2 * held > knots) {
        return Ok(side);
    }
    let points = fitted
        .points()
        .iter()
        .map(|p| [p[0], p[1], p[2], 1.0])
        .collect();
    let work = NurbsCurve::new(fitted.knot_vector().clone(), points, None)
        .map_err(PatchError::Compatible)?;
    Ok(Side { work, ..side })
}

/// Where a side of the layout lies on the patches: a range of its working parameter on a
/// patch's side, from one parameter of the patch to another, and how many stations the
/// whole range takes.
struct Run {
    range: [f64; 2],
    patch: usize,
    uv: [Point2; 2],
    count: usize,
}

impl Run {
    /// The patch's parameter at the side's `g` in the range.
    fn uv_at(&self, g: f64) -> Point2 {
        let [lo, hi] = self.range;
        let [a, b] = self.uv;
        if g <= lo {
            a
        } else if g >= hi {
            b
        } else {
            let f = (g - lo) / (hi - lo);
            Point2::new(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f)
        }
    }
}

/// Side `k` of the `n` sides' runs on the quilt's patches (module docs), in the side's order.
fn side_runs(quilt: &Quilt, n: usize, k: usize) -> Result<Vec<Run>, PatchError> {
    let p = |u: f64, v: f64| Point2::new(u, v);
    Ok(match quilt.layout {
        IsoLayout::One => {
            let patch = quilt.patches.first().ok_or(defect("a patch"))?;
            let corners = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
            let (Some(&a), Some(&b)) = (corners.get(k), corners.get((k + 1) % 4)) else {
                return Err(defect("a side's corners"));
            };
            let kv = if k.is_multiple_of(2) {
                &patch.ku
            } else {
                &patch.kv
            };
            vec![Run {
                range: [0.0, 1.0],
                patch: 0,
                uv: [a, b],
                count: station_count(kv),
            }]
        }
        IsoLayout::Ring => {
            let patch = quilt.patches.get(k).ok_or(defect("a ring patch"))?;
            vec![Run {
                range: [0.0, 1.0],
                patch: k,
                uv: [p(0.0, 0.0), p(1.0, 0.0)],
                count: station_count(&patch.ku),
            }]
        }
        IsoLayout::Centre => {
            let next = (k + 1) % n;
            let (a, b) = (
                quilt.patches.get(k).ok_or(defect("a patch"))?,
                quilt.patches.get(next).ok_or(defect("a patch"))?,
            );
            // Each half is a whole patch side, so it takes as many stations as that side's
            // space asks (the pin's pieces: their share of the patch side, here all of it;
            // row PF1909, halved before).
            vec![
                Run {
                    range: [0.0, 0.5],
                    patch: k,
                    uv: [p(0.0, 0.0), p(1.0, 0.0)],
                    count: station_count(&a.ku),
                },
                Run {
                    range: [0.5, 1.0],
                    patch: next,
                    uv: [p(0.0, 1.0), p(0.0, 0.0)],
                    count: station_count(&b.kv),
                },
            ]
        }
    })
}

/// The point and unit tangent of side `side`'s working curve (homogeneous) at `s`.
fn on_work(side: &Side, s: f64) -> Result<(Point3, Vec3), PatchError> {
    let [h, d] = side
        .work
        .derivs::<2>(s, Approach::Above)
        .map_err(PatchError::Compatible)?;
    let w = h[3];
    let p = Vec3::new(h[0] / w, h[1] / w, h[2] / w);
    let dp = (Vec3::new(d[0], d[1], d[2]) - p * d[3]) * (1.0 / w);
    Ok((Point3::new(p.x, p.y, p.z), dp))
}

/// The fraction of the given side, run the loop's way (`forward`: its curve's way), at its
/// point nearest `p`, from `guess` (Newton on the distance, in the curve's parameter).
fn fraction(given: &PatchSide, forward: bool, p: Point3, guess: f64) -> f64 {
    let (a, b) = (given.interval.min(), given.interval.max());
    let mut u = if forward {
        a + (b - a) * guess
    } else {
        b - (b - a) * guess
    };
    for _ in 0..16 {
        let side = if u >= b {
            Approach::Below
        } else {
            Approach::Above
        };
        let (q, d) = (given.curve.point(u), given.curve.jet::<1>(u, side).d[0]);
        let dd = d.dot(d);
        if dd.is_nan() || dd <= 0.0 {
            break;
        }
        let next = (u + (p - q).dot(d) / dd).clamp(a, b);
        let done = (next - u).abs() <= 1e-15 * (1.0 + u.abs());
        u = next;
        if done {
            break;
        }
    }
    let x = (u - a) / (b - a);
    if forward { x } else { 1.0 - x }
}

/// The continuity a face across asks: G1, or its jet's order (the pin's
/// `jet.map_or(1, |j| j.order)`).
fn asked(a: &MatchedAcross) -> usize {
    a.jet.map_or(1, |j| j.order)
}

/// The diagonal of the box of the sides' control points (the pin's loop size, which carries
/// a jump over the fill: [`turn`]).
fn loop_size(work: &[Side]) -> f64 {
    let points = (work.iter().flat_map(|s| s.work.points()))
        .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
    let d = Extent3d::hull(points).map_or(0.0, |b| b.size().length());
    if d.is_finite() { d } else { 0.0 }
}

/// How many of a side's poles [`past_rim`] reads between two payments.
const POLE_BLOCK: usize = 64;

/// How far the quilt stands above or below the loop `work`, along the loop's area vector: the
/// farthest past the heights of the loop's control points of a grid of its points,
/// [`PAST_SAMPLES`] spans each way of every patch. A sample: what rises between its points is
/// not seen. Each of the two walks over the loop's poles pays for a block of them and asks for
/// the stop before it reads them.
///
/// # Errors
///
/// [`PatchError::Exhausted`] and [`PatchError::Stopped`]; those of the patches' evaluation.
fn past_rim(
    quilt: &Quilt,
    work: &[Side],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, PatchError> {
    let mut walk = |read: &mut dyn FnMut(Vec3)| -> Result<(), PatchError> {
        for block in work.iter().flat_map(|s| s.work.points().chunks(POLE_BLOCK)) {
            stop.check().map_err(|_| PatchError::Stopped)?;
            budget
                .charge(block.len() as u64)
                .map_err(PatchError::Exhausted)?;
            for h in block {
                read(Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]));
            }
        }
        Ok(())
    };
    // The first pole and the last one read, from the first.
    let mut held: Option<(Vec3, Vec3)> = None;
    let mut area = Vec3::ZERO;
    walk(&mut |p| {
        let (first, last) = held.unwrap_or((p, Vec3::ZERO));
        area += last.cross(p - first);
        held = Some((first, p - first));
    })?;
    let (Some((first, _)), Some(up)) =
        (held, area.normalized().map(scx_num::math::UnitVec3::as_vec))
    else {
        return Ok(0.0);
    };
    let height = |p: Vec3| (p - first).dot(up);
    let (mut lo, mut hi) = (0.0f64, 0.0f64);
    walk(&mut |p| {
        let z = height(p);
        (lo, hi) = (lo.min(z), hi.max(z));
    })?;
    let mut past = 0.0f64;
    for patch in &quilt.patches {
        for i in 0..=PAST_SAMPLES {
            for j in 0..=PAST_SAMPLES {
                let uv = [i, j].map(|x| x as f64 / PAST_SAMPLES as f64);
                let z = height(patch.eval(uv, [0, 0])?);
                past = past.max(z - hi).max(lo - z);
            }
        }
    }
    Ok(past)
}

/// How far (radians) a jump `jump` of order `k` turns the normal over half of `size`: by
/// Taylor's theorem a jump of order k (1/length^(k-1)) turns it by `jump d^(k-1) / (k-1)!`
/// at a distance `d` from the edge, and no point of the fill is farther from the loop than
/// half its size (the pin's `turn`).
fn turn(jump: f64, k: usize, size: f64) -> f64 {
    let factorial: f64 = (1..k).map(|i| i as f64).product();
    let e = i32::try_from(k).unwrap_or(i32::MAX).saturating_sub(1);
    jump * fmath::powi(0.5 * size, e) / factorial
}

/// Whether every jump of order 2 ..= `order` is within the angle tolerance once carried into
/// the fill ([`turn`]; the pin's `within_order`).
fn within_order(
    jumps: &[f64; MAX_CONTINUITY + 1],
    order: usize,
    size: f64,
    angle_tol: f64,
) -> bool {
    (2..=order).all(|k| jumps.get(k).is_some_and(|j| turn(*j, k, size) <= angle_tol))
}

/// To what order the faces at each corner (`[k]`: where side `k` starts) agree, from their
/// conditions at the two sides' ends ([`corner_agreement`]); no cap (`usize::MAX`) where
/// either side asks G0 there (the pin's `corner_orders`). With each, what the two faces ask of
/// a spoke starting at the corner ([`Corner`]).
fn corner_orders(
    work: &[Side],
    stations: &mut StationsFn<'_>,
    size: f64,
    angle_tol: f64,
) -> Result<(Vec<usize>, Vec<Corner>), PatchError> {
    let n = work.len();
    let mut out = vec![usize::MAX; n];
    let mut faces = vec![Corner::Open; n];
    for (k, (slot, face)) in out.iter_mut().zip(&mut faces).enumerate() {
        let prev = (k + n - 1) % n;
        let before = read(stations, prev, &[1.0])?.first().and_then(|s| s.1);
        let after = read(stations, k, &[0.0])?.first().and_then(|s| s.1);
        let (Some(x), Some(y), Some(a), Some(b)) = (before, after, work.get(prev), work.get(k))
        else {
            continue;
        };
        let (d0, d1) = (on_work(a, 1.0)?.1, on_work(b, 0.0)?.1);
        let unit = |v: Vec3| v.normalized().map(scx_num::math::UnitVec3::as_vec);
        let (Some(d0), Some(d1)) = (unit(d0), unit(d1)) else {
            continue;
        };
        *slot = corner_agreement(&x, &y, [d0, d1], size, angle_tol);
        // By the tangent planes alone: two faces of one plane whose curvatures differ (an order
        // of 0 all the same) still give the spoke its plane.
        let one_plane = x.normal.dot(y.normal).abs() >= fmath::cos(2.0 * angle_tol);
        *face = match unit(x.leave + y.leave) {
            Some(leave) if one_plane => Corner::Agreed(leave),
            _ => Corner::Clash,
        };
    }
    Ok((out, faces))
}

/// To what order the faces `before` and `after` a corner of the loop agree there, where no
/// surface can meet both with more (the pin's `corner_agreement`): 0 where no surface is
/// within `angle_tol` of both tangent planes (at a corner the fill's normal is the loop's
/// own, `d0 x d1` of the sides' unit tangents `directions`, so each face's must be within
/// the tolerance of it; where the loop runs straight on, the two within twice the tolerance
/// of each other), or, with both faces' jets, where their twists between the two sides
/// differ; else the highest order k up to both jets' whose forms `H_2 ... H_k` agree along
/// both tangents once carried over half the loop's `size` ([`turn`]).
fn corner_agreement(
    before: &MatchedAcross,
    after: &MatchedAcross,
    directions: [Vec3; 2],
    size: f64,
    angle_tol: f64,
) -> usize {
    let cos = before.normal.dot(after.normal);
    let [d0, d1] = directions;
    let cos2 = fmath::cos(2.0 * angle_tol);
    let tangent = match d0.cross(d1).normalized() {
        Some(corner) if d0.dot(d1) < cos2 => [before.normal, after.normal]
            .iter()
            .all(|n| n.dot(corner.as_vec()).abs() >= fmath::cos(angle_tol)),
        _ => cos.abs() >= cos2,
    };
    if !tangent {
        return 0;
    }
    let (Some(a), Some(b)) = (before.jet, after.jet) else {
        return 1;
    };
    // Heights along each one's own normal; along the other's they change sign with the order.
    let sign = if cos < 0.0 { -1.0 } else { 1.0 };
    let form = |x: &MatchedAcross, jet: &Jet, m: usize, d: Vec3| {
        let t = x.normal.cross(x.leave);
        jet.form(m, [d.dot(t), d.dot(x.leave)])
    };
    // G1 along both sides fixes the fill's twist `n . S_uv` at the corner twice, from each
    // face's second form between the two directions, `H_2(d0, d1)`: where those differ, not
    // even G1 holds there.
    let twist = |x: &MatchedAcross, jet: &Jet| {
        Some(0.25 * (form(x, jet, 2, d0 + d1)? - form(x, jet, 2, d0 - d1)?))
    };
    match (twist(before, &a), twist(after, &b)) {
        (Some(x), Some(y)) if turn((x - sign * y).abs(), 2, size) <= angle_tol => {}
        _ => return 0,
    }
    let mut agreed = 1;
    for m in 2..=a.order.min(b.order) {
        let same =
            directions.iter().all(
                |d| match (form(before, &a, m, *d), form(after, &b, m, *d)) {
                    (Some(x), Some(y)) => turn((x - sign * y).abs(), m, size) <= angle_tol,
                    _ => false,
                },
            );
        if !same {
            return agreed;
        }
        agreed = m;
    }
    agreed
}

/// What a station asks by how near it is to corners whose faces agree to less (the pin's
/// `Asked`): within [`CLASH_SHARE`] of such a corner the orders above the corner's agreement
/// are not asked, and over the next share they come back by a smoothstep (`fade` 0 to 1);
/// where the corner's tangent planes disagree the station is not held to the angle
/// tolerance.
#[derive(Clone, Copy, Debug)]
struct Asked {
    /// The order the face across asks.
    want: usize,
    full: usize,
    fade: f64,
    held: bool,
}

impl Asked {
    /// For a station asking `asked`, at fraction `distance` of its side from each of the
    /// side's corners, whose faces agree to `agreement` (`usize::MAX`: no cap).
    fn near(asked: usize, ends: [(usize, f64); 2]) -> Asked {
        let mut a = Asked {
            want: asked,
            full: asked,
            fade: 1.0,
            held: true,
        };
        for (agreed, distance) in ends {
            if agreed >= asked || distance >= 2.0 * CLASH_SHARE {
                continue;
            }
            a.full = a.full.min(agreed);
            let x = ((distance - CLASH_SHARE) / CLASH_SHARE).clamp(0.0, 1.0);
            a.fade = a.fade.min(x * x * (3.0 - 2.0 * x));
            if agreed == 0 && distance < CLASH_SHARE {
                a.held = false;
            }
        }
        a
    }

    /// The highest order asked at all.
    fn order(&self) -> usize {
        if self.fade > 0.0 {
            self.want
        } else {
            self.full
        }
    }
}

/// A tensor patch on `ku x kv` with fixed weights: control `(i, j)` (i along u) at
/// `i * cv + j`.
#[derive(Clone, Debug)]
struct Patch {
    ku: KnotVector,
    kv: KnotVector,
    basis: TensorBasis,
    weights: Vec<f64>,
    net: Vec<Point3>,
    counts: [usize; 2],
    /// The patch collapses along `u = 0` (a three-sided patch's pole).
    pole: bool,
}

/// At fraction `t` of side `s` of the unit square, run the loop's way: (u, v), and the
/// derivative across into the patch (`(du, dv, sign)`).
fn station_on(s: usize, t: f64) -> ([f64; 2], (usize, usize, f64)) {
    match s {
        0 => ([t, 0.0], (0, 1, 1.0)),
        1 => ([1.0, t], (1, 0, -1.0)),
        2 => ([1.0 - t, 1.0], (0, 1, -1.0)),
        _ => ([0.0, 1.0 - t], (1, 0, 1.0)),
    }
}

/// The derivative of order one along side `s` of the unit square, in its running
/// direction: `(du, dv, sign)` (the pin's `along_side`).
fn along_side(s: usize) -> (usize, usize, f64) {
    match s {
        0 => (1, 0, 1.0),
        1 => (0, 1, 1.0),
        2 => (1, 0, -1.0),
        _ => (0, 1, -1.0),
    }
}

/// `c` raised to `degree` at least and refined by the breaks `extra` it does not have.
fn prepared(c: &NurbsCurve<4>, extra: &[f64], degree: usize) -> Result<NurbsCurve<4>, PatchError> {
    let mut c = if c.degree() < degree {
        c.elevate(degree - c.degree())
            .map_err(PatchError::Compatible)?
    } else {
        c.clone()
    };
    for &x in extra {
        if !c.knots().contains(&x) {
            c = c.insert_knot(x, 1).map_err(PatchError::Compatible)?;
        }
    }
    Ok(c)
}

/// The curves raised to `degree`, refined by `extra` and carried into one space (the pin's
/// `compatible`): the space and each curve's points in it.
fn compatible(
    curves: &[NurbsCurve<4>],
    extra: &[f64],
    degree: usize,
) -> Result<(KnotVector, Vec<Vec<H>>), PatchError> {
    let prepped = curves
        .iter()
        .map(|c| prepared(c, extra, degree))
        .collect::<Result<Vec<_>, _>>()?;
    let prepped = snapped(&prepped)?;
    let all = CompatibleCurves::from_curves(&prepped).map_err(PatchError::Compatible)?;
    let (kv, mut points, _) = all.into_parts();
    let n = kv.point_count();
    if points.len() != n * curves.len() {
        return Err(defect("compatible curves' points"));
    }
    let mut out = Vec::with_capacity(curves.len());
    for _ in 0..curves.len() {
        let rest = points.split_off(n);
        out.push(points);
        points = rest;
    }
    Ok((kv, out))
}

/// Breaks of different sides closer than this (on `[0, 1]`) are one break: the rounding of
/// putting each side's parameter on the unit interval (the pin's `BREAK_TOL`).
const BREAK_TOL: f64 = 1e-12;

/// The curves with each interior knot within [`BREAK_TOL`] of a break met before (in any of
/// them) moved onto it (the pin's `snapped`, which its `compatible` applies): two sides'
/// roundings of one break, a span of no length between them in their union, would make it a
/// knot of full multiplicity, its basis an empty span the fill's normal equations cannot
/// solve (a rim of two arcs whose pieces are cut mid-span, row PF4868).
fn snapped(curves: &[NurbsCurve<4>]) -> Result<Vec<NurbsCurve<4>>, PatchError> {
    let mut canonical: Vec<f64> = Vec::new();
    let mut out = Vec::with_capacity(curves.len());
    for c in curves {
        let p = c.degree();
        let knots = c.knots();
        let n = knots.len();
        let mut moved = false;
        let mut new = Vec::with_capacity(n);
        for (i, &k) in knots.iter().enumerate() {
            if i <= p || i + p + 1 >= n {
                new.push(k);
                continue;
            }
            if let Some(&b) = canonical.iter().find(|b| (**b - k).abs() <= BREAK_TOL) {
                moved |= b != k;
                new.push(b);
            } else {
                canonical.push(k);
                new.push(k);
            }
        }
        if moved {
            let kv = KnotVector::new(p, new).map_err(PatchError::Compatible)?;
            out.push(
                NurbsCurve::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec))
                    .map_err(PatchError::Compatible)?,
            );
        } else {
            out.push(c.clone());
        }
    }
    Ok(out)
}

/// `c` with each interior knot within [`BREAK_TOL`] of a break of `breaks` moved onto it: a
/// side's joint at 0.5000000000000002 beside the refinement's middle at 0.5 would leave a span
/// of a rounding error between them, its energy out of all scale (the pin's `compatible`,
/// #27981).
fn onto(c: &NurbsCurve<4>, breaks: &[f64]) -> Result<NurbsCurve<4>, PatchError> {
    let p = c.degree();
    let n = c.knots().len();
    let knots = c.knots().iter().enumerate().map(|(i, &k)| {
        let inner = i > p && i + p + 1 < n;
        let near = breaks
            .iter()
            .find(|b| inner && (**b - k).abs() <= BREAK_TOL);
        near.copied().unwrap_or(k)
    });
    let kv = KnotVector::new(p, knots.collect()).map_err(PatchError::Compatible)?;
    NurbsCurve::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec))
        .map_err(PatchError::Compatible)
}

/// The matrix that carries a spline of `from` into the space `to` that contains it: for each
/// control point in `to`, the ones in `from` it combines and their coefficients, zeros left
/// out (the pin's `spline_space::embedding`). Column `j` is the `j`-th unit vector embedded
/// ([`NurbsCurve::embed`]: knot insertion, exact up to rounding).
fn embedding(from: &KnotVector, to: &KnotVector) -> Result<Vec<Vec<(usize, f64)>>, PatchError> {
    let n = from.point_count();
    let mut rows = vec![Vec::new(); to.point_count()];
    for j in 0..n {
        let unit = (0..n).map(|i| [f64::from(u8::from(i == j))]).collect();
        let column = NurbsCurve::<1>::new(from.clone(), unit, None)
            .and_then(|c| c.embed(to))
            .map_err(PatchError::Compatible)?;
        for (row, [c]) in rows.iter_mut().zip(column.points()) {
            if *c != 0.0 {
                row.push((j, *c));
            }
        }
    }
    Ok(rows)
}

/// The straight homogeneous curve from `a` to `b` on `[0, 1]`.
fn line(a: H, b: H) -> Result<NurbsCurve<4>, PatchError> {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(PatchError::Compatible)?;
    NurbsCurve::new(kv, vec![a, b], None).map_err(PatchError::Compatible)
}

/// `c` run back, on `[0, 1]`.
fn back(c: &NurbsCurve<4>) -> Result<NurbsCurve<4>, PatchError> {
    unit(&c.reversed())
}

impl Patch {
    /// The Coons start on the sides `rows` (bottom, right, top, left, the last two run in
    /// u and v), each raised to `degree` at least and refined by the breaks of `extra` (along
    /// u, along v) it does not have ([`prepared`]; the pin's `Space::refined` adds only knots
    /// not already there, so a side's own full knot at a span's middle stays as it is).
    fn start(
        rows: &[NurbsCurve<4>; 4],
        extra: &[Vec<f64>; 2],
        degree: usize,
    ) -> Result<Patch, PatchError> {
        let prep = |c: &NurbsCurve<4>, extra: &[f64]| prepared(c, extra, degree);
        let [b, r, t, l] = rows;
        let (b, t) = (prep(b, &extra[0])?, prep(t, &extra[0])?);
        let (l, r) = (prep(l, &extra[1])?, prep(r, &extra[1])?);
        let (ku, [bottom, top]) = pair(&b, &t)?;
        let (kv, [left, right]) = pair(&l, &r)?;
        Patch::coons(ku, kv, [&bottom, &top, &left, &right])
    }

    /// The Coons patch on `ku x kv` of the rows bottom, top (along u), left, right (along v),
    /// each running with its parameter.
    fn coons(
        ku: KnotVector,
        kv: KnotVector,
        [bottom, top, left, right]: [&[H]; 4],
    ) -> Result<Patch, PatchError> {
        let net = shared::coons_net(
            &ku,
            &kv,
            Rows {
                bottom,
                top,
                left,
                right,
            },
        )
        .map_err(|_| defect("the net's rows"))?;
        let counts = [ku.point_count(), kv.point_count()];
        if net.len() != counts[0] * counts[1] || net.iter().any(|h| h[3].is_nan() || h[3] <= 0.0) {
            return Err(PatchError::Unsupported(PatchUnsupported::Weights));
        }
        let weights: Vec<f64> = net.iter().map(|h| h[3]).collect();
        let points = net
            .iter()
            .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
            .collect();
        let wnet = Net::new(counts[0], counts[1], weights.clone())
            .map_err(|_| defect("the weights' net"))?;
        let basis = TensorBasis::new(ku.clone(), kv.clone(), wnet)
            .map_err(|_| PatchError::Unsupported(PatchUnsupported::Weights))?;
        Ok(Patch {
            ku,
            kv,
            basis,
            weights,
            net: points,
            counts,
            pole: false,
        })
    }

    fn flat(&self, i: usize, j: usize) -> usize {
        i * self.counts[1] + j
    }

    fn row(&self, uv: [f64; 2], d: [usize; 2], left: [bool; 2]) -> Result<Vec<Term>, PatchError> {
        self.basis
            .row(uv, d, left)
            .map_err(|_| defect("a tensor row"))
    }

    fn eval(&self, uv: [f64; 2], d: [usize; 2]) -> Result<Vec3, PatchError> {
        let row = self.row(uv, d, [false; 2])?;
        self.basis
            .apply(&self.net, &row, |p| *p)
            .map_err(|_| defect("a tensor row's value"))
    }

    fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        self.basis.normal(&self.net, uv, |p| *p)
    }

    fn surface(&self) -> Result<NurbsSurface<3>, PatchError> {
        let h: Vec<H> = self
            .net
            .iter()
            .zip(&self.weights)
            .map(|(p, &w)| [p.x * w, p.y * w, p.z * w, w])
            .collect();
        from_net(
            self.ku.clone(),
            self.kv.clone(),
            self.counts[0],
            self.counts[1],
            &h,
        )
    }
}

/// Where a spoke ends (the pin's `SpokeEnd`): on the loop, or at a vertex inside it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    Loop,
    Inner,
}

/// A curve inside the fill two patches share (the pin's `Seam`): it runs along side `a.1` of
/// patch `a.0` in that side's direction (`t` from 0 to 1) and back along side `b.1` of patch
/// `b.0`. With `D_a`, `D_b` each patch's derivative across it away from itself and `L` the
/// derivative along it, `D_a + beta(t) D_b = alpha(t) L`, `alpha` and `beta` linear between
/// their values at the ends.
#[derive(Clone, Copy, Debug)]
struct Seam {
    a: (usize, usize),
    b: (usize, usize),
    alpha: [f64; 2],
    beta: [f64; 2],
    ends: [End; 2],
    /// Whether no surface could be smooth at the seam's start, for the loop's crease or its
    /// faces ([`Foot::Crease`]): no G1 join holds there, so the first [`CLASH_SHARE`] of the seam is
    /// left free (the pin's `kink_start`).
    crease: bool,
}

impl Seam {
    /// Where on each patch's side the seam is at its parameter `t`.
    fn at(&self, t: f64) -> ([f64; 2], [f64; 2]) {
        (station_on(self.a.1, t).0, station_on(self.b.1, 1.0 - t).0)
    }

    /// The gluing functions at `t`.
    fn gluing(&self, t: f64) -> (f64, f64) {
        let lerp = |x: [f64; 2]| x[0] + (x[1] - x[0]) * t;
        (lerp(self.alpha), lerp(self.beta))
    }

    /// Whether `t` is within `share` of an end inside the loop.
    fn near_inner(&self, t: f64, share: f64) -> bool {
        (self.ends[0] == End::Inner && t < share) || (self.ends[1] == End::Inner && t > 1.0 - share)
    }

    /// Whether the seam is free at `t`, near a crease of the loop (the pin's `near_kink`).
    fn is_free(&self, t: f64) -> bool {
        self.crease && t < CLASH_SHARE
    }
}

/// What the faces beside a corner of the loop ask of the fill there ([`corner_orders`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Corner {
    /// No face on at least one side.
    Open,
    /// Two faces whose tangent planes differ: no surface is smooth to both there.
    Clash,
    /// Two faces of one tangent plane: the unit direction into the fill they share, the way a
    /// spoke starting at the corner must leave.
    Agreed(Vec3),
}

/// How many roundings of a loop's points its two sides at a spoke's foot may stand off one plane
/// with it and still be held smooth across it, in a ring asked for its rim alone.
const FOOT_ROUNDINGS: f64 = 64.0;

/// How far a spoke's foot is held smooth across the loop's crease ([`foot_gluing`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Hold {
    /// While a plane through the spoke is within this length of both sides' tangents.
    Within(f64),
    /// While neither side leaves a plane through the spoke by more than this angle (radians),
    /// however long the sides are.
    Turned(f64),
    /// Never: no surface has a tangent plane at the corner to hold.
    Never,
    /// Whatever the loop does: the faces beside it hold the spoke.
    Always,
}

/// What the loop's two sides ask of a spoke at its foot between them ([`foot_gluing`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Foot {
    /// A surface smooth across the spoke can hold both sides: its gluing there.
    Smooth { beta: f64, alpha: f64 },
    /// No smooth join: the sides crease out of every plane the spoke could leave in, or the
    /// faces beside them clash; the ratio of the sides' speeds.
    Crease { beta: f64 },
}

/// The gluing at a spoke's foot on the loop (the pin's `foot_gluing`): `(beta, alpha)` with
/// `D_a + beta D_b = alpha L` for the two patches' derivatives across it away from
/// themselves (there, the loop's two sides' tangents, run apart) and the way `l` the spoke
/// leaves, least squares in their plane. Where the loop runs straight on, `alpha = 0` and
/// `beta` is the ratio of the sides' speeds.
///
/// `D_a` and `D_b` are the loop's and do not move, so the solve can hold the gluing only by
/// turning and stretching `L` to `(D_a + beta D_b) / alpha`. At a corner lying in the
/// opening that is `l` itself. Where the sides crease out of the opening (two tilted half
/// ellipses meeting on a tube's end), `D_a + beta D_b` stands off `l`, `alpha` shrinks and
/// the spoke would leave the opening, the longer the slighter the crease (row PF11841: a
/// dome of area 1886 over a rim of radius 9 rising by 1). `hold` says when such a foot is a
/// crease instead:
///
/// - with no faces, as soon as no plane through `l` is within the tolerance of both sides'
///   tangents ([`off_plane`]; a length, as those tangents are over a whole side), or within
///   [`FOOT_ROUNDINGS`] where the rim alone is asked. The pin
///   keeps the gluing until its part off `l` is as long as its part along `l` (its #41607); a
///   lens of two arcs, 85 degrees either side of its corners' chord and tilted by 5, then
///   still bulges 3.4 above its rim, by area 257.8 for 227.5. A free foot costs nothing there:
///   the fill of a flat rim is flat either way.
/// - between two faces that clash, always, level rims too. The fill's tangent plane at the
///   corner would have to be both faces', so what the sides ask of the spoke means nothing
///   there. Held, a rim of three arcs with one corner on a prism is refused level and capped
///   by area 675.6 on a saddle, where the free foot gives 536.0 and 518.1, in step with rims
///   of other corners up to the round one.
///
/// The first is asked of the two sides alike: the fit is not, its residual being measured off
/// the plane of `D_b` and `l`, and by it the same opening was held or freed by which of two
/// unequal sides came first. A foot that is held where the loop runs straight on has
/// `alpha = 0`: the rest is mostly off `l`.
fn foot_gluing(da: Vec3, db: Vec3, l: Vec3, hold: Hold) -> Foot {
    let speeds = da.length() / db.length();
    let beta = if speeds.is_finite() { speeds } else { 1.0 };
    let crease = match hold {
        Hold::Always => false,
        Hold::Never => true,
        Hold::Within(tol) => off_plane(da, db, l) > tol,
        Hold::Turned(angle) => off_plane_angle(da, db, l) > angle,
    };
    if crease {
        return Foot::Crease { beta };
    }
    let level = Foot::Smooth { beta, alpha: 0.0 };
    let (a11, a12, a22) = (db.dot(db), -db.dot(l), l.dot(l));
    let (r1, r2) = (-db.dot(da), l.dot(da));
    let det = a11 * a22 - a12 * a12;
    if det.is_nan() || det.abs() <= 1e-300 {
        return level;
    }
    let (b, alpha) = ((r1 * a22 - a12 * r2) / det, (a11 * r2 - a12 * r1) / det);
    if !(b.is_finite() && alpha.is_finite()) {
        return level;
    }
    let off = (da + db * b - l * alpha).length();
    if off <= (l * alpha).length() {
        Foot::Smooth { beta: b, alpha }
    } else {
        level
    }
}

/// How far the ends of `da` and `db` stand off the plane through `l` that the farther of them
/// is nearest to: the same to the last bit with `da` and `db` exchanged, and nought where one
/// of them runs along `l`, whatever plane rounding would then read from the two.
///
/// Across `l` the plane is a line, and the ends the points `a` and `b`. The line equally far
/// from both runs along `a - b` or `a + b`, at the distance `|a x b|` over that length: the
/// longer is the nearer.
fn off_plane(da: Vec3, db: Vec3, l: Vec3) -> f64 {
    let Some(way) = l.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return 0.0;
    };
    let across = |d: Vec3| d - way * d.dot(way);
    let (a, b) = (across(da), across(db));
    let long = (a - b).length().max((a + b).length());
    if long > 0.0 {
        a.cross(b).length() / long
    } else {
        0.0
    }
}

/// The angle (radians) by which `da` and `db` leave the plane through `l` that is as far from
/// both: [`off_plane`] of their directions, whatever their lengths. Nought where one of the
/// three has no length.
fn off_plane_angle(da: Vec3, db: Vec3, l: Vec3) -> f64 {
    let (Some(a), Some(b)) = (da.normalized(), db.normalized()) else {
        return 0.0;
    };
    fmath::asin(off_plane(a.as_vec(), b.as_vec(), l).min(1.0))
}

/// How two patches of a fill join at the outer end of a spoke, its foot on the loop
/// ([`spoke_foot`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SpokeFoot {
    /// How fast the second patch leaves the spoke for the speed of the first: the `beta` of
    /// `da + beta db = alpha l`. The ratio of the lengths of `da` and `db` at a kink, and where
    /// the two sides run straight on.
    pub beta: f64,
    /// How much of the spoke's own direction the two add up to: the `alpha` of
    /// `da + beta db = alpha l`. Nought at a kink, and where the two sides run straight on.
    pub alpha: f64,
    /// Whether the patches keep a kink along the spoke there, no surface smooth across it
    /// holding both sides.
    pub kink: bool,
}

/// How the two patches beside a spoke of a fill join at its foot, its outer end on the loop:
/// smoothly or with a kink, and how fast each leaves the spoke. It is the rule [`iso_fill`]
/// joins the patches of a loop of more than four sides by.
///
/// `da` and `db` are the ways the loop's two sides leave the foot, each with its speed there,
/// and `l` the way the spoke leaves it. A smooth join has a tangent plane, which holds `l`,
/// `da` and `db`. So the two sides make a kink where one of them leaves the plane through `l`
/// lying evenly between them by more than `kink_angle` (radians), however long the three are.
/// (The fill itself has a length to allow and no angle: it asks how far their ends are off.)
///
/// Without a kink `beta` and `alpha` solve `da + beta db = alpha l`, by least squares where the
/// three are not quite in one plane. Where the two sides run straight on, whatever is left is
/// mostly off `l`, and `alpha` is nought and `beta` the ratio of their lengths.
///
/// A direction of no length gives no kink, and `alpha` nought. `beta` is then the ratio of the
/// lengths of `da` and `db`: nought for a `da` of no length, and 1 for a `db` of none, which has
/// no such ratio.
///
/// ```
/// use scx_make::spoke_foot;
/// use scx_num::vector3d::Vec3;
///
/// // The loop runs straight on at the foot, the first side twice as fast as the second.
/// let foot = spoke_foot(
///     Vec3::new(0.0, 4.0, 0.0),
///     Vec3::new(0.0, -2.0, 0.0),
///     Vec3::new(-5.0, 0.0, 0.0),
///     1.0_f64.to_radians(),
/// );
/// assert_eq!((foot.beta, foot.alpha, foot.kink), (2.0, 0.0, false));
/// ```
#[must_use]
pub fn spoke_foot(da: Vec3, db: Vec3, l: Vec3, kink_angle: f64) -> SpokeFoot {
    match foot_gluing(da, db, l, Hold::Turned(kink_angle)) {
        Foot::Smooth { beta, alpha } => SpokeFoot {
            beta,
            alpha,
            kink: false,
        },
        Foot::Crease { beta } => SpokeFoot {
            beta,
            alpha: 0.0,
            kink: true,
        },
    }
}

/// The way a ring's spoke leaves the loop between two faces of one tangent plane, `leave` the
/// way they share into the fill and `l` the start's chord, `da` and `db` the loop's two sides
/// run apart.
///
/// Where the loop turns by no more than `corner_turn`, the spoke leaves along the faces: a
/// tube's cap leaves up the wall, where its rim's rise lies too. At a corner the two sides'
/// directions carry the faces' whole curvature into the fill, so it starts as the faces run
/// on. There, and only there, the angle between `leave` and the chord `l` decides. Within 45
/// degrees the faces run into the opening, as beside a hole, and the chord is read, as the
/// pin's; beyond it they stand up from the opening, and the cap would have to start straight
/// up and only then turn over. That angle is between the faces' departure and the chord; how
/// far the loop creases off the spoke is [`foot_gluing`]'s question, which has no such limit.
///
/// # Errors
///
/// [`PatchUnsupported::IsoRimCorner`] at such a corner: the pin's fill (its #41607) stands
/// 16 high over a rim of radius 9 whose level one it caps 4.3 high.
fn agreed_way(
    da: Vec3,
    db: Vec3,
    l: Vec3,
    leave: Vec3,
    corner_turn: f64,
) -> Result<Vec3, PatchError> {
    let turn = fmath::acos((-da.dot(db) / (da.length() * db.length())).clamp(-1.0, 1.0));
    if turn.is_nan() || turn <= corner_turn {
        return Ok(leave * l.length());
    }
    if leave.dot(l) < core::f64::consts::FRAC_1_SQRT_2 * l.length() {
        return Err(PatchError::Unsupported(PatchUnsupported::IsoRimCorner {
            turn,
        }));
    }
    Ok(l)
}

/// The gluing function `alpha` at an end of a seam at an inner vertex of `valence` patches:
/// `2 cos(2 pi / m)`, the regular characteristic map's, with the seam's parameter running
/// towards the vertex (`towards`), its opposite running away (the pin's `characteristic`).
fn characteristic(valence: usize, towards: bool) -> f64 {
    let a = 2.0 * fmath::cos(core::f64::consts::TAU / valence.max(1) as f64);
    if towards { a } else { -a }
}

/// The fill's patches and which of their control points are free (each free point one
/// unknown, a spoke's or an inner corner's shared by the patches it bounds) (the pin's
/// `Quilt`).
struct Quilt {
    layout: IsoLayout,
    patches: Vec<Patch>,
    /// Per patch, per control point (flat): its unknown, `None` where the loop holds it.
    slots: Vec<Vec<Option<usize>>>,
    /// Per patch, its control points (flat) that are sums of unknowns, each with its
    /// coefficients: a ring patch's row on an inner side is the inner patch's points there
    /// carried into the ring patch's finer space ([`Quilt::ring`], the pin's `Quilt::tied`).
    tied: Vec<BTreeMap<usize, Vec<(usize, f64)>>>,
    unknowns: usize,
    /// The curves inside the fill two patches share, each joined G1 across.
    seams: Vec<Seam>,
}

impl Quilt {
    /// The fill's patches over the loop's sides `work` at degree `degree` (at least) in
    /// spaces refined by `extra` breaks (along u and v; about a centre or in a ring every
    /// space takes `extra[0]`). `faces`: what the faces beside each corner ask of the fill there
    /// ([`corner_orders`]), read at a ring's spokes ([`foot_gluing`]).
    fn new(
        layout: IsoLayout,
        work: &[Side],
        extra: &[Vec<f64>; 2],
        degree: usize,
        spec: &IsoSpec<'_>,
        faces: &[Corner],
    ) -> Result<Quilt, PatchError> {
        match layout {
            IsoLayout::One => Quilt::one(work, extra, degree),
            IsoLayout::Centre => Quilt::centre(work, extra, degree),
            IsoLayout::Ring => Quilt::ring(work, extra, degree, spec, faces),
        }
    }

    fn one(work: &[Side], extra: &[Vec<f64>; 2], degree: usize) -> Result<Quilt, PatchError> {
        // Three sides: the side up `u = 0` collapses to the loop's first corner (a pole).
        let (s0, s1, s2, left) = match work {
            [s0, s1, s2, s3] => (s0, s1, s2, s3.back()?),
            [s0, s1, s2] => {
                let pole = *s0
                    .work
                    .points()
                    .first()
                    .ok_or(defect("a side's first point"))?;
                (s0, s1, s2, line(pole, pole)?)
            }
            _ => return Err(defect("three or four sides")),
        };
        let rows = [s0.work.clone(), s1.work.clone(), s2.back()?, left];
        let mut patch = Patch::start(&rows, extra, degree)?;
        patch.pole = work.len() == 3;
        // The free points: the inside, numbered with the shorter direction fastest (the
        // normal equations' band narrow).
        let [cu, cv] = patch.counts;
        let (iu, iv) = (cu.saturating_sub(2), cv.saturating_sub(2));
        let mut slots = vec![None; cu * cv];
        for i in 1..cu.saturating_sub(1) {
            for j in 1..cv.saturating_sub(1) {
                let id = if iu <= iv {
                    (i - 1) + iu * (j - 1)
                } else {
                    (j - 1) + iv * (i - 1)
                };
                if let Some(s) = slots.get_mut(i * cv + j) {
                    *s = Some(id);
                }
            }
        }
        Ok(Quilt {
            layout: IsoLayout::One,
            patches: vec![patch],
            slots: vec![slots],
            tied: vec![BTreeMap::new()],
            unknowns: iu * iv,
            seams: Vec::new(),
        })
    }

    /// `N` patches about the centre (the pin's `Quilt::new` past four sides).
    fn centre(work: &[Side], extra: &[Vec<f64>; 2], degree: usize) -> Result<Quilt, PatchError> {
        let n = work.len();
        let bad = || defect("patches about a centre");
        let mut middles = Vec::with_capacity(n);
        for side in work {
            middles.push(on_work(side, 0.5)?.0);
        }
        let centre = middles.iter().fold(Vec3::ZERO, |s, p| s + p.to_vec()) * (1.0 / n as f64);
        let lift = |p: Vec3| [p.x, p.y, p.z, 1.0];
        let mut halves: Vec<[NurbsCurve<4>; 2]> = Vec::with_capacity(n);
        for side in work {
            // The second half runs up u = 0 of the next patch: from its end back to M.
            let (first, second) = side.work.split(0.5).map_err(PatchError::Compatible)?;
            halves.push([unit(&first)?, back(&second)?]);
        }
        let mut spokes = Vec::with_capacity(n);
        for side in work {
            let m = side
                .work
                .point(0.5, Approach::Above)
                .map_err(PatchError::Compatible)?;
            // From the middle as the halves end there, its weight theirs (the pin's
            // `line(*m, ..)`): a spoke starting at weight 1 would meet the halves' Coons
            // corner at another weight, and the patch's side would leave the edge (row PF1849).
            spokes.push(line(m, lift(centre))?);
        }
        // Space k runs along spoke k: patch k's along v (side k - 1's second half, spoke k)
        // and patch k + 1's along u (side k + 1's first half, spoke k).
        let mut spaces = Vec::with_capacity(n);
        let mut first_half: Vec<Option<Vec<H>>> = vec![None; n];
        let mut second_half: Vec<Option<Vec<H>>> = vec![None; n];
        let mut spoke_rows = Vec::with_capacity(n);
        for k in 0..n {
            let (prev, next) = ((k + n - 1) % n, (k + 1) % n);
            let curves = [
                halves.get(prev).ok_or_else(bad)?[1].clone(),
                halves.get(next).ok_or_else(bad)?[0].clone(),
                spokes.get(k).cloned().ok_or_else(bad)?,
            ];
            let (space, mut rows) = compatible(&curves, &extra[0], degree)?;
            let spoke = rows.pop().ok_or_else(bad)?;
            let first = rows.pop().ok_or_else(bad)?;
            let second = rows.pop().ok_or_else(bad)?;
            *second_half.get_mut(prev).ok_or_else(bad)? = Some(second);
            *first_half.get_mut(next).ok_or_else(bad)? = Some(first);
            spoke_rows.push(spoke);
            spaces.push(space);
        }
        let got = |v: &[Option<Vec<H>>], k: usize| v.get(k).cloned().flatten().ok_or_else(bad);
        let space = |k: usize| spaces.get(k).cloned().ok_or_else(bad);
        let spoke_row = |k: usize| spoke_rows.get(k).cloned().ok_or_else(bad);
        let mut patches = Vec::with_capacity(n);
        for k in 0..n {
            let prev = (k + n - 1) % n;
            patches.push(Patch::coons(
                space(prev)?,
                space(k)?,
                [
                    &got(&first_half, k)?,
                    &spoke_row(prev)?,
                    &got(&second_half, prev)?,
                    &spoke_row(k)?,
                ],
            )?);
        }
        // Unknowns: the centre once, each spoke's points past its midpoint, each patch's
        // inside.
        let mut unknowns = 0usize;
        let mut next = || {
            unknowns += 1;
            unknowns - 1
        };
        let centre_id = next();
        let spoke_ids: Vec<Vec<usize>> = spaces
            .iter()
            .map(|sp| {
                (1..sp.point_count().saturating_sub(1))
                    .map(|_| next())
                    .collect()
            })
            .collect();
        let mut slots = Vec::with_capacity(n);
        for k in 0..n {
            let prev = (k + n - 1) % n;
            let [cu, cv] = patches.get(k).map(|p| p.counts).ok_or_else(bad)?;
            let mut s = vec![None; cu * cv];
            for j in 1..cv {
                for i in 1..cu {
                    let id = match (i == cu - 1, j == cv - 1) {
                        (true, true) => centre_id,
                        (true, false) => *spoke_ids
                            .get(k)
                            .and_then(|x| x.get(j - 1))
                            .ok_or_else(bad)?,
                        (false, true) => *spoke_ids
                            .get(prev)
                            .and_then(|x| x.get(i - 1))
                            .ok_or_else(bad)?,
                        (false, false) => next(),
                    };
                    if let Some(slot) = s.get_mut(i * cv + j) {
                        *slot = Some(id);
                    }
                }
            }
            slots.push(s);
        }
        let seams = (0..n)
            .map(|k| Seam {
                a: (k, 1),
                b: ((k + 1) % n, 2),
                alpha: [0.0, characteristic(n, true)],
                beta: [1.0, 1.0],
                ends: [End::Loop, End::Inner],
                crease: false,
            })
            .collect();
        Ok(Quilt {
            layout: IsoLayout::Centre,
            patches,
            slots,
            tied: vec![BTreeMap::new(); n],
            unknowns,
            seams,
        })
    }

    /// The ring (the pin's `Quilt::ring`, module docs).
    fn ring(
        work: &[Side],
        extra: &[Vec<f64>; 2],
        degree: usize,
        spec: &IsoSpec<'_>,
        faces: &[Corner],
    ) -> Result<Quilt, PatchError> {
        let bad = || defect("a ring of four sides");
        // A ring asked for its rim alone is flat either way over a flat one, and a foot held across
        // a crease below the tolerance takes the spoke out of the opening by hundreds of times the
        // crease (row PF12183). So its feet are held only within the rounding of the rim's points.
        // The degree asked is 1 at G0 with no points; the sides' own may be higher.
        let plain = degree == 1 && spec.points.is_empty();
        if work.len() != 4 {
            return Err(bad());
        }
        let start = |k: usize| -> Result<Point3, PatchError> {
            on_work(work.get(k % 4).ok_or_else(bad)?, 0.0).map(|x| x.0)
        };
        let mut middle = Vec3::ZERO;
        for side in work {
            middle += on_work(side, 0.5)?.0.to_vec();
        }
        let centre = middle * 0.25;
        let lift = |p: Vec3| [p.x, p.y, p.z, 1.0];
        let mut q = Vec::with_capacity(4);
        for k in 0..4 {
            let p = start(k)?.to_vec();
            q.push(lift(p + (centre - p) * 0.5));
        }
        let at = |k: usize| q.get(k % 4).copied().ok_or_else(bad);
        let mut radial = Vec::with_capacity(4);
        let mut inner = Vec::with_capacity(4);
        for k in 0..4 {
            radial.push(line(lift(start(k)?.to_vec()), at(k)?)?);
            inner.push(line(at(k)?, at(k + 1)?)?);
        }
        // One degree round the ring, so the inner patch's space is in every ring patch's.
        let degree = work
            .iter()
            .map(|s| s.work.degree())
            .fold(degree, usize::max);
        // The inner space: one span cut at the refinement's breaks and their mirror images
        // (the inner patch runs `i_2` and `i_3` back). The breaks are a uniform grid's, exact
        // binary fractions, so an image is a break already.
        let mut inner_breaks: Vec<f64> = extra[0].iter().flat_map(|x| [*x, 1.0 - x]).collect();
        inner_breaks.sort_by(f64::total_cmp);
        inner_breaks.dedup();
        let (inner_space, inner_rows) = compatible(&inner, &inner_breaks, degree)?;
        let mut ring_spaces = Vec::with_capacity(4);
        let mut side_rows = Vec::with_capacity(4);
        let mut far_rows = Vec::with_capacity(4);
        let mut ties = Vec::with_capacity(4);
        for (side, i_k) in work.iter().zip(&inner) {
            let (space, rows) = compatible(
                core::slice::from_ref(&onto(&side.work, &inner_breaks)?),
                &inner_breaks,
                degree,
            )?;
            side_rows.push(rows.into_iter().next().ok_or_else(bad)?);
            let far = i_k.embed(&space).map_err(PatchError::Compatible)?;
            far_rows.push(far.points().to_vec());
            ties.push(embedding(&inner_space, &space)?);
            ring_spaces.push(space);
        }
        let (spoke_space, spoke_rows) = compatible(&radial, &extra[0], degree)?;
        let row = |v: &[Vec<H>], k: usize| v.get(k).cloned().ok_or_else(bad);
        let reversed = |mut r: Vec<H>| {
            r.reverse();
            r
        };
        let mut patches = Vec::with_capacity(5);
        for k in 0..4 {
            patches.push(Patch::coons(
                ring_spaces.get(k).cloned().ok_or_else(bad)?,
                spoke_space.clone(),
                [
                    &row(&side_rows, k)?,
                    &row(&far_rows, k)?,
                    &row(&spoke_rows, k)?,
                    &row(&spoke_rows, (k + 1) % 4)?,
                ],
            )?);
        }
        patches.push(Patch::coons(
            inner_space.clone(),
            inner_space.clone(),
            [
                &row(&inner_rows, 0)?,
                &reversed(row(&inner_rows, 2)?),
                &reversed(row(&inner_rows, 3)?),
                &row(&inner_rows, 1)?,
            ],
        )?);
        let (ci, cv) = (inner_space.point_count(), spoke_space.point_count());
        let mut unknowns = 0usize;
        let mut next = || {
            unknowns += 1;
            unknowns - 1
        };
        let q_id: Vec<usize> = (0..4).map(|_| next()).collect();
        let spoke_ids: Vec<Vec<usize>> = (0..4)
            .map(|_| (1..cv.saturating_sub(1)).map(|_| next()).collect())
            .collect();
        let side_ids: Vec<Vec<usize>> = (0..4)
            .map(|_| (1..ci.saturating_sub(1)).map(|_| next()).collect())
            .collect();
        // Point m (from Q_k) of the inner side i_k in the inner space, and point j (from P_k)
        // of the spoke r_k.
        let on_side = |k: usize, m: usize| -> Option<usize> {
            if m == 0 {
                q_id.get(k % 4).copied()
            } else if m + 1 == ci {
                q_id.get((k + 1) % 4).copied()
            } else {
                side_ids.get(k % 4).and_then(|s| s.get(m - 1)).copied()
            }
        };
        let on_spoke = |k: usize, j: usize| -> Option<usize> {
            if j + 1 == cv {
                q_id.get(k % 4).copied()
            } else {
                spoke_ids.get(k % 4).and_then(|s| s.get(j - 1)).copied()
            }
        };
        let mut slots = Vec::with_capacity(5);
        let mut tied = Vec::with_capacity(5);
        for (k, (space, tie)) in ring_spaces.iter().zip(&ties).enumerate() {
            let cu = space.point_count();
            let mut s = vec![None; cu * cv];
            let mut t = BTreeMap::new();
            for (i, sum) in tie.iter().enumerate() {
                for j in 1..cv {
                    let flat = i * cv + j;
                    if j + 1 == cv {
                        // The inner side's row: its points in the inner space, carried.
                        let terms = sum
                            .iter()
                            .map(|&(m, c)| on_side(k, m).map(|id| (id, c)))
                            .collect::<Option<Vec<_>>>()
                            .ok_or_else(bad)?;
                        t.insert(flat, terms);
                        continue;
                    }
                    let id = if i == 0 {
                        on_spoke(k, j)
                    } else if i + 1 == cu {
                        on_spoke(k + 1, j)
                    } else {
                        Some(next())
                    };
                    if let Some(slot) = s.get_mut(flat) {
                        *slot = Some(id.ok_or_else(bad)?);
                    }
                }
            }
            slots.push(s);
            tied.push(t);
        }
        let mut s = vec![None; ci * ci];
        for j in 0..ci {
            for i in 0..ci {
                let id = if j == 0 {
                    on_side(0, i)
                } else if i + 1 == ci {
                    on_side(1, j)
                } else if j + 1 == ci {
                    on_side(2, ci - 1 - i)
                } else if i == 0 {
                    on_side(3, ci - 1 - j)
                } else {
                    Some(next())
                };
                if let Some(slot) = s.get_mut(i * ci + j) {
                    *slot = Some(id.ok_or_else(bad)?);
                }
            }
        }
        slots.push(s);
        tied.push(BTreeMap::new());
        // The seams: spoke r_k between ring patches k - 1 (its u = 1) and k (its u = 0),
        // glued at P_k by what the loop's two sides there ask and at Q_k by the valence-3
        // characteristic; side i_k between ring patch k (its v = 1, from Q_(k+1) to Q_k) and
        // the inner patch (its side k).
        let mut seams = Vec::with_capacity(8);
        for k in 0..4 {
            let prev = (k + 3) % 4;
            let (Some(a), Some(b)) = (patches.get(prev), patches.get(k)) else {
                return Err(bad());
            };
            let (da, db) = (
                a.eval([1.0, 0.0], [1, 0])?,
                b.eval([0.0, 0.0], [1, 0])? * -1.0,
            );
            let l = b.eval([0.0, 0.0], [0, 1])?;
            let (way, hold) = match faces.get(k).copied().ok_or_else(bad)? {
                Corner::Open if plain => {
                    let at = b.eval([0.0, 0.0], [0, 0])?;
                    let far = [at, da, db].iter().map(|v| v.length()).fold(0.0, f64::max);
                    (l, Hold::Within(FOOT_ROUNDINGS * f64::EPSILON * far))
                }
                Corner::Open => (l, Hold::Within(spec.tol)),
                Corner::Clash => (l, Hold::Never),
                Corner::Agreed(leave) => (
                    agreed_way(da, db, l, leave, spec.corner_turn)?,
                    Hold::Always,
                ),
            };
            let (beta, alpha, crease) = match foot_gluing(da, db, way, hold) {
                Foot::Smooth { beta, alpha } => (beta, alpha, false),
                Foot::Crease { beta } => (beta, 0.0, true),
            };
            seams.push(Seam {
                a: (prev, 1),
                b: (k, 3),
                alpha: [alpha, characteristic(3, true)],
                beta: [beta, 1.0],
                ends: [End::Loop, End::Inner],
                crease,
            });
        }
        let towards = characteristic(3, true);
        for k in 0..4 {
            seams.push(Seam {
                a: (k, 2),
                b: (4, k),
                alpha: [-towards, towards],
                beta: [1.0, 1.0],
                ends: [End::Inner, End::Inner],
                crease: false,
            });
        }
        Ok(Quilt {
            layout: IsoLayout::Ring,
            patches,
            slots,
            tied,
            unknowns,
            seams,
        })
    }

    /// Whether the first span along a spoke from a crease of the loop runs into the share of
    /// it held smooth: the loop's row, which cannot join smoothly there, would then still
    /// weigh on the held stations (the pin's `kink_cramped`).
    // perf: a freed foot takes 8 spans, where a foot held smooth took 1 to 4: 8.7e8
    // instructions a fill for 1.6e8 to 3.3e8 (for 1.15e9 at a rise of 1 on 9, folded first).
    // Fills with no freed foot: within 4 %. A knot at `CLASH_SHARE` alone would do with fewer.
    fn crease_reaches_the_seam(&self) -> bool {
        self.seams.iter().filter(|s| s.crease).any(|s| {
            self.patches.get(s.a.0).is_some_and(|p| {
                let along = if s.a.1 % 2 == 0 { &p.ku } else { &p.kv };
                breaks(along).get(1).is_none_or(|t| *t > CLASH_SHARE)
            })
        })
    }

    /// The unknowns that patch `p`'s control point `flat` is a sum of, with their
    /// coefficients: one for a free point, a tied point's; none where the loop holds it.
    fn terms(&self, p: usize, flat: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let own = self
            .slots
            .get(p)
            .and_then(|s| s.get(flat))
            .copied()
            .flatten();
        let sum = self
            .tied
            .get(p)
            .and_then(|t| t.get(&flat))
            .map_or(&[][..], Vec::as_slice);
        own.map(|id| (id, 1.0))
            .into_iter()
            .chain(sum.iter().copied())
    }

    /// Whether the fill solves for patch `p`'s control point `flat`: the loop does not hold it.
    fn is_free(&self, p: usize, flat: usize) -> bool {
        self.terms(p, flat).next().is_some()
    }

    /// Write the unknowns' values into every patch that holds them, and the tied points.
    fn set(&mut self, values: &[Point3]) {
        for ((patch, slots), tied) in self.patches.iter_mut().zip(&self.slots).zip(&self.tied) {
            for (p, s) in patch.net.iter_mut().zip(slots) {
                if let Some(v) = s.and_then(|s| values.get(s)) {
                    *p = *v;
                }
            }
            for (&flat, terms) in tied {
                if let Some(p) = patch.net.get_mut(flat) {
                    // the coefficients sum to one: an affine combination of points
                    let sum = terms.iter().fold(Vec3::ZERO, |sum, &(id, c)| {
                        sum + values.get(id).map_or(Vec3::ZERO, |v| v.to_vec() * c)
                    });
                    *p = Point3::new(sum.x, sum.y, sum.z);
                }
            }
        }
    }

    /// Every unknown's value, as the patches hold it.
    fn values(&self) -> Vec<Point3> {
        let mut out = vec![Point3::ORIGIN; self.unknowns];
        for (patch, slots) in self.patches.iter().zip(&self.slots) {
            for (p, s) in patch.net.iter().zip(slots) {
                if let Some(v) = s.and_then(|s| out.get_mut(s)) {
                    *v = *p;
                }
            }
        }
        out
    }
}

/// The distinct knots of a knot vector.
fn breaks(kv: &KnotVector) -> Vec<f64> {
    let mut out = kv.knots().to_vec();
    out.dedup();
    out
}

/// Stations along a side in `kv` (the pin's `station_count`).
fn station_count(kv: &KnotVector) -> usize {
    (breaks(kv).len().saturating_sub(1) * STATIONS_PER_SPAN)
        .max(STATIONS_PER_POINT * kv.point_count())
        .max(MIN_STATIONS)
}

/// Whether the spans may be halved in the `wanted` directions (both when the patches share
/// spaces) (the pin's `refinable`).
fn refinable(spans: [usize; 2], wanted: [bool; 2], shared: bool, unknowns: usize) -> bool {
    let wanted = if shared { [true; 2] } else { wanted };
    let grows = wanted.iter().filter(|w| **w).count() as u32;
    let spans_ok = spans
        .iter()
        .zip(wanted)
        .all(|(s, w)| !w || s * 2 <= MAX_ISO_SPANS);
    spans_ok && unknowns.saturating_mul(2usize.pow(grows)) <= MAX_BANDED_POINTS
}

/// Halve every span in the `wanted` directions (the pin's `halve`): one patch's own spans;
/// where patches share spaces, every space takes the middles of the uniform grid as fine as
/// the refinement has reached.
fn halve(extra: &mut [Vec<f64>; 2], spans: &mut [usize; 2], quilt: &Quilt, wanted: [bool; 2]) {
    if !quilt.seams.is_empty() {
        let n = spans[0];
        extra[0].extend((0..n).map(|i| (2 * i + 1) as f64 / (2 * n) as f64));
        spans[0] *= 2;
        spans[1] *= 2;
        return;
    }
    let Some(patch) = quilt.patches.first() else {
        return;
    };
    for (d, kv) in [&patch.ku, &patch.kv].into_iter().enumerate() {
        if wanted.get(d).copied().unwrap_or(false)
            && let (Some(e), Some(n)) = (extra.get_mut(d), spans.get_mut(d))
        {
            e.extend(
                breaks(kv)
                    .windows(2)
                    .filter_map(|w| Some(0.5 * (w.first()? + w.get(1)?))),
            );
            *n *= 2;
        }
    }
}

/// A station of a side with a face across, on a patch (the pin's `Station`).
struct Station {
    patch: usize,
    side: usize,
    uv: [f64; 2],
    across: (usize, usize, f64),
    normal: Vec3,
    leave: Vec3,
    /// The face as a height over its tangent plane, G2 and up.
    jet: Option<Jet>,
    /// The order asked here ([`Asked::order`]): orders up to `full` at full weight, those
    /// above it at `fade`.
    order: usize,
    full: usize,
    /// The smoothstep fade near a corner whose faces agree to less.
    fade: f64,
    /// Clear of the corners (by [`CORNER_SHARE`]) and asked its full order: its jumps are
    /// measured.
    clear: bool,
    /// How far (radians) the edge leans out of the face's tangent plane here.
    tilt: f64,
    /// Held to the angle tolerance.
    held: bool,
    /// The weak rows' targets: `w . c' = speed`, `t . c' = slide`.
    speed: f64,
    slide: f64,
}

/// Where the working parameter `s` of loop side `k` lies on the quilt: patch, its side and
/// the fraction along it.
fn on_quilt(layout: IsoLayout, n: usize, k: usize, s: f64) -> (usize, usize, f64) {
    match layout {
        IsoLayout::One => (0, k, s),
        IsoLayout::Ring => (k, 0, s),
        IsoLayout::Centre if s < 0.5 => (k, 0, 2.0 * s),
        IsoLayout::Centre => ((k + 1) % n, 3, 2.0 * s - 1.0),
    }
}

/// The stations of every side with a face across, placed on the quilt's start: enough for
/// the side's space (the pin's `stations`).
#[allow(clippy::too_many_arguments)]
fn placed(
    given: &[PatchSide],
    work: &[Side],
    sides: &[Side],
    shares: &[Vec<Share>],
    quilt: &Quilt,
    stations: &mut StationsFn<'_>,
    corners: &[usize],
    pay: &mut dyn FnMut(usize) -> Result<(), PatchError>,
) -> Result<Vec<Station>, PatchError> {
    let n = sides.len();
    let mut out = Vec::new();
    for (k, side) in sides.iter().enumerate() {
        let chain = shares.get(k).ok_or(defect("a side's edges"))?;
        // The side's runs on the patches' sides, each cut by the side's edges: as many
        // stations on each piece as its share of the run asks (the pin's).
        for run in side_runs(quilt, n, k)? {
            let [lo, hi] = run.range;
            for sh in chain {
                let (lo_e, hi_e) = (sh.at[0].max(lo), sh.at[1].min(hi));
                if lo_e >= hi_e {
                    continue;
                }
                let count = if lo_e == lo && hi_e == hi {
                    run.count
                } else {
                    ((run.count as f64) * (hi_e - lo_e) / (hi - lo))
                        .ceil()
                        .max(2.0) as usize
                };
                pay(count)?;
                let edge = work.get(sh.edge).ok_or(defect("a side's edge"))?;
                let given = given.get(sh.edge).ok_or(defect("a given side"))?;
                // Whether the edge runs its curve's way round the loop.
                let start = on_work(edge, 0.0)?.0;
                let forward = given.curve.point(given.interval.min()).distance(start)
                    <= given.curve.point(given.interval.max()).distance(start);
                // Evenly in the side's working parameter (the pin's, its sides' own
                // parameters), each asked of the caller at its fraction of the edge.
                let ws: Vec<f64> = (0..count)
                    .map(|i| lo_e + (hi_e - lo_e) * (i as f64 + 0.5) / count as f64)
                    .collect();
                let mut xs = Vec::with_capacity(ws.len());
                for &w in &ws {
                    let x = sh.on_edge(w);
                    xs.push(fraction(given, forward, on_work(edge, x)?.0, x));
                }
                let found = read(stations, sh.edge, &xs)?;
                for (&s, (_, across)) in ws.iter().zip(found) {
                    let Some(across) = across else { continue };
                    let (patch, on, t) = on_quilt(quilt.layout, n, k, s);
                    let Some(p) = quilt.patches.get(patch) else {
                        continue;
                    };
                    let (uv, (du, dv, sign)) = station_on(on, t);
                    // Near a corner whose faces agree to less: the orders above not asked
                    // within the share, faded in over the next; not held where they clash.
                    let want = asked(&across);
                    let ask = Asked::near(
                        want,
                        [
                            (corners.get(k).copied().unwrap_or(usize::MAX), s),
                            (
                                corners.get((k + 1) % n).copied().unwrap_or(usize::MAX),
                                1.0 - s,
                            ),
                        ],
                    );
                    let clear = s > CORNER_SHARE && s < 1.0 - CORNER_SHARE && ask.full == want;
                    let (nrm, w) = (across.normal, across.leave);
                    let d = p.eval(uv, [du, dv])? * sign;
                    let slide = d.dot(nrm.cross(w));
                    let speed = (d.dot(d) - slide * slide).max(0.0).sqrt();
                    let tangent = on_work(side, s)?.1;
                    let tilt = tangent.normalized().map_or(0.0, |t| {
                        fmath::asin(t.as_vec().dot(nrm).abs().clamp(0.0, 1.0))
                    });
                    out.push(Station {
                        patch,
                        side: on,
                        uv,
                        across: (du, dv, sign),
                        normal: nrm,
                        leave: w,
                        jet: across.jet,
                        order: ask.order(),
                        full: ask.full,
                        fade: ask.fade,
                        clear,
                        tilt,
                        held: ask.held,
                        speed,
                        slide,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// One condition row: `sum along . P = value` over its terms' control points (patch, i,
/// j), weighed.
#[derive(Clone)]
struct Row {
    terms: Vec<(usize, usize, usize, Vec3)>,
    value: f64,
    weight: f64,
}

/// The terms of patch `p`'s derivative coefficients taken along `dir`.
fn along(p: usize, c: &[Term], dir: Vec3) -> Vec<(usize, usize, usize, Vec3)> {
    c.iter().map(|&(i, j, x)| (p, i, j, dir * x)).collect()
}

/// The three rows `sum terms . P = value` on each coordinate.
fn on_each_axis(rows: &mut Vec<Row>, terms: &[(usize, Vec<Term>)], value: Vec3, weight: f64) {
    for (axis, v) in [
        (Vec3::new(1.0, 0.0, 0.0), value.x),
        (Vec3::new(0.0, 1.0, 0.0), value.y),
        (Vec3::new(0.0, 0.0, 1.0), value.z),
    ] {
        rows.push(Row {
            terms: terms.iter().flat_map(|(p, c)| along(*p, c, axis)).collect(),
            value: v,
            weight,
        });
    }
}

/// `c` scaled by `x`.
fn scaled(c: Vec<Term>, x: f64) -> Vec<Term> {
    c.into_iter().map(|(i, j, v)| (i, j, v * x)).collect()
}

/// The free points by least squares, rounds of them with points or orders above G1, and
/// what the last achieves along each direction (the pin's `solve`). `pay` is asked for the
/// equations' products before they are made.
fn solve(
    mut quilt: Quilt,
    stations: &[Station],
    spec: &IsoSpec<'_>,
    pay: &mut Pay<'_>,
) -> Result<(Quilt, IsoAchieved, Along), PatchError> {
    let spoke_count = spoke_count(&quilt);
    if quilt.unknowns == 0 {
        let located = spec
            .points
            .iter()
            .map(|p| nearest(&quilt, *p))
            .collect::<Vec<_>>();
        let (a, along) = measure(&quilt, stations, spec.points, &located, spoke_count)?;
        return Ok((quilt, a, along));
    }
    if quilt.unknowns > MAX_BANDED_POINTS {
        return Err(defect("more free points than one solve takes"));
    }
    let top = stations.iter().map(|s| s.order).max().unwrap_or(1);
    // The fairing energy of order n + 1 for a fill asked G^n (the thin plate up to G1).
    let fairing = top.max(1) + 1;
    let energy = quilt
        .patches
        .iter()
        .map(|p| energy(p, fairing, pay))
        .collect::<Result<Vec<_>, _>>()?;
    let smooth = knot_line_rows(&quilt, spec.angle_tol)?;
    let regularization = scx_forms::fill::guide_regularization(
        quilt.patches.iter().flat_map(|p| p.net.iter().copied()),
        spec.points.iter().copied(),
        spec.tol,
    );
    // The free points are solved for as offsets from a point of the fill, so a fill far from
    // the origin is the one near it moved ([`least_squares`]; the pin's #2501467).
    let origin = quilt
        .patches
        .first()
        .and_then(|p| p.net.first())
        .copied()
        .unwrap_or(Point3::ORIGIN);
    let mut located: Vec<(usize, [f64; 2])> = Vec::new();
    let mut achieved = IsoAchieved::default();
    let mut most = Along::default();
    let rounds = if top >= 2 {
        ROUNDS_PER_ORDER * top
    } else {
        ROUNDS
    };
    for round in 0..rounds {
        let mut rows = smooth.clone();
        for s in stations {
            let Some(patch) = quilt.patches.get(s.patch) else {
                continue;
            };
            linkage_rows(&mut rows, patch, s)?;
        }
        // Across each spoke the two patches' derivatives away from it are opposed, up to
        // the gluing functions.
        for seam in &quilt.seams {
            let ((pa, sa), (pb, sb)) = (seam.a, seam.b);
            let (Some(a), Some(b)) = (quilt.patches.get(pa), quilt.patches.get(pb)) else {
                continue;
            };
            for i in 0..spoke_count {
                let t = (i as f64 + 0.5) / spoke_count as f64;
                if seam.is_free(t) {
                    continue;
                }
                let (ua, ub) = seam.at(t);
                let (alpha, beta) = seam.gluing(t);
                let ((_, (da, ea, ga)), (_, (db, eb, gb))) =
                    (station_on(sa, t), station_on(sb, 1.0 - t));
                let (la, ma, ha) = along_side(sa);
                on_each_axis(
                    &mut rows,
                    &[
                        (pa, scaled(a.row(ua, [da, ea], [false; 2])?, -ga)),
                        (pb, scaled(b.row(ub, [db, eb], [false; 2])?, -gb * beta)),
                        (pa, scaled(a.row(ua, [la, ma], [false; 2])?, -alpha * ha)),
                    ],
                    Vec3::ZERO,
                    1.0,
                );
            }
        }
        for (p, (k, uv)) in spec.points.iter().zip(&located) {
            let Some(on) = quilt.patches.get(*k) else {
                continue;
            };
            on_each_axis(
                &mut rows,
                &[(*k, on.row(*uv, [0, 0], [false; 2])?)],
                *p - origin,
                1.0,
            );
        }
        let solved = least_squares(&quilt, &rows, &energy, regularization, origin, pay)?;
        quilt.set(&solved);
        located = spec.points.iter().map(|p| nearest(&quilt, *p)).collect();
        (achieved, most) = measure(&quilt, stations, spec.points, &located, spoke_count)?;
        if top < 2 && spec.points.is_empty() && round == 0 {
            break;
        }
    }
    Ok((quilt, achieved, most))
}

/// Stations along each spoke: the most along any patch's u (the pin's count).
fn spoke_count(quilt: &Quilt) -> usize {
    quilt
        .patches
        .iter()
        .map(|p| station_count(&p.ku))
        .max()
        .unwrap_or(0)
}

/// The quilt with its middle filled out by `crown` times the loop's `size` along the
/// patches' normals (to the side the faces across face), on control points clear of the
/// rows the conditions hold (`n + 1` rows from a G^n side), so the loop and what is held
/// across it do not move (the pin's `crowned`). One patch rises by
/// `16 u (1 - u) v (1 - v)`; patches about a centre by `u (2 - u) v (2 - v)` (nought on the
/// loop, one at the centre, the same on a spoke from either side); a ring's patches by
/// `v (2 - v)` from the loop, its inner patch by one. Each control point moves at its
/// Greville abscissae, once however many patches hold it.
fn crowned(
    mut quilt: Quilt,
    stations: &[Station],
    crown: f64,
    size: f64,
) -> Result<Quilt, PatchError> {
    let held = 1 + stations.iter().map(|s| s.order).max().unwrap_or(0);
    // Out to the side the faces across face (the patches all turn one way).
    let mut facing = 0.0;
    for s in stations {
        if let Some(n) = quilt.patches.get(s.patch).and_then(|p| p.normal(s.uv)) {
            facing += n.dot(s.normal);
        }
    }
    let out = if facing < 0.0 { -1.0 } else { 1.0 };
    let layout = quilt.layout;
    let about_centre = layout != IsoLayout::One;
    let bump = |k: usize, x: f64, y: f64| match layout {
        IsoLayout::One => 16.0 * x * (1.0 - x) * y * (1.0 - y),
        IsoLayout::Centre => x * (2.0 - x) * y * (2.0 - y),
        IsoLayout::Ring if k < 4 => y * (2.0 - y),
        IsoLayout::Ring => 1.0,
    };
    let mut moved: Vec<Option<Point3>> = vec![None; quilt.unknowns];
    let mut any = false;
    for (k, patch) in quilt.patches.iter().enumerate() {
        let [cu, cv] = patch.counts;
        let greville = |kv: &KnotVector| {
            shared::greville(kv).map_err(|_| defect("a Greville abscissa's knots"))
        };
        let (gu, gv) = (greville(&patch.ku)?, greville(&patch.kv)?);
        // The rows clear of those the conditions hold, from the loop's sides of each patch (a
        // ring patch's sides across the loop are spokes; the inner patch has none).
        let ring = layout == IsoLayout::Ring && k < 4;
        let inside = layout == IsoLayout::Ring && k >= 4;
        let first = |across_loop: bool| {
            if inside || (ring && across_loop) {
                0
            } else {
                held
            }
        };
        let far = |c: usize| {
            if about_centre {
                c
            } else {
                c.saturating_sub(held)
            }
        };
        for j in first(false)..far(cv) {
            for i in first(true)..far(cu) {
                let own = quilt.slots.get(k).and_then(|s| s.get(patch.flat(i, j)));
                let Some(id) = own.copied().flatten() else {
                    continue;
                };
                let (x, y) = (
                    gu.get(i).copied().unwrap_or(0.5),
                    gv.get(j).copied().unwrap_or(0.5),
                );
                let Some(n) = patch.normal([x, y]) else {
                    continue;
                };
                let (Some(slot), Some(p)) = (moved.get_mut(id), patch.net.get(patch.flat(i, j)))
                else {
                    continue;
                };
                if slot.is_none() {
                    *slot = Some(*p + n * (out * crown * size * bump(k, x, y)));
                    any = true;
                }
            }
        }
    }
    if !any {
        return Err(PatchError::Unsupported(PatchUnsupported::CrownRoom));
    }
    let mut values = quilt.values();
    for (x, v) in values.iter_mut().zip(moved) {
        *x = v.unwrap_or(*x);
    }
    quilt.set(&values);
    Ok(quilt)
}

/// Whether `s` has an interior knot repeated at least its degree in either direction: where
/// test 4 reads it ([`scx_surface::crease`]).
fn has_full_knot(s: &NurbsSurface<3>) -> bool {
    [ParamAxis::U, ParamAxis::V].into_iter().any(|axis| {
        let p = s.degree(axis);
        let kv = s.knot_vector(axis);
        let (Some(&t0), Some(&t1)) = (kv.knots().first(), kv.knots().last()) else {
            return false;
        };
        kv.breakpoints().any(|(t, m)| t0 < t && t < t1 && m >= p)
    })
}

/// The derivatives `[c', c'', ..., c^(order)]` of the linkage curve leaving a station across
/// its side into the patch: the iso-parameter curve, growing into the patch (the pin's
/// `linkage`).
fn linkage(patch: &Patch, s: &Station, order: usize) -> Result<Vec<Vec3>, PatchError> {
    let (du, dv, sign) = s.across;
    (1..=order)
        .map(|k| Ok(patch.eval(s.uv, [k * du, k * dv])? * sign_power(sign, k)))
        .collect()
}

/// `sign^k` for a sign of one.
fn sign_power(sign: f64, k: usize) -> f64 {
    if sign < 0.0 && !k.is_multiple_of(2) {
        -1.0
    } else {
        1.0
    }
}

/// The mean span across a station's side: of v for sides 0 and 2, of u for 1 and 3.
fn span_across(patch: &Patch, side: usize) -> f64 {
    let kv = if side.is_multiple_of(2) {
        &patch.kv
    } else {
        &patch.ku
    };
    1.0 / breaks(kv).len().saturating_sub(1).max(1) as f64
}

/// A station's rows, linearised about the patch as it stands (the pin's `linkage_rows`):
/// - G1: `n . c' = 0`, and the weak rows `w . c' = s`, `t . c' = a` in the face's tangent
///   plane only (`t = n x w`), so they never pull against the G1 row;
/// - orders k = 2 ..= n: `n . c^(k) = T_k(x_1 ... x_(k-1))` (`Jet::linearised`) by Newton's
///   method: `T_k` replaced by its tangent at the last solution's `x0`, so the row is
///   `n . c^(k) - sum_j grad_j T_k . x_j = T_k(x0) - sum_j grad_j T_k . x0_j`, with
///   `x_j = (t . c^(j), w . c^(j))`; each weighed by `h^(k-1)` against the G1 row (`h` the
///   span across), so every order says how far it misses over one span.
///
/// Orders up to the station's `full` take weight 1, those above its `fade`; a station asking
/// order 0 (faded out at a clashing corner) has no rows.
fn linkage_rows(rows: &mut Vec<Row>, patch: &Patch, s: &Station) -> Result<(), PatchError> {
    let (du, dv, sign) = s.across;
    let (n, w) = (s.normal, s.leave);
    let t = n.cross(w);
    // The coefficients of c' ... c^(order) on the control points.
    let derivative: Vec<Vec<Term>> = (1..=s.order)
        .map(|k| {
            Ok(scaled(
                patch.row(s.uv, [k * du, k * dv], [false; 2])?,
                sign_power(sign, k),
            ))
        })
        .collect::<Result<_, PatchError>>()?;
    let Some(first) = derivative.first() else {
        return Ok(());
    };
    let fade = if s.full >= 1 { 1.0 } else { s.fade };
    rows.push(Row {
        terms: along(s.patch, first, n),
        value: 0.0,
        weight: fade,
    });
    for (dir, value) in [(w, s.speed), (t, s.slide)] {
        rows.push(Row {
            terms: along(s.patch, first, dir),
            value,
            weight: fade * HERMITE_WEIGHT,
        });
    }
    let Some(jet) = s.jet else {
        return Ok(());
    };
    let c = linkage(patch, s, jet.order)?;
    let x0: Vec<[f64; 2]> = c.iter().map(|d| [d.dot(t), d.dot(w)]).collect();
    let Some(targets) = jet.linearised(&x0) else {
        return Ok(());
    };
    let span = span_across(patch, s.side);
    for (k, target) in (2..=s.order).zip(targets) {
        let Some(top) = derivative.get(k - 1) else {
            continue;
        };
        let mut terms = along(s.patch, top, n);
        let mut value = target.value;
        for (j, (g, x)) in target.gradient.iter().zip(&x0).enumerate().take(k - 1) {
            let Some(cj) = derivative.get(j) else {
                continue;
            };
            terms.extend(along(s.patch, cj, (t * g[0] + w * g[1]) * -1.0));
            value -= g[0] * x[0] + g[1] * x[1];
        }
        let fade = if k <= s.full { 1.0 } else { s.fade };
        let e = i32::try_from(k).unwrap_or(i32::MAX).saturating_sub(1);
        rows.push(Row {
            terms,
            value,
            weight: fade * fmath::powi(span, e),
        });
    }
    Ok(())
}

/// Rows keeping each patch tangent continuous across its own C0 knot lines (the pin's
/// `knot_line_rows`): the derivative across from the right is the one from the left times
/// the ratio the crossing sides have there, blended linearly between them; a line where a
/// crossing side turns a corner is left alone.
fn knot_line_rows(quilt: &Quilt, angle_tol: f64) -> Result<Vec<Row>, PatchError> {
    let mut rows = Vec::new();
    let cos = fmath::cos(angle_tol);
    for (k, patch) in quilt.patches.iter().enumerate() {
        for d in 0..2 {
            let (space, other) = if d == 0 {
                (&patch.ku, &patch.kv)
            } else {
                (&patch.kv, &patch.ku)
            };
            let count = station_count(other);
            for (x, m) in space.interior_breakpoints() {
                if m < space.degree() {
                    continue;
                }
                let at = |t: f64| if d == 0 { [x, t] } else { [t, x] };
                let order = if d == 0 { [1, 0] } else { [0, 1] };
                let across = |t: f64, left: bool| {
                    patch.row(
                        at(t),
                        order,
                        if d == 0 { [left, false] } else { [false, left] },
                    )
                };
                let speed = |row: &[Term]| {
                    row.iter().fold(Vec3::ZERO, |s, &(i, j, c)| {
                        s + patch
                            .net
                            .get(patch.flat(i, j))
                            .map_or(Vec3::ZERO, |p| p.to_vec() * c)
                    })
                };
                let ratio = |t: f64| -> Result<Option<f64>, PatchError> {
                    let (a, b) = (speed(&across(t, true)?), speed(&across(t, false)?));
                    let (la, lb) = (a.length(), b.length());
                    if !(la > 0.0 && lb > 0.0) {
                        return Ok(None);
                    }
                    Ok((a.dot(b) / (la * lb) >= cos).then_some(lb / la))
                };
                // A three-sided patch's pole takes the other end's ratio.
                let (r0, r1) = match [ratio(0.0)?, ratio(1.0)?] {
                    [Some(a), Some(b)] => (a, b),
                    [Some(a), None] | [None, Some(a)] if patch.pole && d == 1 => (a, a),
                    _ => continue,
                };
                for i in 0..count {
                    let t = (i as f64 + 0.5) / count as f64;
                    let r = r0 * (1.0 - t) + r1 * t;
                    let mut terms = across(t, false)?;
                    terms.extend(across(t, true)?.into_iter().map(|(i, j, c)| (i, j, -r * c)));
                    on_each_axis(&mut rows, &[(k, terms)], Vec3::ZERO, 1.0);
                }
            }
        }
    }
    Ok(rows)
}

/// A patch's fairing energy for a fill asked G^n, between its control points (flat indices
/// `i * cv + j`; the pin's `energy`): the thin plate (order 2) and, for `m = n + 1 > 2`, the
/// energy of order `m`, each scaled to unit trace. The higher order spreads the change the
/// conditions ask (of curvature, of its rate) over the fill rather than squeezing it into
/// the first span along its sides; the thin plate, whose null space (the planes) the loop
/// pins, keeps the system definite where the higher order's is not.
fn energy(
    patch: &Patch,
    m: usize,
    pay: &mut Pay<'_>,
) -> Result<Vec<(usize, usize, f64)>, PatchError> {
    let thin = energy_of(patch, 2, pay)?;
    if m <= 2 {
        return Ok(thin);
    }
    let high = energy_of(patch, m, pay)?;
    let trace = |e: &[(usize, usize, f64)]| {
        e.iter()
            .filter(|(a, b, _)| a == b)
            .map(|(_, _, x)| *x)
            .sum::<f64>()
    };
    let (t2, tm) = (trace(&thin), trace(&high));
    if !(t2 > 0.0 && tm > 0.0) {
        return Ok(thin);
    }
    Ok(thin
        .into_iter()
        .map(|(a, b, x)| (a, b, x / t2))
        .chain(high.into_iter().map(|(a, b, x)| (a, b, x / tm)))
        .collect())
}

/// A patch's fairing energy of order `m` between its control points (flat indices
/// `i * cv + j`): `int int sum_r C(m, r) |d_u^r d_v^(m - r) S|^2`, the terms
/// `G_u^(r) x G_v^(m - r)` of the spaces' Gram matrices; order 2 is the thin plate
/// `S_uu^2 + 2 S_uv^2 + S_vv^2` (the pin's `energy_of`).
fn energy_of(
    patch: &Patch,
    m: usize,
    pay: &mut Pay<'_>,
) -> Result<Vec<(usize, usize, f64)>, PatchError> {
    let (gu, gv) = (gram(&patch.ku, m)?, gram(&patch.kv, m)?);
    let at = |g: &[Vec<Vec<f64>>], r: usize, a: usize, b: usize| {
        g.get(r)
            .and_then(|x| x.get(a))
            .and_then(|x| x.get(b))
            .copied()
            .unwrap_or(0.0)
    };
    let [cu, cv] = patch.counts;
    let mut out = Vec::new();
    for i in 0..cu {
        // a product an order, for each pair with a point of this row
        pay(products(cu * (m + 1), cv * cv))?;
        for k in 0..cu {
            for j in 0..cv {
                for l in 0..cv {
                    let e: f64 = (0..=m)
                        .map(|r| binomial(m, r) * at(&gu, r, i, k) * at(&gv, m - r, j, l))
                        .sum();
                    if e != 0.0 {
                        out.push((i * cv + j, k * cv + l, e));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The Gram matrices `int N_a^(r) N_b^(r)` for r = 0 ..= `m` (at most the basis rows'
/// [`scx_forms::fill::basis::MAX_ORDER`]; Gauss-Legendre on each span, exact for the
/// degrees used) (the pin's `gram`).
fn gram(kv: &KnotVector, m: usize) -> Result<Vec<Vec<Vec<f64>>>, PatchError> {
    const TOP: usize = scx_forms::fill::basis::MAX_ORDER;
    if m > TOP {
        return Err(defect("a fairing order past the basis rows'"));
    }
    let n = kv.point_count();
    let mut g = vec![vec![vec![0.0; n]; n]; m + 1];
    for w in breaks(kv).windows(2) {
        let (Some(&lo), Some(&hi)) = (w.first(), w.get(1)) else {
            continue;
        };
        for (x, wt) in GAUSS6 {
            let t = 0.5 * (lo + hi) + 0.5 * (hi - lo) * x;
            let weight = 0.5 * (hi - lo) * wt;
            let jet = kv
                .basis_jet::<TOP>(t, Approach::Above)
                .map_err(PatchError::Compatible)?;
            let first = jet.first();
            for (r, gr) in g.iter_mut().enumerate() {
                let vals = jet.row(r).ok_or(defect("a basis row"))?;
                for (a, va) in vals.iter().enumerate() {
                    for (c, vc) in vals.iter().enumerate() {
                        if let Some(cell) =
                            gr.get_mut(first + a).and_then(|row| row.get_mut(first + c))
                        {
                            *cell += weight * va * vc;
                        }
                    }
                }
            }
        }
    }
    Ok(g)
}

/// The free points minimising the weighed rows' squares plus a vanishing multiple of the
/// energy, the loop's rows held: the normal equations by Cholesky, banded for one patch,
/// the block solver for several (the pin's `least_squares`).
///
/// The points are taken as offsets from `origin`, a point of the fill: rows of a position give
/// theirs from it, and the other rows (of derivatives) and the energy do not change when every
/// point moves alike. Solved about the world origin instead, a fill far from it came out off
/// the same fill near it moved (the energy that decides the free points is weak against the
/// rounding of large coordinates; the pin's #2501467).
fn least_squares(
    quilt: &Quilt,
    rows: &[Row],
    energy: &[Vec<(usize, usize, f64)>],
    regularization: f64,
    origin: Point3,
    pay: &mut Pay<'_>,
) -> Result<Vec<Point3>, PatchError> {
    let flat =
        |p: usize, i: usize, j: usize| quilt.patches.get(p).map_or(usize::MAX, |x| x.flat(i, j));
    let dim = 3 * quilt.unknowns;
    let solve_err = |e| match e {
        SolveError::BlocksNonFinite
        | SolveError::FitNonFinite
        | SolveError::FitSingular
        | SolveError::PatchNonFinite
        | SolveError::PatchSingular => PatchError::Unsupported(PatchUnsupported::IsoSingular),
        SolveError::Halted(e) => e.into(),
        _ => defect("the fill's normal equations"),
    };
    let mut a = if quilt.seams.is_empty() {
        // The widest coupling between two unknowns (the pin's `bandwidth`).
        let mut bw = 0usize;
        for r in rows {
            let ids = r
                .terms
                .iter()
                .flat_map(|&(p, i, j, _)| quilt.terms(p, flat(p, i, j)).map(|t| t.0));
            let (lo, hi) = ids.fold((usize::MAX, 0usize), |(lo, hi), x| (lo.min(x), hi.max(x)));
            if lo <= hi {
                bw = bw.max(3 * (hi - lo) + 2);
            }
        }
        for (p, entries) in energy.iter().enumerate() {
            for &(f, g, _) in entries {
                for (x, _) in quilt.terms(p, f) {
                    for (y, _) in quilt.terms(p, g) {
                        bw = bw.max(3 * x.abs_diff(y) + 2);
                    }
                }
            }
        }
        Normal::new(dim, bw).map_err(solve_err)?
    } else {
        Normal::blocks(block_owners(quilt)).map_err(solve_err)?
    };
    let mut b = vec![0.0; dim];
    let value = |p: usize, f: usize| {
        quilt
            .patches
            .get(p)
            .and_then(|x| x.net.get(f))
            .copied()
            .unwrap_or(Point3::ORIGIN)
            - origin
    };
    let mut condition_trace = 0.0;
    for r in rows {
        let mut unknown: Vec<(usize, f64)> = Vec::new();
        let mut known = 0.0;
        for &(p, i, j, dir) in &r.terms {
            let f = flat(p, i, j);
            let v = value(p, f);
            for (k, (c, x)) in [dir.x, dir.y, dir.z]
                .into_iter()
                .zip([v.x, v.y, v.z])
                .enumerate()
            {
                if c == 0.0 {
                    continue;
                }
                if quilt.is_free(p, f) {
                    unknown.extend(quilt.terms(p, f).map(|(id, m)| (3 * id + k, c * m)));
                } else {
                    known += c * x;
                }
            }
        }
        let rhs = r.value - known;
        let w2 = r.weight * r.weight;
        pay(products(unknown.len(), unknown.len()))?;
        for &(x, cx) in &unknown {
            for &(y, cy) in &unknown {
                a.add(x, y, w2 * cx * cy);
            }
            if let Some(cell) = b.get_mut(x) {
                *cell += w2 * cx * rhs;
            }
            condition_trace += w2 * cx * cx;
        }
    }
    let energy_trace: f64 = energy
        .iter()
        .enumerate()
        .flat_map(|(p, e)| {
            e.iter()
                .filter(move |(x, y, _)| x == y && quilt.is_free(p, *x))
        })
        .map(|(_, _, e)| 3.0 * e)
        .sum();
    let lambda = if condition_trace > 0.0 && energy_trace > 0.0 {
        regularization * condition_trace / energy_trace
    } else {
        1.0
    };
    for (p, entries) in energy.iter().enumerate() {
        pay(products(3, entries.len()))?;
        for &(f, g, e) in entries {
            let held = !quilt.is_free(p, g);
            for (x, cx) in quilt.terms(p, f) {
                for (y, cy) in quilt.terms(p, g) {
                    for k in 0..3 {
                        a.add(3 * x + k, 3 * y + k, lambda * e * cx * cy);
                    }
                }
                if held {
                    let fixed = value(p, g);
                    for (k, v) in [fixed.x, fixed.y, fixed.z].into_iter().enumerate() {
                        if let Some(cell) = b.get_mut(3 * x + k) {
                            *cell -= lambda * e * cx * v;
                        }
                    }
                }
            }
        }
    }
    let x = a.solve_paid(b, pay).map_err(solve_err)?;
    Ok((0..quilt.unknowns)
        .map(|i| {
            origin
                + Vec3::new(
                    x.get(3 * i).copied().unwrap_or(0.0),
                    x.get(3 * i + 1).copied().unwrap_or(0.0),
                    x.get(3 * i + 2).copied().unwrap_or(0.0),
                )
        })
        .collect())
}

/// Each coordinate's patch where one patch alone holds its unknown, `None` where patches
/// share it (the pin's `block_owners`).
fn block_owners(quilt: &Quilt) -> Vec<Option<usize>> {
    let mut holders: Vec<Vec<usize>> = vec![Vec::new(); quilt.unknowns];
    for (p, slots) in quilt.slots.iter().enumerate() {
        let tied = quilt.tied.get(p).into_iter().flat_map(BTreeMap::values);
        let tied = tied.flatten().map(|(id, _)| id);
        for id in slots.iter().flatten().chain(tied) {
            if let Some(h) = holders.get_mut(*id)
                && !h.contains(&p)
            {
                h.push(p);
            }
        }
    }
    holders
        .iter()
        .flat_map(|h| {
            let o = if let [p] = h.as_slice() {
                Some(*p)
            } else {
                None
            };
            [o; 3]
        })
        .collect()
}

/// What a fill achieves at the stations of the sides running along u (`[0]`) and along v
/// (`[1]`): where it falls short the spans that way are halved (the pin's `Along`).
#[derive(Clone, Copy, Debug, Default)]
struct Along {
    /// The largest held excess.
    angle: [f64; 2],
    /// The largest jump of each order ([`IsoAchieved::jumps`]).
    jumps: [[f64; MAX_CONTINUITY + 1]; 2],
}

impl Along {
    /// The directions whose sides miss the angle tolerance, or an order's
    /// ([`within_order`]).
    fn missing(&self, order: usize, size: f64, angle_tol: f64) -> [bool; 2] {
        [0, 1].map(|d| {
            self.angle.get(d).is_some_and(|a| *a > angle_tol)
                || self
                    .jumps
                    .get(d)
                    .is_some_and(|j| !within_order(j, order, size, angle_tol))
        })
    }
}

/// What the quilt achieves at the stations, across the spokes (clear of the inner
/// corners) and at the points, and along each direction (the pin's `measure`).
fn measure(
    quilt: &Quilt,
    stations: &[Station],
    points: &[Point3],
    located: &[(usize, [f64; 2])],
    spoke_count: usize,
) -> Result<(IsoAchieved, Along), PatchError> {
    let mut r = IsoAchieved::default();
    let mut most = Along::default();
    for s in stations {
        let Some(patch) = quilt.patches.get(s.patch) else {
            continue;
        };
        let Some(normal) = patch.normal(s.uv) else {
            continue;
        };
        let a = fmath::acos(normal.dot(s.normal).abs().clamp(0.0, 1.0));
        r.normal_deviation_all = r.normal_deviation_all.max(a);
        let d = s.side % 2;
        if s.held {
            r.normal_deviation = r.normal_deviation.max(a);
            r.normal_excess = r.normal_excess.max(a - s.tilt);
            if let Some(x) = most.angle.get_mut(d) {
                *x = x.max(a - s.tilt);
            }
        }
        let Some(jet) = s.jet.filter(|_| s.order >= 2 && s.clear) else {
            continue;
        };
        // The linkage curve's height above the face, per unit length along its foot.
        let c = linkage(patch, s, jet.order)?;
        let (n, t, w) = (s.normal, s.normal.cross(s.leave), s.leave);
        let Some(first) = c.first() else {
            continue;
        };
        let foot = (*first - n * first.dot(n)).length().max(1e-300);
        let x: Vec<[f64; 2]> = c.iter().map(|v| [v.dot(t), v.dot(w)]).collect();
        let mut wants = jet.targets(&x).unwrap_or_default();
        wants.truncate(s.order.saturating_sub(1));
        for (k, want) in (2..).zip(wants) {
            let (Some(ck), Some(jump)) = (c.get(k - 1), r.jumps.get_mut(k)) else {
                continue;
            };
            let e = i32::try_from(k).unwrap_or(i32::MAX);
            let here = ((n.dot(*ck) - want) / fmath::powi(foot, e)).abs();
            *jump = jump.max(here);
            if let Some(x) = most.jumps.get_mut(d).and_then(|j| j.get_mut(k)) {
                *x = x.max(here);
            }
        }
    }
    for seam in &quilt.seams {
        let (Some(a), Some(b)) = (quilt.patches.get(seam.a.0), quilt.patches.get(seam.b.0)) else {
            continue;
        };
        for i in 0..spoke_count {
            let t = (i as f64 + 0.5) / spoke_count as f64;
            let (ua, ub) = seam.at(t);
            if let (Some(na), Some(nb)) = (a.normal(ua), b.normal(ub)) {
                let x = fmath::acos(na.dot(nb).clamp(-1.0, 1.0));
                r.normal_deviation_all = r.normal_deviation_all.max(x);
                if !seam.near_inner(t, CLASH_SHARE) && !seam.is_free(t) {
                    r.normal_deviation = r.normal_deviation.max(x);
                    r.normal_excess = r.normal_excess.max(x);
                    most.angle = most.angle.map(|m| m.max(x));
                }
            }
        }
    }
    for (p, (k, uv)) in points.iter().zip(located) {
        let Some(on) = quilt.patches.get(*k) else {
            continue;
        };
        let q = on.eval(*uv, [0, 0])?;
        r.point_deviation = r.point_deviation.max((q - p.to_vec()).length());
    }
    Ok((r, most))
}

/// The patch and parameters of the quilt's point nearest `p`: on every patch the nearest
/// of a grid, then Gauss-Newton inside that patch's square; the nearest of the patches'
/// feet (ties to the first patch).
///
/// The pin's `nearest` runs Gauss-Newton only in the patch of the nearest grid point of all
/// (row PF1849). Where `p` stands over a patch beside a seam, that grid point may be on the
/// seam, which both patches hold, and rounding picks the patch: in the wrong one the foot is
/// clamped to the seam, not the nearest point of the quilt, and the point's rows then pull
/// the seam towards `p` (the regular pentagon top G0 through `(0.5, -0.5, 3)` moved its
/// centre by 0.1 that way). Each patch's own foot, the nearest taken, is the quilt's nearest
/// point wherever the pin's is, and also where the seam's rounding goes the other way.
// perf: Gauss-Newton on every patch, not one: at most 30 steps of three evaluations a
// patch, against the grid's 625 evaluations a patch it follows.
fn nearest(quilt: &Quilt, p: Point3) -> (usize, [f64; 2]) {
    let n = NEAREST_GRID;
    let target = p.to_vec();
    let mut best = (f64::INFINITY, 0usize, [0.5, 0.5]);
    for (k, patch) in quilt.patches.iter().enumerate() {
        let mut start = (f64::INFINITY, [0.5, 0.5]);
        for i in 0..=n {
            for j in 0..=n {
                let uv = [i as f64 / n as f64, j as f64 / n as f64];
                if let Ok(q) = patch.eval(uv, [0, 0]) {
                    let d = (q - target).length();
                    if d < start.0 {
                        start = (d, uv);
                    }
                }
            }
        }
        if !start.0.is_finite() {
            continue;
        }
        let uv = foot_in(patch, target, start.1);
        let Ok(q) = patch.eval(uv, [0, 0]) else {
            continue;
        };
        let d = (q - target).length();
        if d < best.0 {
            best = (d, k, uv);
        }
    }
    (best.1, best.2)
}

/// Gauss-Newton from `uv` towards the foot of `target` on `patch`, kept in its square (the
/// pin's `nearest`'s steps): the last parameters reached.
fn foot_in(patch: &Patch, target: Vec3, uv: [f64; 2]) -> [f64; 2] {
    let [mut u, mut v] = uv;
    for _ in 0..30 {
        let (Ok(q), Ok(a), Ok(b)) = (
            patch.eval([u, v], [0, 0]),
            patch.eval([u, v], [1, 0]),
            patch.eval([u, v], [0, 1]),
        ) else {
            break;
        };
        let r = q - target;
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = aa * bb - ab * ab;
        if det.is_nan() || det.abs() <= 1e-300 {
            break;
        }
        let (ga, gb) = (a.dot(r), b.dot(r));
        u = (u - (bb * ga - ab * gb) / det).clamp(0.0, 1.0);
        v = (v - (aa * gb - ab * ga) / det).clamp(0.0, 1.0);
    }
    [u, v]
}

/// The way a ring's rim, the sides `lw`, winds: the unit normal it runs round counter-clockwise,
/// where the rim seen along it is an outline that does not cross itself; `None` where it is no
/// such outline. Read on the rim's chords, [`PLAN_SAMPLES`] a side.
fn rim_plan(lw: &[Side], budget: &mut Budget, stop: &Stop) -> Result<Option<Vec3>, PatchError> {
    let chords = PLAN_SAMPLES * lw.len();
    budget
        .charge((chords * chords / 2) as u64)
        .map_err(PatchError::Exhausted)?;
    stop.check().map_err(|_| PatchError::Stopped)?;
    let mut p = Vec::with_capacity(PLAN_SAMPLES * lw.len());
    for side in lw {
        for i in 0..PLAN_SAMPLES {
            p.push(on_work(side, i as f64 / PLAN_SAMPLES as f64)?.0.to_vec());
        }
    }
    let first = p.first().copied().unwrap_or(Vec3::ZERO);
    let chords = || p.iter().copied().zip(p.iter().copied().cycle().skip(1));
    let area = chords().fold(Vec3::ZERO, |a, (x, y)| a + (x - first).cross(y - first));
    let Some(up) = area.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return Ok(None);
    };
    let left = |a: Vec3, b: Vec3, c: Vec3| (b - a).cross(c - a).dot(up) > 0.0;
    let crosses = |(a, b): (Vec3, Vec3), (c, d): (Vec3, Vec3)| {
        left(a, b, c) != left(a, b, d) && left(c, d, a) != left(c, d, b)
    };
    let all: Vec<_> = chords().collect();
    let n = all.len();
    for (i, x) in all.iter().enumerate() {
        for (j, y) in all.iter().enumerate().skip(i + 2) {
            // the last chord ends where the first starts
            if !(i == 0 && j + 1 == n) && crosses(*x, *y) {
                return Ok(None);
            }
        }
    }
    Ok(Some(up))
}

/// Whether a ring over a rim that is an outline seen along `up` ([`rim_plan`]) faces away from
/// `up` anywhere, by more than `angle`, on the fold check's grid: it lies over itself there. The
/// normals beside one another need not turn sharply for it, as [`folds`] asks: a near singular
/// solve rolls a patch over smoothly (row PF11841).
fn turned_over(quilt: &Quilt, up: Vec3, angle: f64) -> bool {
    let n = FOLD_SAMPLES;
    quilt.patches.iter().any(|patch| {
        (0..=n).any(|i| {
            (0..=n).any(|j| {
                let uv = [i as f64 / n as f64, j as f64 / n as f64];
                patch.normal(uv).is_some_and(|m| m.dot(up) < -angle)
            })
        })
    })
}

/// Whether the patch folds back on itself: on a grid its normal reverses between
/// neighbours, or vanishes inside (its corners, and a three-sided patch's pole at `u = 0`,
/// excused) (the pin's `folds`).
fn folds(patch: &Patch) -> bool {
    let n = FOLD_SAMPLES;
    if patch.normal([0.5, 0.5]).is_none() {
        return true;
    }
    let mut grid: Vec<Option<Vec3>> = Vec::with_capacity((n + 1) * (n + 1));
    for i in 0..=n {
        for j in 0..=n {
            let normal = patch.normal([i as f64 / n as f64, j as f64 / n as f64]);
            let excused = (patch.pole && i == 0) || ((i == 0 || i == n) && (j == 0 || j == n));
            if normal.is_none() && !excused {
                return true;
            }
            grid.push(normal);
        }
    }
    let get = |i: usize, j: usize| grid.get(i * (n + 1) + j).copied().flatten();
    for i in 0..=n {
        for j in 0..=n {
            let Some(a) = get(i, j) else { continue };
            for (k, l) in [(i + 1, j), (i, j + 1)] {
                if k <= n && l <= n && get(k, l).is_some_and(|b| a.dot(b) <= 0.0) {
                    return true;
                }
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_num::budget::Meter;

    use super::*;
    use crate::patch::looped;

    /// A polynomial homogeneous curve of `degree` on `knots` through `points` (z 0).
    fn curve(degree: usize, knots: &[f64], points: &[[f64; 2]]) -> NurbsCurve<4> {
        let kv = KnotVector::new(degree, knots.to_vec()).unwrap();
        let h = points.iter().map(|p| [p[0], p[1], 0.0, 1.0]).collect();
        NurbsCurve::new(kv, h, None).unwrap()
    }

    /// Row PF4869: `Patch::start` refines each side through [`prepared`], which adds only
    /// the breaks a side does not hold (the pin's `Space::refined` adds only new knots). The
    /// bottom side holds a full knot at 0.5 (a C0 joint of two quadratic spans); refined at
    /// 0.5 along u it gains nothing there, so the patch's u space holds 0.5 twice (the
    /// degree), not three times; the top, one span, gains the knot once and meets it there.
    /// Along v the straight sides (raised to quadratic) gain 0.5 once.
    #[test]
    fn start_adds_no_knot_a_side_already_holds() {
        let bottom = curve(
            2,
            &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            &[
                [0.0, 0.0],
                [0.25, -0.2],
                [0.5, 0.0],
                [0.75, 0.2],
                [1.0, 0.0],
            ],
        );
        let top = curve(
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            &[[0.0, 1.0], [0.5, 1.3], [1.0, 1.0]],
        );
        let left = curve(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0, 0.0], [0.0, 1.0]]);
        let right = curve(1, &[0.0, 0.0, 1.0, 1.0], &[[1.0, 0.0], [1.0, 1.0]]);
        // `prepared` on the bottom alone: its knots unchanged by a break it has, one more by
        // one it lacks.
        let held = prepared(&bottom, &[0.5], 2).unwrap();
        assert_eq!(held.knots(), bottom.knots());
        let more = prepared(&bottom, &[0.25], 2).unwrap();
        assert_eq!(more.knots().len(), bottom.knots().len() + 1);
        let extra = [vec![0.5], vec![0.5]];
        let patch = Patch::start(&[bottom, right, top, left], &extra, 2).unwrap();
        assert_eq!(patch.ku.multiplicity(0.5), 2);
        assert_eq!(patch.ku.knots(), &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
        assert_eq!(patch.kv.multiplicity(0.5), 1);
        assert_eq!(patch.counts, [5, 4]);
    }

    /// A quarter's side run apart from its neighbour's at a rim's start: along the rim,
    /// creased upwards by `rise`, the spoke leaving along `-x`.
    fn foot(rise: f64) -> Foot {
        foot_gluing(
            Vec3::new(0.0, 14.0, -rise),
            Vec3::new(0.0, -7.0, -0.5 * rise),
            Vec3::new(-4.5, 0.0, 0.0),
            Hold::Within(1e-5),
        )
    }

    /// Which of two unequal sides comes first does not decide whether the foot is free
    /// (review 1388R: speeds of 14 and 7 were freed one way and held the other): not about the
    /// limit, nor where one side runs along the spoke, where the plane of that side and the
    /// spoke is rounding's.
    #[test]
    fn a_foot_reads_the_same_from_either_side() {
        let freed = |da: Vec3, db: Vec3, l: Vec3, hold: Hold| {
            [(da, db), (db, da)]
                .map(|(a, b)| matches!(foot_gluing(a, b, l, hold), Foot::Crease { .. }))
        };
        let free = |da: Vec3, db: Vec3, l: Vec3| freed(da, db, l, Hold::Within(1e-5));
        let l = Vec3::new(-4.5, 0.0, 0.0);
        for (rise, want) in [
            (0.0, false),
            (7e-6, false),
            (1.4e-5, false),
            (1.6e-5, true),
            (2.2e-5, true),
            (0.1, true),
        ] {
            let (da, db) = (
                Vec3::new(0.0, 14.0, -rise),
                Vec3::new(0.0, -7.0, -0.5 * rise),
            );
            assert_eq!(free(da, db, l), [want; 2], "{rise}");
        }
        // One side along the spoke but for `side`, out of the other's plane by `out`; upright
        // and turned.
        let (sin, cos) = (fmath::sin(0.7), fmath::cos(0.7));
        let turned = |v: Vec3| {
            let v = Vec3::new(cos * v.x - sin * v.y, sin * v.x + cos * v.y, v.z);
            Vec3::new(v.x, cos * v.y - sin * v.z, sin * v.y + cos * v.z)
        };
        for (side, out, want) in [
            (0.0, 0.0, false),
            (1e-14, 1e-14, false),
            (1e-9, 0.0, false),
            (0.0, 5e-6, false),
            (1e-9, 1e-4, true),
        ] {
            let (da, db) = (Vec3::new(0.0, 14.0, 0.0), Vec3::new(-7.0, side, out));
            assert_eq!(free(da, db, l), [want; 2], "{side} {out}");
            let read = free(turned(da), turned(db), turned(l));
            assert_eq!(read, [want; 2], "turned {side} {out}");
        }
        // Between faces that clash no foot is held, between faces that agree every one is.
        for up in [0.0, 1.0, 1e2] {
            let (da, db) = (Vec3::new(-3.0, 14.0, up), Vec3::new(-1.5, -7.0, 0.5 * up));
            assert_eq!(freed(da, db, l, Hold::Never), [true; 2], "clash {up}");
            assert_eq!(freed(da, db, l, Hold::Always), [false; 2], "agreed {up}");
        }
    }

    /// The same opening split at `t` and mirrored frees the same spokes: two half ellipses of
    /// radius 9 that rise by `h`, a rim's level and its clear crease on either side of the
    /// rises at which the first and the mirrored loop chose apart.
    #[test]
    fn a_mirrored_rim_frees_the_same_spokes() {
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Length;
        let half = core::f64::consts::FRAC_PI_2;
        let freed = |h: f64, t: f64| -> Vec<bool> {
            let mut sides = Vec::new();
            for s in [1.0, -1.0] {
                let (a, b) = (Vec3::new(9.0 * s, 0.0, 0.0), Vec3::new(0.0, 9.0 * s, h));
                let frame = scx_num::frame::Frame::new(Point3::ORIGIN, a.cross(b), b).unwrap();
                let (big, small) = (Length::from_mm(b.length()), Length::from_mm(9.0));
                let curve = if h == 0.0 {
                    let c = scx_curve::Circle::new(frame, small, Sense::Forward).unwrap();
                    scx_curve::Curve::Circle(c)
                } else {
                    let e = scx_curve::Ellipse::new(frame, big, small, Sense::Forward).unwrap();
                    scx_curve::Curve::Ellipse(e)
                };
                for (from, to) in [(0.0, t), (t, 2.0 * half)] {
                    let on = Extent1d::new(from - half, to - half).unwrap();
                    sides.push(PatchSide::new(curve.clone(), on));
                }
            }
            let work = looped(&sides, 1e-5, ArcForm::Exact, false).unwrap();
            let spec = IsoSpec {
                tol: 1e-5,
                angle_tol: 1e-3,
                corner_turn: 0.02,
                points: &[],
                crown: 0.0,
                arcs: ArcForm::Exact,
                ring: None,
            };
            let none = [Vec::new(), Vec::new()];
            let quilt =
                Quilt::new(IsoLayout::Ring, &work, &none, 1, &spec, &[Corner::Open; 4]).unwrap();
            quilt.seams.iter().take(4).map(|s| s.crease).collect()
        };
        for t in [1.0, 0.4, 0.25] {
            let mirrored = 2.0 * half - t;
            for h in [
                0.0, 3e-6, 4e-6, 5e-6, 7e-6, 9e-6, 1.1e-5, 1.5e-5, 2.5e-5, 0.1,
            ] {
                let (one, other) = (freed(h, t), freed(h, mirrored));
                assert_eq!(one, other, "split at {t}, rising by {h}");
                if h == 0.0 {
                    assert_eq!(one, [false; 4]);
                } else if h == 0.1 {
                    assert_eq!(one, [true, false, true, false]);
                }
            }
        }
    }

    /// The gluing at a spoke's foot: a rim running straight on has none, one creased within
    /// the length allowed the same, one creased by more is a crease however slight; a corner
    /// lying in the opening is glued along the spoke.
    #[test]
    fn a_foot_is_glued_in_the_opening_and_free_out_of_it() {
        let level = Foot::Smooth {
            beta: 2.0,
            alpha: 0.0,
        };
        assert_eq!(foot(0.0), level);
        assert_eq!(foot(1e-6), level);
        for rise in [1e-4, 0.1, 10.0] {
            assert!(matches!(foot(rise), Foot::Crease { beta } if (beta - 2.0).abs() < 1e-12));
        }
        let lens = foot_gluing(
            Vec3::new(3.0, 4.0, 0.0),
            Vec3::new(3.0, -4.0, 0.0),
            Vec3::new(-4.0, 0.0, 0.0),
            Hold::Within(1e-5),
        );
        let Foot::Smooth { beta, alpha } = lens else {
            panic!("{lens:?}");
        };
        assert!((beta - 1.0).abs() < 1e-12 && (alpha + 1.5).abs() < 1e-12);
    }

    /// A circle's four quarters, and what a fill of them through `points` is asked for.
    fn quarters(points: &[Point3]) -> (Vec<Side>, IsoSpec<'_>) {
        let frame = scx_num::frame::Frame::WORLD;
        let r = scx_num::units::Length::from_mm(9.0);
        let circle = scx_curve::Circle::new(frame, r, Sense::Forward).unwrap();
        let quarter = core::f64::consts::FRAC_PI_2;
        let sides: Vec<PatchSide> = [0.0, 1.0, 2.0, 3.0]
            .map(|k| {
                let on = scx_num::extent1d::Extent1d::new(k * quarter, (k + 1.0) * quarter);
                PatchSide::new(scx_curve::Curve::Circle(circle), on.unwrap())
            })
            .to_vec();
        let work = looped(&sides, 1e-5, ArcForm::Exact, false).unwrap();
        let spec = IsoSpec {
            tol: 1e-5,
            angle_tol: 1e-3,
            corner_turn: 0.02,
            points,
            crown: 0.0,
            arcs: ArcForm::Exact,
            ring: None,
        };
        (work, spec)
    }

    /// The rounds of one refinement, of one patch and of a ring's five: a stop set at any of their
    /// charges ends them there, and a budget short of them is `Exhausted`.
    #[test]
    fn a_refinement_hears_its_stop_and_its_budget_within_a_solve() {
        let points = [Point3::new(1.0, -2.0, 4.0)];
        let (work, spec) = quarters(&points);
        let halves = || vec![0.25, 0.5, 0.75];
        for layout in [IsoLayout::One, IsoLayout::Ring] {
            let run = |limit: u64, at: usize| {
                let extra = [halves(), halves()];
                let quilt = Quilt::new(layout, &work, &extra, 2, &spec, &[Corner::Open; 4]);
                let (mut budget, stop, mut calls) = (Budget::new(limit), Stop::new(), 0_usize);
                let mut meter = Meter::new(&mut budget, &stop);
                let made = solve(quilt.unwrap(), &[], &spec, &mut |products| {
                    calls += 1;
                    if calls == at {
                        stop.set();
                    }
                    meter.charge(products)
                });
                (made.map(|(q, ..)| q.values()), budget.charged(), calls)
            };
            let (free, cost, calls) = run(u64::MAX, 0);
            assert!(free.is_ok() && cost > 0, "{layout:?}: {cost}");
            assert_eq!(run(cost, 0), (free, cost, calls));
            for limit in (0..20).map(|k| cost * k / 20) {
                let (made, used, _) = run(limit, 0);
                let out = scx_num::budget::Exhausted { limit };
                assert_eq!(made, Err(PatchError::Exhausted(out)), "{layout:?}");
                assert!(used > limit && used <= cost, "{used} of {cost}");
            }
            for at in (0..20).map(|k| 1 + (calls - 1) * k / 19) {
                let (made, _, heard) = run(u64::MAX, at);
                assert_eq!((made, heard), (Err(PatchError::Stopped), at), "{layout:?}");
            }
        }
    }

    /// [`past_rim`] is nought on a ring lying in its rim's plane, and the height its inside is
    /// lifted by above it.
    #[test]
    fn a_ring_lifted_off_its_rim_is_read_past_it() {
        let (work, spec) = quarters(&[]);
        let none = [Vec::new(), Vec::new()];
        let mut quilt =
            Quilt::new(IsoLayout::Ring, &work, &none, 2, &spec, &[Corner::Open; 4]).unwrap();
        let past = |quilt: &Quilt, limit: u64| {
            past_rim(quilt, &work, &mut Budget::new(limit), &Stop::new())
        };
        // The poles are walked twice, each walk paid for before it reads.
        let poles: u64 = work.iter().map(|s| s.work.points().len() as u64).sum();
        assert!(past(&quilt, 2 * poles).unwrap() < 1e-12);
        for limit in [0, poles, 2 * poles - 1] {
            let short = past(&quilt, limit);
            assert!(matches!(short, Err(PatchError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = past_rim(&quilt, &work, &mut Budget::new(2 * poles), &stop);
        assert!(matches!(stopped, Err(PatchError::Stopped)));
        let up = Vec3::new(0.0, 0.0, 3.0);
        let lifted: Vec<Point3> = quilt.values().into_iter().map(|p| p + up).collect();
        quilt.set(&lifted);
        assert!((past(&quilt, 2 * poles).unwrap() - 3.0).abs() < 1e-9);
    }
}
