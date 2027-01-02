// Written for solidcorex. Apache-2.0.
//! The matched fill (row PF1704): a closed loop filled by one height field that meets the
//! faces beside the loop with G1 or G2. Port of the pin's SolidCraft geometry
//! `fill_matched::fill_matched` with the pieces of `fill.rs` it stands on (`loop_frame`,
//! `check_projectable`, `Grid`), the fill behind the pin's G2 fillet corner
//! (`corner_g2::corner_patch`, `fill::matched_patch`).
//!
//! - **The plane and grid.** The surface is `S(u, v) = o + u x + v y + h(u, v) n`, `h` a
//!   bicubic B-spline on a uniform clamped grid over the projected loop's box (padded by a
//!   hundredth each way), its control heights the unknowns. `o` is the fitted stations'
//!   centroid, `n` their Newell normal turned so its largest component is positive (the first
//!   of equal ones), `x` towards the station farthest from `o` in the plane. Its parameters are
//!   plane coordinates, so an edge's pcurve is the edge projected onto the plane.
//! - **The rows** at each station are linear in the heights: G0 `h = height`; G1
//!   `h_u = -N.x / N.n`, `h_v = -N.y / N.n` (the face's unit normal `N` on `n`'s side); G2
//!   `(a^2 h_uu + 2ab h_uv + b^2 h_vv) = kappa / N.n` along the leave direction `w`
//!   (`a = w.x`, `b = w.y`), `kappa` the face's normal curvature along `w`. G1 rows are
//!   weighed by a cell, G2 rows by a cell squared; the heights minimise the misfit plus
//!   [`FAIRNESS`] times the thin-plate energy.
//! - **Corners.** A corner station holds position only. The G2 rows fade in over
//!   [`FADE_SHARE`] of the run from each corner (a smoothstep of the share along the loop),
//!   since a round ending on a plane asks two curvatures there that no surface meets; G1 rows
//!   fade likewise from a `clash` corner (tangent planes that disagree).
//! - **Grids** of 4 to [`MAX_MATCHED_SPANS`] spans across the box's longer side are tried in
//!   turn, each next one double the last (the pin's), or for a G1 fill sized by how far the
//!   last fell short (`next_level`, at most double: beyond the pin, SD142), the stations doubled when a grid's cells are
//!   finer than twice their step. The
//!   first grid within `tol` of every station, within `angle_tol` of each neighbour's normal
//!   at every G1/G2 station clear of clashing corners, and within `curvature_tol` of each G2
//!   neighbour's normal curvature clear of the fades, is the fill. Otherwise
//!   [`PatchUnsupported::MatchShort`] with how close the best grid came. With positions only
//!   and no points (the pin's plain fill, `fill::fill_loop`, which its crowned patch takes)
//!   the grids double from 4 to `MAX_LOOP_SPANS` (64) and start again from 4 on denser stations,
//!   the pin's schedule, so the net the crown spreads over is the pin's.
//! - **Crown** (`MatchedSpec::crown`, the pin's `fill::crown_fill`): the fitted surface's
//!   control points whose support keeps clear of the loop move along the normal by `crown`
//!   times the domain's diagonal times the bubble `16 s (1 - s) t (1 - t)` blossomed at their
//!   knots; the net is refined by knot insertion until every point supporting the domain's
//!   middle moves (where the middle is inside the loop). The loop does not move
//!   ([`PatchUnsupported::CrownLoop`] if it would); no room within `MAX_LOOP_SPANS` (64) is
//!   [`PatchUnsupported::CrownRoom`].
//!
//! **Sampled** (`Owed::MatchedFill`): the three checks are read at the stations (the fitted
//! ones and the checks halfway between), as the pin reads them; nothing between stations is
//! proved here. The caller proves what it can of the result (the edges' gaps by its pcurve
//! writer, the joins' tangency by its enclosures).
//!
//! A loop that is no height field over its plane (it runs along the normal, folds back or
//! crosses itself seen along it) or a face that stands along the normal is refused
//! ([`PatchUnsupported::NotHeightField`], [`PatchUnsupported::StandsAlong`]).
//!
//! **Points to pass through** (row PF1797, the pin's general fill's `FillSpec::points`, up
//! to [`MAX_FILL_POINTS`]): each point is one more position row, `h(u, v) = height` at its
//! projection onto the plane. The parameters are plane coordinates, so that projection is
//! the point's own `(u, v)` exactly and the row is linear; the pin's general fill, whose
//! domain is a development, relocates its points on the surface and fits again, which a
//! height field needs no rounds of. A point whose projection is not inside the loop's is
//! refused ([`PatchRefusal::PointOutside`]); each grid is checked at the points too (the
//! distance along the normal, never less than the distance to the surface), and when the
//! closest grid met everything but the points the fill is refused
//! [`PatchUnsupported::PointsOff`]. Through points the plane's axes and the grid's box are
//! the pin's general fill's (`develop`, `fit_round`): `x` and `y` turned in the plane so a
//! mostly rectilinear loop ([`RECTILINEAR`]) runs along the grid's lines, which hold data
//! along them exactly, and any other lies on its principal axes, the larger extent along `x`;
//! the box padded by a twentieth of its longer side each way. A square's `x` towards a corner
//! would put its sides across the grid's lines, which no coarse grid holds.
//!
//! **Fairness.** With any G1 or G2 station the thin-plate weight is [`FAIRNESS`] (the pin's
//! matched fill); with positions only (G0 stations and points) it is the pin's plain fill's
//! `SMOOTHNESS`, as the pin's general fill weighs its position-only fit (`fit_positions`).
//! The weight is chosen from the stations up front.

use scx_forms::fill::linkage::Jet;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::ordered_solve::{Band, SolveError};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::{PatchError, PatchRefusal, PatchUnsupported, Pay, defect, products};

/// Most spans of the height field across the box's longer side (the pin's).
pub const MAX_MATCHED_SPANS: usize = 128;
/// Fewest spans: the first grid tried (the pin's).
const MIN_SPANS: usize = 4;
/// Most spans of the plain fill (positions only, no points) across the box's longer side:
/// the pin's `fill::MAX_FILL_SPANS`.
const MAX_LOOP_SPANS: usize = 64;
/// The share of the run from a corner to the next over which what the corner cannot hold
/// fades in (the pin's `FADE_SHARE`).
pub const FADE_SHARE: f64 = 0.15;
/// Most points a fill passes through (the pin's `fill_general::MAX_FILL_POINTS`).
pub const MAX_FILL_POINTS: usize = 64;
/// The pin's `fill::SMOOTHNESS`, the thin-plate weight per fitted point of its plain fill
/// (and of its general fill's position-only fit).
const SMOOTHNESS: f64 = 1e-7;
/// The pin's general fill's `RECTILINEAR`: a loop is rectilinear when this share of its length
/// (weighted by how squarely it runs) lies along two directions at right angles.
const RECTILINEAR: f64 = 0.5;
/// The thin-plate weight per fitted station: a thousand times the plain fill's (the pin's;
/// weaker, the slope and curvature rows pull the surface past a plane it is G2 to).
const FAIRNESS: f64 = 1e3 * SMOOTHNESS;
/// A neighbour whose normal is closer than this cosine to square with the plane's stands
/// along the plane's normal (the pin's `MIN_NORMAL_COS`).
const MIN_NORMAL_COS: f64 = 0.05;
/// Most loop stations (the pin's `MAX_LOOP_POINTS`).
pub(super) const MAX_LOOP_POINTS: usize = 8192;
/// A loop step shorter than this share of its length in space, seen along the normal, runs
/// along the normal (the pin's `MIN_STEP_SLOPE`).
const MIN_STEP_SLOPE: f64 = 0.05;
/// Consecutive steps closer to reversed than this cosine fold the loop (the pin's `FOLD_COS`).
const FOLD_COS: f64 = -0.999;
/// The thin-plate energy's terms: `(order in u, order in v, weight)`.
const ENERGY: [(usize, usize, f64); 3] = [(2, 0, 1.0), (1, 1, 2.0), (0, 2, 1.0)];
/// Four-point Gauss-Legendre nodes and weights on `[-1, 1]`.
const GAUSS4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_2),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_2),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
];

/// What the face beside a station asks of the fill.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Across {
    /// The unit direction the face leaves the loop in, in its tangent plane, square to the
    /// loop, away from the face: where the fill goes.
    pub leave: Vec3,
    /// The face's unit normal (either sign).
    pub normal: Vec3,
    /// G2: the face's normal curvature along `leave`, about `normal` (positive where it bends
    /// toward `normal`). `None` for G1 only.
    pub bend: Option<f64>,
    /// G2 and up, for the isoparametric fill ([`super::iso_fill`]): the face as a height over
    /// its tangent plane to the order asked (`scx_forms::fill::linkage::Jet`, on the frame
    /// `normal x leave`, `leave`; the pin's `Across::jet`). `None` for G1, and where only the
    /// matched fill reads the station (it reads `bend`).
    pub jet: Option<Jet>,
}

/// One sample of the loop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// The loop's point.
    pub point: Point3,
    /// G1 or G2 conditions; `None` for position only.
    pub across: Option<Across>,
    /// A corner of the loop: position only (two faces' conditions meet).
    pub corner: bool,
    /// A corner where the faces' tangent planes disagree: no surface is G1 to both.
    pub clash: bool,
}

/// What [`fill_matched`] is asked for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MatchedSpec<'a> {
    /// How far the surface may be from the loop's stations and from `points`.
    pub tol: f64,
    /// How far (radians) its normal may turn from a G1/G2 neighbour's.
    pub angle_tol: f64,
    /// How far (1/length) its normal curvature across the loop may be from a G2 neighbour's,
    /// clear of the corners' fades; infinite where no station asks G2 (a G1 fill).
    pub curvature_tol: f64,
    /// Points the surface passes through, at most [`MAX_FILL_POINTS`], each over the inside
    /// of the loop (module docs).
    pub points: &'a [Point3],
    /// How full the middle is made (module docs, the pin's plain fill's `crown`): 0 none,
    /// else in [`super::MIN_CROWN`] ..= [`super::MAX_CROWN`].
    pub crown: f64,
}

/// The fill and what it achieved at its stations (sampled, module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct MatchedFill {
    /// The height field: parameters are plane coordinates along `axes` from `origin`.
    pub surface: NurbsSurface<3>,
    /// The plane's origin.
    pub origin: Point3,
    /// The plane's axes, the surface's parameter directions.
    pub axes: [Vec3; 2],
    /// The plane's normal, `axes[0] x axes[1]`.
    pub normal: Vec3,
    /// Whether the loop runs counter-clockwise about `normal`.
    pub counter_clockwise: bool,
    /// The largest distance along the normal from a station to the surface.
    pub deviation: f64,
    /// The largest angle (radians) between the surface's normal and a neighbour's at the
    /// G1/G2 stations clear of clashing corners, and at any.
    pub normal_deviation: f64,
    /// As `normal_deviation`, at every G1/G2 station.
    pub normal_deviation_all: f64,
    /// The largest normal-curvature difference (1/length) at the G2 stations clear of the
    /// corners' fades.
    pub curvature_mismatch: f64,
    /// As `curvature_mismatch`, at every G2 station.
    pub curvature_mismatch_all: f64,
    /// The largest distance along the normal from a point to pass through to the surface
    /// (0 with none).
    pub point_deviation: f64,
    /// Spans each way.
    pub spans: [usize; 2],
    /// Stations read.
    pub stations: usize,
    /// The control points that took the crown's bump (0 uncrowned).
    pub crowned: usize,
}

/// The stations along side `k` at the side parameters given (each in `[0, 1]`).
pub type StationsFn<'a> = dyn FnMut(usize, &[f64]) -> Result<Vec<Station>, PatchError> + 'a;

/// Fill the closed loop of `sides` sides with one height field meeting each station's face as
/// its `across` asks (module docs). `stations(k, ts)` samples side `k` at the parameters `ts`
/// (0 at its start, where side `k - 1` ends, towards 1); a station at `t = 0` marked `corner`
/// is a corner of the loop. Each grid tried is one unit of `budget`, and one more for each
/// [`PRODUCTS_A_UNIT`](scx_num::budget::PRODUCTS_A_UNIT) products of its equations and their solve,
/// charged by their sizes before they are made; the stop is asked with each charge.
///
/// # Errors
///
/// [`PatchRefusal::Count`] for no side or too many; [`PatchRefusal::MatchSpec`] for a
/// tolerance that is not positive;
/// [`PatchRefusal::MatchPoints`] for more than [`MAX_FILL_POINTS`] points or one not finite;
/// [`PatchRefusal::PointOutside`] for a point not over the inside of the loop;
/// [`PatchRefusal::Neighbour`] for a side whose stations are not finite or not as many as
/// asked; [`PatchUnsupported::NotHeightField`], [`PatchUnsupported::StandsAlong`],
/// [`PatchUnsupported::MatchShort`] and [`PatchUnsupported::PointsOff`] (module docs);
/// what `stations` returns; [`PatchError::Exhausted`], [`PatchError::Stopped`].
pub fn fill_matched(
    sides: usize,
    stations: &mut StationsFn<'_>,
    spec: &MatchedSpec<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<MatchedFill, PatchError> {
    fill_matched_held(sides, stations, spec, &mut |_, _, _| Ok(true), budget, stop)
}

/// Whether a grid's fill, within the tolerances at every station, is taken
/// ([`fill_matched_held`]).
pub type HeldFn<'a> = dyn FnMut(&MatchedFill, &mut Budget, &Stop) -> Result<bool, PatchError> + 'a;

/// [`fill_matched`], a grid taken only where `held` takes its fill too. The stations say
/// nothing of the loop between them, where a grid within the tolerance at every one may be
/// past it: a caller that bounds the whole loop's distance passes that bound here, and a grid
/// it turns away is refined as one that misses at a station.
///
/// # Errors
///
/// As [`fill_matched`], and what `held` returns; [`PatchUnsupported::MatchShort`] too where
/// `held` took none of the grids.
pub fn fill_matched_held(
    sides: usize,
    stations: &mut StationsFn<'_>,
    spec: &MatchedSpec<'_>,
    held: &mut HeldFn<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<MatchedFill, PatchError> {
    count_sides(sides)?;
    let positive = |x: f64| x.is_finite() && x > 0.0;
    // The curvature tolerance may be infinite: a G1 fill asks no curvature.
    // A range test also throws out a NaN crown.
    if !(positive(spec.tol)
        && positive(spec.angle_tol)
        && spec.curvature_tol > 0.0
        && (super::MIN_CROWN..=super::MAX_CROWN).contains(&spec.crown))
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
    let mut per = FIRST_PER_SIDE;
    let mut fit = sample(sides, stations, &fitted_at(per))?;
    let mut best = Shortfall::default();
    let mut level = MIN_SPANS;
    loop {
        let check = sample(sides, stations, &checked_at(per))?;
        let all = in_order(&fit, &check);
        match fit_round(&all, spec, level, held, budget, stop)? {
            Round::Done(fill) => return Ok(*fill),
            Round::Denser(s, at) => {
                best = best.min(s);
                level = at;
            }
            Round::Exhausted(s) => {
                best = best.min(s);
                break;
            }
        }
        if all.len() * 2 > MAX_LOOP_POINTS {
            break;
        }
        fit = fit
            .iter()
            .zip(&check)
            .map(|(f, c)| f.iter().zip(c).flat_map(|(a, b)| [*a, *b]).collect())
            .collect();
        per *= 2;
    }
    // Every tolerance met at the stations, points included, is a grid `held` turned away.
    let rest_met = best.points > spec.tol
        && best.deviation <= spec.tol
        && best.angle <= spec.angle_tol
        && best.curvature <= spec.curvature_tol;
    Err(PatchError::Unsupported(if rest_met {
        PatchUnsupported::PointsOff {
            deviation: best.points,
        }
    } else {
        PatchUnsupported::MatchShort {
            deviation: best.deviation,
            angle: best.angle,
            curvature: best.curvature,
        }
    }))
}

/// Whether the loop of `sides` sides stands as a height field over its plane where
/// [`fill_matched`] reads it first (its first round's stations, [`FIRST_PER_SIDE`] fitted and
/// as many checked per side): the loop projects onto the plane of its fitted stations without
/// running along its normal, folding back or crossing itself, and no face across stands along
/// that normal. A caller choosing between the matched fill and another route decides by this
/// before filling; `false` is [`fill_matched`]'s [`PatchUnsupported::NotHeightField`] or
/// [`PatchUnsupported::StandsAlong`] at its first round. Denser rounds can still refuse.
///
/// # Errors
///
/// [`PatchRefusal::Count`] for no side or too many; [`PatchRefusal::Neighbour`] for a side
/// whose stations are not finite or not as many as asked; what `stations` returns.
pub fn stands_as_height_field(
    sides: usize,
    stations: &mut StationsFn<'_>,
) -> Result<bool, PatchError> {
    count_sides(sides)?;
    let fit = sample(sides, stations, &fitted_at(FIRST_PER_SIDE))?;
    let check = sample(sides, stations, &checked_at(FIRST_PER_SIDE))?;
    let all = in_order(&fit, &check);
    let fitted: Vec<Point3> = all
        .iter()
        .filter(|(_, f)| *f)
        .map(|(s, _)| s.point)
        .collect();
    let projected = loop_frame(&fitted).and_then(|frame| {
        let rows = rows(&all, &frame)?;
        let points: Vec<Point3> = all.iter().map(|(s, _)| s.point).collect();
        let uv: Vec<[f64; 2]> = rows.iter().map(|r| r.q).collect();
        check_projectable(&points, &uv)
    });
    match projected {
        Ok(()) => Ok(true),
        Err(PatchError::Unsupported(
            PatchUnsupported::NotHeightField | PatchUnsupported::StandsAlong,
        )) => Ok(false),
        Err(e) => Err(e),
    }
}

/// Stations per side in [`fill_matched`]'s first round, fitted (and as many checked).
const FIRST_PER_SIDE: usize = 16;

/// How many equal steps [`fill_matched`]'s first round takes along a side: its fitted stations
/// and its checked ones between them.
pub const FIRST_SIDE_STATIONS: usize = 2 * FIRST_PER_SIDE;

/// Most sides of [`fill_matched`]: its first round's stations are at most half the loop's most.
pub const MAX_MATCHED_SIDES: usize = MAX_LOOP_POINTS / 2 / FIRST_PER_SIDE;

/// [`PatchRefusal::Count`] for no side or more than [`MAX_MATCHED_SIDES`].
fn count_sides(sides: usize) -> Result<(), PatchError> {
    if sides == 0 || sides > MAX_MATCHED_SIDES {
        return Err(PatchError::Refused(PatchRefusal::Count { given: sides }));
    }
    Ok(())
}

/// The fitted stations' side parameters at `per` a side: `i / per`.
fn fitted_at(per: usize) -> Vec<f64> {
    (0..per).map(|i| i as f64 / per as f64).collect()
}

/// The checked stations' side parameters at `per` a side, halfway between the fitted ones.
fn checked_at(per: usize) -> Vec<f64> {
    (0..per).map(|i| (i as f64 + 0.5) / per as f64).collect()
}

/// Every side's stations at `ts`.
fn sample(
    sides: usize,
    stations: &mut StationsFn<'_>,
    ts: &[f64],
) -> Result<Vec<Vec<Station>>, PatchError> {
    (0..sides)
        .map(|k| {
            let got = stations(k, ts)?;
            if got.len() == ts.len() && got.iter().all(finite_station) {
                Ok(got)
            } else {
                Err(PatchError::Refused(PatchRefusal::Neighbour(k)))
            }
        })
        .collect()
}

/// The loop in order: fitted and checked stations alternating, side by side (`true` for a
/// fitted one).
fn in_order(fit: &[Vec<Station>], check: &[Vec<Station>]) -> Vec<(Station, bool)> {
    let mut all = Vec::with_capacity(2 * fit.iter().map(Vec::len).sum::<usize>());
    for (f, c) in fit.iter().zip(check) {
        for (a, b) in f.iter().zip(c) {
            all.push((*a, true));
            all.push((*b, false));
        }
    }
    all
}

fn finite_station(s: &Station) -> bool {
    let p = s.point;
    [p.x, p.y, p.z].iter().all(|x| x.is_finite())
        && s.across.is_none_or(|a| {
            finite(a.leave) && finite(a.normal) && a.bend.is_none_or(f64::is_finite)
        })
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// How close a grid came.
#[derive(Clone, Copy, Debug)]
struct Shortfall {
    deviation: f64,
    angle: f64,
    curvature: f64,
    /// The distance from the points to pass through.
    points: f64,
}

impl Default for Shortfall {
    fn default() -> Self {
        Self {
            deviation: f64::INFINITY,
            angle: f64::INFINITY,
            curvature: f64::INFINITY,
            points: f64::INFINITY,
        }
    }
}

impl Shortfall {
    /// The closer of two (the pin's sum of the three, the distance the larger of the loop's
    /// and the points', as the pin's general fill takes it).
    fn min(self, other: Self) -> Self {
        let worst = |s: &Self| s.deviation.max(s.points) + s.angle + s.curvature;
        if worst(&other) < worst(&self) {
            other
        } else {
            self
        }
    }
}

enum Round {
    Done(Box<MatchedFill>),
    /// Denser sampling is needed for the grid of this level.
    Denser(Shortfall, usize),
    Exhausted(Shortfall),
}

/// The plane a loop's height field stands on (module docs).
#[derive(Clone, Copy, Debug)]
pub(super) struct LoopFrame {
    pub o: Point3,
    pub x: Vec3,
    pub y: Vec3,
    pub n: Vec3,
    pub counter_clockwise: bool,
}

fn unsupported_shape() -> PatchError {
    PatchError::Unsupported(PatchUnsupported::NotHeightField)
}

/// The sum of `parts`, the same bits in whatever order they come, and its exact negative when
/// every part is negated: what is positive and what is negative is added up apart, each from the
/// smallest to the largest.
fn even_sum(parts: impl Iterator<Item = Vec3>) -> Vec3 {
    let parts: Vec<[f64; 3]> = parts.map(Vec3::to_array).collect();
    let [x, y, z] = [0, 1, 2].map(|d: usize| {
        let mut sizes: Vec<f64> = parts.iter().filter_map(|p| p.get(d).copied()).collect();
        sizes.sort_unstable_by(|a, b| a.abs().total_cmp(&b.abs()));
        let (up, down) = sizes.iter().fold((0.0, 0.0), |(up, down), &c| {
            if c < 0.0 {
                (up, down - c)
            } else {
                (up + c, down)
            }
        });
        up - down
    });
    Vec3::new(x, y, z)
}

/// Twice the area the loop of points `fit` encloses, along its normal, and the points' centroid.
/// No bit of either hangs on the point the loop starts with or the way round it runs, but for
/// the area's sign.
fn enclosed(fit: &[Point3]) -> (Point3, Vec3) {
    let m = fit.len();
    let sum = even_sum(fit.iter().map(|p| p.to_vec()));
    let o = Point3::new(0.0, 0.0, 0.0) + sum * (1.0 / m.max(1) as f64);
    let at = |k: usize| fit.get(k % m.max(1)).copied().unwrap_or(o);
    let area = even_sum((0..m).map(|k| (at(k) - o).cross(at(k + 1) - o)));
    (o, area)
}

/// The pin's `loop_frame` of the loop of points `fit`, the same bits from whichever of the points
/// the loop starts and whichever way round it runs: the pin adds up in the loop's order, so there
/// rounding still decides where the normal's parts are 1e-9 apart, at the edge of what counts as
/// equal ([`Vec3::canonical_axis_direction`]).
fn loop_frame(fit: &[Point3]) -> Result<LoopFrame, PatchError> {
    sided_frame(fit, fit)
}

/// [`loop_frame`] of the stations `fit`, its normal on the side the stations `between` them give.
/// `fit` holds each side's first point and not its last, so at a joint its point comes from the
/// other side when the loop runs the other way, and may differ in the last bit; `between` holds no
/// joint, and a side read from its other end has the same points there.
pub(super) fn sided_frame(fit: &[Point3], between: &[Point3]) -> Result<LoopFrame, PatchError> {
    let m = fit.len();
    if m < 3 {
        return Err(unsupported_shape());
    }
    let (o, area) = enclosed(fit);
    let normal = area.normalized().ok_or_else(unsupported_shape)?.as_vec();
    // On a plane at 45 degrees two parts are of one size: the first decides, not rounding, which
    // follows the point the loop starts with. (Adding nothing makes a zero of either sign one.)
    let side = enclosed(between)
        .1
        .normalized()
        .map_or(normal, scx_num::math::UnitVec3::as_vec);
    let n = if side.canonical_axis_direction().dot(normal) < 0.0 {
        -normal
    } else {
        normal
    } + Vec3::new(0.0, 0.0, 0.0);
    let counter_clockwise = n.dot(normal) > 0.0;
    let flat = |p: &Point3| {
        let d = *p - o;
        d - n * d.dot(n)
    };
    // Points as far as each other are told apart by their height, then by the first coordinate
    // they differ in, as the pin tells them. Each time every point near the largest stays:
    // compared two by two, the choice would hang on the order where a point is near two that are
    // not near each other. What is left after all five lies together, and `x` runs between them.
    let reach = fit.iter().map(|p| flat(p).length()).fold(0.0, f64::max);
    let near = 1e-9 * reach;
    let ranks: [&dyn Fn(&Point3) -> f64; 5] = [
        &|p| flat(p).length(),
        &|p| (*p - o).dot(n),
        &|p| p.x,
        &|p| p.y,
        &|p| p.z,
    ];
    let mut far: Vec<&Point3> = fit.iter().collect();
    for rank in ranks {
        let most = far
            .iter()
            .map(|p| rank(p))
            .fold(f64::NEG_INFINITY, f64::max);
        far.retain(|p| rank(p) >= most - near);
    }
    let far = even_sum(far.into_iter().map(flat));
    let x = far.normalized().ok_or_else(unsupported_shape)?.as_vec();
    let y = n.cross(x);
    Ok(LoopFrame {
        o,
        x,
        y,
        n,
        counter_clockwise,
    })
}

/// The pin's general fill's turn of its domain (`develop`), for a fill through points: the
/// frame turned in its plane so a mostly rectilinear loop runs along the grid's lines, which
/// hold data along them exactly, and any other loop lies on its principal axes; the larger
/// extent along `x`, and the third moments' sum not negative. `all` are the loop's stations
/// in order.
fn turned_frame(f: LoopFrame, all: &[Point3]) -> LoopFrame {
    let m = all.len();
    if m == 0 {
        return f;
    }
    let uv: Vec<[f64; 2]> = all
        .iter()
        .map(|p| {
            let d = *p - f.o;
            [d.dot(f.x), d.dot(f.y)]
        })
        .collect();
    let inv = 1.0 / m as f64;
    let centre = uv
        .iter()
        .fold([0.0, 0.0], |c, p| [c[0] + p[0] * inv, c[1] + p[1] * inv]);
    let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
    for p in &uv {
        let (x, y) = (p[0] - centre[0], p[1] - centre[1]);
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
    }
    let (mut c4, mut s4, mut total) = (0.0, 0.0, 0.0);
    for k in 0..m {
        let (Some(a), Some(b)) = (uv.get(k), uv.get((k + 1) % m)) else {
            continue;
        };
        let st = [b[0] - a[0], b[1] - a[1]];
        let (l, a) = (fmath::hypot(st[0], st[1]), fmath::atan2(st[1], st[0]));
        c4 += l * fmath::cos(4.0 * a);
        s4 += l * fmath::sin(4.0 * a);
        total += l;
    }
    let angle = if fmath::hypot(c4, s4) > RECTILINEAR * total {
        0.25 * fmath::atan2(s4, c4)
    } else {
        0.5 * fmath::atan2(2.0 * sxy, sxx - syy)
    };
    let turned = |angle: f64| -> Vec<[f64; 2]> {
        let (c, s) = (fmath::cos(angle), fmath::sin(angle));
        uv.iter()
            .map(|p| {
                let (x, y) = (p[0] - centre[0], p[1] - centre[1]);
                [c * x + s * y, -s * x + c * y]
            })
            .collect()
    };
    let spread = |d: &[[f64; 2]], k: usize| {
        let (lo, hi) = d
            .iter()
            .filter_map(|p| p.get(k))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(*v), hi.max(*v))
            });
        hi - lo
    };
    let mut angle = angle;
    let d = turned(angle);
    if spread(&d, 1) > spread(&d, 0) * (1.0 + 1e-9) {
        angle += core::f64::consts::FRAC_PI_2;
    }
    let skew: f64 = turned(angle)
        .iter()
        .map(|p| p[0] * p[0] * p[0] + p[1] * p[1] * p[1])
        .sum();
    let sign = if skew < 0.0 { -1.0 } else { 1.0 };
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    LoopFrame {
        x: (f.x * c + f.y * s) * sign,
        y: (f.y * c - f.x * s) * sign,
        ..f
    }
}

/// The pin's `check_projectable`: refuse a loop that bounds no height field over its plane.
pub(super) fn check_projectable(points: &[Point3], uv: &[[f64; 2]]) -> Result<(), PatchError> {
    let m = uv.len();
    let q = |k: usize| uv.get(k % m).copied().unwrap_or([0.0; 2]);
    let p = |k: usize| {
        points
            .get(k % m)
            .copied()
            .unwrap_or(Point3::new(0.0, 0.0, 0.0))
    };
    let step = |k: usize| {
        let (a, b) = (q(k), q(k + 1));
        [b[0] - a[0], b[1] - a[1]]
    };
    for k in 0..m {
        let d = step(k);
        let flat = fmath::hypot(d[0], d[1]);
        let space = (p(k + 1) - p(k)).length();
        if space > 0.0 && flat < MIN_STEP_SLOPE * space {
            return Err(unsupported_shape());
        }
        let e = step(k + 1);
        let fe = fmath::hypot(e[0], e[1]);
        if flat > 0.0 && fe > 0.0 && (d[0] * e[0] + d[1] * e[1]) < FOLD_COS * flat * fe {
            return Err(unsupported_shape());
        }
    }
    // Non-adjacent segments must not meet: a sweep over the segments' u extents.
    let mut segs: Vec<(f64, f64, usize)> = (0..m)
        .map(|k| {
            let (a, b) = (q(k), q(k + 1));
            (a[0].min(b[0]), a[0].max(b[0]), k)
        })
        .collect();
    segs.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (i, &(_, hi, k)) in segs.iter().enumerate() {
        for &(lo2, _, l) in segs.get(i + 1..).into_iter().flatten() {
            if lo2 > hi {
                break;
            }
            let adjacent = (k + 1) % m == l || (l + 1) % m == k;
            if !adjacent && segments_meet(q(k), q(k + 1), q(l), q(l + 1)) {
                return Err(unsupported_shape());
            }
        }
    }
    Ok(())
}

/// Whether the closed segments `ab` and `cd` share a point.
fn segments_meet(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    let orient = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
        (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    };
    let within = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
        r[0] >= p[0].min(q[0])
            && r[0] <= p[0].max(q[0])
            && r[1] >= p[1].min(q[1])
            && r[1] <= p[1].max(q[1])
    };
    let (d1, d2, d3, d4) = (
        orient(c, d, a),
        orient(c, d, b),
        orient(a, b, c),
        orient(a, b, d),
    );
    if ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
    {
        return true;
    }
    (d1 == 0.0 && within(c, d, a))
        || (d2 == 0.0 && within(c, d, b))
        || (d3 == 0.0 && within(a, b, c))
        || (d4 == 0.0 && within(a, b, d))
}

/// Whether `q` is inside the closed polygon `poly` (even-odd crossings of the ray towards
/// increasing `u`).
pub(super) fn inside(poly: &[[f64; 2]], q: [f64; 2]) -> bool {
    let m = poly.len();
    let mut odd = false;
    for k in 0..m {
        let (Some(a), Some(b)) = (poly.get(k), poly.get((k + 1) % m)) else {
            continue;
        };
        if (a[1] > q[1]) != (b[1] > q[1]) {
            let u = a[0] + (q[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if q[0] < u {
                odd = !odd;
            }
        }
    }
    odd
}

/// A point to pass through in the plane's terms: its projection and its height.
#[derive(Clone, Copy, Debug)]
struct PointRow {
    q: [f64; 2],
    h: f64,
}

/// A bicubic height field's grid: uniform clamped knots over `[lo, hi]` each way.
struct Grid {
    knots: [KnotVector; 2],
    count: [usize; 2],
    cell: [f64; 2],
}

impl Grid {
    fn new(spans: [usize; 2], lo: [f64; 2], hi: [f64; 2]) -> Result<Self, PatchError> {
        let make = |(a, b, s): (f64, f64, usize)| {
            let mut k = vec![a; 4];
            k.extend((1..s).map(|i| a + (b - a) * i as f64 / s as f64));
            k.extend([b; 4]);
            KnotVector::new(3, k).map_err(|_| defect("a fill grid's knots"))
        };
        Ok(Self {
            knots: [
                make((lo[0], hi[0], spans[0]))?,
                make((lo[1], hi[1], spans[1]))?,
            ],
            count: spans.map(|s| s + 3),
            cell: [
                (hi[0] - lo[0]) / spans[0] as f64,
                (hi[1] - lo[1]) / spans[1] as f64,
            ],
        })
    }

    /// The four non-zero basis functions' `r`-th derivatives (`r <= 2`) and the first index.
    fn basis(&self, d: usize, x: f64, r: usize) -> Option<(usize, [f64; 4])> {
        let kv = self.knots.get(d)?;
        let ks = kv.knots();
        let (lo, hi) = (*ks.first()?, *ks.last()?);
        let x = x.clamp(lo, hi);
        let side = if x >= hi {
            Approach::Below
        } else {
            Approach::Above
        };
        let b = kv.basis_derivs::<3>(x, side).ok()?;
        let row = b.row(r)?;
        let mut out = [0.0; 4];
        for (o, v) in out.iter_mut().zip(row) {
            *o = *v;
        }
        Some((b.first(), out))
    }

    /// The knot average of control point `i` in direction `d`.
    fn average(&self, d: usize, i: usize) -> f64 {
        self.knots.get(d).map_or(0.0, |k| {
            (1..=3)
                .map(|t| k.knots().get(i + t).copied().unwrap_or(0.0))
                .sum::<f64>()
                / 3.0
        })
    }

    /// Add `lambda` times the thin-plate energy to `band` (unknowns `i` fastest): products
    /// of one-direction Gram matrices of the basis functions' derivatives (the pin's).
    fn add_energy(&self, band: &mut Band, lambda: f64) {
        let [cu, cv] = self.count;
        let gram = |d: usize, r: usize| -> Vec<f64> {
            let c = self.count.get(d).copied().unwrap_or(0);
            let mut g = vec![0.0; c * c];
            let Some(k) = self.knots.get(d) else {
                return g;
            };
            for w in k.knots().windows(2) {
                let &[a, b] = w else { continue };
                if b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater) {
                    continue;
                }
                for (gx, gw) in GAUSS4 {
                    let x = 0.5 * (a + b) + 0.5 * (b - a) * gx;
                    let Some((first, vals)) = self.basis(d, x, r) else {
                        continue;
                    };
                    for (i, vi) in vals.iter().enumerate() {
                        for (j, vj) in vals.iter().enumerate() {
                            if let Some(slot) = g.get_mut((first + i) * c + first + j) {
                                *slot += 0.5 * (b - a) * gw * vi * vj;
                            }
                        }
                    }
                }
            }
            g
        };
        let grams: [[Vec<f64>; 3]; 2] = [0, 1].map(|d| [0, 1, 2].map(|r| gram(d, r)));
        let g = |d: usize, r: usize, i: usize, k: usize| {
            let c = self.count.get(d).copied().unwrap_or(0);
            grams
                .get(d)
                .and_then(|m| m.get(r))
                .and_then(|m| m.get(i * c + k))
                .copied()
                .unwrap_or(0.0)
        };
        for j in 0..cv {
            for i in 0..cu {
                for l in j.saturating_sub(3)..(j + 4).min(cv) {
                    for k in i.saturating_sub(3)..(i + 4).min(cu) {
                        let e: f64 = ENERGY
                            .iter()
                            .map(|&(ru, rv, w)| w * g(0, ru, i, k) * g(1, rv, j, l))
                            .sum();
                        band.add(j * cu + i, l * cu + k, lambda * e);
                    }
                }
            }
        }
    }

    /// The surface of the net `heights` over the plane `f`: control point `(i, j)` at the
    /// knot averages in the plane, `heights[j * count[0] + i]` along `n`.
    fn surface(&self, heights: &[f64], f: &LoopFrame) -> Result<NurbsSurface<3>, PatchError> {
        let [cu, cv] = self.count;
        let mut ctrl = Vec::with_capacity(cu * cv);
        for i in 0..cu {
            for j in 0..cv {
                let h = heights.get(j * cu + i).copied().unwrap_or(f64::NAN);
                let p = f.o + f.x * self.average(0, i) + f.y * self.average(1, j) + f.n * h;
                ctrl.push([p.x, p.y, p.z]);
            }
        }
        let net = Net::new(cu, cv, ctrl).map_err(PatchError::Surface)?;
        let [u, v] = self.knots.clone();
        NurbsSurface::new(u, v, net, None).map_err(PatchError::Surface)
    }

    /// The height field's derivatives at `q`: `[h, h_u, h_v, h_uu, h_uv, h_vv]`.
    fn derivatives(&self, heights: &[f64], q: [f64; 2]) -> Option<[f64; 6]> {
        let cu = self.count[0];
        let mut out = [0.0; 6];
        for (slot, (ru, rv)) in out
            .iter_mut()
            .zip([(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)])
        {
            let (i0, bu) = self.basis(0, q[0], ru)?;
            let (j0, bv) = self.basis(1, q[1], rv)?;
            let mut s = 0.0;
            for (b, wv) in bv.iter().enumerate() {
                for (a, wu) in bu.iter().enumerate() {
                    s += wu * wv * heights.get((j0 + b) * cu + i0 + a)?;
                }
            }
            *slot = s;
        }
        out.iter().all(|x| x.is_finite()).then_some(out)
    }
}

/// A station in the plane's terms (the pin's `Row`).
struct Row {
    q: [f64; 2],
    h: f64,
    fitted: bool,
    /// G1: the gradient asked, and the face's unit normal on `n`'s side.
    gradient: Option<([f64; 2], Vec3)>,
    /// G2: the leave direction's plane components, `kappa / N.n`, and `kappa`.
    curvature: Option<([f64; 2], f64, f64)>,
    /// Share of the run to the nearer corner, and clashing corner (1 with none).
    to_corner: f64,
    to_clash: f64,
    corner: bool,
}

/// The stations in the plane `f`'s terms, with their shares to the corners along the loop.
fn rows(all: &[(Station, bool)], f: &LoopFrame) -> Result<Vec<Row>, PatchError> {
    let m = all.len();
    let mut s = vec![0.0f64; m + 1];
    for k in 0..m {
        let (Some((a, _)), Some((b, _))) = (all.get(k), all.get((k + 1) % m)) else {
            return Err(defect("a fill's stations"));
        };
        let next = s.get(k).copied().unwrap_or(0.0) + (b.point - a.point).length();
        if let Some(slot) = s.get_mut(k + 1) {
            *slot = next;
        }
    }
    let total = s.get(m).copied().unwrap_or(0.0);
    if !(total > 0.0 && total.is_finite()) {
        return Err(unsupported_shape());
    }
    let at = |k: usize| s.get(k).copied().unwrap_or(0.0);
    let corners: Vec<f64> = (0..m)
        .filter(|&k| all.get(k).is_some_and(|(st, _)| st.corner))
        .map(at)
        .collect();
    let clashes: Vec<f64> = (0..m)
        .filter(|&k| all.get(k).is_some_and(|(st, _)| st.clash))
        .map(at)
        .collect();
    let share = |list: &[f64], x: f64| {
        if list.is_empty() {
            return 1.0;
        }
        let back = list
            .iter()
            .map(|c| (x - c).rem_euclid(total))
            .fold(f64::INFINITY, f64::min);
        let ahead = list
            .iter()
            .map(|c| (c - x).rem_euclid(total))
            .filter(|d| *d > 0.0)
            .fold(total, f64::min);
        let run = back + ahead;
        if run > 0.0 {
            back.min(ahead) / run
        } else {
            0.0
        }
    };
    let mut out = Vec::with_capacity(m);
    for (k, (st, fitted)) in all.iter().enumerate() {
        let d = st.point - f.o;
        let q = [d.dot(f.x), d.dot(f.y)];
        let mut gradient = None;
        let mut curvature = None;
        if let Some(a) = st.across {
            let normal = a
                .normal
                .normalized()
                .ok_or_else(unsupported_shape)?
                .as_vec();
            let side = if normal.dot(f.n) >= 0.0 { 1.0 } else { -1.0 };
            let nn = normal * side;
            let c = nn.dot(f.n);
            if c.partial_cmp(&MIN_NORMAL_COS) != Some(core::cmp::Ordering::Greater) {
                return Err(PatchError::Unsupported(PatchUnsupported::StandsAlong));
            }
            gradient = Some(([-nn.dot(f.x) / c, -nn.dot(f.y) / c], nn));
            if let Some(bend) = a.bend {
                let kappa = bend * side;
                let w = a.leave;
                curvature = Some(([w.dot(f.x), w.dot(f.y)], kappa / c, kappa));
            }
        }
        out.push(Row {
            q,
            h: d.dot(f.n),
            fitted: *fitted,
            gradient,
            curvature,
            to_corner: share(&corners, at(k)),
            to_clash: share(&clashes, at(k)),
            corner: st.corner,
        });
    }
    Ok(out)
}

/// The smoothstep `3t^2 - 2t^3` of `share / FADE_SHARE`.
fn fade(share: f64) -> f64 {
    let t = (share / FADE_SHARE).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// One grid's fit of the rows and the points: the normal equations of the weighed rows and
/// the energy, `smoothness` per fitted position. `pay` is asked for their products before they are
/// made.
fn solve(
    grid: &Grid,
    rows: &[Row],
    points: &[PointRow],
    cell: f64,
    smoothness: f64,
    pay: &mut Pay<'_>,
) -> Result<Vec<f64>, PatchError> {
    let [cu, cv] = grid.count;
    let n = cu * cv;
    let solve_err = |e| match e {
        SolveError::Halted(e) => e.into(),
        _ => PatchError::Unsupported(PatchUnsupported::NotHeightField),
    };
    let mut band = Band::new(n, 3 * cu + 3).map_err(solve_err)?;
    let mut rhs = vec![0.0; n];
    let add =
        |terms: &[(usize, f64)], value: f64, weight: f64, band: &mut Band, rhs: &mut [f64]| {
            let w2 = weight * weight;
            for &(r, cr) in terms {
                if let Some(slot) = rhs.get_mut(r) {
                    *slot += w2 * cr * value;
                }
                for &(s, cs) in terms {
                    band.add(r, s, w2 * cr * cs);
                }
            }
        };
    // an equation holds the 16 heights round its station: a product a pair of them
    let pairs = 16 * 16;
    let mut fitted = 0usize;
    // Each point is a position row like a station's (the pin's general fill's `extra`).
    for p in points {
        let (Some((i0, bu)), Some((j0, bv))) = (grid.basis(0, p.q[0], 0), grid.basis(1, p.q[1], 0))
        else {
            return Err(defect("a point off the fill grid"));
        };
        let mut t = Vec::with_capacity(16);
        for (b, wv) in bv.iter().enumerate() {
            for (a, wu) in bu.iter().enumerate() {
                t.push(((j0 + b) * cu + i0 + a, wu * wv));
            }
        }
        pay(pairs)?;
        add(&t, p.h, 1.0, &mut band, &mut rhs);
        fitted += 1;
    }
    for row in rows.iter().filter(|r| r.fitted) {
        // The 16 control heights a derivative of order `r` at the station draws on, scaled.
        let terms = |r: [usize; 2], scale: f64| -> Result<Vec<(usize, f64)>, PatchError> {
            let (Some((i0, bu)), Some((j0, bv))) =
                (grid.basis(0, row.q[0], r[0]), grid.basis(1, row.q[1], r[1]))
            else {
                return Err(defect("a loop station off the fill grid"));
            };
            let mut t = Vec::with_capacity(16);
            for (b, wv) in bv.iter().enumerate() {
                for (a, wu) in bu.iter().enumerate() {
                    t.push(((j0 + b) * cu + i0 + a, wu * wv * scale));
                }
            }
            Ok(t)
        };
        // its position, its two slopes and its curvature
        let slopes = 2 * u64::from(row.gradient.is_some() && !row.corner);
        let curved = u64::from(row.curvature.is_some() && !row.corner);
        pay((1 + slopes + curved) * pairs)?;
        add(&terms([0, 0], 1.0)?, row.h, 1.0, &mut band, &mut rhs);
        fitted += 1;
        if row.corner {
            continue;
        }
        if let Some((g, _)) = row.gradient {
            let w = cell * fade(row.to_clash);
            if w > 0.0 {
                add(&terms([1, 0], 1.0)?, g[0], w, &mut band, &mut rhs);
                add(&terms([0, 1], 1.0)?, g[1], w, &mut band, &mut rhs);
            }
        }
        if let Some(([a, b], second, _)) = row.curvature {
            let w = cell * cell * fade(row.to_corner) * fade(row.to_clash);
            if w > 0.0 {
                let mut sum: Vec<(usize, f64)> = Vec::with_capacity(48);
                for (r, s) in [([2, 0], a * a), ([1, 1], 2.0 * a * b), ([0, 2], b * b)] {
                    for (idx, v) in terms(r, s)? {
                        match sum.iter_mut().find(|(i, _)| *i == idx) {
                            Some(slot) => slot.1 += v,
                            None => sum.push((idx, v)),
                        }
                    }
                }
                add(&sum, second, w, &mut band, &mut rhs);
            }
        }
    }
    let lambda = smoothness * fitted as f64 / n as f64 * grid.cell[0] * grid.cell[1];
    // three products for each of a height's neighbours, up to three off each way
    pay(products(n, 3 * 7 * 7))?;
    grid.add_energy(&mut band, lambda);
    band.solve_paid(rhs, pay).map_err(solve_err)
}

/// What a fitted grid achieves at the rows and the points: `[deviation, angle held, angle
/// all, curvature held, curvature all, points]`.
fn achieved(
    grid: &Grid,
    heights: &[f64],
    rows: &[Row],
    points: &[PointRow],
    f: &LoopFrame,
) -> Result<[f64; 6], PatchError> {
    let reach = FADE_SHARE;
    let (mut dev, mut ang, mut ang_all, mut cur, mut cur_all) =
        (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut off = 0.0f64;
    for p in points {
        let Some([h, ..]) = grid.derivatives(heights, p.q) else {
            return Err(unsupported_shape());
        };
        off = off.max((h - p.h).abs());
    }
    for row in rows {
        let Some([h, hu, hv, huu, huv, hvv]) = grid.derivatives(heights, row.q) else {
            return Err(unsupported_shape());
        };
        dev = dev.max((h - row.h).abs());
        if row.corner {
            continue;
        }
        let up = (1.0 + hu * hu + hv * hv).sqrt();
        let normal = (f.n - f.x * hu - f.y * hv) * (1.0 / up);
        if let Some((_, nn)) = row.gradient {
            let a = fmath::acos(normal.dot(nn).clamp(-1.0, 1.0));
            ang_all = ang_all.max(a);
            if row.to_clash >= reach {
                ang = ang.max(a);
            }
        }
        if let Some(([a, b], _, kappa)) = row.curvature {
            // The second fundamental form over the first, along the surface's tangent over
            // `(a, b)`.
            let t = f.x * a + f.y * b + f.n * (a * hu + b * hv);
            let ii = (a * a * huu + 2.0 * a * b * huv + b * b * hvv) / up;
            let k = ii / t.dot(t).max(1e-300);
            let miss = (k - kappa).abs();
            cur_all = cur_all.max(miss);
            if row.to_corner >= reach && row.to_clash >= reach {
                cur = cur.max(miss);
            }
        }
    }
    Ok([dev, ang, ang_all, cur, cur_all, off])
}

/// The share past the predicted grid a G1 fill's next level asks: enough that a grid
/// predicted to meet the tolerances clears them rather than landing just short and costing
/// one more solve (the window's level 16 fell short by 19% in deviation; 16 times 1.09 times
/// this is 20, which meets it with room). It picks a grid size only: every grid is still
/// checked against the same tolerances.
const LEVEL_MARGIN: f64 = 1.1;
/// The fewest spans a next level adds: each grid moves on, so the sizing always ends.
const LEVEL_STEP_LEAST: usize = 1;
/// The most a next level multiplies the last by: the pin's doubling, so a grid sized by
/// its shortfall is never denser than the pin's next one.
const LEVEL_GROWTH_MOST: usize = 2;

/// The next level after a grid of `level` spans fell short by `s`.
///
/// A G2 fill (a finite `curvature_tol`) doubles, the pin's rule: sized by its shortfall,
/// the ball corner's G2 grid fell from 64 to 55 spans and its seam, measured between the
/// stations, went past the pin's 0.05 degree (SD142).
///
/// A G1 fill is sized by its shortfall (beyond the pin, which doubles: SD142). The fitted
/// heights' deviation falls about as the cell squared and the slope miss about as the cell,
/// so the level that meets the worse of the two is `level` times its ratio to its tolerance
/// (square-rooted for the deviation), times [`LEVEL_MARGIN`]; then at least
/// [`LEVEL_STEP_LEAST`] more, at most [`LEVEL_GROWTH_MOST`] times `level`, and at most
/// [`MAX_MATCHED_SPANS`] while below it (the pin's last grid is still tried). A grid that
/// falls short again is sized again by the same rule.
fn next_level(level: usize, s: Shortfall, spec: &MatchedSpec) -> usize {
    if spec.curvature_tol.is_finite() {
        return LEVEL_GROWTH_MOST * level;
    }
    let need = [(s.deviation / spec.tol).sqrt(), s.angle / spec.angle_tol]
        .into_iter()
        .fold(1.0_f64, f64::max);
    let least = level + LEVEL_STEP_LEAST;
    let predicted = (level as f64 * need * LEVEL_MARGIN).ceil() as usize;
    let most = (LEVEL_GROWTH_MOST * level).min(MAX_MATCHED_SPANS.max(least));
    predicted.clamp(least, most)
}

/// One round: the grids from `level` up, on these stations.
fn fit_round(
    all: &[(Station, bool)],
    spec: &MatchedSpec<'_>,
    level: usize,
    held: &mut HeldFn<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Round, PatchError> {
    let fitted: Vec<Point3> = all
        .iter()
        .filter(|(_, f)| *f)
        .map(|(s, _)| s.point)
        .collect();
    let points: Vec<Point3> = all.iter().map(|(s, _)| s.point).collect();
    let between: Vec<Point3> = all
        .iter()
        .filter(|(_, f)| !*f)
        .map(|(s, _)| s.point)
        .collect();
    let frame = sided_frame(&fitted, &between)?;
    // Through points the pin fills by its general fill, whose domain is turned (module docs).
    let frame = if spec.points.is_empty() {
        frame
    } else {
        turned_frame(frame, &points)
    };
    let rows = rows(all, &frame)?;
    let uv: Vec<[f64; 2]> = rows.iter().map(|r| r.q).collect();
    check_projectable(&points, &uv)?;
    let mut through = Vec::with_capacity(spec.points.len());
    for (k, p) in spec.points.iter().enumerate() {
        let d = *p - frame.o;
        let q = [d.dot(frame.x), d.dot(frame.y)];
        if !inside(&uv, q) {
            return Err(PatchError::Refused(PatchRefusal::PointOutside(k)));
        }
        through.push(PointRow {
            q,
            h: d.dot(frame.n),
        });
    }
    // The pin's matched fill's weight with slope or curvature rows, its plain fill's with
    // positions only (module docs).
    let smoothness = if rows.iter().any(|r| r.gradient.is_some()) {
        FAIRNESS
    } else {
        SMOOTHNESS
    };
    // Positions only and no points: the pin's plain fill (`fill::fill_loop`, which its
    // crowned patch takes), whose grids double from [`MIN_SPANS`] to `MAX_LOOP_SPANS` (64) and
    // start again from the coarsest on denser samples. Its net is what the crown's bump
    // spreads over, so its grids are the pin's, not sized by the shortfall.
    let plain = spec.points.is_empty() && smoothness == SMOOTHNESS;
    let last = if plain {
        MAX_LOOP_SPANS
    } else {
        MAX_MATCHED_SPANS
    };
    let over = Extent2d::hull(uv.iter().map(|&q| Point2::from(q))).ok_or_else(unsupported_shape)?;
    // The pin's matched fill pads each way by a hundredth of its extent; its general fill
    // (through points) by a twentieth of the longer extent.
    let pad = if spec.points.is_empty() {
        Vec2::new(0.01 * over.x_length(), 0.01 * over.y_length())
    } else {
        let by = 0.05 * over.x_length().max(over.y_length());
        Vec2::new(by, by)
    };
    let (lo, hi) = (over.expanded_vec(pad))
        .filter(|b| b.x_length() > 0.0 && b.y_length() > 0.0 && b.size().is_finite())
        .map(|b| (b.min().to_array(), b.max().to_array()))
        .ok_or_else(unsupported_shape)?;
    // The fitted stations' largest step each way: a grid finer than half of it waits for
    // denser sampling.
    let fq: Vec<[f64; 2]> = rows.iter().filter(|r| r.fitted).map(|r| r.q).collect();
    let mut step = [0.0f64; 2];
    for k in 0..fq.len() {
        let (p, q) = (
            fq.get(k).copied().unwrap_or([0.0; 2]),
            fq.get((k + 1) % fq.len()).copied().unwrap_or([0.0; 2]),
        );
        for ((s, a), b) in step.iter_mut().zip(p).zip(q) {
            *s = s.max((b - a).abs());
        }
    }
    let extent = [hi[0] - lo[0], hi[1] - lo[1]];
    let longer = extent[0].max(extent[1]);
    let mut best = Shortfall::default();
    let mut level = if plain { MIN_SPANS } else { level };
    while level <= last {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        if stop.is_set() {
            return Err(PatchError::Stopped);
        }
        let spans = extent.map(|e| ((e / longer * level as f64).ceil() as usize).clamp(1, level));
        let holds = extent
            .iter()
            .zip(spans)
            .zip(step)
            .all(|((e, n), st)| e / n as f64 >= 2.0 * st);
        if !holds && level > MIN_SPANS {
            return Ok(Round::Denser(best, level));
        }
        let grid = Grid::new(spans, lo, hi)?;
        let cell = grid.cell[0].max(grid.cell[1]);
        let mut meter = scx_num::budget::Meter::new(budget, stop);
        let pay: &mut Pay<'_> = &mut |n| meter.charge(n);
        let heights = solve(&grid, &rows, &through, cell, smoothness, pay)?;
        let [dev, ang, ang_all, cur, cur_all, off] =
            achieved(&grid, &heights, &rows, &through, &frame)?;
        let s = Shortfall {
            deviation: dev,
            angle: ang,
            curvature: cur,
            points: off,
        };
        best = best.min(s);
        let curved = cur <= spec.curvature_tol;
        if dev <= spec.tol && off <= spec.tol && ang <= spec.angle_tol && curved && holds {
            let surface = grid.surface(&heights, &frame)?;
            let (surface, crowned) = crown_fill(surface, &uv, spec.crown, frame.n)?;
            let fill = MatchedFill {
                surface,
                origin: frame.o,
                axes: [frame.x, frame.y],
                normal: frame.n,
                counter_clockwise: frame.counter_clockwise,
                deviation: dev,
                normal_deviation: ang,
                normal_deviation_all: ang_all,
                curvature_mismatch: cur,
                curvature_mismatch_all: cur_all,
                point_deviation: off,
                spans,
                stations: all.len(),
                crowned,
            };
            if held(&fill, budget, stop)? {
                return Ok(Round::Done(Box::new(fill)));
            }
        }
        if !holds {
            return Ok(Round::Denser(best, level));
        }
        level = if plain {
            2 * level
        } else {
            next_level(level, s, spec)
        };
    }
    Ok(Round::Exhausted(best))
}

/// The fitted height field `surface` (parameters plane coordinates) with the crown's bump
/// (the pin's `fill::crown_fill`): 0 gives it back as it is. A control point whose support
/// rectangle keeps clear of the sampled loop `uv` moves along `normal` by `crown` times the
/// domain's diagonal times the bubble `16 s (1 - s) t (1 - t)` blossomed at its knots, so the
/// surface between the moved points is the bubble exactly and the surface over the loop does
/// not move (those points' basis functions are nought along it). A net too coarse to give
/// every point supporting the domain's middle that room (where the middle is inside the
/// loop) is refined by knot insertion, which leaves the surface as it is, up to
/// `MAX_LOOP_SPANS` (64) each way. The surface and how many points took the bump.
fn crown_fill(
    surface: NurbsSurface<3>,
    uv: &[[f64; 2]],
    crown: f64,
    normal: Vec3,
) -> Result<(NurbsSurface<3>, usize), PatchError> {
    if crown == 0.0 {
        return Ok((surface, 0));
    }
    if !finite(normal) {
        return Err(unsupported_shape());
    }
    let gap = loop_gap(uv);
    let mut base = surface;
    loop {
        if let Some((crowned, points)) = crown_net(&base, uv, gap, crown, normal)? {
            // The bump's support keeps clear of the loop, so the loop's samples do not move
            // (the pin's `crown_drift` check).
            let at = |s: &NurbsSurface<3>, q: [f64; 2]| s.point(q, [Approach::Above; 2]).ok();
            let mut drift = 0.0f64;
            for q in uv {
                if let (Some(a), Some(b)) = (at(&base, *q), at(&crowned, *q)) {
                    let d = fmath::hypot(fmath::hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
                    drift = drift.max(d);
                }
            }
            if drift > 0.0 {
                return Err(PatchError::Unsupported(PatchUnsupported::CrownLoop {
                    drift,
                }));
            }
            return Ok((crowned, points));
        }
        // No room inside the loop yet: halve the cells (the surface itself does not change).
        let counts = [base.points().nrows(), base.points().ncols()];
        let spans = counts.map(|c| c.saturating_sub(3));
        if spans.iter().all(|s| *s >= MAX_LOOP_SPANS) {
            return Err(PatchError::Unsupported(PatchUnsupported::CrownRoom));
        }
        for (axis, s) in [ParamAxis::U, ParamAxis::V].into_iter().zip(spans) {
            if s < MAX_LOOP_SPANS {
                base = subdivide(&base, axis)?;
            }
        }
    }
}

/// The crown's bump on the net of `base` (the pin's `crown_net`): `None` when no control point
/// keeps clear of the loop, or when a point supporting the domain's middle (inside the loop)
/// does not; else the bumped surface and how many points moved.
fn crown_net(
    base: &NurbsSurface<3>,
    uv: &[[f64; 2]],
    gap: [f64; 2],
    crown: f64,
    normal: Vec3,
) -> Result<Option<(NurbsSurface<3>, usize)>, PatchError> {
    let domain = base.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let ends = [[lo.x, hi.x], [lo.y, hi.y]];
    let size = fmath::hypot(ends[0][1] - ends[0][0], ends[1][1] - ends[1][0]);
    if !(size > 0.0 && size.is_finite()) {
        return Err(unsupported_shape());
    }
    // The bubble `4 s (1 - s)` each way, a quadratic in the plane coordinate.
    let quad = |[lo, hi]: [f64; 2]| {
        let w2 = (hi - lo) * (hi - lo);
        [-4.0 * lo * hi / w2, 4.0 * (lo + hi) / w2, -4.0 / w2]
    };
    let (qu, qv) = (quad(ends[0]), quad(ends[1]));
    let (ku, kv) = (base.knots(ParamAxis::U), base.knots(ParamAxis::V));
    let net = base.points();
    let cols = net.ncols();
    let middle = [
        0.5 * (ends[0][0] + ends[0][1]),
        0.5 * (ends[1][0] + ends[1][1]),
    ];
    let holds = |span: [f64; 2], x: f64| span[0] < x && x < span[1];
    let (mut at_middle, mut raised_middle, mut moved) = (0usize, 0usize, 0usize);
    let mut ctrl: Vec<[f64; 3]> = Vec::with_capacity(net.nrows() * cols);
    for (i, row) in net.rows().enumerate() {
        let su = support(ku, i);
        for (j, p) in row.iter().enumerate() {
            let mut q = *p;
            if let (Some((u_span, u_knots)), Some((v_span, v_knots))) = (su, support(kv, j)) {
                let supports = holds(u_span, middle[0]) && holds(v_span, middle[1]);
                at_middle += usize::from(supports);
                if clear_of_loop(u_span, v_span, uv, gap) {
                    let bump = crown * size * blossom(qu, u_knots) * blossom(qv, v_knots);
                    q = [
                        p[0] + normal.x * bump,
                        p[1] + normal.y * bump,
                        p[2] + normal.z * bump,
                    ];
                    moved += 1;
                    raised_middle += usize::from(supports);
                }
            }
            ctrl.push(q);
        }
    }
    if moved == 0 || (raised_middle != at_middle && inside(uv, middle)) {
        return Ok(None);
    }
    let points = Net::new(net.nrows(), cols, ctrl).map_err(PatchError::Surface)?;
    let crowned = base.with_points(points).map_err(PatchError::Surface)?;
    Ok(Some((crowned, moved)))
}

/// The same surface with a knot inserted in the middle of every span along `axis` (the pin's
/// `subdivide`): only its net is finer.
fn subdivide(surface: &NurbsSurface<3>, axis: ParamAxis) -> Result<NurbsSurface<3>, PatchError> {
    let knots = surface.knots(axis);
    let mut mids: Vec<f64> = knots
        .windows(2)
        .filter_map(|w| match *w {
            [a, b] if b > a => Some(0.5 * (a + b)),
            _ => None,
        })
        .collect();
    mids.dedup();
    let mut out = surface.clone();
    for m in mids {
        out = out
            .insert_knot(axis, m, 1)
            .map_err(|_| defect("a crown's knot insertion"))?;
    }
    Ok(out)
}

/// A cubic control point's knot interval (where its basis is not nought) and its knot triple,
/// whose blossom is the value the point takes for the spline to be a quadratic exactly (the
/// pin's `support`).
fn support(knots: &[f64], i: usize) -> Option<([f64; 2], [f64; 3])> {
    let interval = [*knots.get(i)?, *knots.get(i + 4)?];
    let triple = [*knots.get(i + 1)?, *knots.get(i + 2)?, *knots.get(i + 3)?];
    (interval[1] >= interval[0]).then_some((interval, triple))
}

/// The quadratic `a + b x + c x^2`'s blossom at a knot triple (the pin's `blossom`).
fn blossom([a, b, c]: [f64; 3], t: [f64; 3]) -> f64 {
    let mean = (t[0] + t[1] + t[2]) / 3.0;
    let pair = (t[0] * t[1] + t[1] * t[2] + t[0] * t[2]) / 3.0;
    a + b * mean + c * pair
}

/// Whether the rectangle `u` x `v` keeps clear of the sampled loop `uv`: its middle inside
/// the loop and no loop segment within `gap` of it (the pin's `clear_of_loop`).
fn clear_of_loop(u: [f64; 2], v: [f64; 2], uv: &[[f64; 2]], gap: [f64; 2]) -> bool {
    if !inside(uv, [(u[0] + u[1]) / 2.0, (v[0] + v[1]) / 2.0]) {
        return false;
    }
    let lo = [u[0] - gap[0], v[0] - gap[1]];
    let hi = [u[1] + gap[0], v[1] + gap[1]];
    let m = uv.len();
    (0..m).all(|k| match (uv.get(k), uv.get((k + 1) % m)) {
        (Some(a), Some(b)) => !segment_meets_rect(*a, *b, lo, hi),
        _ => false,
    })
}

/// The largest step between neighbouring loop samples each way (the pin's `loop_gap`): a
/// rectangle this far clear of the samples is clear of the loop between them too.
fn loop_gap(uv: &[[f64; 2]]) -> [f64; 2] {
    let m = uv.len();
    let mut gap = [0.0f64; 2];
    for k in 0..m {
        let (Some(a), Some(b)) = (uv.get(k), uv.get((k + 1) % m)) else {
            continue;
        };
        for ((g, x), y) in gap.iter_mut().zip(a).zip(b) {
            *g = g.max((y - x).abs());
        }
    }
    gap
}

/// Whether the segment `p`-`q` meets the rectangle `lo`-`hi` (Liang-Barsky clipping, the
/// pin's `segment_meets_rect`).
fn segment_meets_rect(p: [f64; 2], q: [f64; 2], lo: [f64; 2], hi: [f64; 2]) -> bool {
    let (mut t0, mut t1) = (0.0f64, 1.0f64);
    for (((pd, qd), l), h) in p.into_iter().zip(q).zip(lo).zip(hi) {
        let delta = qd - pd;
        if delta == 0.0 {
            if pd < l || pd > h {
                return false;
            }
            continue;
        }
        let (a, b) = ((l - pd) / delta, (h - pd) / delta);
        let (a, b) = if a > b { (b, a) } else { (a, b) };
        t0 = t0.max(a);
        t1 = t1.min(b);
        if t0 > t1 {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod frame_tests {
    use super::{LoopFrame, loop_frame};
    use scx_num::vector3d::{Point3, Vec3};

    /// A loop has one frame from each of its lines and both ways round, each line run from the
    /// same end every time. On planes at 45 degrees two parts of the normal are of one size. The
    /// kite's two far corners are as far out as each other, and on its slope their `x` is the
    /// same: rounding chose which one the first axis runs to.
    #[test]
    fn a_loops_frame_is_the_same_from_every_start_and_either_way_round() {
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let quad = [[-15.0, 15.0], [10.0, 10.0], [-10.0, -25.0], [-30.0, 30.0]];
        let kite = [[16.4, -42.7], [25.762, -12.5], [16.4, 17.7], [-3.23, -12.5]];
        let unit = |v: Vec3| v.normalized().unwrap().as_vec();
        // The kite's slope: its normal along (3, 2, 5), `v` level in x, `u = v x n`.
        let n = unit(Vec3::new(3.0, 2.0, 5.0));
        let v = unit(n.cross(Vec3::X));
        let planes = [
            (
                quad,
                Vec3::X,
                Vec3::new(0.0, half, half),
                Vec3::new(0.0, half, -half),
            ),
            (
                quad,
                Vec3::new(half, 0.0, half),
                Vec3::Y,
                Vec3::new(half, 0.0, -half),
            ),
            (
                quad,
                Vec3::new(half, half, 0.0),
                Vec3::Z,
                Vec3::new(half, -half, 0.0),
            ),
            (kite, v.cross(n), v, n),
        ];
        for (corners, u, v, normal) in planes {
            let at = corners.map(|[x, y]| Point3::new(3.7, -1.3, 2.9) + u * x + v * y);
            let frame = |start: usize, back: bool| {
                let points: Vec<Point3> = (0..96)
                    .map(|i| (i / 24, (i % 24) as f64 / 24.0))
                    .map(|(k, t)| {
                        if back {
                            ((start + 3 - k) % 4, 1.0 - t)
                        } else {
                            ((start + k) % 4, t)
                        }
                    })
                    .map(|(k, t)| at[k] + (at[(k + 1) % 4] - at[k]) * t)
                    .collect();
                loop_frame(&points).unwrap()
            };
            let first = frame(0, false);
            assert!((first.n - normal).length() < 1e-9, "{:?}", first.n);
            for start in 0..4 {
                for back in [false, true] {
                    let this = frame(start, back);
                    let apart = (this.n - first.n).length().max((this.x - first.x).length());
                    assert!(
                        apart < 1e-9,
                        "from {start}, back {back}, on {normal:?}: {apart:e} apart"
                    );
                    assert_eq!(this.counter_clockwise, first.counter_clockwise != back);
                }
            }
        }
    }

    /// Where the normal's first part is smaller than its largest by the 1e-9 that still counts as
    /// equal, the last bit decides the side. The same points in any cyclic order and either way
    /// round have to give that bit alike: the two neighbouring slopes between which the side
    /// changes are looked for, near the origin and far from it, and each has one frame.
    #[test]
    fn a_loops_frame_is_the_same_to_the_bit_where_the_tie_ends() {
        let bits = |f: &LoopFrame| {
            let o = f.o.to_vec();
            [o, f.x, f.y, f.n].map(|v| v.to_array().map(f64::to_bits))
        };
        let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
        let mut moved = Vec::new();
        for (ox, turn) in [
            (3.7, 1.0),
            (9e6, 1.0),
            (-4.1e5, 1.0),
            (3.7, -1.0),
            (9e6, -1.0),
        ] {
            let o = Point3::new(ox, -1.3, 2.9);
            let mut side = |e: f64| {
                let n = Vec3::new(turn, -turn * (1.0 + e), 0.0);
                let n = n.normalized().unwrap().as_vec();
                let v = n.cross(Vec3::Z);
                let at = corners.map(|[x, y]| o + Vec3::Z * x + v * y);
                let points: Vec<Point3> = (0..64)
                    .map(|i| (i / 16, (i % 16) as f64 / 16.0))
                    .map(|(k, t)| at[k] + (at[(k + 1) % 4] - at[k]) * t)
                    .collect();
                let first = loop_frame(&points).unwrap();
                for start in 0..points.len() {
                    for back in [false, true] {
                        let mut given = points.clone();
                        given.rotate_left(start);
                        if back {
                            given.reverse();
                        }
                        let this = loop_frame(&given).unwrap();
                        if bits(&this) != bits(&first)
                            || this.counter_clockwise != (first.counter_clockwise != back)
                        {
                            moved.push(format!("{ox} {turn} {e:e} from {start}, back {back}"));
                        }
                    }
                }
                first.n.x > 0.0
            };
            let (mut near, mut off) = (0.0, 1e-8);
            assert!(side(near) && !side(off), "{ox} {turn}");
            loop {
                let middle = 0.5 * (near + off);
                if middle <= near || middle >= off {
                    break;
                }
                if side(middle) {
                    near = middle;
                } else {
                    off = middle;
                }
            }
            assert!((near - 1e-9).abs() < 1e-9, "{ox} {turn}: {near:e}");
        }
        assert!(moved.is_empty(), "{}: {:?}", moved.len(), moved.first());
    }
}

#[cfg(test)]
mod solve_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::budget::Meter;

    use super::{Budget, Grid, PatchError, PointRow, Row, Stop, solve};

    /// One grid's solve: a stop set at any of its charges ends it there, and a budget short of it
    /// is `Exhausted`.
    #[test]
    fn a_grid_hears_its_stop_and_its_budget_within_a_solve() {
        let grid = Grid::new([12, 12], [0.0; 2], [12.0; 2]).unwrap();
        let along = (0..12).map(f64::from);
        let rows: Vec<Row> = along
            .flat_map(|t| [[t, 0.0], [12.0, t], [12.0 - t, 12.0], [0.0, 12.0 - t]])
            .map(|q| Row {
                q,
                h: q[0] * q[1] / 50.0,
                fitted: true,
                gradient: None,
                curvature: None,
                to_corner: 1.0,
                to_clash: 1.0,
                corner: false,
            })
            .collect();
        let through = [PointRow {
            q: [5.0, 6.0],
            h: 2.0,
        }];
        let run = |limit: u64, at: usize| {
            let (mut budget, stop, mut calls) = (Budget::new(limit), Stop::new(), 0_usize);
            let mut meter = Meter::new(&mut budget, &stop);
            let made = solve(&grid, &rows, &through, 1.0, 1e-6, &mut |products| {
                calls += 1;
                if calls == at {
                    stop.set();
                }
                meter.charge(products)
            });
            (made, budget.charged(), calls)
        };
        let (free, cost, calls) = run(u64::MAX, 0);
        assert!(free.is_ok() && cost > 0, "{cost}");
        assert_eq!(run(cost, 0), (free, cost, calls));
        for limit in 0..cost {
            let (made, used, _) = run(limit, 0);
            let out = scx_num::budget::Exhausted { limit };
            assert_eq!(made, Err(PatchError::Exhausted(out)));
            assert!(used > limit && used <= cost, "{used} of {cost}");
        }
        for at in 1..=calls {
            let (made, _, heard) = run(u64::MAX, at);
            assert_eq!((made, heard), (Err(PatchError::Stopped), at));
        }
    }
}

#[cfg(test)]
mod level_tests {
    use super::{MAX_MATCHED_SPANS, MatchedSpec, Shortfall, next_level};

    fn short(deviation: f64, angle: f64) -> Shortfall {
        Shortfall {
            deviation,
            angle,
            curvature: 0.0,
            points: 0.0,
        }
    }

    const G1: MatchedSpec = MatchedSpec {
        tol: 1e-4,
        angle_tol: 1e-3,
        curvature_tol: f64::INFINITY,
        points: &[],
        crown: 0.0,
    };

    /// SD142: a G2 fill doubles as the pin does, whatever its shortfall.
    #[test]
    fn a_g2_fill_doubles() {
        let g2 = MatchedSpec {
            curvature_tol: 1e-3,
            ..G1
        };
        assert_eq!(next_level(16, short(1.2e-4, 0.0), &g2), 32);
        assert_eq!(next_level(4, short(1.0, 1.0), &g2), 8);
    }

    /// SD142: a G1 fill just short (19% in deviation, the window's level 16) takes the grid
    /// its shortfall predicts with the margin, not the pin's double; a slope miss counts as
    /// the cell, the deviation as the cell squared.
    #[test]
    fn a_g1_fill_is_sized_by_its_shortfall() {
        assert_eq!(next_level(16, short(1.19e-4, 0.0), &G1), 20);
        assert_eq!(next_level(16, short(0.0, 1.19e-3), &G1), 21);
        // Far short: at most the pin's double; met already (refined for a station step):
        // the margin over it, and at least one more.
        assert_eq!(next_level(16, short(1.0, 0.0), &G1), 32);
        assert_eq!(next_level(16, short(f64::INFINITY, f64::NAN), &G1), 32);
        assert_eq!(next_level(16, short(0.0, 0.0), &G1), 18);
        assert_eq!(next_level(4, short(0.0, 0.0), &G1), 5);
        // The pin's last grid is still tried, and never passed.
        assert_eq!(next_level(100, short(1.0, 0.0), &G1), MAX_MATCHED_SPANS);
        assert!(next_level(MAX_MATCHED_SPANS, short(1.0, 0.0), &G1) > MAX_MATCHED_SPANS);
    }
}
