// Written for solidcorex. Apache-2.0.
//! A certified proof that two NURBS patches are one place over a piece (row PF4990, scx's own
//! design: the pin reads the shape at one point, `check_shape_match`, with an angle allowance
//! of its tolerance over the boxes' diagonal, which two fits of one wall a few nanometres apart
//! can miss at scx's resolution).
//!
//! The piece is a rectangle of the first patch's parameters. It is cut into cells at the first
//! patch's knots and into an even grid, and each cell carries a bicubic map `M` into the second
//! patch's extent, through the feet of the cell's `4 x 4` even points, its control points held
//! inside the extent. Neighbouring cells share the feet of their common side and so `M` along
//! it: `M` is one continuous map of the piece, and its image never leaves the covered part of
//! the second patch. `M` is only a pairing; nothing is asked of the feet. The claims are:
//!
//! - **`|A(s, t) - B(M(s, t))|` is within the limit at every point of every cell**, the
//!   rational Bernstein form of each patch's span read on the same `(s, t)`, so that what the
//!   two fits have in common cancels. The whole paired distance is bounded, not its normal
//!   part, so it holds the drift along the patches too: every point of the piece is within the
//!   limit of a point of the second patch's extent, and every point of the image within the
//!   limit of a point of the piece, with no strip left out at a side or a knot. (The cubic
//!   pairing's drift falls 256 times a refinement, a bilinear one's 4 times.)
//! - **`M` is one-to-one.** With `L` the inverse of its mean derivative over the piece, the
//!   symmetric part of `L DM` is positive definite in every cell. The piece is convex, so along
//!   the segment between two of its points `L M` moves forward, and no two share an image: one
//!   check of the whole piece, not of each cell's turn.
//! - **The normals keep one sense over the piece**: a cone of each over every cell
//!   ([`Surface::normal_cone_over`]), the two within a quarter turn of each other or of its
//!   reverse, the same one in every cell. A fold or a second sheet within the distance cannot
//!   pass.
//!
//! That sense leaves the normals of a pair of points up to a quarter turn apart, and two patches
//! that cross at a small angle inside the limit pass it. Where a caller may leave a crossing out
//! only between parallel patches it asks for more ([`Within::turn`]): **the normals of every
//! pair `p`, `M(p)` within an angle**. With `D = A - B o M` the partials of `B o M` are `A`'s less
//! `D`'s, so their cross product is `A`'s to `|D_s| |A_t| + |A_s| |D_t| + |D_s| |D_t|`, and it
//! lies along `B`'s normal, `DM` being regular. `D_s` and `D_t` are bounded by the coefficients of
//! the same polynomials as the distance, so what the patches have in common cancels here too:
//! the angle is of the film, not of the patches' own bend over a cell.
//!
//! `B` composed with `M` is a polynomial: each span of `B` that `M`'s image box meets is read in
//! its own coordinates, past its knots where the box crosses them (a span's polynomial is the
//! patch's own only inside the span, so the bound over the cell is the largest over those spans:
//! at every point of the cell one of them is the patch). Where such spans join with unlike
//! speeds the feet are not smooth across the knot and the cell stays undecided: not one place.
//! Every coefficient carries its rounding ([`Bounded`]), the spans' nets their distance from the
//! patch ([`Net::delta`]), so the bound is outward.
//!
//! The grid is refined evenly while a cell's bound is over the limit, to a fixed depth: an
//! adaptive subdivision by a stated bound, not a retry. Every foot and every cell is charged to
//! the budget and polls the stop, those of a refinement given up too.
//!
//! The proof is of the piece alone: what the region holds away from it is the caller's lattice
//! ([`Region`](super::region::Region)), sampled, owing `Owed::CoincidentPatches`.

use scx_algo::bernstein::{Bernstein2, Bounded, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::net::{Net, up};
use super::rims::Cut;
use crate::SsiError;

mod crossings;

pub(super) use crossings::{Along, uncovered};

/// The deepest even refinement of the piece: `2^DEPTH` cells a side, past its knots. A cap of
/// the cost, not a tolerance.
const DEPTH: usize = 4;

/// Even points a side of a cell its map goes through, both ends counted: a cubic's.
const NODES: usize = 4;

/// What the pairs of points of a map are held to ([`paired`]).
#[derive(Clone, Copy)]
pub(super) struct Within {
    /// The largest distance.
    pub(super) gap: f64,
    /// The largest angle between the normals, either way, under a quarter turn; `None` where
    /// their common sense is enough (module docs).
    pub(super) turn: Option<f64>,
}

/// What [`paired`] proves of a piece.
pub(super) enum Proof {
    /// The map, its pairs within all that was asked.
    Held(Paired),
    /// One place, but the normals not proved as near parallel as asked: the patches may cross
    /// inside the limit.
    Turned,
    /// Not proved one place.
    Not,
}

/// Whether `a` over `piece` and `b` over `eb` are one place, within `tol` everywhere over it,
/// with the pairing above: the distance and the sense alone, no angle. `feet` gives a point's foot on `b`, from a start near it (`None`
/// where there is none inside `eb`); `near` is the foot of a point of `piece`. `false` where
/// the bound does not prove it: undecided reads as not one place.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
#[cfg(test)]
#[allow(clippy::too_many_arguments)] // the pair, the piece and the limits
pub(super) fn one_place(
    s: [&Surface; 2],
    piece: &Extent2d,
    eb: &Extent2d,
    near: Point2,
    tol: f64,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let within = Within {
        gap: tol,
        turn: None,
    };
    let proof = paired(s, piece, eb, near, within, feet, budget, stop)?;
    Ok(matches!(proof, Proof::Held(_)))
}

/// The map `M` of `a` over `piece` into `b` over `eb` (module docs), its cells in order, its pairs
/// held to `within`. `feet` gives a point's foot on `b`, from a start near it (`None` where there
/// is none inside `eb`); `near` is the foot of a point of `piece`.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
#[allow(clippy::too_many_arguments)] // the pair, the piece and the limits
pub(super) fn paired(
    [a, b]: [&Surface; 2],
    piece: &Extent2d,
    eb: &Extent2d,
    near: Point2,
    within: Within,
    feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, Cut> {
    let Some(asked) = Asked::of([a, b], piece, eb, near, within.gap, feet) else {
        return Ok(Proof::Not);
    };
    // What stands where no more is proved: a grid whose cells all hold but for the angle proves
    // one place, and the finer ones are asked for the angle alone.
    let mut short = Proof::Not;
    'depth: for depth in 0..=DEPTH {
        let Some(read) = asked.reading(depth, budget, stop)? else {
            return Ok(short);
        };
        let cuts = &read.cuts;
        let mut sense: Option<bool> = None;
        let mut parallel = true;
        let mut cells = Vec::new();
        for i in 0..cuts[0].len() - 1 {
            for j in 0..cuts[1].len() - 1 {
                pay(budget, stop)?;
                let Some(cell) = asked.cell(&read, i, j) else {
                    return Ok(short);
                };
                // A bound over the limit, a map not proved to move forward, normals too spread
                // for one cone or not proved as near parallel as asked, asks for smaller cells.
                let slopes = within.turn.is_some();
                let bound = if read.steady.holds(&cell) {
                    gap(&asked, &cell, slopes, budget, stop)?
                } else {
                    None
                };
                let Some(bound) = bound.filter(|x| x.gap <= within.gap) else {
                    continue 'depth;
                };
                let Some(here) = cell.sense(a, b) else {
                    continue 'depth;
                };
                if *sense.get_or_insert(here) != here {
                    return Ok(short);
                }
                if within
                    .turn
                    .is_some_and(|most| !cell.turns_at_most(a, &bound, most))
                {
                    if matches!(short, Proof::Turned) {
                        continue 'depth;
                    }
                    parallel = false;
                }
                cells.push(cell);
            }
        }
        if parallel {
            return Ok(Proof::Held(Paired {
                cells,
                eb: asked.eb,
            }));
        }
        short = Proof::Turned;
    }
    Ok(short)
}

/// What a map is asked of: the pair, the piece and what is read of them once.
struct Asked<'x> {
    s: [&'x Surface; 2],
    piece: &'x Extent2d,
    /// The second patch's extent, inside its knots.
    eb: Extent2d,
    knots: [[&'x [f64]; 2]; 2],
    /// The first patch's [`window`] over the piece.
    slack: [f64; 2],
    /// The second patch's knots in `eb` ([`active`]).
    active: [Vec<f64>; 2],
    near: Point2,
    gap: f64,
    feet: &'x dyn Fn(Point2, Point2) -> Option<Point2>,
}

/// The grid of the piece at one depth.
struct Reading {
    cuts: [Vec<f64>; 2],
    grid: Grid,
    steady: Steady,
    /// The map's window on the second patch ([`Grid::slack`]).
    slack: [f64; 2],
}

impl<'x> Asked<'x> {
    /// `None` where a patch is no net, or none of `eb` is inside the second one's knots.
    fn of(
        s: [&'x Surface; 2],
        piece: &'x Extent2d,
        eb: &Extent2d,
        near: Point2,
        gap: f64,
        feet: &'x dyn Fn(Point2, Point2) -> Option<Point2>,
    ) -> Option<Self> {
        let [Surface::Nurbs(na), Surface::Nurbs(nb)] = s else {
            return None;
        };
        let knots = [na, nb].map(|n| [n.knots(ParamAxis::U), n.knots(ParamAxis::V)]);
        // `M` keeps to the knots there are: an extent past them, or one that runs over the seam
        // of a patch closed on itself, has no span there to be read, and a piece whose feet lie
        // there is squeezed onto the domain's side and not proved.
        let eb = eb.intersect(nb.domain())?;
        let [a, _] = s;
        let [_, [ku, kv]] = knots;
        Some(Self {
            s,
            piece,
            eb,
            knots,
            slack: window(a, piece),
            active: [
                active(ku, eb.x_min(), eb.x_max()),
                active(kv, eb.y_min(), eb.y_max()),
            ],
            near,
            gap,
            feet,
        })
    }

    fn reading(
        &self,
        depth: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Reading>, Cut> {
        let ([ku, kv], [_, b], piece) = (self.knots[0], self.s, self.piece);
        let cuts = [
            cuts(piece.x_min(), piece.x_max(), depth, ku, self.slack[0]),
            cuts(piece.y_min(), piece.y_max(), depth, kv, self.slack[1]),
        ];
        let grid = Grid::of(self.s, &cuts, self.near, self.gap, self.feet, budget, stop)?;
        Ok(grid.and_then(|grid| {
            Some(Reading {
                steady: Steady::of(piece, &grid)?,
                slack: grid.slack(b)?,
                cuts,
                grid,
            })
        }))
    }

    fn cell(&self, read: &Reading, i: usize, j: usize) -> Option<Cell> {
        read.grid
            .cell(&read.cuts, &self.eb, &self.active, read.slack, i, j)
    }
}

/// A map `M` proved one place over a piece ([`paired`]).
pub(super) struct Paired {
    cells: Vec<Cell>,
    /// The extent its image is in.
    eb: Extent2d,
}

impl Paired {
    /// Whether the pair `(p, q)` is proved of this correspondence: `p` is in the piece, and `q`
    /// is on the sheet of `b` that `M(p)` is on. The second patch is read over the box of `q`
    /// and `M(p)`: where it is one-to-one over that box ([`is_one_sheet`]) the two are joined in
    /// it by one sheet, and a sheet that folds back between them, or meets the place again
    /// somewhere else, is another. A place with two parameters on a patch closed on itself is
    /// taken at the one in the box alone: undecided reads as not of it.
    pub(super) fn holds(
        &self,
        b: &Surface,
        [p, q]: [Point2; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Cut> {
        let Some(cell) = self.cells.iter().find(|c| c.uv.contains_point(p, 0.0)) else {
            return Ok(false);
        };
        pay(budget, stop)?;
        let Some(m) = cell.at(p) else {
            return Ok(false);
        };
        // A side's point may stand a rounding past the extent it is on the side of.
        let room = f64::EPSILON * self.eb.max_dimension();
        let near = self.eb.clamp_point(q);
        if (near - q).length() > EFF_ZERO * self.eb.max_dimension() {
            return Ok(false);
        }
        let Some(m) = m.expanded(room) else {
            return Ok(false);
        };
        let over = Extent2d::from_point(near)
            .map(|q| m.union(q))
            .and_then(|x| x.intersect(self.eb));
        Ok(over.is_some_and(|over| is_one_sheet(b, over)))
    }
}

/// Whether `s` is proved one-to-one over the box `over`, with its normals within a quarter turn
/// of the middle's: its projection onto the two directions dual to the middle's partials has a
/// derivative whose symmetric part is positive definite over the box, which is convex (as the
/// map's own check, [`Steady`]). The parameters are taken in lengths, by the middle's partials.
fn is_one_sheet(s: &Surface, over: Extent2d) -> bool {
    let mid = s.jet::<1>(over.mid(), [Approach::Above; 2]);
    let (Some(du), Some(dv)) = (mid.get(1, 0), mid.get(0, 1)) else {
        return false;
    };
    let (lu, lv) = (du.length(), dv.length());
    let n = du.cross(dv);
    let nn = n.dot(n);
    // `x . u = 1`, `x . v = 0` for the unit partials `u` and `v`, and the other way about.
    // Any two directions do for the proof: their own rounding needs no allowance.
    let (x, y) = (dv.cross(n) * (lu / nn), n.cross(du) * (lv / nn));
    if ![x.x, x.y, x.z, y.x, y.y, y.z, lu, lv]
        .iter()
        .all(|c| c.is_finite())
        || lu <= 0.0
        || lv <= 0.0
    {
        return false;
    }
    let Some(jet) = s.jet1_over(over) else {
        return false;
    };
    let along = |d: Vec3, p: Vec3<Ivl>, size: f64| {
        (p.x * Ivl::from(d.x) + p.y * Ivl::from(d.y) + p.z * Ivl::from(d.z)) / Ivl::from(size)
    };
    let (a, d) = (along(x, jet.su, lu), along(y, jet.sv, lv));
    let cross = along(x, jet.sv, lv) + along(y, jet.su, lu);
    let most = cross.lo.abs().max(cross.hi.abs());
    a.lo > 0.0 && d.lo > 0.0 && 4.0 * a.lo * d.lo * (1.0 - gamma(4)) > up(most * most)
}

/// One foot or cell of the proof: a unit of `budget`, and `stop` polled.
pub(super) fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), Cut> {
    budget.charge(1).map_err(|x| Cut::End(x.into()))?;
    stop.check().map_err(|_| Cut::End(SsiError::Stopped))
}

/// The cuts of `lo..hi`: `2^depth` even parts, and the knots inside. An even cut within `slack`
/// of a knot ([`window`]) is left out for it: the cell between them would be a rounding wide,
/// and its map's derivative of no sign. Both ends and every distinct knot stay, however close.
#[allow(clippy::cast_precision_loss)] // at most 2^DEPTH parts
fn cuts(lo: f64, hi: f64, depth: usize, knots: &[f64], slack: f64) -> Vec<f64> {
    let n = 1_usize << depth;
    let inside: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .collect();
    let mut out: Vec<f64> = (1..n)
        .map(|k| lo + (hi - lo) * (k as f64 / n as f64))
        .filter(|x| !inside.iter().any(|k| (k - x).abs() <= slack))
        .chain([lo, hi])
        .chain(inside.iter().copied())
        .collect();
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The feet on the second patch of every cell's even points, `feet[i][j]` at the `i`-th and
/// `j`-th of the points each way ([`NODES`] a cell, its ends shared with its neighbours).
struct Grid {
    feet: Vec<Vec<Point2>>,
}

impl Grid {
    /// Each foot found from its neighbour's (the first from `near`): along each row from the
    /// row's start, and each row's start from the one before. `None` where a point has no foot,
    /// or one over `tol` from it, which disproves the piece.
    fn of(
        [a, b]: [&Surface; 2],
        [cu, cv]: &[Vec<f64>; 2],
        near: Point2,
        tol: f64,
        feet: &dyn Fn(Point2, Point2) -> Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Cut> {
        let (us, vs) = (nodes(cu), nodes(cv));
        let mut out: Vec<Vec<Point2>> = Vec::with_capacity(us.len());
        let mut start = near;
        for &u in &us {
            let mut row: Vec<Point2> = Vec::with_capacity(vs.len());
            for &v in &vs {
                pay(budget, stop)?;
                let at = Point2::new(u, v);
                let from = row.last().copied().unwrap_or(start);
                match feet(at, from) {
                    Some(f) if (a.point(at) - b.point(f)).length() <= tol => row.push(f),
                    _ => return Ok(None),
                }
            }
            start = row.first().copied().unwrap_or(start);
            out.push(row);
        }
        Ok(Some(Self { feet: out }))
    }

    /// The feet of the piece's corners: `(0, 0)`, `(0, 1)`, `(1, 0)`, `(1, 1)`.
    fn corners(&self) -> Option<[Point2; 4]> {
        let (lo, hi) = (self.feet.first()?, self.feet.last()?);
        Some([*lo.first()?, *lo.last()?, *hi.first()?, *hi.last()?])
    }

    /// The [`window`] of a control point of the map on `b`: that of a foot, through the two
    /// passes of [`control`], whose weights' magnitudes add up to `34 / 6 < 6` each.
    fn slack(&self, b: &Surface) -> Option<[f64; 2]> {
        let c = self.corners()?;
        let lo = |f: fn(&Point2) -> f64| c.iter().map(f).fold(f64::INFINITY, f64::min);
        let hi = |f: fn(&Point2) -> f64| c.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
        let over = Extent2d::from_bounds(lo(|p| p.x), lo(|p| p.y), hi(|p| p.x), hi(|p| p.y))?;
        Some(window(b, &over).map(|r| 36.0 * r))
    }

    /// The cell `(i, j)` of the cuts, its map held inside `eb`, a control point at one of the
    /// second patch's `knots` but for rounding set on it ([`on_knot`]): a cell that ends at a
    /// knot of both patches meets the spans on its own side of it alone, where an image a
    /// rounding past it had the next span's polynomial read over the whole cell, at every
    /// depth (PF6896: two copies of one cylinder's wall, read about the knot half way round).
    /// Each control point is moved by the same rule from its own place alone, so the cells on
    /// either side still share theirs, and everything asked of the cell is asked of the net so
    /// made. `knots` are the distinct ones in `eb` ([`active`]).
    fn cell(
        &self,
        [cu, cv]: &[Vec<f64>; 2],
        eb: &Extent2d,
        [ku, kv]: &[Vec<f64>; 2],
        slack: [f64; 2],
        i: usize,
        j: usize,
    ) -> Option<Cell> {
        let uv = Extent2d::from_bounds(*cu.get(i)?, *cv.get(j)?, *cu.get(i + 1)?, *cv.get(j + 1)?)?;
        // Along v at each of the four rows of points, then across them: a side's control points
        // come from its own feet alone, in the same steps from either cell.
        let (i, j) = (i * (NODES - 1), j * (NODES - 1));
        let mut rows = [[Point2::new(0.0, 0.0); NODES]; NODES];
        for (k, row) in rows.iter_mut().enumerate() {
            let at: [Point2; NODES] = self.feet.get(i + k)?.get(j..j + NODES)?.try_into().ok()?;
            *row = control(at);
        }
        let mut net = [Point2::new(0.0, 0.0); NODES * NODES];
        let [r0, r1, r2, r3] = rows;
        for (l, (((a, b), c), d)) in r0.into_iter().zip(r1).zip(r2).zip(r3).enumerate() {
            let column = control([a, b, c, d]);
            for (to, p) in net.iter_mut().skip(l).step_by(NODES).zip(column) {
                let p = eb.clamp_point(p);
                *to = eb.clamp_point(Point2::new(
                    on_knot(p.x, ku, slack[0]),
                    on_knot(p.y, kv, slack[1]),
                ));
            }
        }
        Some(Cell { uv, net })
    }
}

/// How near a knot of the net `s`, along u and along v, a parameter read near `over` may stand
/// by rounding alone: a parameter's own rounding, and a foot's, whose last Newton step is taken
/// from a residual rounded with the points' coordinates. A coordinate is taken as rounded by
/// `gamma(32 + 8 (p + q))` of its size, as [`Net::of`] counts an evaluation; the local inverse
/// takes that into the parameter, `|S_v| / |S_u x S_v|` along u and the like along v. So it is
/// neither zero at a knot at 0 nor of the parameter's size alone.
///
/// It is read at `over`'s corners, not proved over it: a scale for proposing a map and its
/// cells, no tolerance of the proof, which is of the map and the cells so made. Zero, no
/// knot proposed but one met exactly, where the partials are parallel at a corner (a pole).
fn window(s: &Surface, over: &Extent2d) -> [f64; 2] {
    let Surface::Nurbs(n) = s else {
        return [0.0; 2];
    };
    let unit = gamma(32 + 8 * (n.degree(ParamAxis::U) + n.degree(ParamAxis::V)));
    let (lo, hi) = (over.min(), over.max());
    let mut most = [0.0_f64; 2];
    for at in [lo, Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y), hi] {
        let jet = s.jet::<1>(at, [Approach::Above; 2]);
        let (Some(du), Some(dv)) = (jet.get(1, 0), jet.get(0, 1)) else {
            return [0.0; 2];
        };
        let p = s.point(at);
        let reach = p.x.abs() + p.y.abs() + p.z.abs();
        let square = du.cross(dv).length();
        let here = [(at.x, dv.length()), (at.y, du.length())]
            .map(|(x, other)| unit * (x.abs() + reach * other / square));
        if !here.iter().all(|x| x.is_finite()) {
            return [0.0; 2];
        }
        most = [most[0].max(here[0]), most[1].max(here[1])];
    }
    most
}

/// The distinct `knots` from `lo` to `hi`.
fn active(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let mut out: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| k >= lo && k <= hi)
        .collect();
    out.dedup();
    out
}

/// `x`, or the one of the distinct `knots` within `slack` of it ([`window`]); `x` where two
/// are, which tells of neither.
fn on_knot(x: f64, knots: &[f64], slack: f64) -> f64 {
    let mut near = knots.iter().copied().filter(|k| (k - x).abs() <= slack);
    match (near.next(), near.next()) {
        (Some(k), None) => k,
        _ => x,
    }
}

/// The points of every cell of `cuts`: its ends and the even points between.
#[allow(clippy::cast_precision_loss)] // under NODES
fn nodes(cuts: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = cuts.first().copied().into_iter().collect();
    for w in cuts.windows(2) {
        let [lo, hi] = *w else { continue };
        let n = NODES - 1;
        out.extend((1..n).map(|k| lo + (hi - lo) * (k as f64 / n as f64)));
        out.push(hi);
    }
    out
}

/// The control points of the cubic through `f` at `0, 1/3, 2/3, 1`; its ends are `f`'s own.
fn control(f: [Point2; NODES]) -> [Point2; NODES] {
    let inner = |a: Point2, b: Point2, c: Point2, d: Point2| {
        let of =
            |x: fn(&Point2) -> f64| (-5.0 * x(&a) + 18.0 * x(&b) - 9.0 * x(&c) + 2.0 * x(&d)) / 6.0;
        Point2::new(of(|p| p.x), of(|p| p.y))
    };
    let [a, b, c, d] = f;
    [a, inner(a, b, c, d), inner(d, c, b, a), d]
}

/// A cell of the first patch and its map into the second patch's extent: bicubic, by its
/// Bernstein coefficients, `net[4 i + j]` that of `B_i(s) B_j(t)`.
struct Cell {
    uv: Extent2d,
    net: [Point2; NODES * NODES],
}

impl Cell {
    /// A box holding the map's image of the point `p` of the cell, by de Casteljau's steps: each
    /// is a mean of two values, so the whole is within `gamma(24)` of the net's size.
    fn at(&self, p: Point2) -> Option<Extent2d> {
        let part = |x: f64, lo: f64, len: f64| ((x - lo) / len).clamp(0.0, 1.0);
        let (s, t) = (
            part(p.x, self.uv.x_min(), self.uv.x_length()),
            part(p.y, self.uv.y_min(), self.uv.y_length()),
        );
        let mean = |p: Point2, q: Point2, t: f64| {
            Point2::new(p.x * (1.0 - t) + q.x * t, p.y * (1.0 - t) + q.y * t)
        };
        let cubic = |[a, b, c, d]: [Point2; NODES], t: f64| {
            let (ab, bc, cd) = (mean(a, b, t), mean(b, c, t), mean(c, d, t));
            mean(mean(ab, bc, t), mean(bc, cd, t), t)
        };
        let mut rows = [Point2::new(0.0, 0.0); NODES];
        for (to, row) in rows.iter_mut().zip(self.net.as_chunks::<NODES>().0) {
            *to = cubic(*row, t);
        }
        let m = cubic(rows, s);
        let most = |f: fn(&Point2) -> f64| self.net.iter().map(|p| f(p).abs()).fold(0.0, f64::max);
        let (x, y) = (up(gamma(24) * most(|p| p.x)), up(gamma(24) * most(|p| p.y)));
        Extent2d::from_bounds(m.x - x, m.y - y, m.x + x, m.y + y)
    }

    /// The box of the control points, which holds the map's image.
    fn image(&self) -> Option<Extent2d> {
        let lo = |f: fn(&Point2) -> f64| self.net.iter().map(f).fold(f64::INFINITY, f64::min);
        let hi = |f: fn(&Point2) -> f64| self.net.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
        Extent2d::from_bounds(lo(|p| p.x), lo(|p| p.y), hi(|p| p.x), hi(|p| p.y))
    }

    /// The box of the map's image of `part` of the cell, by its coefficients there.
    fn image_over(&self, part: Extent2d) -> Option<Extent2d> {
        let uv = self.uv;
        let on = |x: f64, lo: f64, len: f64| ((x - lo) / len).clamp(0.0, 1.0);
        let [u0, u1] = [part.x_min(), part.x_max()].map(|x| on(x, uv.x_min(), uv.x_length()));
        let [v0, v1] = [part.y_min(), part.y_max()].map(|y| on(y, uv.y_min(), uv.y_length()));
        let range = |f: fn(&Point2) -> f64| {
            let c = self.net.iter().map(f).collect();
            let whole = Bernstein2::new(NODES - 1, NODES - 1, c).ok()?;
            // Four rounds of means of two values.
            let err = up(gamma(48) * whole.max_abs_coefficient());
            let c = whole.restrict(u0, u1, v0, v1);
            Some([c.min_coefficient() - err, c.max_coefficient() + err])
        };
        let ([x0, x1], [y0, y1]) = (range(|p| p.x)?, range(|p| p.y)?);
        Extent2d::from_bounds(x0, y0, x1, y1)
    }

    /// Whether `a`'s normal and the second patch's at the map's point are proved within `most` of
    /// each other, either way, at every point of the cell, `x` the bounds of the difference of
    /// the two over it (module docs). `most` is under a quarter turn.
    fn turns_at_most(&self, a: &Surface, x: &Apart, most: f64) -> bool {
        let Some(jet) = a.jet1_over(self.uv) else {
            return false;
        };
        let size = |lo: f64, hi: f64| Ivl::from(hi) - Ivl::from(lo);
        let along = |v: Vec3<Ivl>, by: Ivl| Vec3::new(v.x * by, v.y * by, v.z * by);
        let s = along(jet.su, size(self.uv.x_min(), self.uv.x_max()));
        let t = along(jet.sv, size(self.uv.y_min(), self.uv.y_max()));
        let length = |v: Vec3<Ivl>| norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()]);
        let least = least_cross(s, t);
        let [ds, dt] = x.slopes;
        let off = up(up(up(ds * length(t)) + up(dt * length(s))) + up(ds * dt));
        // `sin` of the angle is at most `off` over that length, and the angle is under a quarter
        // turn where the sine is under 1.
        off.is_finite() && least > 0.0 && off <= least * fmath::sin(most) * (1.0 - gamma(8))
    }

    /// Whether the normals' cones over the cell and over the image agree (`true`) or are
    /// reversed (`false`); `None` where neither is proved.
    fn sense(&self, a: &Surface, b: &Surface) -> Option<bool> {
        let (na, ha) = a.normal_cone_over(self.uv)?;
        let (nb, hb) = b.normal_cone_over(self.image()?)?;
        let (na, nb) = (na.normalized()?, nb.normalized()?);
        let cos = na.as_vec().dot(nb.as_vec());
        let room = std::f64::consts::FRAC_PI_2 - ha - hb;
        if room <= 0.0 {
            return None;
        }
        let angle = fmath::acos(cos.clamp(-1.0, 1.0));
        if angle < room {
            Some(true)
        } else if std::f64::consts::PI - angle < room {
            Some(false)
        } else {
            None
        }
    }
}

/// The least length of the cross product of a vector of each box, along the middle of the
/// product's own; not over 0 where none is proved.
fn least_cross(s: Vec3<Ivl>, t: Vec3<Ivl>) -> f64 {
    let n = Vec3::new(
        s.y * t.z - s.z * t.y,
        s.z * t.x - s.x * t.z,
        s.x * t.y - s.y * t.x,
    );
    let mid = [n.x.mid(), n.y.mid(), n.z.mid()];
    let [x, y, z] = mid.map(Ivl::from);
    ((n.x * x + n.y * y + n.z * z) / Ivl::from(norm3_upper(mid))).lo
}

/// The check that the cells' maps are together one-to-one over the piece (module docs): `L`,
/// the inverse of the mean derivative over the piece, its parameters taken from 0 to 1.
struct Steady {
    /// The piece's size.
    size: [f64; 2],
    /// `L`'s rows.
    l: [[f64; 2]; 2],
}

impl Steady {
    fn of(piece: &Extent2d, grid: &Grid) -> Option<Self> {
        let [p00, p01, p10, p11] = grid.corners()?;
        let du = ((p10 - p00) + (p11 - p01)) * 0.5;
        let dv = ((p01 - p00) + (p11 - p10)) * 0.5;
        let det = du.cross(dv);
        let l = [[dv.y / det, -dv.x / det], [-du.y / det, du.x / det]];
        l.iter().flatten().all(|x| x.is_finite()).then_some(Self {
            size: [piece.x_length(), piece.y_length()],
            l,
        })
    }

    /// Whether the symmetric part of `L DM` is positive definite over `cell`: with `P = L M`,
    /// `4 min(P1_s) min(P2_t) > (max |P1_t| + max |P2_s|)^2`, each by the coefficients of the
    /// derivative.
    fn holds(&self, cell: &Cell) -> bool {
        let [p1, p2] = self.l.map(|[x, y]| cell.net.map(|p| x * p.x + y * p.y));
        // The rounding of a coefficient of `P`, twice over in a difference of two.
        let err = |[x, y]: [f64; 2]| {
            let most =
                |f: fn(&Point2) -> f64| cell.net.iter().map(|p| f(p).abs()).fold(0.0, f64::max);
            up(2.0 * gamma(8) * (x.abs() * most(|p| p.x) + y.abs() * most(|p| p.y)))
        };
        let [e1, e2] = self.l.map(err);
        let degree = 3.0;
        let [along_s, along_t] = [
            degree * self.size[0] / cell.uv.x_length(),
            degree * self.size[1] / cell.uv.y_length(),
        ];
        // The least and the largest size of a derivative's coefficients, outward.
        let range = |c: &[f64; NODES * NODES], axis: ParamAxis, err: f64| -> [f64; 2] {
            let (step, along) = match axis {
                ParamAxis::U => (NODES, along_s),
                ParamAxis::V => (1, along_t),
            };
            let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
            for (k, (x, y)) in c.iter().zip(c.iter().skip(step)).enumerate() {
                if axis == ParamAxis::V && k % NODES == NODES - 1 {
                    continue;
                }
                lo = lo.min(y - x);
                hi = hi.max((y - x).abs());
            }
            [
                (lo - err) * along * (1.0 - gamma(8)),
                up((hi + err) * along * (1.0 + gamma(8))),
            ]
        };
        let ([a, _], [d, _]) = (range(&p1, ParamAxis::U, e1), range(&p2, ParamAxis::V, e2));
        let cross = up(range(&p1, ParamAxis::V, e1)[1] + range(&p2, ParamAxis::U, e2)[1]);
        a > 0.0 && d > 0.0 && 4.0 * a * d * (1.0 - gamma(8)) > up(cross * cross)
    }
}

/// Bounds over a cell of `D = A - B o M` ([`gap`]).
struct Apart {
    /// Of `|D|`.
    gap: f64,
    /// Of `|D_s|` and `|D_t|`, the cell taken from 0 to 1 each way; infinite where not asked for.
    slopes: [f64; 2],
}

impl Apart {
    fn widen(&mut self, by: &Self) {
        self.gap = self.gap.max(by.gap);
        for (m, x) in self.slopes.iter_mut().zip(by.slopes) {
            *m = m.max(x);
        }
    }
}

/// Bounds over the cell of `A - B o M` (module docs), with its `slopes` where asked for; `None`
/// where a net cannot be read or a weight is not proved positive.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
fn gap(
    asked: &Asked<'_>,
    cell: &Cell,
    slopes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Apart>, Cut> {
    let mut most = Apart {
        gap: 0.0,
        slopes: [0.0; 2],
    };
    let read = each_span(asked, cell, slopes, budget, stop, |d| {
        most.widen(&d.bounds(slopes)?);
        Some(())
    })?;
    Ok(read.map(|()| most))
}

/// `then` of the difference `A - B o M` over the cell with each of `b`'s spans the image meets,
/// each charged; `None` where one cannot be read, or `then` gives none.
///
/// # Errors
///
/// [`Cut::End`] when `budget` runs out or `stop` is set.
fn each_span(
    asked: &Asked<'_>,
    cell: &Cell,
    slopes: bool,
    budget: &mut Budget,
    stop: &Stop,
    mut then: impl FnMut(Difference) -> Option<()>,
) -> Result<Option<()>, Cut> {
    let [a, b] = asked.s;
    let (Some(na), Some(image)) = (Net::of(a, &cell.uv), cell.image()) else {
        return Ok(None);
    };
    let Surface::Nurbs(n) = b else {
        return Ok(None);
    };
    let (dom, [_, [ku, kv]]) = (n.domain(), asked.knots);
    let spans = |lo: f64, hi: f64, knots: &[f64], dlo: f64, dhi: f64| -> Vec<(f64, f64)> {
        active(knots, dlo, dhi)
            .windows(2)
            .filter_map(|w| match *w {
                [x, y] if y > x && y > lo && x < hi => Some((x, y)),
                _ => None,
            })
            .collect()
    };
    let su = spans(image.x_min(), image.x_max(), ku, dom.x_min(), dom.x_max());
    let sv = spans(image.y_min(), image.y_max(), kv, dom.y_min(), dom.y_max());
    if su.is_empty() || sv.is_empty() {
        return Ok(None);
    }
    let over_span = |(u0, u1): (f64, f64), (v0, v1): (f64, f64)| -> Option<Difference> {
        let nb = Net::of(b, &Extent2d::from_bounds(u0, v0, u1, v1)?)?;
        let local = |f: fn(&Point2) -> f64, lo: f64, len: f64| {
            bicubic(cell.net.map(|p| (f(&p) - lo) / len))
        };
        let lu = local(|p| p.x, u0, u1 - u0)?;
        let lv = local(|p| p.y, v0, v1 - v0)?;
        difference(&na, &nb, &lu, &lv, slopes)
    };
    for &u in &su {
        for &v in &sv {
            pay(budget, stop)?;
            if over_span(u, v).and_then(&mut then).is_none() {
                return Ok(None);
            }
        }
    }
    Ok(Some(()))
}

/// The bicubic with coefficients `c`, each within its own rounding of the exact one.
fn bicubic(c: [f64; NODES * NODES]) -> Option<Bounded> {
    let size = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let f = Bernstein2::new(NODES - 1, NODES - 1, c.to_vec()).ok()?;
    Some(Bounded {
        f,
        err: up(gamma(3) * size),
    })
}

/// A bound of the length of `v` over the square.
fn norm(v: &Poly3<Bounded>) -> f64 {
    let most = |x: &Bounded| up(x.f.max_abs_coefficient() + x.err);
    let (x, y, z) = (most(&v.x), most(&v.y), most(&v.z));
    up(up(up(up(x * x) + up(y * y)) + up(z * z)).sqrt() * (1.0 + gamma(1)))
}

/// `D = A - B o M` over the square, for one span of `B`: `E / (W_a W_b)`.
struct Difference {
    e: Poly3<Bounded>,
    /// `W_a` and `W_b o M`, positive.
    w: [Bounded; 2],
    /// The least of their product.
    low: f64,
    /// The nets' own distances from their patches.
    deltas: f64,
}

impl Difference {
    /// Bounds of `|D|` and, where `slopes` asks for them, of its two partials.
    fn bounds(&self, slopes: bool) -> Option<Apart> {
        let size = up(norm(&self.e) / self.low);
        // `D_s = (E_s - D W_s) / W`.
        let slopes = if slopes {
            let [wa, wb] = &self.w;
            let w = wa.mul(wb).ok()?;
            let most = |x: &Bounded| up(x.f.max_abs_coefficient() + x.err);
            let of =
                |e: &Poly3<Bounded>, w: &Bounded| up(up(norm(e) + up(size * most(w))) / self.low);
            [
                of(&self.e.deriv_u(), &w.deriv_u()),
                of(&self.e.deriv_v(), &w.deriv_v()),
            ]
        } else {
            [f64::INFINITY; 2]
        };
        let gap = up(size + self.deltas);
        gap.is_finite().then_some(Apart { gap, slopes })
    }
}

/// `H_a / W_a - H_b(M) / W_b(M)` over the square, `M = (lu, lv)`. Its partials, where `slopes`
/// asks for them, are to be the patches' own, not the nets': the nets' coefficients are then
/// taken with their distance from the patches' ([`Net::err`]). `None` where a weight is not
/// proved positive.
// perf: the partials are four derivatives a cell and span pair more, asked along a film only.
fn difference(na: &Net, nb: &Net, lu: &Bounded, lv: &Bounded, slopes: bool) -> Option<Difference> {
    let own = |f: &Bernstein2, err: f64| Bounded {
        f: f.clone(),
        err: if slopes { err } else { 0.0 },
    };
    let (p, q) = nb.w.degrees();
    let one = Bounded::exact(Bernstein2::constant(1.0));
    let minus = |x: &Bounded| one.sub(x).ok();
    let basis = |x: &Bounded, d: usize| -> Option<Vec<Bounded>> {
        let y = minus(x)?;
        let pow = |z: &Bounded| -> Option<Vec<Bounded>> {
            let mut out = vec![one.clone()];
            for _ in 0..d {
                let next = out.last()?.mul(z).ok()?;
                out.push(next);
            }
            Some(out)
        };
        let (xs, ys) = (pow(x)?, pow(&y)?);
        (0..=d)
            .map(|i| {
                let t = xs.get(i)?.mul(ys.get(d - i)?).ok()?;
                Some(t.scale(binomial(d, i)?))
            })
            .collect()
    };
    let (bu, bv) = (basis(lu, p)?, basis(lv, q)?);
    let mut terms = Vec::with_capacity((p + 1) * (q + 1));
    for x in &bu {
        for y in &bv {
            terms.push(x.mul(y).ok()?);
        }
    }
    let compose = |c: &Bernstein2, err: f64| -> Option<Bounded> {
        let mut out: Option<Bounded> = None;
        for (t, &k) in terms.iter().zip(c.coefficients()) {
            out = Some(match out {
                None => t.scale(k),
                Some(o) => o.plus_scaled(t, k).ok()?,
            });
        }
        // A change of the coefficients by `err` changes the composition by `err` times the basis'
        // own coefficients, added up.
        if slopes && let Some(o) = &mut out {
            let basis = |x: &Bounded| up(x.f.max_abs_coefficient() + x.err);
            let sum = terms.iter().map(basis).sum::<f64>() * (1.0 + gamma(terms.len()));
            o.err = up(o.err + up(err * up(sum)));
        }
        out
    };
    let wb = compose(&nb.w, nb.err[1])?;
    let wa = own(&na.w, na.err[1]);
    let w_least = |w: &Bounded| w.f.min_coefficient() - w.err;
    let (la, lb) = (w_least(&wa), w_least(&wb));
    if !(la > 0.0 && lb > 0.0) {
        return None;
    }
    // `W_a W_b (A - B o M)`, one polynomial per axis.
    let mut diff = Vec::with_capacity(3);
    for (ha, hb) in na.h.iter().zip(&nb.h) {
        let hb = compose(hb, nb.err[0])?;
        let ha = own(ha, na.err[0]);
        diff.push(ha.mul(&wb).ok()?.sub(&hb.mul(&wa).ok()?).ok()?);
    }
    let [dx, dy, dz]: [Bounded; 3] = diff.try_into().ok()?;
    Some(Difference {
        e: Poly3::new(dx, dy, dz),
        low: la * lb * (1.0 - gamma(4)),
        w: [wa, wb],
        deltas: up(na.delta + nb.delta),
    })
}

/// `C(n, k)`, exact as a float for the degrees a net has.
#[allow(clippy::cast_precision_loss)] // under 2^53
fn binomial(n: usize, k: usize) -> Option<f64> {
    let k = k.min(n.checked_sub(k)?);
    let mut out: u64 = 1;
    for i in 0..k {
        // `C(n, i + 1)` from `C(n, i)`: a whole number at each step.
        out = out.checked_mul(u64::try_from(n - i).ok()?)? / u64::try_from(i + 1).ok()?;
    }
    Some(out as f64)
}

/// The meter inside a cell's product with the second patch's spans ([`gap`]).
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]
mod gap_tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net as Points, NurbsSurface};

    use super::*;

    /// The unit square of `z = 0` over itself, in `n` even spans a side.
    fn square(n: u32) -> Surface {
        let at: Vec<f64> = (0..=n).map(|k| f64::from(k) / f64::from(n)).collect();
        let knots = || KnotVector::new(1, [&[0.0], &at[..], &[1.0]].concat()).unwrap();
        let net = at
            .iter()
            .flat_map(|&x| at.iter().map(move |&y| [x, y, 0.0]))
            .collect();
        let net = Points::new(at.len(), at.len(), net).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// A stop set once a cell of the first patch is mapped ends its product with the second's
    /// 400 spans at the next pair of spans, not at the cell's end.
    #[test]
    fn a_stop_ends_the_product_of_a_cells_spans() {
        let (a, b) = (square(1), square(20));
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (origin, feet, stop) = (Point2::new(0.0, 0.0), |p, _| Some(p), Stop::new());
        let asked = Asked::of([&a, &b], &unit, &unit, origin, 1e-6, &feet).unwrap();
        let read = asked.reading(0, &mut Budget::unlimited(), &stop);
        let cell = asked.cell(&read.ok().flatten().unwrap(), 0, 0).unwrap();
        let run = |budget: &mut Budget| gap(&asked, &cell, false, budget, &stop);
        let mut whole = Budget::unlimited();
        assert!(
            run(&mut whole)
                .ok()
                .flatten()
                .is_some_and(|g| g.gap <= 1e-6)
        );
        assert_eq!(whole.used(), 400);
        stop.set();
        let mut cut = Budget::unlimited();
        assert!(matches!(run(&mut cut), Err(Cut::End(SsiError::Stopped))));
        assert_eq!(cut.used(), 1);
    }

    /// Half a round wall of radius 1 about `(x0, 0)`, over `z` in `[0, 1]`, in two quarter spans
    /// `size` of `u` long that meet at the knot `u = k`: one circle, but not one polynomial.
    /// `back` runs it the other way round.
    fn half_round(x0: f64, k: f64, size: f64, back: bool) -> Surface {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let mut section = [
            ([1.0, 0.0], 1.0),
            ([1.0, 1.0], w),
            ([0.0, 1.0], 1.0),
            ([-1.0, 1.0], w),
            ([-1.0, 0.0], 1.0),
        ];
        if back {
            section.reverse();
        }
        let points = section
            .iter()
            .flat_map(|&([x, y], _)| [[x0 + x, y, 0.0], [x0 + x, y, 1.0]])
            .collect();
        let weights = section.iter().flat_map(|&(_, w)| [w, w]).collect();
        let (a, b) = (k - size, k + size);
        let n = NurbsSurface::new(
            KnotVector::new(2, vec![a, a, a, k, k, b, b, b]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Points::new(5, 2, points).unwrap(),
            Some(Points::new(5, 2, weights).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// PF6896: two copies of one wall are one place about a knot, though the feet are read a
    /// rounding past it on either side: the parameter's (a knot far from 0) or the coordinates'
    /// (a knot at 0, the wall at 2000). The copies' knots stand at places and sizes of their
    /// own, and one may run back; the knot falls at the piece's middle, where an even cut may
    /// stand a rounding beside it, or off it. Moved `1e-3` round, the copies are not one place
    /// within `1e-6`.
    #[test]
    fn copies_of_a_wall_are_one_place_about_a_knot() {
        for x0 in [0.0, 2000.0] {
            for ([ka, sa], [kb, sb], back) in [
                ([1.0, 1.0], [1.0, 1.0], false),
                ([0.0, 1.0], [0.0, 1.0], false),
                ([0.0, 1.0], [0.0, 1.0], true),
                ([0.0, 1.0], [2000.0, 3.0], false),
                ([2000.0, 3.0], [0.0, 1.0], true),
                ([0.0, 1.0], [1e6, 30.0], false),
                ([1e6, 30.0], [1e6, 30.0], true),
            ] {
                let a = half_round(x0, ka, sa, false);
                let b = half_round(x0, kb, sb, back);
                let eb = Extent2d::from_bounds(kb - sb, 0.0, kb + sb, 1.0).unwrap();
                let turn = if back { -sb / sa } else { sb / sa };
                // `off` along `b`, in parts of its span.
                let ask = |lo: f64, hi: f64, off: f64| {
                    let piece = Extent2d::from_bounds(ka + lo * sa, 0.25, ka + hi * sa, 0.75);
                    let feet = |p: Point2, _: Point2| {
                        Some(Point2::new(kb + (p.x - ka) * turn + off * sb, p.y))
                    };
                    one_place(
                        [&a, &b],
                        &piece.unwrap(),
                        &eb,
                        Point2::new(kb, 0.25),
                        1e-6,
                        &feet,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .ok()
                };
                // A rounding of the parameter, or of the coordinates, in parts of a span.
                let ulp = f64::EPSILON * (1.0 + x0).max(kb.abs() / sb);
                for (lo, hi) in [
                    (-0.25, 0.25),
                    (-0.3, 0.3),
                    (-0.1, 0.4),
                    (-0.25, 0.25 + 2.0 * ulp),
                ] {
                    let case = format!("x {x0}, knots {ka} and {kb}, back {back}, {lo}..{hi}");
                    for off in [0.0, ulp, -ulp, 4.0 * ulp, -4.0 * ulp] {
                        assert_eq!(ask(lo, hi, off), Some(true), "{case}, off {off:e}");
                    }
                    for off in [1e-3, -1e-3] {
                        assert_eq!(ask(lo, hi, off), Some(false), "{case}, moved {off:e}");
                    }
                }
            }
        }
    }

    /// The cells either side of a knot have the same control points on their common side, set on
    /// the knot, and each one's image stays on its own side of it, for feet a rounding past it
    /// either way.
    #[test]
    fn cells_beside_a_knot_share_their_side_on_it() {
        let a = half_round(0.0, 1.0, 1.0, false);
        let all = Extent2d::from_bounds(0.0, 0.0, 2.0, 1.0).unwrap();
        let cuts = [vec![0.75, 1.0, 1.25], vec![0.25, 0.75]];
        let knots = [vec![0.0, 1.0, 2.0], vec![0.0, 1.0]];
        for off in [2e-16, -2e-16, 1e-15, -1e-15] {
            let grid = Grid::of(
                [&a, &a],
                &cuts,
                Point2::new(0.75, 0.25),
                1e-6,
                &|p, _| Some(Point2::new(p.x + off, p.y)),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .ok()
            .flatten()
            .unwrap();
            let slack = grid.slack(&a).unwrap();
            let [low, high] = [0, 1].map(|i| grid.cell(&cuts, &all, &knots, slack, i, 0).unwrap());
            for j in 0..NODES {
                let (p, q) = (low.net[NODES * (NODES - 1) + j], high.net[j]);
                assert!(p == q && p.x == 1.0, "{off:e}: {p:?} {q:?}");
            }
            assert_eq!(low.image().unwrap().x_max(), 1.0, "{off:e}");
            assert_eq!(high.image().unwrap().x_min(), 1.0, "{off:e}");
        }
    }

    /// Two distinct knots within the window of a point tell of neither, one alone does, and
    /// none outside the extent. The cuts keep both ends and every distinct knot, however close,
    /// and leave out only the even cut beside them.
    #[test]
    fn close_knots_are_kept_and_set_nothing() {
        let (k, l) = (0.5, 0.5 + 1e-15);
        let knots = [0.0, 0.0, k, k, l, 1.0, 1.0];
        let there = active(&knots, 0.0, 1.0);
        assert_eq!(there, [0.0, k, l, 1.0]);
        let x = 0.5 + 4e-16;
        assert_eq!(on_knot(x, &there, 1e-13), x);
        assert_eq!(on_knot(x, &active(&knots, 0.0, k), 1e-13), k);
        assert_eq!(on_knot(x, &active(&knots, 0.75, 1.0), 1e-13), x);
        let (lo, hi) = (k - 1e-15, 1.0);
        assert_eq!(cuts(lo, hi, 0, &knots, 1e-13), [lo, k, l, hi]);
        assert_eq!(cuts(0.0, 1.0, 1, &knots, 1e-13), [0.0, k, l, 1.0]);
        assert_eq!(cuts(0.0, 1.0, 1, &[0.0, x, 1.0], 1e-13), [0.0, x, 1.0]);
    }
}
