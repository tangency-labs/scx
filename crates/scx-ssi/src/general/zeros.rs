// Written for solidcorex. Apache-2.0.
//! The zero set of a polynomial field over a surface's Bézier cells, traced and certified:
//! the core of the field path ([`super::field`], research 73 row `SM6a`), shared with any
//! caller that has such a field ([`trace_zeros`]; `scx-hlr`'s freeform silhouettes, research
//! 74 `HL4b`).
//!
//! Each cell's unit square is cut into dyadic squares. A square is screened first (the
//! field path drops it by its box or by the sign proof and takes a coincident piece whole;
//! [`trace_zeros`] drops it when `g` is strictly signed and refuses it when every
//! coefficient is within its bound), then refused when the zero set may run along a rim
//! edge, taken by the rules' critical test when they have one (the field path's touches,
//! [`Near`]), kept as a **graph square** when `g_t` (or `g_s`) is strictly signed, taken as a
//! **node square** when the rules ask for saddles ([`Rules::CRITICAL`]) and its Hessian is
//! proved indefinite within half the tolerance in space, and otherwise split (or refused,
//! where the screen found the square within its margin: [`Screen::Band`]), down to a floor
//! where it is refused. A square carries its parent's Hessian bounds, quartered, when the
//! rules ask for them.
//!
//! The crossings with the squares' edges are found once per edge segment from the field
//! restricted to it ([`bernstein_roots`]), with their parity made to agree with one sign
//! per grid point, so the squares on both sides of a segment see the same crossings at the
//! same bits. A graph square's arcs pair its crossings along the graph's parameter; each
//! arc's vertices are column roots at equal steps, as many as keep the chord's sag within
//! half the tolerance, each with its own distance bound `(|g| + rounding) / min |g_t|` in
//! the column's parameter, times the column's length and the bound of the surface's
//! partial. The arcs link through their crossings into chains: exactly within a cell, by
//! place across cells.

use std::collections::{BTreeMap, BTreeSet};
use std::convert::Infallible;

use scx_algo::bernstein::{Bernstein2, Bounded, Half, RootLimits, bernstein_roots};
use scx_algo::box_tree::BoxTree;
use scx_algo::krawczyk::{Invert, contraction, k_operator};
use scx_base::union_find;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::flat::FlatEdges;
use super::net::up;
use crate::analytic::Overlap;

/// The finest square: `2^-MAX_LEVEL` of the piece. Grid coordinates are integers at this
/// scale, so every square's corners are exact.
pub(super) const MAX_LEVEL: u32 = 48;

/// The most vertices one arc of one square may need before the square is split instead.
const MAX_VERTICES: usize = 4096;

/// How many times an arc's `sigma` range is halved, at most, for its pieces' bends.
const SPLIT_DEPTH: u32 = 10;

/// The vertex count below which a piece of an arc is not halved: its halves' bends would
/// save fewer vertices than their bounds cost.
const SPLIT_LEAST: f64 = 16.0;

/// The part of an arc's chord target that its pieces, each spaced by its own bend, are
/// spaced to ([`Cell::arc`]).
const PIECE_TARGET: f64 = 0.1;

/// `2^MAX_LEVEL`, the grid's scale.
#[allow(clippy::cast_precision_loss)]
const SCALE: f64 = (1_u64 << MAX_LEVEL) as f64;

// ---------------------------------------------------------------------------------------
// The public face: a zero set over a surface's cells.

/// One traced chain of a zero set: vertices in the surface's uv, each with a bound of its
/// distance (in space, on the surface) to the zero set, and the bound of every chord's sag.
#[derive(Debug, Clone, PartialEq)]
pub struct ZeroChain {
    /// The vertices in order, each with its distance bound.
    pub verts: Vec<(Point2, f64)>,
    /// Whether the chain is a loop (its last vertex joins its first).
    pub closed: bool,
    /// A bound of how far each chord strays from the zero set between its vertices.
    pub sag: f64,
}

/// Why a zero set is not traced, and where (in the surface's uv).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stall {
    /// The reason.
    pub why: StallWhy,
    /// A place in the surface's uv where it arose.
    pub at: Point2,
}

/// Why a zero set is not traced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum StallWhy {
    /// The field is within its rounding over a whole square: a region of zeros.
    EdgeOn,
    /// The zero set may run along the rim of the traced parameters, where its pieces
    /// cannot be told from the rim.
    AlongRim,
    /// The zero set is not resolved within the tolerance: a singular point or two branches
    /// closer than it.
    Unresolved,
    /// The surface's partials have no finite bound over a cell.
    NoBound,
}

/// Why a zero-set trace ended without an answer: the caller's limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Interrupted {
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

/// The zero set of the fields `g` over `cells` (each a cell of `surface` inside `over`
/// with the field in Bernstein form over its unit square, its rounding bounded), traced
/// within `tol`: every chain's vertex distance plus its sag is at most `tol` (with
/// rounding), and every piece of the zero set in the cells is found. A chain ending on the
/// rim of `over` is open there; one inside is closed. The cells must tile their union, and
/// adjacent cells must share whole edges' grid (as the Bézier cells of one surface do).
///
/// A zero set that may run along the rim of `over` is refused ([`StallWhy::AlongRim`]);
/// [`trace_zeros_on_rim`] answers it.
///
/// Charges one unit of the budget per square classified.
///
/// # Errors
///
/// [`Interrupted`] for the budget and the caller's stop. A zero set that is not resolved is
/// `Ok(Err(_))`.
pub fn trace_zeros(
    surface: &Surface,
    over: &Extent2d,
    cells: impl IntoIterator<Item = (Extent2d, Bounded)>,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<ZeroChain>, Stall>, Interrupted> {
    Ok(trace_with::<false>(surface, over, cells, tol, budget, stop)?.map(|t| t.chains))
}

/// [`trace_zeros`], with a zero set along the rim of `over` answered as the rim (research 73
/// §34, as the field path's rules [`Rules::RIM`]): a square on the rim whose field is within
/// its rounding all along the rim edge, with the quotient off the edge strictly signed, has
/// every zero within an eighth of `tol` (in space) of that edge, and is returned as a
/// [`ZeroRim`] span, not a chain; a rim edge along which the field is strictly monotone, or
/// crossed at isolated simple zeros more than `tol` apart, is crossed, not run along. A chain
/// that leaves the rim into the cells ends on the rim, as any chain ending there. The spans
/// are the caller's to answer: they are zeros, within their strip of the rim, that no chain
/// holds.
///
/// Charges one unit of the budget per square classified.
///
/// # Errors
///
/// As [`trace_zeros`].
pub fn trace_zeros_on_rim(
    surface: &Surface,
    over: &Extent2d,
    cells: impl IntoIterator<Item = (Extent2d, Bounded)>,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<ZeroTrace, Stall>, Interrupted> {
    trace_with::<true>(surface, over, cells, tol, budget, stop)
}

/// What [`trace_zeros_on_rim`] finds: the chains, and the spans of the rim that are zeros.
#[derive(Debug, Clone, PartialEq)]
pub struct ZeroTrace {
    /// The traced chains, as [`trace_zeros`] gives them.
    pub chains: Vec<ZeroChain>,
    /// The spans of the traced extent's rim along which the zero set runs, in the cells'
    /// order, abutting spans of one side merged.
    pub rims: Vec<ZeroRim>,
}

/// A span of the traced extent's rim along which the zero set runs: every zero of the
/// squares it bounds lies within `strip` (in space) of the rim isocurve over `along`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZeroRim {
    /// The side of the extent.
    pub side: RimSide,
    /// The span along the side, in the other parameter.
    pub along: Extent1d,
    /// How far from the rim isocurve (in space, an upper bound) the zeros may lie.
    pub strip: f64,
    /// Upper bounds of `|S_u|` and `|S_v|` over the span's cells, to carry a distance in
    /// the parameters into space.
    pub speed: [f64; 2],
}

/// A side of a parameter extent.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RimSide {
    /// `u` at its least.
    ULow,
    /// `u` at its most.
    UHigh,
    /// `v` at its least.
    VLow,
    /// `v` at its most.
    VHigh,
}

impl RimSide {
    /// The side of a cell's edge `k` (`s = 0`, `s = 1`, `t = 0`, `t = 1`).
    const fn of_edge(k: usize) -> Self {
        match k {
            0 => Self::ULow,
            1 => Self::UHigh,
            2 => Self::VLow,
            _ => Self::VHigh,
        }
    }

    /// Whether the side is one of `u` (so it runs along `v`).
    #[must_use]
    pub const fn is_u(self) -> bool {
        matches!(self, Self::ULow | Self::UHigh)
    }

    /// The side's fixed parameter on `e`.
    #[must_use]
    pub fn fixed_on(self, e: &Extent2d) -> f64 {
        match self {
            Self::ULow => e.x_min(),
            Self::UHigh => e.x_max(),
            Self::VLow => e.y_min(),
            Self::VHigh => e.y_max(),
        }
    }
}

/// The trace under the plain rules, with rim spans answered when `RIM` ([`trace_zeros`],
/// [`trace_zeros_on_rim`]).
fn trace_with<const RIM: bool>(
    surface: &Surface,
    over: &Extent2d,
    cells: impl IntoIterator<Item = (Extent2d, Bounded)>,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<ZeroTrace, Stall>, Interrupted> {
    let tol = tol.mm();
    let plain = Plain::<RIM> {
        floor: tol / 64.0,
        surface,
    };
    let mut arcs = Vec::new();
    let mut ports = BTreeMap::new();
    let mut spans: Vec<ZeroRim> = Vec::new();
    let stall = |s: StallAt| Stall {
        why: s.why,
        at: s.uv,
    };
    let (uvs, fields): (Vec<Extent2d>, Vec<Bounded>) = cells.into_iter().unzip();
    let mut flat = FlatEdges::new(&uvs, |k| fields.get(k).cloned());
    for (id, (&uv, g)) in uvs.iter().zip(&fields).enumerate() {
        // A strictly signed cell has no zero, and its first square would be dropped
        // unseen by anything else: charge that square and skip the partials' bounds and
        // the cell (research 74 §53d).
        if strict_sign(g).is_some() {
            budget.charge(1).map_err(Interrupted::Exhausted)?;
            stop.check().map_err(|_| Interrupted::Stopped)?;
            continue;
        }
        let Some((net, j, d2)) = cell_bounds(surface, &uv) else {
            return Ok(Err(Stall {
                why: StallWhy::NoBound,
                at: uv.mid(),
            }));
        };
        let cell = Cell {
            id,
            uv,
            tol,
            bar: tol,
            g: flat.settle(id, g.clone()),
            j,
            d2,
            net,
            rim: rim(&uv, over),
            rules: &plain,
        };
        match trace_cell(&cell, None, budget, stop) {
            Ok(out) => {
                // No floor is traced here, so none joins a group left at an inner edge.
                if let Some(j) = out.joins.first() {
                    return Ok(Err(Stall {
                        why: StallWhy::Unresolved,
                        at: j.uv.mid(),
                    }));
                }
                arcs.extend(out.arcs);
                ports.extend(out.ports);
                spans.extend(out.rims.iter().filter_map(|r| zero_rim(&uv, r, j)));
            }
            Err(Halt::Stall(s)) => return Ok(Err(stall(s))),
            Err(Halt::Exhausted(e)) => return Err(Interrupted::Exhausted(e)),
            Err(Halt::Stopped) => return Err(Interrupted::Stopped),
            Err(Halt::Rule(never)) => match never {},
        }
    }
    // A fold along a crease between cells joins the crossings either side of it (PF1935).
    let folds = crease::folds(over, &uvs, &fields, &arcs, &ports, tol);
    arcs.extend(folds);
    let chains = match link(over, &arcs, &ports, &[], false) {
        Ok(c) => c,
        Err(s) => return Ok(Err(stall(s))),
    };
    let mut out = Vec::with_capacity(chains.len());
    for chain in chains {
        // A chain's end inside the rim is a crossing no neighbour matched.
        if let Some(ends) = chain.ends
            && let Some(k) = ends.iter().position(|e| *e == Open::Loose)
        {
            let at = if k == 0 {
                chain.verts.first()
            } else {
                chain.verts.last()
            };
            return Ok(Err(Stall {
                why: StallWhy::Unresolved,
                at: at.map_or_else(|| over.mid(), |v| v.0),
            }));
        }
        out.push(ZeroChain {
            verts: chain.verts,
            closed: chain.ends.is_none(),
            sag: chain.sag,
        });
    }
    Ok(Ok(ZeroTrace {
        chains: out,
        rims: merge_rims(spans),
    }))
}

/// A cell's rim span in the surface's uv, with the cell's bounds `j` of `|S_u|`, `|S_v|`.
fn zero_rim(uv: &Extent2d, r: &RimSpan, j: [f64; 2]) -> Option<ZeroRim> {
    let side = RimSide::of_edge(r.edge);
    let (lo, hi) = if side.is_u() {
        (uv.y_min(), uv.y_max())
    } else {
        (uv.x_min(), uv.x_max())
    };
    let [a, b] = r.along;
    Some(ZeroRim {
        side,
        along: Extent1d::new(lerp(lo, hi, a), lerp(lo, hi, b))?,
        strip: r.strip,
        speed: j,
    })
}

/// The spans sorted by side and place, those of one side whose ends are the same bits (as
/// the cells' and squares' edges are) merged, each keeping the larger strip and speeds.
fn merge_rims(mut spans: Vec<ZeroRim>) -> Vec<ZeroRim> {
    spans.sort_by(|x, y| {
        x.side
            .cmp(&y.side)
            .then(x.along.min().total_cmp(&y.along.min()))
    });
    let mut out: Vec<ZeroRim> = Vec::with_capacity(spans.len());
    for s in spans {
        if let Some(m) = out.last_mut()
            && m.side == s.side
            && m.along.max() == s.along.min()
            && let Some(along) = Extent1d::new(m.along.min(), s.along.max())
        {
            m.along = along;
            m.strip = m.strip.max(s.strip);
            m.speed = [m.speed[0].max(s.speed[0]), m.speed[1].max(s.speed[1])];
            continue;
        }
        out.push(s);
    }
    out
}

/// Which of the cell `uv`'s edges (`s = 0`, `s = 1`, `t = 0`, `t = 1`) lie on the rim of
/// `over`.
pub(super) fn rim(uv: &Extent2d, over: &Extent2d) -> [bool; 4] {
    [
        uv.x_min() <= over.x_min(),
        uv.x_max() >= over.x_max(),
        uv.y_min() <= over.y_min(),
        uv.y_max() >= over.y_max(),
    ]
}

/// The rules of [`trace_zeros`] (and, with `RIM`, of [`trace_zeros_on_rim`]): no weights,
/// no margins; a square is dropped when `g` is strictly signed and refused when every
/// coefficient is within its bound.
struct Plain<'a, const RIM: bool> {
    /// The size (an estimate from the partials' bounds) below which a square is refused.
    floor: f64,
    /// The traced surface, for a saddle square's box (with `RIM`).
    surface: &'a Surface,
}

impl<const RIM: bool> Rules for Plain<'_, RIM> {
    type Error = Infallible;

    const RIM: bool = RIM;

    /// With `RIM`, a rim junction (a zero leaving the rim, [`Along::Junction`]) is split to
    /// a node square, as the field path's saddles are.
    // perf: PF2051, the rim's saddle and junction tests cost shell/16806's HLR census +7.3%
    // instructions (43.03e9 -> 46.15e9, its lines unchanged); sweeps/1140's is unchanged.
    const CRITICAL: bool = RIM;

    fn screen(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        _: &mut Budget,
        _: &Stop,
    ) -> Result<Screen, Halt<Infallible>> {
        if strict_sign(&q.g).is_some() {
            return Ok(Screen::Drop);
        }
        // A proved saddle's box on the rim, for its node square there (the box is read only
        // there; inside the cell a saddle is split as before, with no box).
        let bbox = if Self::CRITICAL && q.saddle() && cell.on_rim(q.grid()).contains(&true) {
            cell.square_uv(q).and_then(|uv| self.surface.box_over(uv))
        } else {
            None
        };
        if q.g.f.coefficients().iter().all(|c| c.abs() <= q.g.err) {
            // A saddle within its rounding goes on to the node test, refused where it
            // would split ([`Screen::Band`]); any other square is refused here.
            return match bbox {
                Some(b) => Ok(Screen::Band(Some(b))),
                None => Err(cell.stall(StallWhy::EdgeOn, q, None)),
            };
        }
        Ok(Screen::Keep(bbox))
    }

    fn exact(&self) -> f64 {
        0.0
    }

    fn rim_within(&self, g: &Bounded, _: Option<&Bounded>) -> bool {
        g.f.coefficients().iter().all(|c| c.abs() <= g.err)
    }

    fn at_floor(&self, size: f64, _: Option<&Extent3d>) -> bool {
        size <= self.floor
    }
}

// ---------------------------------------------------------------------------------------
// The rules a caller sets, and how a trace halts.

/// What the caller's screen makes of a square before the core's own tests.
pub(super) enum Screen {
    /// No zero there.
    Drop,
    /// A coincident region, taken whole.
    Take(Vec<Overlap>),
    /// On to the rim and graph tests, with the square's box when known.
    Keep(Option<Extent3d>),
    /// Split, with the square's box when known.
    Split(Option<Extent3d>),
    /// Within the rules' margin: on to the rim, critical, graph and saddle tests, but
    /// refused where it would be split (the surfaces run tangent within the margin, or touch
    /// to a higher order).
    Band(Option<Extent3d>),
}

/// The choices a caller of the core makes (module docs).
pub(super) trait Rules: Sized {
    /// What the screen may fail with besides a stall and the caller's limits.
    type Error;

    /// The caller's screen of a square (module docs).
    fn screen(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Screen, Halt<Self::Error>>;

    /// How far, in units of the weight power, the exact field's zero may be from the
    /// computed one's (0 without weights).
    fn exact(&self) -> f64;

    /// Whether `g` (with the weight power `wk` when there is one) is within the margin all
    /// along one rim edge of a square, whose coefficients are given.
    fn rim_within(&self, g: &Bounded, wk: Option<&Bounded>) -> bool;

    /// Whether `g`, as in [`Self::rim_within`], is zero to its rounding along the edge where
    /// the margin says nothing. Such an edge is a rim run only where its strip is proved over
    /// the cell's whole side ([`RimSpan`]) and the field is proved to cross zero there at
    /// every place along it ([`crossing_past`]); the square is read on otherwise, neither split nor
    /// refused for it.
    fn rim_zero(&self, _: &Bounded, _: Option<&Bounded>) -> bool {
        false
    }

    /// Whether a square of size `size` (an estimate from the partials' bounds) with box
    /// `bbox` (when known) is at the resolution, where it may not split.
    fn at_floor(&self, size: f64, bbox: Option<&Extent3d>) -> bool;

    /// Whether squares carry their Hessian bounds down and a saddle square within half the
    /// tolerance (by its box) is a node square (module docs).
    const CRITICAL: bool = false;

    /// Whether a curve along a rim edge is answered as that edge ([`RimSpan`], research 73
    /// §34) rather than refused: the field is within the margin all along the edge,
    /// strictly monotone off it, and its zeros in the square lie within an eighth of the
    /// tolerance of it in space.
    const RIM: bool = false;

    /// The rules' critical test of a square with box `bbox`, after the rim test and before
    /// the graph test; `None` passes the square on.
    ///
    /// # Errors
    ///
    /// The caller's limits, as the screen's.
    fn critical(
        &self,
        _cell: &Cell<'_, Self>,
        _q: &Square,
        _bbox: &Extent3d,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Option<Critical>, Halt<Self::Error>> {
        Ok(None)
    }

    /// The field and weight power of a proved saddle square the screen put within the margin
    /// ([`Screen::Band`]), made again over the square's own net about its middle, whose
    /// rounding is of the square's size rather than the cell's (row `PF2043`); `None` keeps
    /// the square's own. The square's edges and corners are then read on this field too
    /// ([`Memo::locals`]). Takes the square's extent in the surface's uv, `uv`; a node
    /// group's box is made again the same way to prove its node ([`Cell::proved_node`]).
    fn about(&self, _cell: &Cell<'_, Self>, _uv: &Extent2d) -> Option<Remade> {
        None
    }

    /// A bound of the exact field's coefficients along the cell's edge `k` (row PF1858),
    /// where the cell's squares carry the piece's own field (not one made again, nor a
    /// quotient), computed exactly rather than read from the rounded field: a square's
    /// coefficients on its piece of that edge are convex combinations of these (de
    /// Casteljau), so they bound the exact field there at every level. `None` where the
    /// rules have none.
    fn edge_exact(&self, _k: usize) -> Option<f64> {
        None
    }

    /// A crossing node proved in a group of node squares with box `bbox` wider than the
    /// tolerance (row PF2513, [`Cell::node_arcs`]), `uv` the group's own: the node's point in the cell's uv where
    /// the rules prove a common tangency of the two surfaces whose relative curvature is
    /// indefinite inside `bbox`, and how far past `bbox` the surface's point there lies at
    /// most; `None` where they prove none. The point lies in the cell itself, its edges
    /// with it: the chords to it are bounded by the cell's second partials.
    ///
    /// # Errors
    ///
    /// The caller's limits, as the screen's.
    fn wide_node(
        &self,
        _cell: &Cell<'_, Self>,
        _uv: &Extent2d,
        _bbox: &Extent3d,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Option<(Point2, f64)>, Halt<Self::Error>> {
        Ok(None)
    }

    /// Whether the square `q` with box `bbox`, a saddle of a node's size, is by a saddle whose two
    /// branches the rules tell apart: it is then split on, to two branches, never read as one
    /// node.
    fn keeps_apart(&self, _cell: &Cell<'_, Self>, _q: &Square, _bbox: &Extent3d) -> bool {
        false
    }

    /// Whether a crossing node lies in or just beside a group of node squares, with box `bbox`
    /// and `uv` its own, that meets no branch.
    fn node_beside(&self, _uv: &Extent2d, _bbox: &Extent3d) -> bool {
        false
    }

    /// Whether a square with box `bbox` that is no graph is read on a field made again about it
    /// ([`Rules::about`]) before it is split or taken as a node: the cell's field split down to
    /// it keeps the cell's rounding, which hides the field's slope at a node's size.
    fn remakes(&self, _bbox: &Extent3d) -> bool {
        false
    }

    /// Whether a node square's crossings are read on the edges it shares with other node squares
    /// too. They lie inside the group and join nothing; a node on such an edge (a net's own
    /// middle line, where symmetric bodies cross) is a double zero of it that no split decides.
    /// `false` leaves them unread.
    fn reads_shared_edges(&self) -> bool {
        true
    }

    /// Whether the rules prove a crossing node whose reach holds the box `bbox` of a square
    /// read on a field remade within its exact band ([`Cell::about`]): a common tangency of
    /// the two surfaces whose relative curvature is indefinite, within the resolution of
    /// every point of the box; `false` where they prove none.
    ///
    /// # Errors
    ///
    /// The caller's limits, as the screen's.
    fn node_covers(
        &self,
        _cell: &Cell<'_, Self>,
        _bbox: &Extent3d,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<bool, Halt<Self::Error>> {
        Ok(false)
    }

    /// Whether the rules prove that no point of the surface over `edge`, a square's edge on
    /// the rim (an extent of no width), is a point the caller asks for: a curve running along
    /// that edge is then none of its zeros. `false` where they prove nothing.
    ///
    /// # Errors
    ///
    /// The caller's limits, as the screen's.
    fn edge_apart(
        &self,
        _edge: &Extent2d,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<bool, Halt<Self::Error>> {
        Ok(false)
    }
}

/// A square's field made again about its middle ([`Rules::about`], row `PF2043`): the field,
/// its weight power and its exact band, how far (in units of the weight power) the exact
/// surfaces' field may be from it (row `PF2450`).
pub(super) struct Remade {
    pub(super) g: Bounded,
    pub(super) wk: Bounded,
    pub(super) exact: f64,
}

/// A square refused: why, where (its middle, or a port, in uv), its size and its box when
/// known.
#[derive(Clone, Copy, Debug)]
pub(super) struct StallAt {
    pub(super) why: StallWhy,
    pub(super) uv: Point2,
    pub(super) size: f64,
    pub(super) bbox: Option<Extent3d>,
    /// The side of the cell (`s = 0`, `s = 1`, `t = 0`, `t = 1`) nearest the stalled square
    /// that is no rim, a knot line between two pieces, where there is one.
    pub(super) knot: Option<usize>,
}

/// How a cell's trace halts.
#[derive(Clone, Copy, Debug)]
pub(super) enum Halt<E> {
    Stall(StallAt),
    Exhausted(Exhausted),
    Stopped,
    Rule(E),
}

impl<E> From<Exhausted> for Halt<E> {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl<E> From<Stopped> for Halt<E> {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

// ---------------------------------------------------------------------------------------
// Small Bernstein tools.

/// `+1` or `-1` when every value of `b` over the square is strictly of that sign, past its
/// rounding bound; `None` otherwise.
pub(super) fn strict_sign(b: &Bounded) -> Option<i8> {
    let lo = (Ivl::from(b.f.min_coefficient()) - Ivl::from(b.err)).lo;
    let hi = (Ivl::from(b.f.max_coefficient()) + Ivl::from(b.err)).hi;
    if lo > 0.0 {
        Some(1)
    } else if hi < 0.0 {
        Some(-1)
    } else {
        None
    }
}

/// An interval holding every value of `b` over the square.
pub(super) fn range(b: &Bounded) -> Ivl {
    Ivl::new(
        (Ivl::from(b.f.min_coefficient()) - Ivl::from(b.err)).lo,
        (Ivl::from(b.f.max_coefficient()) + Ivl::from(b.err)).hi,
    )
}

/// The value at `t` of the 1D Bernstein polynomial `c` (de Casteljau). A vertex's bound
/// relies on each level being one convex combination with at most three roundings
/// (research 74 §53c).
pub(super) fn eval1(c: &[f64], t: f64) -> f64 {
    eval1_in(c.iter().copied(), t, &mut Vec::new())
}

/// [`eval1`] of the coefficients `c` with `w` as its working row (its contents are
/// replaced): the same operations in the same order, so the same bits, without allocating
/// once `w` has room (research 74 §53e).
fn eval1_in(c: impl IntoIterator<Item = f64>, t: f64, w: &mut Vec<f64>) -> f64 {
    w.clear();
    w.extend(c);
    let r = 1.0 - t;
    for m in (1..w.len()).rev() {
        casteljau_level(w, m, r, t);
    }
    w.first().copied().unwrap_or(0.0)
}

/// One de Casteljau level: the first `m` values of `w` become `r * w[k] + t * w[k + 1]`.
fn casteljau_level(w: &mut [f64], m: usize, r: f64, t: f64) {
    let mut level = w.iter_mut().take(m + 1);
    if let Some(mut a) = level.next() {
        for b in level {
            *a = r * *a + t * *b;
            a = b;
        }
    }
}

/// [`eval1`] of `c` and of `d` at `t` together, with `w` and `wd` as their working rows:
/// each sees [`eval1`]'s operations in its order (the same bits). Reduce longer rows
/// side by side (research 74 §53e), then finish each from its live prefix.
fn eval1_pair(c: &[f64], d: &[f64], t: f64, w: &mut Vec<f64>, wd: &mut Vec<f64>) -> (f64, f64) {
    let r = 1.0 - t;
    // Finish the last three levels from the live coefficients. This is
    // the whole evaluation for columns up to degree three.
    let mix = |x: f64, y: f64| r * x + t * y;
    let finish = |row: &[f64]| match *row {
        [] => 0.0,
        [a] => a,
        [a, b] => mix(a, b),
        [a, b, c] => mix(mix(a, b), mix(b, c)),
        [a, b, c, e, ..] => {
            let (ab, bc, ce) = (mix(a, b), mix(b, c), mix(c, e));
            mix(mix(ab, bc), mix(bc, ce))
        }
    };
    let n = c.len().max(d.len());
    if n <= 4 {
        return (finish(c), finish(d));
    }
    w.clear();
    w.extend_from_slice(c);
    wd.clear();
    wd.extend_from_slice(d);
    for m in (4..n).rev() {
        if m < w.len() {
            casteljau_level(w, m, r, t);
        }
        if m < wd.len() {
            casteljau_level(wd, m, r, t);
        }
    }
    (finish(w), finish(wd))
}

/// The two halves of the 1D polynomial `c` split at `t`, each on `[0, 1]`.
fn split1(c: &[f64], t: f64) -> (Vec<f64>, Vec<f64>) {
    let [left, right] = scx_num::de_casteljau::split_by(c, |&a, &b| (1.0 - t) * a + t * b);
    (left, right)
}

/// The 1D polynomial `c` on `[a, b]` of `[0, 1]`, reparametrised to `[0, 1]`: as
/// [`scx_nurbs::bezier::part`], but on plain numbers and cut at `a` first. The proofs here read
/// a polynomial piece by piece, and would copy it into points and back for each.
pub(super) fn restrict1(c: &[f64], a: f64, b: f64) -> Vec<f64> {
    let mut p = c.to_vec();
    if a > 0.0 {
        p = split1(&p, a).1;
    }
    if b < 1.0 {
        p = split1(&p, (b - a) / (1.0 - a)).0;
    }
    p
}

/// The restriction of `g` to its edge `k` (`s = 0`, `s = 1`, `t = 0`, `t = 1`) and its
/// quotient off that edge, whose rows run from the edge inward.
///
/// With the edge as the first row and `d` the distance from it, `g = g0 + d h` exactly, where
/// `g0` is the edge's restriction and `h`'s coefficients are `n / (i + 1) (b_{i+1} - b_0)`
/// (degree `n` across the edge). `None` at degree 0 across it.
fn quotient(g: &Bounded, k: usize) -> Option<(Vec<f64>, Bounded)> {
    let turned;
    let oriented = match k {
        0 | 1 => g,
        _ => {
            turned = g.transpose_uv();
            &turned
        }
    };
    let (n, m) = oriented.f.degrees();
    if n == 0 {
        return None;
    }
    let rows: Vec<Vec<f64>> = (0..=n).map(|i| row(&oriented.f, i)).collect();
    let rows: Vec<Vec<f64>> = if k == 1 || k == 3 {
        rows.into_iter().rev().collect()
    } else {
        rows
    };
    let first = rows.first()?;
    let mut h = Vec::with_capacity(n * (m + 1));
    for (i, r) in rows.iter().skip(1).enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let f = n as f64 / (i + 1) as f64;
        for (x, y) in r.iter().zip(first) {
            h.push(f * (x - y));
        }
    }
    let max_h = h.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    #[allow(clippy::cast_precision_loss)]
    let err = up(2.0 * n as f64 * oriented.err + gamma(4) * max_h);
    let h = Bounded {
        f: Bernstein2::new(n - 1, m, h).ok()?,
        err,
    };
    Some((first.clone(), h))
}

/// Whether `g`'s row on its edge `k` is zero to its rounding: every Bernstein coefficient of
/// the row is within the settled field's error. A conservative eligibility check, made before
/// any trace (row PF5474, `field::traced`): on a net pole it says the pole may lie on the field
/// side, so the square's zeros beside it may be decided on `g` itself; on another edge it says
/// the edge may run in the field side, which keeps the square off that route. It certifies
/// neither exact coincidence, nor that the edge has length in space, nor that it lies in the
/// other surface's trimmed face; it only sorts squares between routes.
pub(super) fn zero_edge(g: &Bounded, k: usize) -> bool {
    quotient(g, k).is_some_and(|(first, _)| first.iter().all(|x| x.abs() <= g.err))
}

/// `g` divided by the distance from its edge `k`, where it is zero along that edge to its
/// rounding: the edge is one point in space (a pole), and the quotient's zeros are the curves
/// beside it. The flag says whether the quotient has a zero on the edge, where a curve runs to
/// the pole. `None` where the quotient is zero along the edge too (`g` touches zero at the
/// pole): `g` is then read as it is.
pub(super) fn off_pole(g: &Bounded, k: usize) -> Option<(Bounded, bool)> {
    let (first, h) = quotient(g, k)?;
    if first.iter().any(|x| x.abs() > g.err) {
        return None;
    }
    let edge = Bounded {
        f: Bernstein2::new(0, h.f.degrees().1, row(&h.f, 0)).ok()?,
        err: h.err,
    };
    if edge.f.coefficients().iter().all(|x| x.abs() <= h.err) {
        return None;
    }
    let runs = strict_sign(&edge).is_none();
    Some((in_square(h, k)?, runs))
}

/// The quotient `h` off edge `k` ([`quotient`]: its rows from the edge inward) in the
/// square's own parameters.
fn in_square(h: Bounded, k: usize) -> Option<Bounded> {
    let (n, m) = h.f.degrees();
    let inward = if k == 1 || k == 3 {
        let rows = (0..=n).rev().flat_map(|i| row(&h.f, i)).collect();
        Bounded {
            f: Bernstein2::new(n, m, rows).ok()?,
            err: h.err,
        }
    } else {
        h
    };
    Some(if k < 2 { inward } else { inward.transpose_uv() })
}

/// `g` divided by the distance from its edge `k`, where `g` is zero along that edge to its
/// rounding and the quotient's restriction to the edge is strictly monotone with its ends
/// signed apart, past its rounding (row PF1859): the edge lies on both surfaces, and exactly
/// one curve leaves it, crossing it once at a simple zero of the quotient (a ruling of a wall
/// through its straight rim on a plane). The quotient's zeros are that curve; the edge itself
/// is the other branch, answered as a rim run. `None` otherwise: `g` is read as it is.
///
/// One end may be zero to its rounding (row PF8326): the curve then leaves the edge at the
/// square's corner, into this square or the one beside it (the wall of an oblique tube and the
/// ball about its end circle's centre: the wall touches the ball at two points of the circle,
/// both on knot lines of the net, and the circle's mirror image leaves it there). The value is
/// made zero at such a corner and what that moves added to the bound, and the flags say at which
/// ends, from the edge's start. Two things are then the caller's:
///
/// - the squares that meet there must all read the corner so ([`zero_off_rim`]): each has its own
///   scale and rounding, and one may sign a value that another cannot;
/// - the bound is the quotient's, and says nothing of the row divided out. The surfaces touch at
///   the corner, and a gap of the field's own rounding there can part the curves, or leave the
///   square none: what is read from the quotient is where they would meet, not that they do.
pub(super) fn off_rim(g: &Bounded, k: usize) -> Option<(Bounded, [bool; 2])> {
    let (first, mut h) = quotient(g, k)?;
    if first.iter().any(|x| x.abs() > g.err) {
        return None;
    }
    let (n, m) = h.f.degrees();
    let mut rows: Vec<f64> = (0..=n).flat_map(|i| row(&h.f, i)).collect();
    let mut moved = 0.0_f64;
    let mut at_end = [false; 2];
    for (at, zero) in [0, m].into_iter().zip(&mut at_end) {
        if let Some(x) = rows.get_mut(at)
            && x.abs() <= h.err
        {
            moved = moved.max(x.abs());
            *x = 0.0;
            *zero = true;
        }
    }
    if moved > 0.0 {
        h = Bounded {
            f: Bernstein2::new(n, m, rows).ok()?,
            err: up(h.err + moved),
        };
    }
    let edge = Bounded {
        f: Bernstein2::new(0, m, row(&h.f, 0)).ok()?,
        err: h.err,
    };
    let c = edge.f.coefficients();
    let ends = [c.first()?, c.last()?].map(|&x| {
        strict_sign(&Bounded {
            f: Bernstein2::new(0, 0, vec![x]).ok()?,
            err: h.err,
        })
    });
    if ends[0] == ends[1] || strict_sign(&edge.deriv_v()).is_none() {
        return None;
    }
    Some((in_square(h, k)?, at_end))
}

/// Whether `g` is zero along its edge `k` to its rounding and its quotient off it is zero, to its
/// own, at the edge's start or at its end (`last`): what a square beside one whose corner
/// [`off_rim`] made zero must read there too.
pub(super) fn zero_off_rim(g: &Bounded, k: usize, last: bool) -> bool {
    quotient(g, k).is_some_and(|(first, h)| {
        let edge = row(&h.f, 0);
        let end = if last { edge.last() } else { edge.first() };
        first.iter().all(|x| x.abs() <= g.err) && end.is_some_and(|x| x.abs() <= h.err)
    })
}

/// `g` divided by the distance from its edge `k`, where `g` is zero along that edge to its
/// rounding and exactly one curve crosses the square's columns beside it, none leaving it
/// (row PF7411): the quotient is strictly signed along the edge, strictly the other way along
/// the opposite one, and strictly monotone between. The edge lies on both surfaces and is
/// answered as a rim run; the quotient's zeros are the other curve, one graph over the edge.
/// `None` otherwise.
///
/// A spline wall that leaves its rim on a plane upwards and turns down through it a hair on (a
/// flare's top, 3e-6 high over 6e-3): on `g` itself the two zeros of each column stand within
/// the coincidence of one floor between them, so neither a crossing nor a valley's end could be
/// told there, while the quotient holds the crossing alone, as well placed as any.
pub(super) fn beside_rim(g: &Bounded, k: usize) -> Option<Bounded> {
    let (first, h) = quotient(g, k)?;
    if first.iter().any(|x| x.abs() > g.err) {
        return None;
    }
    let (n, m) = h.f.degrees();
    let side = |i: usize| {
        strict_sign(&Bounded {
            f: Bernstein2::new(0, m, row(&h.f, i)).ok()?,
            err: h.err,
        })
    };
    if side(0)? == side(n)? {
        return None;
    }
    strict_sign(&h.deriv_u())?;
    in_square(h, k)
}

/// `g` divided by the distances from two adjacent edges of the square, `k` (`s = 0` or
/// `s = 1`) and `k2` (`t = 0` or `t = 1`), where `g` is zero along both to its rounding and
/// that double quotient `H` is strictly signed past its rounding (row PF1858): both edges lie
/// on both surfaces, meeting at the corner, and no other curve crosses the square (the
/// blended wrap's crown on its cap plane, holding the section's rim and the axis's).
///
/// With `g0` the edge `k`'s restriction, `h` the quotient off it ([`quotient`]) and `h0` that
/// quotient's restriction to the edge `k2`, `g = g0 + d h0 + d e H` (`d`, `e` the distances
/// from the edges in the unit square), so a zero of the exact field has
/// `d e <= eps = (max |g0| + err g + max |h0| + err h) / min |H|`, and lies within `sqrt(eps)`
/// of one edge or the other. Returns `H`'s sign (the field's past that strip) and
/// `sqrt(eps)`. `None` otherwise ([`off_rim`] reads one edge alone).
///
/// `exact`, when given, bounds the exact field's coefficients along the edges `k` and `k2`
/// ([`Rules::edge_exact`]), with no rounding of the field in it. It bounds `g0` itself, and
/// `h0`, whose coefficients are `n / (i + 1)` times differences of `g`'s along `k2` (`n`
/// the degree across `k`, [`quotient`]), within `2 n` times it. Where the plane is tangent
/// to the crown at the corner, `H` is of the order of the square's side squared while the
/// field's rounding is of its coordinates' size, so the rounding alone blurs the corner by
/// `sqrt(err / |H|)` in space at every level (5.6e-6 at the floor on the different-legs
/// wrap, over the eighth bar); the exact edges bound it by the net's own distance from the
/// plane there.
pub(super) fn off_corner(
    g: &Bounded,
    k: usize,
    k2: usize,
    exact: Option<[f64; 2]>,
) -> Option<(i8, f64)> {
    if k > 1 || !(2..4).contains(&k2) {
        return None;
    }
    let n = g.f.degrees().0;
    let (g0, h) = quotient(g, k)?;
    if g0.iter().any(|x| x.abs() > g.err) {
        return None;
    }
    // `h`'s rows run from the edge `k` inward; its columns are the square's `t`, so `k2` is
    // its edge as it is the square's.
    let (h0, hh) = quotient(&h, k2)?;
    if h0.iter().any(|x| x.abs() > h.err) {
        return None;
    }
    let sign = strict_sign(&hh)?;
    let r = range(&hh);
    let least = if sign > 0 { r.lo } else { -r.hi };
    let max = |c: &[f64]| c.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    let mut on_k = (Ivl::from(max(&g0)) + Ivl::from(g.err)).hi;
    let mut on_k2 = (Ivl::from(max(&h0)) + Ivl::from(h.err)).hi;
    if let Some([a, b]) = exact {
        #[allow(clippy::cast_precision_loss)]
        let across = (Ivl::from(2.0 * n as f64) * Ivl::from(b)).hi;
        on_k = on_k.min(a);
        on_k2 = on_k2.min(across);
    }
    let eps = (Ivl::from(on_k) + Ivl::from(on_k2)) / Ivl::from(least);
    let root = eps.hi.sqrt();
    if !root.is_finite() {
        return None;
    }
    // The square root rounds within an ulp of the exact one: `up` keeps it a bound.
    Some((sign, up(root)))
}

/// The row `i` (fixed first parameter index) of a 2D coefficient array.
fn row(b: &Bernstein2, i: usize) -> Vec<f64> {
    let (_, dv) = b.degrees();
    b.coefficients()
        .iter()
        .skip(i * (dv + 1))
        .take(dv + 1)
        .copied()
        .collect()
}

/// The column `j` (fixed second parameter index).
pub(super) fn column(b: &Bernstein2, j: usize) -> Vec<f64> {
    let (_, dv) = b.degrees();
    b.coefficients()
        .iter()
        .skip(j)
        .step_by(dv + 1)
        .copied()
        .collect()
}

/// The 1D polynomial in the second parameter at first parameter `s`, each column by
/// [`eval1`] (a vertex's bound relies on it: research 74 §53c).
pub(super) fn at_first(b: &Bernstein2, s: f64) -> Vec<f64> {
    let mut out = Vec::new();
    at_first_in(b, s, &mut out, &mut Vec::new());
    out
}

/// [`at_first`] into `out` (its contents are replaced), with `w` as working space. The
/// columns are evaluated together, level by level over whole rows: each column sees
/// [`eval1`]'s operations in [`eval1`]'s order, so the values are the same bits (research
/// 74 §53e).
fn at_first_in(b: &Bernstein2, s: f64, out: &mut Vec<f64>, w: &mut Vec<f64>) {
    let (du, dv) = b.degrees();
    let row = dv + 1;
    let r = 1.0 - s;
    // Pair each coefficient with the one a row below. The zip drops one row per level.
    let level = |src: &[f64], dst: &mut Vec<f64>| {
        dst.clear();
        dst.extend(
            src.iter()
                .zip(src.iter().skip(row))
                .map(|(&x, &y)| r * x + s * y),
        );
    };
    if du == 0 {
        out.clear();
        out.extend_from_slice(b.coefficients());
        return;
    }
    // Read the first level straight from the net. Alternate buffers so the last
    // level always lands in `out`.
    let (mut prev, mut next) = if du.is_multiple_of(2) {
        (w, out)
    } else {
        (out, w)
    };
    level(b.coefficients(), prev);
    for _ in 1..du {
        level(prev, next);
        (prev, next) = (next, prev);
    }
}

/// The buffers an arc's column roots reuse from vertex to vertex.
#[derive(Default)]
struct Columns {
    /// The column at a vertex's first parameter.
    col: Vec<f64>,
    /// Its derivative's coefficients.
    dc: Vec<f64>,
    /// Working rows: [`at_first_in`]'s and the column's, and the derivative's.
    w: Vec<f64>,
    wd: Vec<f64>,
}

/// The 1D polynomial in the first parameter at second parameter `t`.
fn at_second(b: &Bernstein2, t: f64) -> Vec<f64> {
    let (du, _) = b.degrees();
    (0..=du).map(|i| eval1(&row(b, i), t)).collect()
}

/// A bound of the rounding of evaluating or restricting `b` by de Casteljau along `levels`
/// levels: each level is a convex combination with three roundings.
pub(super) fn casteljau_err(b: &Bounded, levels: usize) -> f64 {
    up(b.err + gamma(3 * levels + 6) * b.f.max_abs_coefficient())
}

/// An interval holding the value of `b` at `st` in its unit square: de Casteljau, its
/// rounding counted ([`casteljau_err`]).
fn point(b: &Bounded, [s, t]: [f64; 2]) -> Ivl {
    let (du, dv) = b.f.degrees();
    let v = eval1(&at_first(&b.f, s), t);
    let e = casteljau_err(b, 2 * (du + dv));
    Ivl::from(v) + Ivl::new(-e, e)
}

/// Whether a function on the unit square with Hessian bounds `[f_ss, f_st, f_tt]` over it and
/// gradient `grad` at its middle has exactly one critical point in the square, a
/// non-degenerate saddle (row PF2621): the Hessian's determinant proved negative over the
/// square, and one step of Krawczyk's test on `grad f = 0` with the square itself as the
/// box, `K(X)` strictly inside `X` (no widening), the preconditioner the inverse of the
/// Hessian's middle.
fn saddle_in([a, b, c]: [Ivl; 3], grad: [Ivl; 2]) -> bool {
    if (a * c - b * b).hi >= 0.0 {
        return false;
    }
    let Some(inv) = [[a.mid(), b.mid()], [b.mid(), c.mid()]].inverse_of_columns() else {
        return false;
    };
    let unit = [Ivl::new(0.0, 1.0); 2];
    let (cm, _) = contraction(&inv, &[[a, b], [b, c]]);
    let k = k_operator(&[0.5, 0.5], &inv, &grad, &cm, &unit);
    k.iter().all(|k| k.lo > 0.0 && k.hi < 1.0)
}

/// Whether the band rule splits a square ([`Cell::classify`], row PF2726) whose Hessian bounds
/// are `[a, b, c]` and whose box's diagonal is `diag`, `node` being the diagonal at which a
/// proved saddle is a node square (half the tolerance in space). The determinant `a c - b^2`
/// must look negative, its middle below 0, and its spread must be one the splits can close by
/// the node size. The spread's excess over the true determinant's range narrows with the
/// square's side (the third derivatives' share is linear in it), so `k` halvings take the
/// spread to about `spread / 2^k`, and [`Square::saddle`] proves the sign once that is below
/// `2 |middle|`, which is `det.hi < 0`. The levels left above the node size are
/// `log2(diag / node)`, so the rule splits only where `spread < 2 (diag / node) |middle|`. No
/// constant of its own: the levels come from the tolerance the node squares already use, and
/// at the node size the test is `det.hi < 0`, a proved saddle, so it splits no further there.
/// It proves nothing; it only chooses where to split.
fn band_splits([a, b, c]: [Ivl; 3], diag: f64, node: f64) -> bool {
    let det = a * c - b * b;
    let mid = det.mid();
    mid < 0.0 && det.hi - det.lo < 2.0 * (diag / node) * -mid
}

/// The length of a box's diagonal, an upper bound.
pub(super) fn diagonal(b: &Extent3d) -> f64 {
    let d = b.size();
    (Ivl::from(d.x) * Ivl::from(d.x)
        + Ivl::from(d.y) * Ivl::from(d.y)
        + Ivl::from(d.z) * Ivl::from(d.z))
    .sqrt()
    .hi
}

pub(super) fn lerp(a: f64, b: f64, s: f64) -> f64 {
    if s == 0.0 {
        a
    } else if s == 1.0 {
        b
    } else {
        a + (b - a) * s
    }
}

// ---------------------------------------------------------------------------------------
// One cell.

/// A square of a cell: corner `(i, j)` and side `2^-level`, in grid units of the cell's
/// unit square (`s` along the surface's u), with the field (and the weight power, when the
/// rules have one) over it.
#[derive(Clone, Debug)]
pub(super) struct Square {
    i: u64,
    j: u64,
    pub(super) level: u32,
    pub(super) g: Bounded,
    pub(super) wk: Option<Bounded>,
    /// Bounds of `g_ss`, `g_st` and `g_tt` over the square in its own unit square, from
    /// the square it was split from (a quarter of that one's: halving the sides quarters
    /// the second derivatives exactly), when the rules ask for them. They hold where `g`'s
    /// own rounding outgrows its second derivatives, so a Hessian proved definite or
    /// indefinite stays proved.
    hess: Option<[Ivl; 3]>,
    /// Split from a square where the rules' critical test proved a loop
    /// ([`Critical::Loop`]): `g` (or `-g`) is convex over this square too, so its zeros
    /// are arcs of that loop and no contact.
    pub(super) in_loop: bool,
    /// `g` and `wk` were made over this square's own net, about its middle
    /// ([`Rules::about`]), or split from a square whose were.
    pub(super) local: bool,
}

impl Square {
    /// Bounds of `g_ss`, `g_st` and `g_tt` over the square: its own, narrowed by those
    /// carried from the square it was split from.
    pub(super) fn hessian(&self) -> [Ivl; 3] {
        let (gs, gt) = (self.g.deriv_u(), self.g.deriv_v());
        let own = [
            range(&gs.deriv_u()),
            range(&gs.deriv_v()),
            range(&gt.deriv_v()),
        ];
        let Some(from) = self.hess else {
            return own;
        };
        let mut out = own;
        for (o, f) in out.iter_mut().zip(from) {
            let (lo, hi) = (o.lo.max(f.lo), o.hi.min(f.hi));
            if lo <= hi {
                *o = Ivl::new(lo, hi);
            }
        }
        out
    }

    /// Whether the Hessian of `g` is proved indefinite over the square (its determinant
    /// negative for every symmetric matrix in the entries' ranges): the gradient is then
    /// one to one on the square, so `g` has at most one critical point there, a saddle,
    /// and its zero set no loop.
    fn saddle(&self) -> bool {
        let [a, b, c] = self.hessian();
        let det = a * c - b * b;
        det.hi < 0.0
    }

    /// The span in space, about the node of a proved saddle square with box `bbox`, over
    /// which `g` is within its rounding: `sqrt(rounding / |lambda|)` in the square's unit
    /// square (research 73 §26.2 decision 7), `|lambda|` the smaller eigenvalue of the
    /// Hessian, bounded below by `-det / |H|_F` over the Hessian's bounds, times the box's
    /// diagonal. `None` where the square is no saddle or the span is not inside it.
    ///
    /// `sides` bounds the square's sides in space (along `s`, then `t`). The Hessian is
    /// taken with each axis scaled to its side's share of the longer one, so the unit
    /// square has the square's shape in space: a square far longer than wide (in a sliver
    /// piece, a knot just inside the extent) has tiny second partials across its width,
    /// which say nothing of the field's curvature there (row `PF1148`). A square whose
    /// sides are equal in space is measured as before.
    fn floor_span(&self, bbox: &Extent3d, sides: [f64; 2]) -> Option<f64> {
        let [a, b, c] = self.hessian();
        let long = sides[0].max(sides[1]);
        let [rs, rt] = sides.map(|x| {
            if long.is_finite() && x > 0.0 {
                Ivl::from(x) / Ivl::from(long)
            } else {
                Ivl::from(1.0)
            }
        });
        let (a, b, c) = (a / (rs * rs), b / (rs * rt), c / (rt * rt));
        let det = a * c - b * b;
        let frob = (a.mag() * a.mag() + 2.0 * b.mag() * b.mag() + c.mag() * c.mag()).sqrt();
        let lambda = -det.hi / frob;
        let u = (self.g.err / lambda).sqrt();
        (det.hi < 0.0 && u.is_finite() && u <= 1.0).then(|| u * diagonal(bbox))
    }

    /// The side in grid units.
    const fn side(&self) -> u64 {
        1_u64 << (MAX_LEVEL - self.level)
    }

    /// The corners in grid units: `[s0, s1, t0, t1]`.
    const fn grid(&self) -> [u64; 4] {
        let h = self.side();
        [self.i, self.i + h, self.j, self.j + h]
    }

    /// Whether `st` (in the cell's unit square) is one of the square's corners, bit for bit.
    fn at_corner(&self, [s, t]: [f64; 2]) -> bool {
        let [s0, s1, t0, t1] = self.grid().map(|x| x as f64 / SCALE);
        (s == s0 || s == s1) && (t == t0 || t == t1)
    }
}

impl<R: Rules> Cell<'_, R> {
    /// Which of the square's sides (`s = 0`, `s = 1`, `t = 0`, `t = 1`) lie on the rim of
    /// the traced extent: past them there is no neighbour square.
    pub(super) fn rim_sides(&self, q: &Square) -> [bool; 4] {
        let [s0, s1, t0, t1] = q.grid();
        let end = 1_u64 << MAX_LEVEL;
        let on = [s0 == 0, s1 == end, t0 == 0, t1 == end];
        let mut out = [false; 4];
        for ((o, &on), &rim) in out.iter_mut().zip(&on).zip(&self.rim) {
            *o = on && rim;
        }
        out
    }

    /// The side of the cell nearest the square that is no rim of the traced extent (a knot
    /// line between two pieces), if any: the side the square lies on, or the one it stalled
    /// nearest (row PF2444, ruled 12-09: the trigger only chooses the question, the fork's
    /// node is still proved; `offset_tube_flare` two thick stalls 1.1e-6 short of its knot
    /// line in `u`, about two of the square's own sizes in space).
    fn knot_side(&self, q: &Square) -> Option<usize> {
        let [s0, s1, t0, t1] = q.grid();
        let end = 1_u64 << MAX_LEVEL;
        let gap = [s0, end - s1, t0, end - t1];
        (0..4)
            .filter(|&k| self.rim.get(k) == Some(&false))
            .min_by_key(|&k| gap.get(k).copied().unwrap_or(u64::MAX))
    }
}

/// What a square read on a field made again about it ([`Class::About`]) says of the exact
/// surfaces (row PF2450), in rising order of what it leaves owed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Band {
    /// The remade field is not within its exact band everywhere: its signs are the exact
    /// surfaces'.
    #[default]
    Clear,
    /// Within its band, and in the reach of a proved crossing tangency ([`Rules::node_covers`]):
    /// two branches cross there, the square the node's.
    Node,
    /// Within its band, with no crossing proved about it: the branch count at the node is the
    /// remade field's reading, sampled (`Owed::BandNode`).
    Open,
}

/// How a square is taken.
enum Class {
    Drop,
    Coincident(Vec<Overlap>),
    /// A graph over `s` (`true`: `g_t` signed) or over `t`.
    Graph(bool),
    /// A critical square holding a contact and no other zero ([`Near`]).
    Touch(Near),
    /// A saddle square within half the tolerance in space, with its box: its crossings meet
    /// at one point.
    Node(Extent3d),
    /// A proved saddle within the margin whose field and weight power are made again about it
    /// ([`Rules::about`]), to be classified on those; `true` where the remade field lies within
    /// what its exact band says of the exact surfaces there ([`Band`], [`Cell::about`]).
    About(Bounded, Bounded, Band),
    Split,
    /// Split, its squares in a loop ([`Critical::Loop`]).
    Loop,
    /// A loop's square whose field and weight power are made again about it ([`Critical::Ring`]), to
    /// be classified on those as one in the loop.
    Ring(Bounded, Bounded),
    /// A rim square whose zeros are its rim edge ([`RimSpan`]).
    Rim(RimSpan),
    /// A rim square at a corner of the cell whose zeros are its two rim edges there
    /// ([`off_corner`]).
    Corner([RimSpan; 2]),
}

/// How a rim square's zeros run along the cell's rim ([`Cell::runs_along_the_rim`]).
enum Along {
    /// Along one edge.
    Edge(RimSpan),
    /// Along two edges meeting at a corner of the cell.
    Corner([RimSpan; 2]),
    /// Along one edge, whose quotient off it is strictly signed on the edge itself, but which
    /// is no span whole: another zero lies across the square (row PF1861), or the field strays
    /// from the edge by more than the bar between its zeros there (row PF7189). The quarters
    /// by the edge settle it: each a [`RimSpan`], or signed, or crossed once
    /// ([`Cell::rim_settles`]). Also an edge zero at both its ends alone, which the grid's
    /// signs cannot read until it is split.
    Settles,
    /// Along one edge, whose quotient off it crosses zero on the edge only at simple zeros
    /// more than the tolerance apart ([`crossed`]): at each, a zero leaves the rim into the
    /// square, `g = s h` crossing itself there (a saddle of `g`: its Hessian's determinant is
    /// `-h_t^2 < 0`). With the rules' saddles ([`Rules::CRITICAL`]) the square is split
    /// toward node squares at those points, and the quarters away from them settle as spans
    /// (row PF2051).
    Junction,
}

/// A span of a cell's rim edge that is the zero set of every square it bounds (research
/// 73 §34): the field is within the rules' margin all along it ([`Rules::rim_within`]),
/// and its quotient off the edge, `h = (g - g|edge) / d` (`d` the distance from the edge
/// in the square's unit square), is strictly signed past its rounding. Every zero of the
/// exact field in the square then lies within `strip` (in space) of the edge, and the
/// field has the sign `sign` past that strip.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct RimSpan {
    /// The cell's edge (`s = 0`, `s = 1`, `t = 0`, `t = 1`).
    pub(super) edge: usize,
    /// Where the span starts and ends along the edge, in the cell's unit square.
    pub(super) along: [f64; 2],
    /// How far from the edge (in space, an upper bound) the square's zeros may lie.
    pub(super) strip: f64,
    /// The field's sign inside the square past the strip.
    pub(super) sign: i8,
}

/// A critical square's contact, as the rules' critical test finds it (the field path's:
/// `g` or `-g` is convex over the square, every exact zero of the field in it lies in
/// `zeros`, and the surfaces are proved within the coincidence at `uv` when `proved`).
#[derive(Clone, Debug)]
pub(super) struct Near {
    /// The square in the surface's uv.
    pub(super) rect: Extent2d,
    /// The square's box.
    pub(super) bbox: Extent3d,
    /// The deepest point found, in the surface's uv.
    pub(super) uv: Point2,
    /// `|g| / W^k` there, an upper bound.
    pub(super) depth: f64,
    /// A box holding every zero of the exact field over the square, `None` when it has
    /// none (a gap within the coincidence).
    pub(super) zeros: Option<Extent3d>,
    /// `zeros` is wider than the tolerance only by the rounding of `g`: the field is not
    /// proved negative anywhere, so any loop there is shallower than the rounding.
    pub(super) wide: bool,
    /// The coincidence at `uv` is proved. A wide square whose depth is undecided is
    /// answered only with a proved one.
    pub(super) proved: bool,
    /// The deepest point is on the rim of the traced extent, a side the field falls out across,
    /// so it has no neighbour (row PF2112). That is a fact of this surface alone: where its foot
    /// lies past the field side's extent, the contact is dropped only if its zeros are proved to
    /// miss the face too (`rim_contact`, row PF7317).
    pub(super) rim: bool,
    /// What the square's claim stands for: a contact, or the slope of one a neighbour holds.
    pub(super) claim: Claim,
}

/// What a [`Near`] square's claim stands for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Claim {
    /// The square may hold a least point of the field: its claim may be the touch.
    Contact,
    /// The square holds no least point of the field over the extent: `uv` is on a side off
    /// the rim, the field proved still falling out across it (row PF2874). It joins a
    /// touch's group but is never the touch, and a group of slopes alone is no touch.
    Slope,
}

/// What the rules' critical test of a square finds.
pub(super) enum Critical {
    /// No zero of the exact field, and no point proved within the coincidence.
    Clear,
    Touch(Near),
    /// A contact whose zeros are small but not yet proved within the coincidence: split.
    Refine,
    /// A loop proved around the square's least point, `g` (or `-g`) convex over the
    /// square: the field there is past the exact threshold, so the exact surfaces cross on
    /// one closed curve (or arcs of it) around that point, however close they run (within
    /// the coincidence too), and no other contact is in the square. Split, and every square
    /// split from it is in the loop ([`Square::in_loop`]): traced as graphs, else split.
    Loop,
    /// A loop as [`Critical::Loop`], so small that the piece's field cannot show it: its rounding
    /// hides the slope beside the zeros, or the floor comes before its squares are graphs. The
    /// field is made again over the square, about its middle ([`Rules::about`]), and the loop is
    /// traced on that.
    Ring,
    /// In a loop's square, the field past the exact threshold over the whole square, of
    /// either sign: no zero of the exact field in it. Dropped.
    Signed,
}

/// A port: one crossing of the zero set with an edge segment, shared by the squares on
/// both sides of the segment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct PortKey {
    cell: usize,
    /// Along a line of constant `t` (`true`) or of constant `s`.
    horizontal: bool,
    line: u64,
    a: u64,
    b: u64,
    index: usize,
}

impl PortKey {
    /// Whether the port is a node, not a crossing of an edge.
    pub(super) fn is_node(&self) -> bool {
        self.line == NODE_LINE
    }
}

/// A port as the cells' arcs are linked through it: its point, the slack it is matched
/// within, and the uv span of its edge segment along the segment's line (`u` for a
/// horizontal segment, `v` for a vertical one). A node's third field is instead its rounding
/// floor ([`Square::floor_span`], the largest of its group's squares) in uv along `u` and
/// along `v`, infinite where a square's floor is not known.
pub(super) type Port = (Point2, f64, [f64; 2]);

/// A crossing as an arc's end sees it: its port and its point in the cell's unit square.
#[derive(Clone, Copy, Debug)]
struct Crossing {
    key: PortKey,
    /// Along the edge, in the unit square.
    along: f64,
    st: [f64; 2],
}

/// What [`Cell::piece_bend`] reads of an arc's square: its polynomial with the graph's
/// parameter first, the slope of its zero set over the square, its place among the cell's
/// squares, and the uv scales of its sides.
struct Fit<'a> {
    p: &'a Bounded,
    phi1: Ivl,
    over_s: bool,
    side: f64,
    origin: [f64; 2],
    /// The uv lengths of the square's sides along `sigma` and `tau`, times the cell's.
    h: [f64; 2],
    /// The surface's first-partial bound along `tau`.
    j_tau: f64,
}

/// What [`Cell::graph_bend`] reads of a graph square: `g`'s partials along `sigma` and
/// `tau`, the zero set's slope `tau'(sigma)`, the uv lengths of the square's sides along
/// `sigma` and `tau` (times the cell's), the surface's first-partial bound along `tau`, and
/// a bound of the arc's bend in space over `sigma`.
struct GraphBend {
    gs: Ivl,
    gt: Ivl,
    phi1: Ivl,
    h: [f64; 2],
    j_tau: f64,
    k: f64,
}

/// A traced arc: its vertices in the surface's uv with each one's distance bound to the
/// zero set (3D), its ends' ports, and the bounds its chain's certificate needs.
#[derive(Clone, Debug)]
pub(super) struct ArcOut {
    pub(super) verts: Vec<(Point2, f64)>,
    ports: [PortKey; 2],
    /// The chord sag bound.
    sag: f64,
    /// A bound of each chord's sag from the surface along its uv chord: the arc's spacing
    /// bounds the surface's bend along those chords as well as the zero set's.
    net: f64,
    /// The surface's second-partial bound over its cell.
    d2: f64,
    /// Its cell, in uv: `d2` bounds a chord's sag only where both its ends lie in it. Past an
    /// edge that is a knot line the surface may run at another speed, and a chord over the
    /// line is off it to the first order of its length, whatever the second partials are.
    cell: Extent2d,
}

/// A bound of the sag from the surface of its uv chord from `a` to `b`, by `d2` the
/// surface's second-partial bound over the chord.
pub(super) fn chord_net(a: Point2, b: Point2, d2: f64) -> f64 {
    let l1 = up((b.x - a.x).abs() + (b.y - a.y).abs());
    up(0.125 * up(l1 * l1) * d2)
}

/// `net` raised by the chord that joins `verts` to the next arc's `vs` once its shared first
/// vertex is skipped, when that vertex differs from the last one kept.
fn joined_net(net: f64, verts: &[(Point2, f64)], vs: &[(Point2, f64)], d2: f64) -> f64 {
    match (verts.last(), vs.first()) {
        (Some(l), Some(f)) if l.0 != f.0 => {
            let to = vs.get(1).unwrap_or(f);
            net.max(chord_net(l.0, to.0, d2))
        }
        _ => net,
    }
}

/// The fixed data of one cell's trace, with the caller's rules.
pub(super) struct Cell<'a, R> {
    pub(super) id: usize,
    pub(super) uv: Extent2d,
    pub(super) tol: f64,
    /// The bound the caller asks of each arc's chords, at most `tol`: their sag is kept
    /// within half of it (73 §27).
    pub(super) bar: f64,
    pub(super) g: Bounded,
    /// `|S_u|` and `|S_v|` over the cell, upper bounds.
    pub(super) j: [f64; 2],
    /// The largest second partial's length over the cell.
    pub(super) d2: f64,
    /// The surface's NURBS form over the cell, for the partials over each graph square's
    /// part (research 87 "`QK3a` as built").
    pub(super) net: NurbsSurface<3>,
    /// Which of the cell's edges (`s = 0`, `s = 1`, `t = 0`, `t = 1`) lie on the rim of the
    /// traced extent ([`rim`]).
    pub(super) rim: [bool; 4],
    pub(super) rules: &'a R,
}

/// A node group on a cell's inner edge left to the floor join ([`CellOut::joins`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Join {
    /// The group's squares, in the surface's uv.
    pub(super) uv: Extent2d,
    /// The box of the group and of the graph squares beside it that take an edge of its with
    /// it ([`Cell::beside`]), and the largest size of those with no box: every point the zero
    /// set may have lost there is within `more` of the box (PF7363).
    pub(super) bbox: Extent3d,
    pub(super) more: f64,
}

impl Join {
    /// How far from `p` a point of the zero set lost at the group may lie.
    pub(super) fn reach(&self, p: Point3) -> f64 {
        up(self.bbox.max_distance_to_point(p) + self.more)
    }
}

/// What one cell gives: arcs (with their ports) and coincident regions.
pub(super) struct CellOut {
    pub(super) arcs: Vec<ArcOut>,
    /// The critical squares' contacts, in the squares' order.
    pub(super) touches: Vec<Near>,
    pub(super) overlaps: Vec<Overlap>,
    /// Each port's point in uv and its matching slack, for linking across cells.
    pub(super) ports: BTreeMap<PortKey, Port>,
    /// The rim squares' spans, in the squares' grid order ([`RimSpan`]).
    pub(super) rims: Vec<RimSpan>,
    /// The squares [`Cell::about`] proved a saddle, each holding one node at most, in the
    /// surface's uv: where a floor's end may join the crossing chain (row PF2415).
    pub(super) abouts: Vec<Extent2d>,
    /// The node groups on the cell's inner edges whose own edges read no crossing and are not
    /// proved clear of the zeros, in the surface's uv (row PF2528): each must lie in one of
    /// the `abouts` squares that a floor's end is joined at, with all it may have lost within
    /// the tolerance of the node's vertex there ([`Join::reach`]), else the trace is refused.
    /// On a difference form, the groups beside a node that meet no branch
    /// ([`Rules::node_beside`]): the node must have its arms from another group.
    pub(super) joins: Vec<Join>,
    /// The most any square read on a remade field says of the exact surfaces ([`Band`]).
    pub(super) banded: Band,
}

impl<R: Rules> Cell<'_, R> {
    fn u_at(&self, s: f64) -> f64 {
        lerp(self.uv.x_min(), self.uv.x_max(), s)
    }

    fn v_at(&self, t: f64) -> f64 {
        lerp(self.uv.y_min(), self.uv.y_max(), t)
    }

    fn uv_at(&self, st: [f64; 2]) -> Point2 {
        let [s, t] = st;
        Point2::new(self.u_at(s), self.v_at(t))
    }

    /// Upper bounds of a square's sides in space, along `s` and along `t`: its side in the
    /// unit square times the cell's side in uv and the bound of the partial along it.
    fn sides(&self, q: &Square) -> [f64; 2] {
        let side = Ivl::from(q.side() as f64 / SCALE);
        let [ju, jv] = self.j;
        [
            (side * Ivl::from(self.uv.x_length()) * Ivl::from(ju)).hi,
            (side * Ivl::from(self.uv.y_length()) * Ivl::from(jv)).hi,
        ]
    }

    /// Which of a square's edges (grid `[s0, s1, t0, t1]`) lie on the traced rim, in the
    /// order of [`Self::rim`]: `s = 0`, `s = 1`, `t = 0`, `t = 1`.
    fn on_rim(&self, [s0, s1, t0, t1]: [u64; 4]) -> [bool; 4] {
        let end = 1_u64 << MAX_LEVEL;
        let on = [s0 == 0, s1 == end, t0 == 0, t1 == end];
        let rim = |k: usize| self.rim.get(k) == Some(&true) && on.get(k) == Some(&true);
        [rim(0), rim(1), rim(2), rim(3)]
    }

    /// The uv box of the cell's `s` and `t` ranges (each in `[0, 1]`), widened by a few
    /// units of rounding and kept inside the cell's uv: it holds the exact image of the
    /// ranges, which lies in the cell.
    fn uv_box(&self, s: [f64; 2], t: [f64; 2]) -> [Ivl; 2] {
        let widen = |lo: f64, hi: f64, min: f64, max: f64| {
            let pad = 4.0 * f64::EPSILON * (lo.abs().max(hi.abs()) + (max - min));
            Ivl::new((lo - pad).max(min), (hi + pad).min(max))
        };
        let [s0, s1] = s;
        let [t0, t1] = t;
        [
            widen(
                self.u_at(s0),
                self.u_at(s1),
                self.uv.x_min(),
                self.uv.x_max(),
            ),
            widen(
                self.v_at(t0),
                self.v_at(t1),
                self.uv.y_min(),
                self.uv.y_max(),
            ),
        ]
    }

    /// The square's extent in the surface's uv.
    pub(super) fn square_uv(&self, q: &Square) -> Option<Extent2d> {
        let [s0, s1, t0, t1] = q.grid().map(|x| x as f64 / SCALE);
        Extent2d::from_bounds(self.u_at(s0), self.v_at(t0), self.u_at(s1), self.v_at(t1))
    }

    /// The square's edge `k` (`s = 0`, `s = 1`, `t = 0`, `t = 1`) in the surface's uv, an
    /// extent of no width.
    fn edge_uv(&self, q: &Square, k: usize) -> Option<Extent2d> {
        let e = self.square_uv(q)?;
        let [(u0, u1), (v0, v1)] = [(e.x_min(), e.x_max()), (e.y_min(), e.y_max())];
        match k {
            0 => Extent2d::from_bounds(u0, v0, u0, v1),
            1 => Extent2d::from_bounds(u1, v0, u1, v1),
            2 => Extent2d::from_bounds(u0, v0, u1, v0),
            _ => Extent2d::from_bounds(u0, v1, u1, v1),
        }
    }

    /// The square's size in space, an estimate from the partials' bounds.
    fn size(&self, q: &Square) -> f64 {
        let side = q.side() as f64 / SCALE;
        let [ju, jv] = self.j;
        side * (ju * self.uv.x_length() + jv * self.uv.y_length())
    }

    /// The square refused for `why`, with its box when known.
    pub(super) fn stall<E>(&self, why: StallWhy, q: &Square, bbox: Option<Extent3d>) -> Halt<E> {
        let [s0, s1, t0, t1] = q.grid().map(|x| x as f64 / SCALE);
        Halt::Stall(StallAt {
            why,
            uv: self.uv_at([0.5 * (s0 + s1), 0.5 * (t0 + t1)]),
            size: self.size(q),
            bbox,
            knot: self.knot_side(q),
        })
    }

    /// Classifies a square (module docs).
    fn classify(
        &self,
        q: &Square,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Class, Option<Extent3d>), Halt<R::Error>> {
        budget.charge(1)?;
        stop.check()?;
        let (bbox, band) = match self.rules.screen(self, q, budget, stop)? {
            Screen::Drop => return Ok((Class::Drop, None)),
            Screen::Take(o) => return Ok((Class::Coincident(o), None)),
            Screen::Split(bbox) => return Ok((Class::Split, bbox)),
            Screen::Keep(bbox) => (bbox, false),
            Screen::Band(bbox) => (bbox, true),
        };
        // Any answer of the critical test puts the square's zeros in a disc about one
        // point, so no curve runs along its rim: a touch on the rim is found (or refined
        // toward) as one inside, before the rim is refused.
        if let Some(b) = &bbox {
            match self.rules.critical(self, q, b, budget, stop)? {
                Some(Critical::Clear | Critical::Signed) => return Ok((Class::Drop, bbox)),
                Some(Critical::Touch(n)) => return Ok((Class::Touch(n), bbox)),
                Some(Critical::Refine) => return Ok((Class::Split, bbox)),
                Some(Critical::Loop) => return Ok((Class::Loop, bbox)),
                Some(Critical::Ring) => {
                    budget.charge(1)?;
                    stop.check()?;
                    let made = self.square_uv(q).and_then(|uv| self.rules.about(self, &uv));
                    let class = made.map_or(Class::Loop, |m| Class::Ring(m.g, m.wk));
                    return Ok((class, bbox));
                }
                None => {}
            }
        }
        match self.runs_along_the_rim(q) {
            Some(Ok(Along::Edge(span))) => return Ok((Class::Rim(span), bbox)),
            Some(Ok(Along::Corner(spans))) => return Ok((Class::Corner(spans), bbox)),
            // A proved saddle has at most one critical point and no loop: its zero set is
            // the two branches through (or beside) that point, which cross the rim and do
            // not run along it. Split towards a node square on the rim (PF1148: a crossing
            // node on the net side's rim).
            Some(along @ (Ok(Along::Settles | Along::Junction) | Err(_)))
                if R::CRITICAL && q.saddle() =>
            {
                if let Some(b) = bbox
                    && diagonal(&b) <= 0.5 * self.tol
                    && !self.rules.keeps_apart(self, q, &b)
                {
                    return Ok((Class::Node(b), bbox));
                }
                // No square split from this one settles its edge as a span (row PF2051): the
                // field is zero along the edge to its rounding, and that rounding over the
                // quotient's largest value on the edge is already a strip over the bar. A
                // saddle there is the ruled field `s h` all along the edge (its Hessian's
                // determinant `-h_t^2`), not a junction, and splitting toward a node at
                // every point of the edge doubles the squares per level: refused here.
                if let Err(k) = along
                    && Self::zero_on_edge(q, k)
                    && self.strip_floor(q, k).is_some_and(|f| f > 0.125 * self.tol)
                {
                    return Err(self.stall(StallWhy::AlongRim, q, bbox));
                }
                return Ok((Class::Split, bbox));
            }
            // perf: SD194, #19680's w = 0 hole builds at 2.63x the pin (refused before).
            // Split towards the edge's span while the square is above the floor: the strip is
            // already within the bar (`rim_settles`), so only the quotient's sign across the
            // square is left, and the quarters by the edge leave the other zero behind. A
            // junction not yet in a saddle square is split the same way, toward its node
            // square (PF2051).
            Some(Ok(Along::Settles | Along::Junction)) => {
                if self.rules.at_floor(self.size(q), bbox.as_ref()) {
                    return Err(self.stall(StallWhy::AlongRim, q, bbox));
                }
                return Ok((Class::Split, bbox));
            }
            // The curve that may run along the edge is off the face the caller asks about
            // (row `PF7444`: a bevel's rail on a torus, asked against a strip of the torus
            // beside it): the square is split until its parts by the edge are dropped for
            // that, as every such part is once it is small. Decided before the refusal, from
            // the edge alone.
            // perf: up to `2^FLOOR_CUT_DEPTH` boxes of the edge, only where the square was
            // refused.
            Some(Err(k)) => {
                if !self.rules.at_floor(self.size(q), bbox.as_ref())
                    && let Some(edge) = self.edge_uv(q, k)
                    && self.rules.edge_apart(&edge, budget, stop)?
                {
                    return Ok((Class::Split, bbox));
                }
                return Err(self.stall(StallWhy::AlongRim, q, bbox));
            }
            None => {}
        }
        // A square within the margin whose field is within the exact bound everywhere may
        // hold a zero anywhere: the signs of its derivatives are the rounding's, and no graph
        // is read from them (PF1818: a NURBS hook lying on a fitted plane read a curve across
        // the region they share). A proved saddle whose field was made about it
        // ([`Rules::about`], row `PF2043`) is read on, as any square: its field's rounding is
        // of its own size, so its derivatives' signs are its own, and it has at most one
        // critical point and no loop (a region of zeros has none); it is a graph or split on
        // to a node square, whose zeros, whatever the exact field's, lie in its box.
        if band
            && !(R::CRITICAL && q.local && q.saddle() && bbox.is_some())
            && q.wk
                .as_ref()
                .is_some_and(|wk| super::field::within(&q.g, wk, self.rules.exact()))
        {
            if let Some(about) = self.about(q, bbox.as_ref(), true, budget, stop)? {
                return Ok((about, bbox));
            }
            return Err(self.stall(StallWhy::EdgeOn, q, bbox));
        }
        // On a field made about a loop ([`Critical::Ring`]) both slopes are signed also where one
        // is next to nothing, beside the lines through the loop's middle. Read along that one, the
        // curve is split until nothing but rounding is left; along the other it is a graph at once.
        if q.in_loop && q.local && self.steeper_in_s(q) {
            return Ok((Class::Graph(false), bbox));
        }
        if strict_sign(&q.g.deriv_v()).is_some() {
            return Ok((Class::Graph(true), bbox));
        }
        if strict_sign(&q.g.deriv_u()).is_some() {
            return Ok((Class::Graph(false), bbox));
        }
        if let Some(b) = &bbox
            && !q.local
            && self.rules.remakes(b)
            && let Some(Remade { g, wk, .. }) =
                self.square_uv(q).and_then(|uv| self.rules.about(self, &uv))
        {
            return Ok((Class::About(g, wk, Band::Clear), bbox));
        }
        // A saddle: at most one critical point, and no loop. Split until the square is
        // within half the tolerance in space, then it is a node square. One within the
        // margin whose rounding floor is not inside it may be made again about it first
        // ([`Self::about`]): only at the node size, so a long saddle band is not remade
        // square by square on its way down.
        if R::CRITICAL && q.saddle() {
            if let Some(b) = bbox
                && diagonal(&b) <= 0.5 * self.tol
                && !self.rules.keeps_apart(self, q, &b)
            {
                if band && let Some(about) = self.about(q, Some(&b), false, budget, stop)? {
                    return Ok((about, bbox));
                }
                return Ok((Class::Node(b), bbox));
            }
            return Ok((Class::Split, bbox));
        }
        // A square within the margin that is neither a graph nor a proved saddle is refused,
        // unless its Hessian looks indefinite in a way the splits can prove by the node size
        // ([`band_splits`], row PF2726): then it is split, to let the certified test
        // ([`Square::saddle`]) prove the saddle at a tangent crossing on a fitted net. Only
        // that proof makes a node; the rule chooses where to split, and a square it does not
        // split is refused as before. A tangent run's determinant is 0 to its spread, so it
        // is refused at once.
        if band {
            if R::CRITICAL
                && let Some(b) = bbox
                && band_splits(q.hessian(), diagonal(&b), 0.5 * self.tol)
            {
                return Ok((Class::Split, bbox));
            }
            return Err(self.stall(StallWhy::EdgeOn, q, bbox));
        }
        Ok((Class::Split, bbox))
    }

    /// Whether `g_s` is strictly signed over `q` and places the zero set better than `g_t` does: an
    /// error of the field moves the curve less far in space along `s` than along `t`.
    fn steeper_in_s(&self, q: &Square) -> bool {
        let least = |b: &Bounded| {
            (Ivl::new(b.f.min_coefficient(), b.f.max_coefficient()) + Ivl::new(-b.err, b.err)).mig()
        };
        let (gs, gt) = (least(&q.g.deriv_u()), least(&q.g.deriv_v()));
        let [ju, jv] = self.j;
        gs > 0.0 && ju * self.uv.x_length() * gt < jv * self.uv.y_length() * gs
    }

    /// A proved saddle square within the margin, about to stall [`StallWhy::EdgeOn`] or to be
    /// taken as a node square, whose rounding floor ([`Square::floor_span`]) is not inside
    /// it: its field cannot place its node there. Its field is made again about its middle
    /// ([`Rules::about`], row `PF2043`) and the square is classified on that, where the
    /// remade field is a proved saddle whose own floor is inside the square (an isolated
    /// crossing node: Viviani's). Where it is not (a run of node squares along a near
    /// tangency, as `offset_tube_flare`'s six thick shell's section of edge 22), the
    /// remade field is not used: the square goes on as before, to the piece's floors
    /// (`valley`). Decided from the remade field before the square is classified, not after
    /// a refusal.
    ///
    /// With `edge_on` (the square is about to stall [`StallWhy::EdgeOn`], its field within the
    /// exact bound everywhere) a square wider than the tolerance is remade even where its floor
    /// is inside it (row PF2415: a
    /// crossing node on a piece edge that a tangent floor ends at, 26766 after PF2409; the
    /// floor joins the crossing there, [`CellOut::abouts`]): only a square that would
    /// otherwise refuse pays it.
    ///
    /// A remade field within its exact band everywhere ([`super::field::within`]) says
    /// nothing of the exact surfaces' signs in the square: its band is the nets' and the
    /// form's, which no remaking shrinks. The node read on it is the exact surfaces' where the
    /// rules prove a common tangency whose relative curvature is indefinite and whose reach
    /// holds the square's box ([`Rules::node_covers`]): a regular root of the tangency system,
    /// Krawczyk's box, and the relative second fundamental form's determinant proved negative
    /// over it (Patrikalakis and Maekawa, *Shape Interrogation* §5.8.2.3 and §6.4.1; Mukundan
    /// et al. 2004), so two branches cross there and the square, within the resolution of
    /// it, is the node's. Where it is not
    /// proved (a tangent line ending at the node, whose form is semi-definite), the class
    /// says so: the answer owes the branch count at the node (`Owed::BandNode`).
    ///
    /// perf: SD row asked (ledger-ssi-18): every candidate square pays one `Net::of` and one
    /// `field_about`; on `offset_tube_flare`'s six thick shell 162k squares pay it, 9.8k use
    /// it (+2.8% instructions on that test). A square read within its band also pays one
    /// tangency proof (Newton on the feet, one Krawczyk box, two Hessian enclosures).
    ///
    /// # Errors
    ///
    /// The caller's limits, from the tangency proof's feet.
    fn about(
        &self,
        q: &Square,
        bbox: Option<&Extent3d>,
        edge_on: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Class>, Halt<R::Error>> {
        if !R::CRITICAL || q.local || !q.saddle() {
            return Ok(None);
        }
        let Some(b) = bbox else {
            return Ok(None);
        };
        let sides = self.sides(q);
        // A square about to stall that is still wider than the tolerance in space is remade
        // even where its floor is inside it (PF2415): a narrower one is a node's size, and
        // its stall hands the piece to its floors, whose crossing squares answer the node
        // (PF1829: the torus figure eight).
        if !(edge_on && diagonal(b) > self.tol) && q.floor_span(b, sides).is_some() {
            return Ok(None);
        }
        let Some(Remade { g, wk, exact }) =
            self.square_uv(q).and_then(|uv| self.rules.about(self, &uv))
        else {
            return Ok(None);
        };
        let within = super::field::within(&g, &wk, exact);
        let remade = Square {
            g,
            wk: Some(wk),
            hess: None,
            local: true,
            ..q.clone()
        };
        let ok = remade.saddle() && remade.floor_span(b, sides).is_some();
        let Some(wk) = remade.wk.filter(|_| ok) else {
            return Ok(None);
        };
        let banded = if !within {
            Band::Clear
        } else if self.rules.node_covers(self, b, budget, stop)? {
            Band::Node
        } else {
            Band::Open
        };
        Ok(Some(Class::About(remade.g, wk, banded)))
    }

    /// The first edge of `q` on the rim along which the field is within the rules' margin:
    /// the curve may then run along the rim, where the sign at the grid points (zero
    /// counted positive) cannot see it, so the square is refused (research 73 §19) unless
    /// the rules answer it as the edge ([`Rules::RIM`], [`Cell::rim_span`]). With those
    /// rules an edge along which the field is strictly monotone is passed over: the field
    /// has at most one zero on it, so the curve crosses the rim there and does not run
    /// along it. The edge's coefficients are the square's own: no arithmetic.
    fn runs_along_the_rim(&self, q: &Square) -> Option<Result<Along, usize>> {
        let [s0, s1, t0, t1] = q.grid();
        let end = 1_u64 << MAX_LEVEL;
        let edge = |b: &Bounded, k: usize| -> Option<Bounded> {
            let (du, dv) = b.f.degrees();
            let f = match k {
                0 => Bernstein2::new(0, dv, row(&b.f, 0)),
                1 => Bernstein2::new(0, dv, row(&b.f, du)),
                2 => Bernstein2::new(du, 0, column(&b.f, 0)),
                _ => Bernstein2::new(du, 0, column(&b.f, dv)),
            }
            .ok()?;
            Some(Bounded { f, err: b.err })
        };
        let on = [s0 == 0, s1 == end, t0 == 0, t1 == end];
        // The edge's length in space: the square's side times the cell's side and the bound
        // of the partial along it.
        let side = q.side() as f64 / SCALE;
        let length = |k: usize| {
            let (jac, len) = if k < 2 {
                (self.j.get(1).copied(), self.uv.y_length())
            } else {
                (self.j.first().copied(), self.uv.x_length())
            };
            jac.map(|j| (Ivl::from(side) * Ivl::from(len) * Ivl::from(j)).hi)
        };
        let monotone = |g: &Bounded, k: usize| {
            R::RIM
                && if k < 2 {
                    strict_sign(&g.deriv_v()).is_some()
                } else {
                    strict_sign(&g.deriv_u()).is_some()
                }
        };
        // Whether the field, monotone along the edge, is within its rounding from one end of it
        // on past the window a crossing is taken at that end in ([`Self::crossings`]): where on
        // that stretch the zero lies is not known to the window, so it is no one crossing there
        // (row PF7189: a rail that touches the other surface at a knot, a rounding under it,
        // was one such point in each square by the knot and no run, where its twins at the
        // other knots were spans). A rail that crosses the surface at a knot is past the
        // rounding within the window, and is read as crossed there. Only for a rail on the
        // surface at both its knots ([`Self::knotted`]): one that comes onto it at one end alone
        // is the graph a hair beside the edge, and a span here would end apart from it.
        let at_end = |g: &Bounded, k: usize| {
            let c = g.f.coefficients();
            let (Some(&a), Some(&b), Some(l)) = (c.first(), c.last(), length(k)) else {
                return false;
            };
            let w = if l > 0.0 {
                (0.25 * self.tol / l).min(0.125)
            } else {
                0.125
            };
            let zero = |x: f64| x.abs() <= 4.0 * g.err;
            zero(a) && zero(eval1(c, w)) || zero(b) && zero(eval1(c, 1.0 - w))
        };
        // Whether the field runs along the rim edge `k` (on the rim, within the margin, not
        // monotone but for a zero at an end), with the edge's restriction.
        let along = |k: usize| -> Option<Bounded> {
            if !(self.rim.get(k).copied().unwrap_or(false) && on.get(k).copied().unwrap_or(false)) {
                return None;
            }
            let g = edge(&q.g, k)?;
            let within = match &q.wk {
                Some(wk) => edge(wk, k).is_some_and(|wk| self.rules.rim_within(&g, Some(&wk))),
                None => self.rules.rim_within(&g, None),
            };
            (within && (!monotone(&g, k) || self.knotted(k) && at_end(&g, k))).then_some(g)
        };
        // An edge zero at both its ends, to the rounding, and past the margin between them (row
        // PF7189: a rail on the other surface at its knots, off it between). The rail is by the
        // other surface near each end, a run or a contact there, and no sign of the whole edge
        // shows it. The parts by the ends do.
        let blind = |k: usize| {
            self.rim.get(k).copied().unwrap_or(false)
                && on.get(k).copied().unwrap_or(false)
                && edge(&q.g, k).is_some_and(|g| {
                    let c = g.f.coefficients();
                    let zero = |x: Option<&f64>| x.is_some_and(|x| x.abs() <= g.err);
                    zero(c.first()) && zero(c.last()) && c.iter().any(|x| x.abs() > g.err)
                })
        };
        // Whether the field is zero to its rounding along the cell's whole rim edge `k`
        // ([`Rules::rim_zero`]). A side has one reading: proved a run square by square, it
        // ended where a square beside a corner was not proved, 5e-6 short, on a side the
        // curve does not end on (a swept ellipse's wall, refused). A square whose field was
        // made again about it ([`Self::about`]) has other bounds than the piece's.
        let whole = on == [true; 4] && !q.local;
        let zero = |k: usize| {
            whole
                && self.rim.get(k).copied().unwrap_or(false)
                && edge(&q.g, k).is_some_and(|g| {
                    let wk = q.wk.as_ref().and_then(|wk| edge(wk, k));
                    self.rules.rim_zero(&g, wk.as_ref()) && !monotone(&g, k)
                })
        };
        for k in 0..4 {
            let Some(g) = along(k) else {
                if R::RIM
                    && zero(k)
                    && let Some(span) = self.rim_span(q, k)
                    && let Some(past) = self.crosses_at(q, k)
                {
                    return Some(Ok(Along::Edge(RimSpan {
                        strip: span.strip.max(past),
                        ..span
                    })));
                }
                if R::RIM && blind(k) {
                    return Some(Ok(Along::Settles));
                }
                continue;
            };
            if R::RIM {
                if let Some(span) = self.rim_span(q, k) {
                    return Some(Ok(Along::Edge(span)));
                }
                // The edge meets another the field runs along at a corner of the cell (row
                // PF1858): the double quotient off both may answer the square as both.
                if k < 2
                    && let Some(spans) = [2, 3]
                        .into_iter()
                        .filter(|&k2| along(k2).is_some())
                        .find_map(|k2| self.corner_spans(q, k, k2))
                {
                    return Some(Ok(Along::Corner(spans)));
                }
                // Monotone, its zero at an end: split to a span by that end, where one is there.
                if monotone(&g, k) {
                    if self.rim_settles(q, k) {
                        return Some(Ok(Along::Settles));
                    }
                    continue;
                }
                if length(k).is_some_and(|l| crossed(&g, l, self.tol)) {
                    if blind(k) {
                        return Some(Ok(Along::Settles));
                    }
                    continue;
                }
                if self.rim_settles(q, k) {
                    return Some(Ok(Along::Settles));
                }
                if R::CRITICAL && length(k).is_some_and(|l| self.junction(q, k, l)) {
                    return Some(Ok(Along::Junction));
                }
            }
            return Some(Err(k));
        }
        None
    }

    /// The rim spans of `q` along its rim edges `k` (`s = 0` or `s = 1`) and `k2` (`t = 0` or
    /// `t = 1`), which meet at a corner of the cell (row PF1858), or `None` when the double
    /// quotient off them is not strictly signed or the strip it bounds is wider than an eighth
    /// of the tolerance in space ([`rim_span`](Self::rim_span)'s bar). Every zero of the exact
    /// field in the square lies within `sqrt(eps)` (in the unit square, [`off_corner`]) of one
    /// edge or the other: the wider of the square's sides at that depth is both spans' strip.
    fn corner_spans(&self, q: &Square, k: usize, k2: usize) -> Option<[RimSpan; 2]> {
        let exact = if q.local {
            None
        } else {
            self.rules
                .edge_exact(k)
                .zip(self.rules.edge_exact(k2))
                .map(|(a, b)| [a, b])
        };
        let (sign, root) = off_corner(&q.g, k, k2, exact)?;
        let side = q.side() as f64 / SCALE;
        let x = Ivl::from(side) * Ivl::from(self.uv.x_length()) * Ivl::from(*self.j.first()?);
        let y = Ivl::from(side) * Ivl::from(self.uv.y_length()) * Ivl::from(*self.j.get(1)?);
        let strip = (Ivl::from(root) * x).hi.max((Ivl::from(root) * y).hi);
        if strip.is_nan() || strip > 0.125 * self.tol {
            return None;
        }
        let [s0, s1, t0, t1] = q.grid().map(|x| x as f64 / SCALE);
        let span = |edge: usize, along: [f64; 2]| RimSpan {
            edge,
            along,
            strip,
            sign,
        };
        Some([span(k, [t0, t1]), span(k2, [s0, s1])])
    }

    /// Whether the zeros of `q` by its rim edge `k` are told apart by splitting, the field
    /// leaving the edge at a signed rate all along it: the quotient off the edge
    /// ([`quotient`]) restricted to the edge is strictly signed past its rounding, and that
    /// rounding alone bounds a strip within [`rim_span`](Self::rim_span)'s bar
    /// ([`strip_floor`](Self::strip_floor)), where the cell's edge is on the other surface at
    /// both its knots ([`knotted`](Self::knotted)). Beside the edge the zeros are then the graph
    /// `d = -g0 / h` over it, and each part of the edge, once short enough, is one of three:
    /// `|g0 / h|` within the bar, a span; `g0` signed, the graph off the edge or no zero; or
    /// `g0` strictly monotone through its zero, where the graph crosses the edge. The rounding's
    /// strip does not shrink as the square is halved (the quotient shrinks with the side), so
    /// one wider than the bar is refused here, not split toward (a small joint whose walls
    /// meet at a small angle along the rim).
    ///
    /// Row PF1861: a hole's wall through an extruded spline's seam meets the spline wall along
    /// the seam (the rim) and again about 0.038 away across the piece, so the quotient over the
    /// whole piece holds that second zero. Row PF7189: a bevel's rail lies on a torus at its
    /// knots, to second order, and up to 6.4e-6 off it between them; the strip of the whole
    /// edge is 8e-6 against a bar of 1.25e-6, and the parts by the knots are spans, the rest
    /// the graph. An edge that is not on the other surface at both knots settles only where its
    /// whole strip is within the bar: a rail that merely passes the surface at a small angle, or
    /// that starts on it and leaves the extent, is not the pair's shared edge.
    // perf: PF7189, such an edge is split where it was refused at once; a piece that is
    // refused in the end costs those squares more.
    fn rim_settles(&self, q: &Square, k: usize) -> bool {
        let Some(strip) = self.edge_strip(q, k) else {
            return false;
        };
        let strip = if self.knotted(k) {
            self.strip_floor(q, k)
        } else {
            Some(strip)
        };
        strip.is_some_and(|strip| strip <= 0.125 * self.tol)
    }

    /// Whether the cell's edge `k` is on the other surface, to a few roundings, at both its
    /// ends: the rail of a fitted net, which its fit holds on the surface at its knots and
    /// which may stray between them (row PF7189). The zeros by it are then the rail itself by
    /// each knot and a graph beside it between, and the parts of the edge tell them apart.
    fn knotted(&self, k: usize) -> bool {
        let (du, dv) = self.g.f.degrees();
        let c = match k {
            0 => row(&self.g.f, 0),
            1 => row(&self.g.f, du),
            2 => column(&self.g.f, 0),
            _ => column(&self.g.f, dv),
        };
        let zero = |x: Option<&f64>| x.is_some_and(|x| x.abs() <= 4.0 * self.g.err);
        zero(c.first()) && zero(c.last())
    }

    /// Whether the zeros of `q` along its rim edge `k` (of `length` in space at most) leave
    /// the rim only at junctions ([`Along::Junction`], row PF2051): the quotient off the edge
    /// ([`quotient`]), restricted to the edge, is proved to cross zero there only at simple
    /// zeros more than the tolerance apart ([`crossed`]), and is no zero all along it.
    fn junction(&self, q: &Square, k: usize, length: f64) -> bool {
        let Some((_, h)) = quotient(&q.g, k) else {
            return false;
        };
        let (_, m) = h.f.degrees();
        let Ok(f) = Bernstein2::new(0, m, row(&h.f, 0)) else {
            return false;
        };
        let on_edge = Bounded { f, err: h.err };
        strict_sign(&on_edge).is_none() && simple_zeros(&on_edge, length, self.tol, true)
    }

    /// The least strip any square split from `q` may bound along its rim edge `k`
    /// ([`rim_span`](Self::rim_span), [`rim_settles`](Self::rim_settles)): the field's rounding
    /// over the largest of the quotient's coefficients on the edge (and its rounding), times
    /// the side in space. A split square's quotient
    /// coefficients on its piece of the edge are convex combinations of these (de Casteljau),
    /// scaled with its side as its strip's side factor is, and its rounding is no smaller;
    /// so its strip is no smaller either. `None` at degree 0.
    fn strip_floor(&self, q: &Square, k: usize) -> Option<f64> {
        let (_, h) = quotient(&q.g, k)?;
        // The split squares' coefficients are within the quotient's rounding of those
        // convex combinations.
        let most = row(&h.f, 0).iter().fold(0.0_f64, |a, x| a.max(x.abs())) + h.err;
        let side = q.side() as f64 / SCALE;
        let (jac, len) = if k < 2 {
            (self.j.first().copied()?, self.uv.x_length())
        } else {
            (self.j.get(1).copied()?, self.uv.y_length())
        };
        // Rounded down: a lower bound.
        let strip = (Ivl::from(q.g.err) / Ivl::from(most))
            * Ivl::from(side)
            * Ivl::from(len)
            * Ivl::from(jac);
        Some(strip.lo)
    }

    /// Whether the field is zero along the rim edge `k` of `q` to its rounding.
    fn zero_on_edge(q: &Square, k: usize) -> bool {
        quotient(&q.g, k).is_some_and(|(first, _)| first.iter().all(|x| x.abs() <= q.g.err))
    }

    /// The strip the quotient on the rim edge `k` alone bounds there: `None` where it is not
    /// signed on the edge.
    fn edge_strip(&self, q: &Square, k: usize) -> Option<f64> {
        let (first, h) = quotient(&q.g, k)?;
        let (_, m) = h.f.degrees();
        let on_edge = Bounded {
            f: Bernstein2::new(0, m, row(&h.f, 0)).ok()?,
            err: h.err,
        };
        let sign = strict_sign(&on_edge)?;
        let r = range(&on_edge);
        let least = if sign > 0 { r.lo } else { -r.hi };
        let g0 = first.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
        let side = q.side() as f64 / SCALE;
        let (jac, len) = if k < 2 {
            (self.j.first().copied()?, self.uv.x_length())
        } else {
            (self.j.get(1).copied()?, self.uv.y_length())
        };
        let strip = (((Ivl::from(g0) + Ivl::from(q.g.err)) / Ivl::from(least))
            * Ivl::from(side)
            * Ivl::from(len)
            * Ivl::from(jac))
        .hi;
        Some(strip)
    }

    /// How far from the edge `k` of the cell's whole square `q`, in space and to either side,
    /// the crossing [`crossing_past`] proves may lie; `None` where it proves none, or none
    /// within an eighth of the tolerance.
    ///
    /// Past the edge the surface is its net's own polynomials run on, `S = P / W`. With `J`
    /// the partial's bound over the cell, `n` the net's degree and `r` its largest weight
    /// over its least, `S' = N / W^2` with `N` of degree `2 n` at most and `|N| <= J max W^2`
    /// on the cell. By Markov's inequality `|N'| <= 8 n^2 J max W^2` and `|W'| <= 2 n^2 max W`
    /// there, so within `d <= 1 / (64 n^2 r^2)` past the edge `|S'| <= 2 J`.
    fn crosses_at(&self, q: &Square, k: usize) -> Option<f64> {
        let d = crossing_past(&q.g, q.wk.as_ref(), k, self.rules.exact())?;
        let (jac, len, axis) = if k < 2 {
            (self.j.first().copied()?, self.uv.x_length(), ParamAxis::U)
        } else {
            (self.j.get(1).copied()?, self.uv.y_length(), ParamAxis::V)
        };
        let ratio = self.net.weights().map_or(1.0, |w| {
            let (lo, hi) = w
                .points()
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
            hi / lo
        });
        #[allow(clippy::cast_precision_loss)]
        let n = self.net.degree(axis) as f64;
        let room = Ivl::from(64.0 * n * n) * Ivl::from(ratio) * Ivl::from(ratio) * Ivl::from(d);
        let past = (Ivl::from(2.0 * d) * Ivl::from(len) * Ivl::from(jac)).hi;
        (room.hi <= 1.0 && past <= 0.125 * self.tol).then_some(past)
    }

    /// The rim span of `q` along its rim edge `k` (research 73 §34), or `None` when the
    /// quotient off the edge is not strictly signed or the strip it bounds is wider than
    /// an eighth of the tolerance in space (the surfaces then meet at a small angle along
    /// the rim, or the curve leaves it: refused as before).
    ///
    /// With `g0` the edge's restriction and `h` the quotient off it ([`quotient`]), a zero at
    /// `d` has
    /// `d |h| <= |g0| + err`, so `d <= (max |g0| + err) / min |h|`. The window a segment's
    /// root is taken at its end within is a quarter of the tolerance; an eighth keeps
    /// every zero on the square's other edges inside it.
    fn rim_span(&self, q: &Square, k: usize) -> Option<RimSpan> {
        let side = q.side() as f64 / SCALE;
        let (jac, len) = if k < 2 {
            (self.j.first().copied()?, self.uv.x_length())
        } else {
            (self.j.get(1).copied()?, self.uv.y_length())
        };
        let (strip, sign) = strip_off(&q.g, k, Ivl::from(side) * Ivl::from(len) * Ivl::from(jac))?;
        if strip.is_nan() || strip > 0.125 * self.tol {
            return None;
        }
        let [s0, s1, t0, t1] = q.grid().map(|x| x as f64 / SCALE);
        Some(RimSpan {
            edge: k,
            along: if k < 2 { [t0, t1] } else { [s0, s1] },
            strip,
            sign,
        })
    }
}

/// A distance `d` from the edge `k` of the unit square within which the exact field crosses
/// zero at every place along the edge, the field run on past the edge by its own polynomial;
/// `None` where that is not proved (row PF8460).
///
/// A field zero to its rounding along an edge, its quotient off the edge signed, has its zeros
/// near the edge *if it has any*: `5e-15 + 1e-7 s + s^2`, its coefficients known to `1e-14`,
/// is such a field and is never zero, on either side of the edge. What proves a zero is the
/// field's derivative `D` across the edge. With `D0` its least size on the edge (one sign, past
/// its rounding), `M` the largest of the second derivative, `a` the largest the field may be on
/// the edge, and `e W^k` what the exact field may differ from the computed one by:
///
/// - over `[-d, d]` the derivative is at least `D0 - d M` and keeps its sign, so the computed
///   field has one zero at most;
/// - at `-d` and `d` the field is past `d D0 - d^2 M / 2 - a > e W^k` and of opposite signs, so
///   the exact field has a zero between, at every place along the edge.
///
/// The zero is at a fixed place along the edge, and no claim is made that the plane across the
/// curve there holds no other.
///
/// Past the edge a Bernstein polynomial of degree `n` is within `(1 + 2 d)^n` of its largest
/// coefficient, which `M` and `W^k` are widened by. `d` is four times the least the errors ask.
pub(super) fn crossing_past(
    g: &Bounded,
    wk: Option<&Bounded>,
    k: usize,
    exact: f64,
) -> Option<f64> {
    let line = |b: &Bounded| {
        if k < 2 {
            row(&b.f, if k == 0 { 0 } else { b.f.degrees().0 })
        } else {
            column(&b.f, if k == 2 { 0 } else { b.f.degrees().1 })
        }
    };
    let across = |b: &Bounded| if k < 2 { b.deriv_u() } else { b.deriv_v() };
    let largest = |b: &Bounded| {
        let r = range(b);
        r.hi.max(-r.lo)
    };
    let first = across(g);
    let on = line(&first)
        .iter()
        .map(|&x| Ivl::from(x) + Ivl::new(-first.err, first.err))
        .reduce(|a, b| Ivl::new(a.lo.min(b.lo), a.hi.max(b.hi)))?;
    let least = on.lo.max(-on.hi);
    if least.is_nan() || least <= 0.0 {
        return None;
    }
    let a = line(g).iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let a = (Ivl::from(a) + Ivl::from(g.err)).hi;
    // `(1 + 2 d)^n <= 2` for `d` within the room below.
    let off = (Ivl::from(2.0 * exact) * Ivl::from(wk.map_or(0.0, largest))).hi;
    let bend = 2.0 * largest(&across(&first));
    let d = (Ivl::from(4.0) * (Ivl::from(a) + Ivl::from(off)) / Ivl::from(least)).hi;
    #[allow(clippy::cast_precision_loss)]
    let n = [Some(g), wk].into_iter().flatten().fold(1, |n, b| {
        let (du, dv) = b.f.degrees();
        n.max(du).max(dv)
    }) as f64;
    // `(1 + 2 d)^n <= e^(2 n d) <= e^(1/2) < 2`.
    if d.is_nan() || d > 0.25 / n {
        return None;
    }
    let bent = Ivl::from(d) * Ivl::from(bend);
    let signed = (Ivl::from(least) - bent).lo > 0.0;
    let ends =
        Ivl::from(d) * (Ivl::from(least) - Ivl::from(0.5) * bent) - Ivl::from(a) - Ivl::from(off);
    (signed && ends.lo > 0.0).then_some(d)
}

/// The strip along the edge `k` of the unit square that holds every zero of `g` in it, where
/// the quotient off the edge is strictly signed, and that sign ([`Cell::rim_span`]'s proof);
/// `across` is the square's side across the edge in space, an upper bound.
pub(super) fn strip_off(g: &Bounded, k: usize, across: Ivl) -> Option<(f64, i8)> {
    let (first, h) = quotient(g, k)?;
    let sign = strict_sign(&h)?;
    let r = range(&h);
    let least = if sign > 0 { r.lo } else { -r.hi };
    let g0 = first.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    let strip = (((Ivl::from(g0) + Ivl::from(g.err)) / Ivl::from(least)) * across).hi;
    Some((strip, sign))
}

/// Whether the zero set only crosses the rim edge `g` (one variable, its Bernstein
/// coefficients along the edge, of `length` in space at most) and does not run along it (row
/// PF1093): `g` is cut into pieces by halving, each of which is proved either signed (no zero
/// on it) or strictly monotone with its ends signed apart (exactly one zero, a simple one: the
/// curve crosses the edge there, not along it), every sign past the rounding of the pieces'
/// coefficients; and any two pieces that hold a zero lie more than the coincidence `tol` apart
/// in space. A piece is halved while it is longer than a quarter of `tol` in space; one that is
/// not proved by then fails the proof, and the edge keeps its refusal.
///
/// Two curves of a thin lens between two nearly tangent surfaces cross the rim this way, the
/// field within the coincidence all along the edge between them (the 17118 wedges' groove).
fn crossed(g: &Bounded, length: f64, tol: f64) -> bool {
    simple_zeros(g, length, tol, false)
}

/// [`crossed`]'s proof; with `open_ends`, a zero may also lie at a piece's end, to the
/// rounding (row PF2051): a strictly monotone piece with one end not past the rounding and
/// the other past it holds its zero there or by that end. At an end of the edge (a junction
/// at a corner of the cell) the zero is then the only one in the piece, at the end or just
/// beyond it. At a halving point (a junction at a dyadic point of the edge, as a symmetric
/// part's) the piece beside it must be the same: monotone the same way, so the two are one
/// monotone run holding one simple zero; anything else (a touching zero, monotone the other
/// way) fails the proof.
fn simple_zeros(g: &Bounded, length: f64, tol: f64, open_ends: bool) -> bool {
    let c = g.f.coefficients();
    let n = c.len();
    if n < 2 || !(length.is_finite() && tol > 0.0) {
        return false;
    }
    // Every piece is restricted from the whole edge (two de Casteljau passes of `n - 1`
    // levels each).
    let e = casteljau_err(g, 2 * n);
    let past =
        |x: f64| (Ivl::from(x) - Ivl::from(e)).lo > 0.0 || (Ivl::from(x) + Ivl::from(e)).hi < 0.0;
    let positive = |x: f64| (Ivl::from(x) - Ivl::from(e)).lo > 0.0;
    let mut todo = vec![(0.0_f64, 1.0_f64)];
    // Each zero piece: its ends, whether it rises, and whether its value at each end is
    // within the rounding.
    let mut zeros: Vec<(f64, f64, bool, [bool; 2])> = Vec::new();
    while let Some((a, b)) = todo.pop() {
        let p = restrict1(c, a, b);
        if p.iter().all(|&x| positive(x)) || p.iter().all(|&x| past(x) && !positive(x)) {
            continue;
        }
        // The derivative's coefficients are `n - 1` times the differences, each within twice
        // the rounding.
        let rising = p.windows(2).all(|w| match w {
            [x, y] => (Ivl::from(*y) - Ivl::from(*x) - Ivl::from(2.0 * e)).lo > 0.0,
            _ => false,
        });
        let falling = p.windows(2).all(|w| match w {
            [x, y] => (Ivl::from(*y) - Ivl::from(*x) + Ivl::from(2.0 * e)).hi < 0.0,
            _ => false,
        });
        let ends = match (p.first(), p.last()) {
            (Some(&x), Some(&y)) => {
                if past(x) && past(y) && positive(x) != positive(y) {
                    Some([false, false])
                } else if open_ends && past(x) != past(y) {
                    Some([!past(x), !past(y)])
                } else {
                    None
                }
            }
            _ => None,
        };
        if let Some(open) = ends
            && (rising || falling)
        {
            zeros.push((a, b, rising, open));
            continue;
        }
        if (b - a) * length <= 0.25 * tol {
            return false;
        }
        let m = 0.5 * (a + b);
        todo.push((m, b));
        todo.push((a, m));
    }
    zeros.sort_by(|x, y| x.0.total_cmp(&y.0));
    // A zero at a halving point: the pieces either side, monotone the same way, are one.
    let mut runs: Vec<(f64, f64)> = Vec::new();
    let mut i = 0;
    while let Some(&(a, mut b, rising, [open_a, mut open_b])) = zeros.get(i) {
        if open_a && a != 0.0 {
            return false;
        }
        i += 1;
        if open_b && b != 1.0 {
            match zeros.get(i) {
                Some(&(a2, b2, r2, [true, o2])) if a2 == b && r2 == rising => {
                    (b, open_b) = (b2, o2);
                    i += 1;
                }
                _ => return false,
            }
            if open_b && b != 1.0 {
                return false;
            }
        }
        runs.push((a, b));
    }
    runs.windows(2).all(
        |w| matches!(w, [x, y] if ((Ivl::from(y.0) - Ivl::from(x.1)) * Ivl::from(length)).lo > tol),
    )
}

// ---------------------------------------------------------------------------------------
// Edge segments and their crossings.

/// The crossings of one edge segment, by position along it in the unit square; `None`
/// when they cannot be decided (the squares beside it are split).
type Segment = Option<Vec<f64>>;

/// The shared state of one piece's assembly: segment crossings and grid-point signs,
/// computed once each.
#[derive(Default)]
struct Memo {
    segments: BTreeMap<(bool, u64, u64, u64), Segment>,
    /// The segments read with both their end roots dropped and no proof that a curve does not
    /// leave the one end and come back at the other ([`EdgeLine::keeps_sign`]): unread, but
    /// for a node square's, read by a square within half the tolerance ([`Memo::node_edges`]).
    unproved: BTreeSet<(bool, u64, u64, u64)>,
    /// The edges of the node squares ([`Class::Node`]) of the assembly being read, by line.
    /// Such a square is within half the tolerance, so the two ends of a segment of its edge
    /// are one place within it, and the field about it is near its rounding on every side: no
    /// split proves more. The segment is taken as read, though no curve is proved off it.
    ///
    /// What that can lose, and where it lies. A curve lost at a segment crosses it twice. It
    /// is on the one side in a node square, on the other in a node square or in a graph square
    /// whose box is within half the tolerance ([`Cell::square_arcs`]), and a graph square's other
    /// edges are read only where proved. So every point of a lost piece is within half
    /// the tolerance of the box of a node group, which is not within half the tolerance of the
    /// answer: the node and the crossings lie anywhere in that box, so its diagonal adds. And where it runs through several squares its two
    /// tracks cross each segment between them, at most half the tolerance apart. Its length is
    /// not bounded by the tolerance. Each point of it is in a square with such an edge, so in
    /// a group or a graph square beside one ([`Cell::beside`]). The box of both is judged:
    /// - a group with a node ([`Cell::node_arcs`]): where that box is within the tolerance the
    ///   point is within the coincidence of the node; else the chords state the box's diagonal;
    /// - a group on the rim that reads no crossing is dropped only where the box is within the
    ///   tolerance.
    ///
    /// A group on a cell's inner edge left to the floor join ([`CellOut::joins`]) carries the
    /// box there: it is refused where no floor joins it, and where the box is not within the
    /// tolerance of the vertex it is joined at ([`Join::reach`]).
    node_edges: BTreeMap<(bool, u64), Vec<[u64; 2]>>,
    /// The corners, as grid points, of the squares whose zero set is a span of the rim
    /// ([`Class::Rim`], [`Class::Corner`]): a traced chain continues the rim run there.
    rim_ends: BTreeSet<(u64, u64)>,
    signs: BTreeMap<(u64, u64), bool>,
    /// The squares whose field was made again about them ([`Class::About`]), by level and
    /// grid corner, with that field. They do not overlap: a square split from one is not
    /// made again.
    locals: BTreeMap<(u32, u64, u64), (usize, Bounded)>,
    /// The levels in `locals`.
    levels: BTreeSet<u32>,
}

impl Memo {
    /// Takes `nodes` as the node squares of the assembly being read ([`Memo::node_edges`]).
    fn set_nodes(&mut self, nodes: &[(Square, Extent3d)]) {
        self.node_edges.clear();
        for (q, _) in nodes {
            let [s0, s1, t0, t1] = q.grid();
            for (line, along) in [
                ((true, t0), [s0, s1]),
                ((true, t1), [s0, s1]),
                ((false, s0), [t0, t1]),
                ((false, s1), [t0, t1]),
            ] {
                self.node_edges.entry(line).or_default().push(along);
            }
        }
    }

    /// Whether the segment `key` as read is to be taken ([`Memo::unproved`]) by a square,
    /// `small` where its box is within half the tolerance, as a node square's is.
    fn takes(&self, key: (bool, u64, u64, u64), small: bool) -> bool {
        let (horizontal, line, a, b) = key;
        !self.unproved.contains(&key)
            || small
                && self
                    .node_edges
                    .get(&(horizontal, line))
                    .is_some_and(|e| e.iter().any(|&[x, y]| x <= a && b <= y))
    }

    /// Takes the corners of `q`, a square whose zero set is a span of the rim
    /// ([`Memo::rim_ends`]).
    fn add_rim_square(&mut self, q: &Square) {
        let [s0, s1, t0, t1] = q.grid();
        self.rim_ends
            .extend([(s0, t0), (s1, t0), (s0, t1), (s1, t1)]);
    }

    /// Takes `g` as the field of square `q` ([`Memo::locals`]). A sign already read at a
    /// grid point is kept: one sign per point, and each segment's crossings agree with the
    /// signs at its ends.
    fn add_local(&mut self, q: &Square, g: Bounded) {
        let n = self.locals.len();
        self.locals.insert((q.level, q.i, q.j), (n, g));
        self.levels.insert(q.level);
    }

    /// A square made again about it ([`Memo::locals`]) whose closed grid box holds
    /// `[s0, s1] x [t0, t1]` (the first taken, where squares meet there): its corners and
    /// field.
    fn local(&self, s0: u64, s1: u64, t0: u64, t1: u64) -> Option<([u64; 4], &Bounded)> {
        if self.locals.is_empty() {
            return None;
        }
        let (ms, mt) = (s0 + (s1 - s0) / 2, t0 + (t1 - t0) / 2);
        let mut best: Option<(usize, [u64; 4], &Bounded)> = None;
        for &level in &self.levels {
            let side = 1_u64 << (MAX_LEVEL - level);
            // The squares of this level whose closed box holds the middle: one, or two
            // across a grid line it lies on, per axis.
            let near = |x: u64| {
                let base = x / side * side;
                [Some(base), (x == base && base >= side).then(|| base - side)]
            };
            for i in near(ms).into_iter().flatten() {
                for j in near(mt).into_iter().flatten() {
                    let Some((n, g)) = self.locals.get(&(level, i, j)) else {
                        continue;
                    };
                    let grid = [i, i + side, j, j + side];
                    let [a0, a1, b0, b1] = grid;
                    if a0 <= s0
                        && s1 <= a1
                        && b0 <= t0
                        && t1 <= b1
                        && best.is_none_or(|(m, _, _)| *n < m)
                    {
                        best = Some((*n, grid, g));
                    }
                }
            }
        }
        best.map(|(_, grid, g)| (grid, g))
    }
}

impl<R: Rules> Cell<'_, R> {
    /// The sign of `g` at grid point `(s, t)` (zero counted positive), one value per point.
    ///
    /// A point in a square whose field was made again about it ([`Memo::locals`]) takes
    /// that field's sign: the cell's is its rounding's there.
    fn sign(&self, memo: &mut Memo, s: u64, t: u64) -> bool {
        if let Some(&x) = memo.signs.get(&(s, t)) {
            return x;
        }
        let x = match memo.local(s, s, t, t) {
            Some(([s0, s1, t0, _], g)) => {
                let side = (s1 - s0) as f64;
                g.f.eval((s - s0) as f64 / side, (t - t0) as f64 / side) >= 0.0
            }
            None => self.g.f.eval(s as f64 / SCALE, t as f64 / SCALE) >= 0.0,
        };
        memo.signs.insert((s, t), x);
        x
    }

    /// The crossings of the segment `[a, b]` of the line `line` (grid units), along it, read
    /// for a square whose box is within half the tolerance (`small`) or not ([`Memo::takes`]).
    fn segment(
        &self,
        memo: &mut Memo,
        horizontal: bool,
        [line, a, b]: [u64; 3],
        small: bool,
    ) -> Segment {
        let key = (horizontal, line, a, b);
        if let Some(s) = memo.segments.get(&key) {
            return s.clone().filter(|_| memo.takes(key, small));
        }
        let ends = if horizontal {
            [self.sign(memo, a, line), self.sign(memo, b, line)]
        } else {
            [self.sign(memo, line, a), self.sign(memo, line, b)]
        };
        // A segment in a square whose field was made again about it is read on that field
        // (in the square's own unit square), as the square's arcs are.
        let local = if horizontal {
            memo.local(a, b, line, line)
        } else {
            memo.local(line, line, a, b)
        };
        let at_rim_run = if horizontal {
            [(a, line), (b, line)]
        } else {
            [(line, a), (line, b)]
        }
        .map(|p| memo.rim_ends.contains(&p));
        let read = if let Some(([s0, s1, t0, _], g)) = local {
            let side = (s1 - s0) as f64;
            let (o_line, o_along) = if horizontal { (t0, s0) } else { (s0, t0) };
            let at = [
                (line - o_line) as f64 / side,
                (a - o_along) as f64 / side,
                (b - o_along) as f64 / side,
            ];
            self.crossings(g, horizontal, at, [line, a, b], ends, at_rim_run)
        } else {
            let at = [line, a, b].map(|x| x as f64 / SCALE);
            self.crossings(&self.g, horizontal, at, [line, a, b], ends, at_rim_run)
        };
        let (out, proved) = match read {
            Some((found, proved)) => (Some(found), proved),
            None => (None, true),
        };
        memo.segments.insert(key, out.clone());
        if !proved {
            memo.unproved.insert(key);
        }
        out.filter(|_| memo.takes(key, small))
    }

    /// Whether the grid point at `end` along the line `line` (grid units; horizontal: `t =
    /// line`) is a corner of the traced extent: the line and the side through the point
    /// both on its rim.
    fn rim_corner(&self, horizontal: bool, line: u64, end: u64) -> bool {
        let full = 1_u64 << MAX_LEVEL;
        let on = |k: usize, at: u64, edge: u64| at == edge && self.rim.get(k) == Some(&true);
        let side = |at: u64, lo: usize| on(lo, at, 0) || on(lo + 1, at, full);
        if horizontal {
            side(line, 2) && side(end, 0)
        } else {
            side(line, 0) && side(end, 2)
        }
    }

    /// The crossings of the segment `[a, b]` of the line `line` (grid units) of field `g`,
    /// which holds it at `at`: the line and the segment's ends in `g`'s own unit square.
    /// `at_rim_run` marks the ends that are corners of a square whose zero set is a span
    /// of the rim ([`Memo::rim_ends`]). With them, whether end roots dropped from the segment
    /// are proved to hide no curve ([`Memo::unproved`]).
    fn crossings(
        &self,
        g: &Bounded,
        horizontal: bool,
        at: [f64; 3],
        [line, a, b]: [u64; 3],
        ends: [bool; 2],
        at_rim_run: [bool; 2],
    ) -> Option<(Vec<f64>, bool)> {
        let [c, ga, gb] = at;
        let (fa, fb) = (a as f64 / SCALE, b as f64 / SCALE);
        let full = if horizontal {
            at_second(&g.f, c)
        } else {
            at_first(&g.f, c)
        };
        let e = restrict1(&full, ga, gb);
        let (du, dv) = g.f.degrees();
        let err = casteljau_err(g, 2 * (du + dv));
        let parity = ends.first() != ends.last();
        let lo = e.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if lo > err || hi < -err {
            return (!parity).then(|| (Vec::new(), true));
        }
        // The window within which a root is taken at the segment's end: a quarter of the
        // coincidence along the edge.
        let (jac, len) = if horizontal {
            (self.j.first().copied()?, self.uv.x_length())
        } else {
            (self.j.get(1).copied()?, self.uv.y_length())
        };
        let span = (fb - fa) * len * jac;
        let w = if span > 0.0 {
            (0.25 * self.tol / span).min(0.125)
        } else {
            0.125
        };
        let roots = bernstein_roots(&e, 0.0, 1.0, RootLimits::DEFAULT);
        // A piece of the segment whose roots are not decided is one unit: where it reaches into
        // an end's window the window holds the whole of it, never its one end alone (review
        // 1241P). Such a piece is read as one place, so one wider than the window splits the
        // square, as one inside the segment does.
        let mut held = [0.0_f64, 1.0];
        for &[p, q] in &roots.undecided {
            if p < w || p <= held[0] {
                held[0] = q;
            }
        }
        for &[p, q] in roots.undecided.iter().rev() {
            if q > 1.0 - w || q >= held[1] {
                held[1] = p;
            }
        }
        if held[0] > 2.0 * w || held[1] < 1.0 - 2.0 * w {
            return None;
        }
        let in_window = |k: usize, x: f64| {
            if k == 0 {
                x < w || x <= held[0]
            } else {
                x > 1.0 - w || x >= held[1]
            }
        };
        let mut near_end = [false; 2];
        // The roots within the window of each end, counted, and the last one seen.
        let mut near = [(0_usize, 0.0_f64); 2];
        let mut inner = Vec::new();
        for &x in &roots.places {
            let Some(k) = (0..2).find(|&k| in_window(k, x)) else {
                inner.push(x);
                continue;
            };
            if let (Some(f), Some(n)) = (near_end.get_mut(k), near.get_mut(k)) {
                *f = true;
                *n = (n.0 + 1, x);
            }
        }
        let mut local = if roots.isolated {
            inner.clone()
        } else {
            match (inner.first(), inner.last()) {
                (Some(&p), Some(&q)) if q - p <= 2.0 * w => {
                    if parity {
                        vec![0.5 * (p + q)]
                    } else {
                        Vec::new()
                    }
                }
                (None, _) | (_, None) => Vec::new(),
                _ => return None,
            }
        };
        let (c0, c1) = (e.first()?.abs(), e.last()?.abs());
        // Where a crossing in the window of end `k` is taken: that end, or its own place.
        // At a corner of the traced extent (the segment and the side through that end
        // both on its rim) the end is no grid point another square shares along this
        // line, and the crossing of the side through it is a second end there: taken
        // at the corner, an arc clipping the corner would have both its ends at one
        // point and no length (PF2290, the PF2280 corner clip over a net face). The
        // one root in the window is then taken where it lies. So it is where the field
        // at that end is signed past four times its rounding (PF3941): the end's sign is
        // then sure, no segment of this line or of the line across it has a root at the
        // end, and the root lies inside the segment. Taken at the end, a curve within
        // the window of a cell's side all along it (a plane 1e-7 beside a dome's seam)
        // had its crossings moved onto the side, so far from the curve that its arcs'
        // ends missed half the bar, and each assembly split one more square along the
        // side, without end. Not at a corner of a square whose zero set is a span of
        // the rim: the traced chain continues the rim run at that corner
        // (`join_rim_runs`), and one ending beside it would leave the run's end loose.
        let place = |k: usize| {
            let (small, end, x_end) = if k == 0 { (c0, a, 0.0) } else { (c1, b, 1.0) };
            match near.get(k) {
                Some(&(1, x))
                    if (small > 4.0 * err && at_rim_run.get(k) == Some(&false))
                        || self.rim_corner(horizontal, line, end) =>
                {
                    x
                }
                _ => x_end,
            }
        };
        // Whether the field just past the window of end `k` is proved of the other sign than the end.
        let turned = |k: usize, x: f64| {
            let v = eval1(&e, x);
            v.abs() > 4.0 * err && ends.get(k).is_some_and(|&up| up != (v > 0.0))
        };
        // A crossing in the window of each end: the ends' signs agree with the rest whether both are
        // counted or neither, but the field between them is of the other sign. Both dropped, the zero
        // set's other crossings of the square were joined to each other, along a rim the curve is
        // past, and the arcs that end in the windows were lost (row PF7021: a thin lens whose two
        // crossings of a strip's side lie 2e-7 from its corners).
        if local.len() % 2 == usize::from(parity) && turned(0, w) && turned(1, 1.0 - w) {
            local.insert(0, place(0));
            local.push(place(1));
        }
        if local.len() % 2 != usize::from(parity) {
            let at_start = match near_end {
                [true, false] => true,
                [false, true] => false,
                _ => c0 <= c1,
            };
            let small = if at_start { c0 } else { c1 };
            if !(near_end[0] || near_end[1] || small <= 4.0 * err) {
                return None;
            }
            let x = place(usize::from(!at_start));
            if at_start {
                local.insert(0, x);
            } else {
                local.push(x);
            }
        }
        // The segment as [`EdgeLine`] reads it, made only where a proof is asked.
        let edge_line = || {
            // The segment's length in `g`'s unit square over its length in the cell's.
            #[allow(clippy::cast_precision_loss)]
            let line_at = line as f64 / SCALE;
            let per_cell = (gb - ga) / (fb - fa);
            EdgeLine {
                g,
                horizontal,
                at: c,
                along: [ga, gb],
                e: &e,
                reach: self.reach_across(horizontal, line_at, [fa, fb]) * per_cell,
                w,
            }
        };
        // Several roots within one end's window, of which one at most is kept above: the curve
        // between two of them leaves the edge inside the window, as far as the field's rate
        // along the edge takes it, whatever their distance (PF7363, review 1237B: roots 2^-19
        // apart, their section 24 tolerances deep). Dropped only where it is proved within the
        // coincidence, else every crossing of the window is kept where it lies.
        let mut proved = true;
        for (k, &grid) in ends.iter().enumerate() {
            let in_window = |x: f64| in_window(k, x);
            let mut places: Vec<f64> = roots.places.clone();
            if k == 1 {
                places.reverse();
            }
            let count = places.iter().take_while(|x| in_window(**x)).count();
            let end = if k == 0 { 0.0 } else { 1.0 };
            // One root there is a crossing, where it lies or taken at the end. An undecided
            // piece gives two places, both of the window.
            if count < 2 {
                continue;
            }
            let next = places.get(count).copied().unwrap_or(1.0 - end);
            places.truncate(count);
            let odd = local.iter().filter(|x| in_window(**x)).count() % 2 == 1;
            match edge_line().window([end, next], &places, grid, odd) {
                Window::Dropped => {}
                Window::Unproved => proved = false,
                Window::Crossed(mut at) => {
                    local.retain(|x| !in_window(*x));
                    if k == 0 {
                        at.append(&mut local);
                        local = at;
                    } else {
                        at.reverse();
                        local.append(&mut at);
                    }
                }
            }
        }
        // So with the roots taken as one place inside the segment, where some are undecided.
        if let (false, Some(&p), Some(&q)) = (roots.isolated, inner.first(), inner.last())
            && p < q
        {
            let before = roots.places.iter().rev().find(|x| **x < p);
            let after = roots.places.iter().find(|x| **x > q);
            let from = before.copied().unwrap_or(0.0);
            let next = after.copied().unwrap_or(1.0);
            let line = edge_line();
            let within = |x: &f64| (p..=q).contains(x);
            let odd = local.iter().any(within);
            match line
                .sign(from, p)
                .map(|s| line.window([p, next], &inner, s, odd))
            {
                Some(Window::Dropped) => {}
                None | Some(Window::Unproved) => proved = false,
                Some(Window::Crossed(at)) => {
                    let k = local.iter().take_while(|x| **x < p).count();
                    local.retain(|x| !within(x));
                    local.splice(k..k, at);
                }
            }
        }
        // Roots at both ends, and as many kept as the ends' signs ask for: a root dropped at
        // each end is a crossing lost at each where the field between has the other sign
        // (PF7363: a rail zero at both its knots and under the other surface between them, its
        // section inside the square from the one knot to the other, was read as crossed
        // nowhere). Not read, so the square is split, which puts a signed grid point between.
        // Nor is it taken where the field between may have the other sign, unless it is
        // monotone there and so zero once at most ([`EdgeLine::crossed_once`]), or a curve it
        // would hold is proved within the coincidence of the edge ([`EdgeLine::keeps_sign`]): the
        // rounding here is of the whole field's size, and an edge far smaller than the field
        // across the square is under it all along.
        let at_end = |k: usize, c: Option<&f64>| {
            near_end.get(k) == Some(&true) || c.is_some_and(|c| c.abs() <= 4.0 * err)
        };
        if at_end(0, e.first())
            && at_end(1, e.last())
            && (turns_between(
                &e,
                ends[0],
                0.0,
                local.first().copied().unwrap_or(1.0),
                w,
                err,
            ) || turns_between(
                &e,
                ends[1],
                local.last().copied().unwrap_or(0.0),
                1.0,
                w,
                err,
            ))
        {
            return None;
        }
        // Asked only where an end root was dropped, or the end's sign is not the field's own
        // here: an edge with neither is read as the field is, of one sign up to the grid point,
        // and the squares about that point read its sign alike. A field under its error all
        // over (two surfaces that touch along the rim) drops none, and no split would sign it.
        let dropped = |k: usize, c: Option<&f64>| {
            near_end.get(k) == Some(&true) || c.is_some_and(|&c| ends.get(k) != Some(&(c >= 0.0)))
        };
        let (from, to) = (dropped(0, e.first()), dropped(1, e.last()));
        if (from && to) || (!roots.isolated && (from || to)) {
            let edge = edge_line();
            // Up to a kept root's own window, past which its sign is the end's.
            let first = local.first().map_or(1.0, |x| x - w);
            let last = local.last().map_or(0.0, |x| x + w);
            proved &= edge.crossed_once()
                || (!from || edge.keeps_sign(ends[0], [w, first.min(1.0 - w)]))
                    && (!to || edge.keeps_sign(ends[1], [last.max(w), 1.0 - w]));
        }
        let found = local.into_iter().map(|x| lerp(fa, fb, x)).collect();
        Some((found, proved))
    }

    /// The coincidence across the segment `[a, b]` of the grid line at `c` (`horizontal`:
    /// along `u`), in the cell's unit square, by the surface's speed over the strip beside it.
    fn reach_across(&self, horizontal: bool, c: f64, [a, b]: [f64; 2]) -> f64 {
        let (k, len) = if horizontal {
            (1, self.uv.y_length())
        } else {
            (0, self.uv.x_length())
        };
        let over = |speed: Option<&f64>| {
            let across = speed.map_or(f64::INFINITY, |j| j * len);
            if across > 0.0 { self.tol / across } else { 1.0 }
        };
        // The cell's speed gives a strip; the speed over a few of its widths may be far less.
        let wide = over(self.j.get(k)).min(0.25);
        let (c0, c1) = ((c - 4.0 * wide).max(0.0), (c + 4.0 * wide).min(1.0));
        let strip = if horizontal {
            Extent2d::from_bounds(self.u_at(a), self.v_at(c0), self.u_at(b), self.v_at(c1))
        } else {
            Extent2d::from_bounds(self.u_at(c0), self.v_at(a), self.u_at(c1), self.v_at(b))
        };
        strip
            .and_then(|uv| scx_surface::no_width::partial_bounds(&self.net, &uv))
            .map_or(wide, |(j, _)| over(j.get(k)).clamp(wide, 4.0 * wide))
    }
}

/// What [`EdgeLine::window`] makes of the roots within one end's window of a segment.
#[derive(Debug, PartialEq)]
enum Window {
    /// The curve between those not kept is within the coincidence of the line.
    Dropped,
    /// Neither that nor their crossings are proved.
    Unproved,
    /// Every crossing there, from the end inward, where it lies.
    Crossed(Vec<f64>),
}

/// A segment of a grid line whose roots at its ends are to be dropped ([`Cell::crossings`]).
struct EdgeLine<'a> {
    /// The field, and the line and the segment in its unit square.
    g: &'a Bounded,
    horizontal: bool,
    at: f64,
    along: [f64; 2],
    /// The field on the segment: Bernstein coefficients over it.
    e: &'a [f64],
    /// The coincidence across the line, in the field's unit square, and the window a root is
    /// taken at the segment's end within, in the segment's own.
    reach: f64,
    w: f64,
}

impl EdgeLine<'_> {
    /// Whether the field is strictly monotone along the segment, past the error of its rate: it
    /// has one zero there at most, so no curve leaves the segment and comes back to it. That
    /// zero, near an end its sign is not sure at, is the crossing there of whichever of the two
    /// segments the end's sign gives it to.
    fn crossed_once(&self) -> bool {
        let rate = if self.horizontal {
            self.g.deriv_u()
        } else {
            self.g.deriv_v()
        };
        let on = |b: &Bernstein2| {
            let full = if self.horizontal {
                at_second(b, self.at)
            } else {
                at_first(b, self.at)
            };
            restrict1(&full, self.along[0], self.along[1])
        };
        let (du, dv) = rate.f.degrees();
        let err = casteljau_err(&rate, 2 * (du + dv));
        let c = on(&rate.f);
        c.iter().all(|&x| x > err) || c.iter().all(|&x| x < -err)
    }

    /// The field's error on the line: its own, and the rounding at the size of the field's
    /// values there, by de Casteljau on the coefficients' magnitudes across the line, not at
    /// the size of its values across the square.
    fn error(&self) -> f64 {
        let (du, dv) = self.g.f.degrees();
        let rounding = gamma(12 * (du + dv) + 6);
        let on = |c: Vec<f64>| {
            let c: Vec<f64> = c.into_iter().map(f64::abs).collect();
            eval1(&c, self.at)
        };
        let size = if self.horizontal {
            (0..=du).map(|i| on(row(&self.g.f, i))).fold(0.0, f64::max)
        } else {
            (0..=dv)
                .map(|j| on(column(&self.g.f, j)))
                .fold(0.0, f64::max)
        };
        up(self.g.err + rounding * size)
    }

    /// The field's sign midway between `a` and `b` on the segment, where it is past
    /// [`Self::error`].
    fn sign(&self, a: f64, b: f64) -> Option<bool> {
        let x = eval1(self.e, 0.5 * (a + b));
        (x.abs() > self.error()).then_some(x > 0.0)
    }

    /// What the roots `places` within the window of the segment's `end` come to, from the end
    /// inward, `next` the root after them (or the other end), `grid` the sign the end's grid
    /// point has, and `odd` whether an odd number of them is kept as crossings.
    ///
    /// Between two of them the field has one sign, read midway past [`Self::error`]; the
    /// crossings are where it changes, from the grid point's sign on. A stretch whose sign is
    /// not that of the segment past the window holds the curve that is lost with its roots: it
    /// is dropped where [`Self::keeps_sign`] proves it within the coincidence of the line. So
    /// is the stretch between the end and the first of them: the curve that leaves by that root
    /// comes back across the line through the end. A window with one root is not asked: its
    /// crossing is moved along the edge by the window at most, and no more is proved of it.
    fn window(&self, [end, next]: [f64; 2], places: &[f64], grid: bool, odd: bool) -> Window {
        let past = grid != odd;
        let (mut crossed, mut now) = (Vec::new(), grid);
        let (mut sure, mut within) = (true, true);
        let mut from = end;
        for &x in places {
            if x != from {
                let read = self.sign(from, x);
                sure &= read.is_some();
                if read != Some(past) {
                    within &= self.keeps_sign(past, [from.min(x), from.max(x)]);
                }
                if let Some(s) = read.filter(|s| *s != now) {
                    crossed.push(from);
                    now = s;
                }
            }
            from = x;
        }
        match self.sign(from, next) {
            Some(s) if s != now => {
                crossed.push(from);
                now = s;
            }
            Some(_) => {}
            None => sure = false,
        }
        if within {
            Window::Dropped
        } else if sure && now == past {
            Window::Crossed(crossed)
        } else {
            Window::Unproved
        }
    }

    /// The most pieces [`Self::keeps_sign`] reads: past them the stretch is not proved.
    const PIECES: usize = 64;

    /// Whether the stretch `[a, b]` of the segment hides no curve: each piece of it, halved
    /// down to the window, either has the sign `positive` past the field's error, or has
    /// every zero near it within the coincidence of the line. The second: the field is at most
    /// `d` past zero to the other sign on the piece, and leaves the line at a rate signed and
    /// at least `m` all over the strip of that width beside it, so it is back at zero within
    /// `d / m`. An empty stretch hides none.
    ///
    /// The error is [`Self::error`]: on a side of the square, exact but for the restriction.
    fn keeps_sign(&self, positive: bool, [a, b]: [f64; 2]) -> bool {
        if a >= b {
            return true;
        }
        let (du, dv) = self.g.f.degrees();
        let rounding = gamma(12 * (du + dv) + 6);
        let abs = |c: Vec<f64>| -> Vec<f64> { c.into_iter().map(f64::abs).collect() };
        // The coefficients across the line, one list per coefficient along it.
        let across = |g: &Bounded| -> Vec<Vec<f64>> {
            let (du, dv) = g.f.degrees();
            if self.horizontal {
                (0..=du).map(|i| row(&g.f, i)).collect()
            } else {
                (0..=dv).map(|j| column(&g.f, j)).collect()
            }
        };
        let err = self.error();
        // The rate off the line over the strip: its least and greatest coefficients along it.
        let rate = if self.horizontal {
            self.g.deriv_v()
        } else {
            self.g.deriv_u()
        };
        let (c0, c1) = (
            (self.at - self.reach).max(0.0),
            (self.at + self.reach).min(1.0),
        );
        let (mut low, mut high, mut most) = (Vec::new(), Vec::new(), 0.0_f64);
        for c in across(&rate) {
            let strip = restrict1(&c, c0, c1);
            low.push(strip.iter().copied().fold(f64::INFINITY, f64::min));
            high.push(strip.iter().copied().fold(f64::NEG_INFINITY, f64::max));
            most = restrict1(&abs(c), c0, c1).into_iter().fold(most, f64::max);
        }
        let rate_err = up(rate.err + rounding * most);
        let least = |x0: f64, x1: f64| {
            let [ga, gb] = self.along;
            let on = |c: &[f64]| restrict1(c, lerp(ga, gb, x0), lerp(ga, gb, x1));
            let up_by = on(&low).into_iter().fold(f64::INFINITY, f64::min);
            let down_by = on(&high).into_iter().fold(f64::NEG_INFINITY, f64::max);
            up_by.max(-down_by) - rate_err
        };
        let mut pieces = vec![(a, b)];
        let mut read = 0;
        while let Some((x0, x1)) = pieces.pop() {
            read += 1;
            if read > Self::PIECES {
                return false;
            }
            let mut p = restrict1(self.e, x0, x1);
            if !positive {
                for x in &mut p {
                    *x = -*x;
                }
            }
            let lo = p.iter().copied().fold(f64::INFINITY, f64::min);
            if lo > err {
                continue;
            }
            let past = up((-lo).max(0.0) + err);
            let m = least(x0, x1);
            if m > 0.0 && (Ivl::from(m) * Ivl::from(self.reach)).lo >= past {
                continue;
            }
            let other = |x: Option<&f64>| x.is_some_and(|x| *x < -err);
            if other(p.first()) || other(p.last()) || x1 - x0 <= self.w {
                return false;
            }
            let mid = 0.5 * (x0 + x1);
            pieces.push((mid, x1));
            pieces.push((x0, mid));
        }
        true
    }
}

/// Whether the polynomial `e` (Bernstein coefficients over the unit segment, each within
/// `err`) has the sign opposite to `positive`, past its rounding, at one of its degree's equal
/// steps strictly between `a` and `b`, a stretch longer than `w` it has no kept root in. That
/// none is found proves nothing of the stretch: [`EdgeLine::keeps_sign`] does.
fn turns_between(e: &[f64], positive: bool, a: f64, b: f64, w: f64, err: f64) -> bool {
    let n = e.len().saturating_sub(1);
    b - a > w
        && (1..n).any(|k| {
            #[allow(clippy::cast_precision_loss)]
            let x = eval1(e, lerp(a, b, k as f64 / n as f64));
            if positive {
                x < -4.0 * err
            } else {
                x > 4.0 * err
            }
        })
}

// ---------------------------------------------------------------------------------------
// Assembly.

/// Which squares failed in an assembly pass (to split: graph squares, then node
/// squares), else the arcs; or a node group refused where it lies (its box).
enum Assembled {
    /// The arcs, their ports, and the node groups on the cell's inner edges left to the
    /// floor join ([`CellOut::joins`]).
    Arcs(Vec<ArcOut>, BTreeMap<PortKey, Port>, Vec<Join>),
    Failed(Vec<usize>, Vec<usize>),
    Refused(Extent3d),
}

/// What [`Cell::node_arcs`] reads, or the box of a group it refuses.
type NodeArcs = Result<NodeRead, Extent3d>;

/// What [`Cell::node_arcs`] read of a cell's node groups.
#[derive(Default)]
struct NodeRead {
    /// The graph squares to split (a ring's, [`Cell::ring`]).
    split: Vec<usize>,
    /// The node squares to split.
    failed: Vec<usize>,
    /// The groups on the cell's inner edges left to the floor join ([`CellOut::joins`]).
    joins: Vec<Join>,
}

/// The `line` of a node's port key: no grid line has it.
const NODE_LINE: u64 = u64::MAX;

/// The graph squares one assembly read, for the rings of node groups ([`Cell::ring`]).
struct GraphRead<'g> {
    squares: &'g [(Square, bool)],
    boxes: &'g [Option<Extent3d>],
    /// Each square's arcs: their positions in the assembly's arcs.
    arcs: &'g [std::ops::Range<usize>],
}

/// A node group's ring ([`Cell::ring`]).
enum Ring {
    /// The graph squares that make it.
    Read(Vec<usize>),
    /// Touching graph squares larger than the group's squares, to split first.
    Split(Vec<usize>),
    /// No touching graph square holds an arc.
    Empty,
    /// A touching square is already another group's.
    Refused,
}

/// Drops the arcs of the graph squares `taken` into node groups' rings, and the ports only
/// they ended at.
fn drop_ring_arcs(
    taken: &[usize],
    read: &GraphRead<'_>,
    arcs: &mut Vec<ArcOut>,
    ports: &mut BTreeMap<PortKey, Port>,
) {
    let mut gone = vec![false; arcs.len()];
    for r in taken.iter().filter_map(|&k| read.arcs.get(k)) {
        for g in gone.iter_mut().take(r.end).skip(r.start) {
            *g = true;
        }
    }
    let mut keys: Vec<PortKey> = Vec::new();
    let mut at = 0;
    arcs.retain(|a| {
        let keep = !gone.get(at).copied().unwrap_or(false);
        at += 1;
        if !keep {
            keys.extend(a.ports);
        }
        keep
    });
    let used: BTreeSet<PortKey> = arcs.iter().flat_map(|a| a.ports).collect();
    for k in keys {
        if !used.contains(&k) {
            ports.remove(&k);
        }
    }
}

impl<R: Rules> Cell<'_, R> {
    /// The cut points of each grid line: every graph and node square's corners on it.
    fn cuts<'q>(squares: impl Iterator<Item = &'q Square>) -> BTreeMap<(bool, u64), Vec<u64>> {
        let mut cuts: BTreeMap<(bool, u64), Vec<u64>> = BTreeMap::new();
        for q in squares {
            let [s0, s1, t0, t1] = q.grid();
            for t in [t0, t1] {
                cuts.entry((true, t)).or_default().extend([s0, s1]);
            }
            for s in [s0, s1] {
                cuts.entry((false, s)).or_default().extend([t0, t1]);
            }
        }
        for v in cuts.values_mut() {
            v.sort_unstable();
            v.dedup();
        }
        cuts
    }

    /// The crossings of one square's edge `[a, b]` on `line`, in order along it; `small` as
    /// [`Self::segment`] takes it.
    fn edge(
        &self,
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
        horizontal: bool,
        [line, a, b]: [u64; 3],
        small: bool,
    ) -> Option<Vec<Crossing>> {
        let points = cuts.get(&(horizontal, line))?;
        // `points` is sorted and deduplicated ([`Self::cuts`]): the stops strictly inside
        // `(a, b)` are one run of it, found by two binary searches, not a scan of the line.
        let lo = points.partition_point(|&x| x <= a);
        let hi = points.partition_point(|&x| x < b).max(lo);
        let inner = points.get(lo..hi)?;
        let mut stops: Vec<u64> = Vec::with_capacity(inner.len() + 2);
        stops.push(a);
        stops.extend_from_slice(inner);
        stops.push(b);
        let mut out = Vec::new();
        for w in stops.windows(2) {
            let (&x, &y) = (w.first()?, w.last()?);
            let found = self.segment(memo, horizontal, [line, x, y], small)?;
            let c = line as f64 / SCALE;
            for (index, along) in found.into_iter().enumerate() {
                out.push(Crossing {
                    key: PortKey {
                        cell: self.id,
                        horizontal,
                        line,
                        a: x,
                        b: y,
                        index,
                    },
                    along,
                    st: if horizontal { [along, c] } else { [c, along] },
                });
            }
        }
        Some(out)
    }

    /// Every graph and node square's arcs, or the squares that failed.
    fn assemble(
        &self,
        graph: &[(Square, bool)],
        boxes: &[Option<Extent3d>],
        nodes: &[(Square, Extent3d)],
        memo: &mut Memo,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Assembled, Halt<R::Error>> {
        let cuts = Self::cuts(
            graph
                .iter()
                .map(|(q, _)| q)
                .chain(nodes.iter().map(|(q, _)| q)),
        );
        memo.set_nodes(nodes);
        let mut arcs = Vec::new();
        let mut failed = Vec::new();
        let mut ports = BTreeMap::new();
        let mut spans = Vec::with_capacity(graph.len());
        for (k, (q, over_s)) in graph.iter().enumerate() {
            let start = arcs.len();
            let small = match boxes.get(k) {
                Some(Some(b)) => diagonal(b),
                _ => self.size(q),
            } <= 0.5 * self.tol;
            match self.square_arcs(q, *over_s, small, memo, &cuts) {
                Some(found) => {
                    for a in &found {
                        for (key, uv) in a
                            .ports
                            .iter()
                            .zip([a.verts.first().map(|v| v.0), a.verts.last().map(|v| v.0)])
                        {
                            if let Some(uv) = uv {
                                ports.insert(*key, (uv, self.slack(key, uv), self.span(key)));
                            }
                        }
                    }
                    arcs.extend(found);
                }
                None => failed.push(k),
            }
            spans.push(start..arcs.len());
        }
        let read = GraphRead {
            squares: graph,
            boxes,
            arcs: &spans,
        };
        let NodeRead {
            split: ring_failed,
            failed: failed_nodes,
            joins,
        } = match self.node_arcs(
            nodes, &read, memo, &cuts, &mut arcs, &mut ports, budget, stop,
        )? {
            Ok(f) => f,
            Err(b) => return Ok(Assembled::Refused(b)),
        };
        if !ring_failed.is_empty() {
            failed.extend(ring_failed);
            failed.sort_unstable();
            failed.dedup();
        }
        Ok(if failed.is_empty() && failed_nodes.is_empty() {
            Assembled::Arcs(arcs, ports, joins)
        } else {
            Assembled::Failed(failed, failed_nodes)
        })
    }

    /// The arcs of the node squares (module docs): the squares whose boxes meet are one
    /// node; each crossing of the group's outer edges is joined to the node by a chord,
    /// both ends within the group's box of the zero set. A group wider than the tolerance
    /// by more than its rounding floor on both sides ([`Square::floor_span`]) is refused
    /// unless the rules prove its node ([`Rules::wide_node`], row PF2513); one with
    /// crossings inside it but none out is refused; the squares whose edges have no
    /// crossings decided are returned to split (the second list; the first holds graph
    /// squares to split, [`Self::ring`]).
    ///
    /// A group whose edges read no crossing at all is dropped only where its field is
    /// proved clear of the exact zeros ([`Self::clear_of_zeros`]). Otherwise its edges lie
    /// within the field's rounding of the node (row PF2516: a knot beside the node leaves
    /// the node inside a square's edge, where `g` is below the cell's rounding and every
    /// edge reads none), and its crossings are read one ring of graph squares out
    /// ([`Self::ring`]). So is a group that reads some crossings but leaves an outer edge
    /// undecided ([`Self::undecided`]) where its node is proved ([`Self::proved_node`], row
    /// PF2621: a node within rounding of one edge reads no crossing there but two on the
    /// other, which joined two of its four branches).
    fn node_arcs(
        &self,
        nodes: &[(Square, Extent3d)],
        read: &GraphRead<'_>,
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
        arcs: &mut Vec<ArcOut>,
        ports: &mut BTreeMap<PortKey, Port>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<NodeArcs, Halt<R::Error>> {
        let mut failed = Vec::new();
        let mut crossings: Vec<Vec<Crossing>> = Vec::with_capacity(nodes.len());
        let shared = if self.rules.reads_shared_edges() {
            BTreeSet::new()
        } else {
            shared_edges(nodes)
        };
        for (k, (q, _)) in nodes.iter().enumerate() {
            if let Some(found) = self.square_crossings(q, memo, cuts, &shared) {
                crossings.push(found);
            } else {
                failed.push(k);
                crossings.push(Vec::new());
            }
        }
        if !failed.is_empty() {
            return Ok(Ok(NodeRead {
                failed,
                ..NodeRead::default()
            }));
        }
        let mut split = Vec::new();
        let mut joins = Vec::new();
        // The graph squares taken into a group's ring, and their arcs, dropped at the end.
        let mut taken: Vec<usize> = Vec::new();
        let boxes: Vec<Extent3d> = nodes.iter().map(|n| n.1).collect();
        for members in box_groups(&boxes, 0.0) {
            let Some(&g) = members.first() else {
                continue;
            };
            let Some(bbox) = members
                .iter()
                .filter_map(|&k| nodes.get(k).map(|n| n.1))
                .reduce(Extent3d::union)
            else {
                continue;
            };
            let mut err = diagonal(&bbox);
            // A group of saddle squares wider than the tolerance: the field's rounding
            // leaves the squares near a tangent node signless over its floor, about
            // `sqrt(rounding / |lambda|)` (research 73 §26.2 decision 7), which can pass the
            // coincidence. The node lies inside the group's box, so its chords are within
            // `err` of the zero set: taken while the group is within the tolerance and the
            // floor on both sides, the floor inside each square, the arcs stating `err`
            // (the caller judges them by its bar and takes them by the pin's span test,
            // `Owed::TangentContact`, row `PT13f`). Branches that pass each other wider
            // than that (a near miss) stay refused.
            let floor = members
                .iter()
                .map(|&k| {
                    nodes
                        .get(k)
                        .and_then(|(q, b)| q.floor_span(b, self.sides(q)))
                })
                .try_fold(0.0_f64, |m, s| s.map(|s| m.max(s)));
            // A group wider than that whose node the rules prove, a common tangency inside
            // the group's box at which the two surfaces cross (row PF2513: a weak saddle on
            // the rim, 26766's outer round and fillet tangent at their shared corner, where
            // the field's rounding leaves the node squares signless eight squares along the
            // rim): the node is that point, every chord from the group's edges to it lies in
            // the box, so within `err` of the zero set as before. Decided from the group's
            // width before any arc is made; any other wide group stays refused.
            let too_wide =
                |err: f64| err > self.tol && floor.is_none_or(|f| err > self.tol + 2.0 * f);
            let wide = too_wide(err);
            let mut proved = None;
            if wide {
                let uv = members
                    .iter()
                    .filter_map(|&k| nodes.get(k).and_then(|(q, _)| self.square_uv(q)))
                    .reduce(Extent2d::union)
                    .unwrap_or(self.uv);
                proved = self.rules.wide_node(self, &uv, &bbox, budget, stop)?;
                if proved.is_none() {
                    return Ok(Err(bbox));
                }
            }
            // A crossing seen from two squares of the group is inside it.
            let mut seen: BTreeMap<PortKey, (usize, Crossing)> = BTreeMap::new();
            for &k in &members {
                for c in crossings.get(k).into_iter().flatten() {
                    seen.entry(c.key).or_insert((0, *c)).0 += 1;
                }
            }
            // What a segment of the group's edges taken unproved may hide (row PF7363) lies in
            // the group's squares or in the graph squares that take the segment with them. The
            // node and the group's crossings lie in the box of both, so every point of a piece
            // lost there is within its diagonal of each of them.
            let beside = self.beside(&members, nodes, read, memo);
            let footprint = |b: Extent3d| {
                beside.map_or((b, 0.0), |(x, more)| (x.map_or(b, |x| b.union(x)), more))
            };
            let with_beside = |b: Extent3d| {
                let (b, more) = footprint(b);
                if more > 0.0 {
                    up(diagonal(&b) + more)
                } else {
                    diagonal(&b)
                }
            };
            let mut ring_uv = None;
            let mut reached = bbox;
            let blind = seen.is_empty();
            let group: Vec<&Square> = members
                .iter()
                .filter_map(|&k| nodes.get(k).map(|n| &n.0))
                .collect();
            // A group whose own edges read crossings but leave some undecided takes its ring,
            // splitting the squares beside it first where they are larger, only where its
            // field proves one non-degenerate saddle in its box ([`Self::proved_node`]): the
            // node is then inside, and its branches cross the ring. A tangent band or sliver
            // proves none, and the group's own read stands, as it is judged by its width (row
            // PF2621). So does a wide group: its node is the rules' ([`Rules::wide_node`]),
            // and a ring around it, split to its squares' size, would only join it as more
            // node squares, the group growing past the tolerance square by square
            // (`tangent::crossing_nodes_are_traced_through`, a tangent crossing node).
            let met: Vec<[f64; 2]> = seen.values().map(|v| v.1.st).collect();
            let undecided = !blind
                && !wide
                && self.undecided(&group, memo, cuts, &met)
                && self.proved_node(&group);
            if blind || undecided {
                // Proved clear: nothing to join.
                if blind
                    && members
                        .iter()
                        .all(|&k| nodes.get(k).is_some_and(|(q, _)| self.clear_of_zeros(q)))
                {
                    continue;
                }
                // A blind group of saddle squares holds no arc: a saddle's zero set has no loop,
                // and every edge an arc could leave by was read, but the ones inside the group.
                // By a node, though, its branches may pass just outside it: whether the node
                // is held by another group, of this cell or the next, is judged once every
                // cell is linked ([`CellOut::joins`]).
                if blind && !self.rules.reads_shared_edges() {
                    let uv = members
                        .iter()
                        .filter_map(|&k| nodes.get(k).and_then(|(q, _)| self.square_uv(q)))
                        .reduce(Extent2d::union)
                        .unwrap_or(self.uv);
                    if self.rules.node_beside(&uv, &bbox) {
                        let (bbox, more) = footprint(bbox);
                        joins.push(Join { uv, bbox, more });
                    }
                    continue;
                }
                // On the cell's edge the group's ring is cut by it (row PF2528). On an inner
                // edge (a knot line) its other half is the next cell's squares, which this
                // cell cannot read: the group is left to the floor join, which places a node
                // only inside a square proved a saddle about it, one node at most there
                // ([`CellOut::joins`], row PF2415; 26766's wall crossing, its node on the
                // fillet's `v = 5` knot line, `node_join::field_path_crossings_are_bounded_away_from_their_proved_node`),
                // and refuses it where no floor joins one. On the rim the ring is read as
                // inside, cut by the rim as the pin's crossing box is clamped to its cell
                // (`trace2d::crossing`), whose branches leave by the roots on the box's
                // edges; where no square beside the group holds an arc, nothing of the zero
                // set inside the extent leaves the group's box (its inner edges read no
                // crossing), so its branches leave by the rim, within the box: the pin's
                // crossing with no ends, which it drops (22186's free caps, the round's
                // corners on the opening).
                let end = 1_u64 << MAX_LEVEL;
                let mut sides = [false; 4];
                for &k in &members {
                    if let Some((q, _)) = nodes.get(k) {
                        let [s0, s1, t0, t1] = q.grid();
                        for (side, on) in
                            sides
                                .iter_mut()
                                .zip([s0 == 0, s1 == end, t0 == 0, t1 == end])
                        {
                            *side |= on;
                        }
                    }
                }
                let rim = |k: usize| self.rim.get(k) == Some(&true);
                if blind && (0..4).any(|k| sides.get(k) == Some(&true) && !rim(k)) {
                    let uv = members
                        .iter()
                        .filter_map(|&k| nodes.get(k).and_then(|(q, _)| self.square_uv(q)))
                        .reduce(Extent2d::union);
                    let Some(uv) = uv else {
                        return Ok(Err(bbox));
                    };
                    let (bbox, more) = footprint(bbox);
                    joins.push(Join { uv, bbox, more });
                    continue;
                }
                let rimmed = sides.contains(&true);
                // A wide group's ring is read at the size its squares are (row PF3803): its
                // node is the rules' and its chords are judged by the grown box, so splitting
                // the ring would only join it as more node squares, the group growing square
                // by square past the tolerance, as above (a tangent run along the rim, left
                // signless by the field's rounding, grew from 1536 node squares to 13024
                // through 127 re-assemblies of its cell, case 1207 under `Proofs::Sample`).
                match Self::ring(&members, nodes, read, &taken, proved.is_some()) {
                    Ring::Split(ks) => {
                        split.extend(ks);
                        continue;
                    }
                    // The curves lost are within that box: only one within the tolerance is
                    // dropped, no rounding floor added to it.
                    Ring::Empty if blind && rimmed && with_beside(bbox) <= self.tol => {
                        continue;
                    }
                    Ring::Empty | Ring::Refused if blind => return Ok(Err(bbox)),
                    // No ring to read: the proved node's own read stands.
                    Ring::Empty | Ring::Refused => {}
                    Ring::Read(ring) => {
                        let mut grown = bbox;
                        for &k in &ring {
                            let (Some((q, _)), Some(Some(b))) =
                                (read.squares.get(k), read.boxes.get(k))
                            else {
                                return Ok(Err(bbox));
                            };
                            let Some(found) =
                                self.square_crossings(q, memo, cuts, &BTreeSet::new())
                            else {
                                return Ok(Err(bbox));
                            };
                            for c in found {
                                seen.entry(c.key).or_insert((0, c)).0 += 1;
                            }
                            grown = grown.union(*b);
                            ring_uv = self
                                .square_uv(q)
                                .map(|r| ring_uv.map_or(r, |u: Extent2d| u.union(r)));
                        }
                        // The chords now run across the ring: judged by the grown box as
                        // the group is by its own above, and taken past that as the wide
                        // group is, where the rules prove its node in that box (rows PF2513,
                        // PF7503: Viviani's 1000 mm out, whose group is within the tolerance
                        // and its ring not): its chords lie in the grown box, `err` its
                        // diagonal.
                        err = diagonal(&grown);
                        if proved.is_none() && too_wide(err) {
                            let uv = ring_uv.unwrap_or(self.uv);
                            proved = self.rules.wide_node(self, &uv, &grown, budget, stop)?;
                            if proved.is_none() {
                                return Ok(Err(grown));
                            }
                        }
                        reached = grown;
                        taken.extend(ring);
                    }
                }
            }
            // Within the tolerance of the node and of each crossing, a lost piece is within the
            // coincidence of the answer; past it the chords' bound holds it.
            let held = with_beside(reached);
            if beside.is_some() && held > self.tol {
                err = err.max(held);
            }
            let outer: Vec<Crossing> = seen
                .values()
                .filter(|(n, _)| *n == 1)
                .map(|(_, c)| *c)
                .collect();
            if outer.is_empty() {
                return Ok(Err(bbox));
            }
            let Some((first, _)) = nodes.get(g) else {
                continue;
            };
            let [s0, s1, t0, t1] = first.grid().map(|x| x as f64 / SCALE);
            let mut st = [0.5 * (s0 + s1), 0.5 * (t0 + t1)];
            // A group on the rim has its node on the rim (inside the group's box, so within
            // `err` of the zero set as well), where its branches end ([`link`]).
            for &k in &members {
                let Some((q, _)) = nodes.get(k) else { continue };
                let on = self.on_rim(q.grid());
                for (side, (axis, value)) in [(0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0)]
                    .into_iter()
                    .enumerate()
                {
                    if on.get(side) == Some(&true)
                        && let Some(x) = st.get_mut(axis)
                    {
                        *x = value;
                    }
                }
            }
            let at = proved.map_or_else(|| self.uv_at(st), |(at, _)| at);
            // A proved node's place may lie past the box by its rounding.
            let err = proved.map_or(err, |(_, past)| up(err + past));
            let key = PortKey {
                cell: self.id,
                horizontal: false,
                line: NODE_LINE,
                a: first.i,
                b: first.j,
                index: first.level as usize,
            };
            let reach = members
                .iter()
                .filter_map(|&k| nodes.get(k).and_then(|(q, _)| self.square_uv(q)))
                .chain(ring_uv)
                .reduce(Extent2d::union)
                .map_or(0.0, |r| r.x_length().max(r.y_length()));
            // The node's floor in uv along each axis, for [`link`]: two crossings nearer
            // together than it are not told apart from one point of the node.
            let [ju, jv] = self.j;
            let in_uv = |j: f64| floor.filter(|_| j > 0.0).map_or(f64::INFINITY, |f| f / j);
            ports.insert(key, (at, reach, [in_uv(ju), in_uv(jv)]));
            for c in outer {
                let uv = self.uv_at(c.st);
                ports.insert(c.key, (uv, self.slack(&c.key, uv), self.span(&c.key)));
                arcs.push(ArcOut {
                    verts: vec![(uv, err), (at, err)],
                    ports: [c.key, key],
                    sag: 0.0,
                    net: chord_net(uv, at, self.d2),
                    d2: self.d2,
                    cell: self.uv,
                });
            }
        }
        if !split.is_empty() {
            return Ok(Ok(NodeRead {
                split,
                failed,
                ..NodeRead::default()
            }));
        }
        if !taken.is_empty() {
            drop_ring_arcs(&taken, read, arcs, ports);
        }
        Ok(Ok(NodeRead {
            failed,
            joins,
            ..NodeRead::default()
        }))
    }

    /// The box of the graph squares that share with the node squares `members` a segment not
    /// proved to hide no curve ([`Memo::unproved`]), and the largest size of those with no box,
    /// or `None` where no square does. Such a
    /// square takes the segment only where its own box is within half the tolerance.
    fn beside(
        &self,
        members: &[usize],
        nodes: &[(Square, Extent3d)],
        read: &GraphRead<'_>,
        memo: &Memo,
    ) -> Option<(Option<Extent3d>, f64)> {
        let on = |[s0, s1, t0, t1]: [u64; 4], key: &(bool, u64, u64, u64)| {
            let &(horizontal, line, a, b) = key;
            if horizontal {
                (line == t0 || line == t1) && s0 <= a && b <= s1
            } else {
                (line == s0 || line == s1) && t0 <= a && b <= t1
            }
        };
        let shared: Vec<_> = memo
            .unproved
            .iter()
            .filter(|key| {
                members
                    .iter()
                    .filter_map(|&k| nodes.get(k))
                    .any(|(q, _)| on(q.grid(), key))
            })
            .collect();
        let mut found = None;
        for (k, (q, _)) in read.squares.iter().enumerate() {
            if !shared.iter().any(|key| on(q.grid(), key)) {
                continue;
            }
            let (all, more) = found.get_or_insert((None::<Extent3d>, 0.0_f64));
            match read.boxes.get(k) {
                Some(&Some(b)) => *all = Some(all.map_or(b, |x| x.union(b))),
                _ => *more = more.max(self.size(q)),
            }
        }
        found
    }

    /// The crossings of a node square's four edges, or `None` where one is not decided.
    fn square_crossings(
        &self,
        q: &Square,
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
        shared: &BTreeSet<EdgeSpan>,
    ) -> Option<Vec<Crossing>> {
        let [s0, s1, t0, t1] = q.grid();
        // An edge on the rim whose crossings are not decided (the node on it, a double
        // zero there) has none taken: a branch that leaves through it ends at the node,
        // which is on the rim within the group's box. So does a section that leaves the edge
        // and comes back to it: the square is within half the tolerance, and a group that
        // reads no crossing at all is dropped only within the tolerance ([`Self::node_arcs`]).
        let on = self.on_rim([s0, s1, t0, t1]);
        let or_rim = |e: Option<Vec<Crossing>>, k: usize| match e {
            None if on.get(k) == Some(&true) => Some(Vec::new()),
            e => e,
        };
        let mut read = |(h, line, a, b): EdgeSpan, k: usize| {
            if shared.contains(&(h, line, a, b)) {
                return Some(Vec::new());
            }
            or_rim(self.edge(memo, cuts, h, [line, a, b], true), k)
        };
        let found = [
            read((true, t0, s0, s1), 2)?,
            read((true, t1, s0, s1), 3)?,
            read((false, s0, t0, t1), 0)?,
            read((false, s1, t0, t1), 1)?,
        ];
        Some(found.into_iter().flatten().collect())
    }

    /// Whether the exact field has no zero over the square: its field signed past the
    /// rules' exact bound ([`super::field::signed_past`]; strictly signed where the rules
    /// carry no weight power).
    fn clear_of_zeros(&self, q: &Square) -> bool {
        match &q.wk {
            Some(wk) => super::field::signed_past(&q.g, wk, self.rules.exact()),
            None => strict_sign(&q.g).is_some(),
        }
    }

    /// Whether the field of a node group has, proved, exactly one critical point in the
    /// group's box and that point is a non-degenerate saddle, a node of the zero set (row
    /// PF2621, ruled 12-10): Krawczyk's test on `grad g = 0` over the box ([`saddle_in`]),
    /// with the Hessian's determinant proved negative over the whole box. A tangent band or
    /// sliver has `grad g` near zero along a curve and a Hessian not proved non-degenerate
    /// there, so it fails, as does a node outside the box, or a group too small for the
    /// rounding of its field: decided from the group as it is, before any square is split.
    ///
    /// The box is the members' bounding box in the grid, and `g` the field made again over
    /// the box's own net about its middle ([`Rules::about`], as a saddle square's is), so its
    /// rounding is of the box's size: the members' own fields may be the cell's, whose
    /// gradient's rounding at a node-size square can pass the Newton step many times over,
    /// or each remade about its own square (two polynomials). Its partials over the box are
    /// bounded by their Bernstein coefficients, its gradient at the middle by de Casteljau
    /// ([`point`]). Rules that cannot remake a field (a quotient off a pole or a rim, a
    /// field settled on a flat edge) prove nothing. One more net, only for an undecided
    /// group ([`Self::undecided`]).
    fn proved_node(&self, group: &[&Square]) -> bool {
        let Some([s0, s1, t0, t1]) =
            group
                .iter()
                .map(|q| q.grid())
                .reduce(|[a0, a1, b0, b1], [c0, c1, d0, d1]| {
                    [a0.min(c0), a1.max(c1), b0.min(d0), b1.max(d1)]
                })
        else {
            return false;
        };
        let [s0, s1, t0, t1] = [s0, s1, t0, t1].map(|x| x as f64 / SCALE);
        let Some(Remade { g, .. }) =
            Extent2d::from_bounds(self.u_at(s0), self.v_at(t0), self.u_at(s1), self.v_at(t1))
                .and_then(|uv| self.rules.about(self, &uv))
        else {
            return false;
        };
        let (gs, gt) = (g.deriv_u(), g.deriv_v());
        let hess = [
            range(&gs.deriv_u()),
            range(&gs.deriv_v()),
            range(&gt.deriv_v()),
        ];
        let grad = [point(&gs, [0.5, 0.5]), point(&gt, [0.5, 0.5])];
        saddle_in(hess, grad)
    }

    /// Whether the exact field is proved signed on the segment `[a, b]` of the grid line
    /// `line` (grid units), an edge of square `q`: the square's own field restricted to it,
    /// against the rules' exact bound ([`Self::clear_of_zeros`] on one edge), its
    /// restriction's rounding counted.
    fn segment_clear(&self, q: &Square, horizontal: bool, [line, a, b]: [u64; 3]) -> bool {
        let [s0, s1, t0, t1] = q.grid();
        let (hs, ht) = ((s1 - s0) as f64, (t1 - t0) as f64);
        let (c, x0, x1) = if horizontal {
            (
                (line - t0) as f64 / ht,
                (a - s0) as f64 / hs,
                (b - s0) as f64 / hs,
            )
        } else {
            (
                (line - s0) as f64 / hs,
                (a - t0) as f64 / ht,
                (b - t0) as f64 / ht,
            )
        };
        // The least and greatest coefficient of `p` on the segment, widened by its
        // rounding: `[lo, hi]` holds every value of its exact restriction.
        let range = |p: &Bounded| -> [f64; 2] {
            let full = if horizontal {
                at_second(&p.f, c)
            } else {
                at_first(&p.f, c)
            };
            let e = restrict1(&full, x0, x1);
            let (du, dv) = p.f.degrees();
            let err = casteljau_err(p, 2 * (du + dv));
            let lo = e.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            [
                (Ivl::from(lo) - Ivl::from(err)).lo,
                (Ivl::from(hi) + Ivl::from(err)).hi,
            ]
        };
        // The exact field lies between `g - exact wk` and `g + exact wk` on the segment.
        if let Some(wk) = &q.wk {
            let c = self.rules.exact();
            match (q.g.add_scaled(wk, -c), q.g.add_scaled(wk, c)) {
                (Ok(below), Ok(above)) => range(&below)[0] > 0.0 || range(&above)[1] < 0.0,
                _ => false,
            }
        } else {
            let [lo, hi] = range(&q.g);
            lo > 0.0 || hi < 0.0
        }
    }

    /// Whether some outer edge of a node group reads no crossing where the exact field is
    /// not proved clear of zeros on it (row PF2621): a node within the field's rounding of
    /// the edge may leave its branches' crossings there unread, so the group's own edges
    /// need not give its branches. Which squares are cut where must not decide how many
    /// branches the node has: such a group reads its ring where its node is proved
    /// ([`Self::proved_node`], [`Self::node_arcs`]). An outer segment is an edge segment only
    /// one member has, off the rim (the rim rule, [`Self::square_crossings`]). One with an
    /// end at a crossing the group read (`read`, in the cell's unit square) is accounted
    /// for there: the zero set meets its line at that grid point (an exact saddle's zeros
    /// along grid lines, `tangent::an_exact_saddle_on_a_floor_meets_it_at_a_crossing_node`).
    fn undecided(
        &self,
        squares: &[&Square],
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
        read: &[[f64; 2]],
    ) -> bool {
        type Seg = (bool, u64, u64, u64);
        let mut segs: BTreeMap<Seg, (usize, usize, bool)> = BTreeMap::new();
        for (k, q) in squares.iter().enumerate() {
            let [s0, s1, t0, t1] = q.grid();
            let on = self.on_rim(q.grid());
            for (side, (horizontal, line, a, b)) in [
                (false, s0, t0, t1),
                (false, s1, t0, t1),
                (true, t0, s0, s1),
                (true, t1, s0, s1),
            ]
            .into_iter()
            .enumerate()
            {
                let rim = on.get(side) == Some(&true);
                let Some(points) = cuts.get(&(horizontal, line)) else {
                    continue;
                };
                let lo = points.partition_point(|&x| x <= a);
                let hi = points.partition_point(|&x| x < b).max(lo);
                let inner = points.get(lo..hi).unwrap_or_default();
                let stops: Vec<u64> = std::iter::once(a)
                    .chain(inner.iter().copied())
                    .chain(std::iter::once(b))
                    .collect();
                for w in stops.windows(2) {
                    if let [x, y] = *w {
                        segs.entry((horizontal, line, x, y))
                            .or_insert((0, k, rim))
                            .0 += 1;
                    }
                }
            }
        }
        let at_read = |horizontal: bool, line: u64, x: u64| {
            let (l, x) = (line as f64 / SCALE, x as f64 / SCALE);
            read.contains(&if horizontal { [x, l] } else { [l, x] })
        };
        segs.into_iter()
            .any(|((horizontal, line, a, b), (n, k, rim))| {
                n == 1
                    && !rim
                    && !at_read(horizontal, line, a)
                    && !at_read(horizontal, line, b)
                    && self
                        .segment(memo, horizontal, [line, a, b], true)
                        .is_some_and(|c| c.is_empty())
                    && squares
                        .get(k)
                        .is_some_and(|q| !self.segment_clear(q, horizontal, [line, a, b]))
            })
    }

    /// The ring of a node group whose own edges read no crossing (row PF2516), or leave one
    /// undecided around a proved node (row PF2621, [`Self::node_arcs`]): the graph
    /// squares that touch a member (by an edge or a corner) and hold arcs. Their crossings
    /// with the rest of the grid stand clear of the rounding the group's edges are within,
    /// as the pin's crossing box is sized to (`trace2d::crossing`, the box "wide enough that
    /// g on its edges stands clear of the rounding band its roots are found against"), and
    /// are the group's outer crossings; the ring's own arcs, read from that rounding, are
    /// dropped. A touching square larger than the group's smallest member is split first
    /// ([`Ring::Split`]), so the ring is no wider than the group's squares, unless `whole`
    /// (a wide group whose node the rules proved, row PF3803): then it is read as it is,
    /// the grown box stating its width. Empty where no
    /// square around holds arcs (inside, the branches have nowhere to leave by: refused; on
    /// the rim they leave by it, [`Self::node_arcs`]); refused where one is already another
    /// group's.
    fn ring(
        members: &[usize],
        nodes: &[(Square, Extent3d)],
        read: &GraphRead<'_>,
        taken: &[usize],
        whole: bool,
    ) -> Ring {
        let grids: Vec<[u64; 4]> = members
            .iter()
            .filter_map(|&k| nodes.get(k).map(|(q, _)| q.grid()))
            .collect();
        let Some(side) = members
            .iter()
            .filter_map(|&k| nodes.get(k).map(|(q, _)| q.side()))
            .min()
        else {
            return Ring::Refused;
        };
        let touches = |a: &[u64; 4], b: &[u64; 4]| {
            a[0] <= b[1] && b[0] <= a[1] && a[2] <= b[3] && b[2] <= a[3]
        };
        let (mut ring, mut split) = (Vec::new(), Vec::new());
        for (k, (q, _)) in read.squares.iter().enumerate() {
            let g = q.grid();
            if read.arcs.get(k).is_none_or(std::ops::Range::is_empty)
                || !grids.iter().any(|m| touches(m, &g))
            {
                continue;
            }
            if taken.contains(&k) {
                return Ring::Refused;
            }
            if q.side() > side && !whole {
                split.push(k);
            } else {
                ring.push(k);
            }
        }
        if !split.is_empty() {
            Ring::Split(split)
        } else if ring.is_empty() {
            Ring::Empty
        } else {
            Ring::Read(ring)
        }
    }

    /// How far the same crossing seen from the next piece may lie: twice the end window,
    /// in uv, plus rounding.
    /// The uv span of a port's edge segment along its line ([`Port`]).
    fn span(&self, key: &PortKey) -> [f64; 2] {
        let [a, b] = [key.a, key.b].map(|x| x as f64 / SCALE);
        if key.horizontal {
            [self.u_at(a), self.u_at(b)]
        } else {
            [self.v_at(a), self.v_at(b)]
        }
    }

    fn slack(&self, key: &PortKey, uv: Point2) -> f64 {
        let (jac, len) = if key.horizontal {
            (self.j.first().copied().unwrap_or(0.0), self.uv.x_length())
        } else {
            (self.j.get(1).copied().unwrap_or(0.0), self.uv.y_length())
        };
        let window = if jac > 0.0 {
            (0.5 * self.tol / jac).min(0.25 * len)
        } else {
            0.25 * len
        };
        window + 1e-12 * (1.0 + uv.x.abs() + uv.y.abs())
    }

    /// The arcs of one graph square (module docs), or `None` when its crossings do not
    /// make a graph (it is split). `small`: its box is within half the tolerance. Until it is, an
    /// edge shared with a node square is read only where it is proved ([`Memo::node_edges`]).
    fn square_arcs(
        &self,
        q: &Square,
        over_s: bool,
        small: bool,
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
    ) -> Option<Vec<ArcOut>> {
        let [s0, s1, t0, t1] = q.grid();
        let (h0, h1, v0, v1) = (
            self.edge(memo, cuts, true, [t0, s0, s1], small)?,
            self.edge(memo, cuts, true, [t1, s0, s1], small)?,
            self.edge(memo, cuts, false, [s0, t0, t1], small)?,
            self.edge(memo, cuts, false, [s1, t0, t1], small)?,
        );
        // The graph is read over `s` where `g_t` is strictly signed ([`Self::classify`]).
        // Where `g_s` is strictly signed too, a crossing on the bottom or top edge taken at a
        // corner of the square (a root within the window of the edge's end) lies so far from
        // the zero set along its column that its vertex misses half the bar, and read over
        // `t` every end meets it, the square is read over `t` (PF3655): a curve within the
        // coincidence of a knot line or a cell side all along it, a graph over `s` so steep
        // that its crossing of the rim, taken at the line's end, has its column's root at
        // the far end of the square. Decided from the square's crossings and bounds before
        // any arc is traced; the zero set is the same either way.
        // perf: the bend over `s` is computed again here only where such a corner crossing
        // exists, and over `t` only where that one misses (PF3655).
        let over_s = if over_s && strict_sign(&q.g.deriv_u()).is_some() {
            let at_corner: Vec<Crossing> = h0
                .iter()
                .chain(&h1)
                .filter(|c| q.at_corner(c.st))
                .copied()
                .collect();
            let target = 0.5 * self.bar;
            let flip = !at_corner.is_empty() && self.ends_bound(q, true, &at_corner) > target && {
                let ends = [h0.as_slice(), h1.as_slice(), v0.as_slice(), v1.as_slice()].concat();
                self.ends_bound(q, false, &ends) <= target
            };
            !flip
        } else {
            over_s
        };
        // Bottom, top, left, right in the graph's orientation: bottom and top are the edges
        // at the low and high end of the root's parameter.
        let (bottom, top, left, right) = if over_s {
            (h0, h1, v0, v1)
        } else {
            (v0, v1, h0, h1)
        };
        if left.len() > 1 || right.len() > 1 {
            return None;
        }
        let mut events: Vec<Crossing> = bottom.into_iter().chain(top).collect();
        events.sort_by(|x, y| x.along.total_cmp(&y.along));
        // Two crossings of bottom and top at one place where the sweep would pair one of
        // them with a crossing before them: which one the order gives is not read from the
        // places, so not a graph that the sweep can read. Where the sweep pairs the two with
        // each other (an even count before them, the left edge's crossing counted), they
        // are one arc's ends whatever their order: an arc the graph runs along within the
        // window its crossings are taken at an edge's end in (row PF1214: a crossing that
        // runs tangent to the rim of the traced extent, both its crossings taken at the
        // rim's corners).
        let before = left.len();
        if events.windows(2).enumerate().any(|(i, w)| {
            (before + i) % 2 == 1
                && matches!(w, [x, y] if y.along - x.along <= 0.0 && x.key.horizontal == y.key.horizontal && x.key.line != y.key.line)
        }) {
            return None;
        }
        let mut pairs = Vec::new();
        let mut open = left.first().copied();
        for e in events {
            match open.take() {
                Some(start) => pairs.push((start, e)),
                None => open = Some(e),
            }
        }
        match (open, right.first().copied()) {
            (Some(start), Some(end)) => pairs.push((start, end)),
            (None, None) => {}
            _ => return None,
        }
        let p = if over_s {
            q.g.clone()
        } else {
            q.g.transpose_uv()
        };
        let side = q.side() as f64 / SCALE;
        let origin = if over_s {
            [s0 as f64 / SCALE, t0 as f64 / SCALE]
        } else {
            [t0 as f64 / SCALE, s0 as f64 / SCALE]
        };
        let mut out = Vec::with_capacity(pairs.len());
        for (a, b) in pairs {
            out.push(self.arc(&p, q.wk.as_ref(), over_s, side, origin, a, b)?);
        }
        Some(out)
    }

    /// The slope and bend of a graph square's arcs with the graph's parameter `sigma`
    /// first (`p`, the square's `g` in that order; `side` and `origin` the square's place in
    /// the cell, in the same order): `None` where `g_tau` is not strictly signed.
    fn graph_bend(
        &self,
        p: &Bounded,
        over_s: bool,
        side: f64,
        [o_sig, o_tau]: [f64; 2],
    ) -> Option<GraphBend> {
        let ps = p.deriv_u();
        let pt = p.deriv_v();
        let gt = range(&pt);
        if !(gt.lo > 0.0 || gt.hi < 0.0) {
            return None;
        }
        let gs = range(&ps);
        let gss = range(&ps.deriv_u());
        let gst = range(&ps.deriv_v());
        let gtt = range(&pt.deriv_v());
        let zero = Ivl::from(0.0);
        let phi1 = zero - gs / gt;
        let phi2 = zero - (gss + Ivl::from(2.0) * gst * phi1 + gtt * phi1 * phi1) / gt;
        let [ju, jv] = self.j;
        let (wu, wv) = (self.uv.x_length() * side, self.uv.y_length() * side);
        let (h_sig, h_tau, j_tau) = if over_s { (wu, wv, jv) } else { (wv, wu, ju) };
        let lead = h_sig + phi1.mag() * h_tau;
        let cell_k = up(phi2.mag() * h_tau * j_tau + lead * lead * self.d2);
        // The arc's own bend, from the partials over its square (research 87 "QK3a as
        // built"): the arc's uv path lies there, its velocity in uv is `(h_sig, phi1 h_tau)`
        // and its acceleration `(0, phi2 h_tau)` (in the graph's order), and a chord's
        // direction lies in the velocity's hull. Both bounds hold, so the smaller is kept.
        let sig = [o_sig, o_sig + side];
        let tau = [o_tau, o_tau + side];
        let (vel, acc) = (
            [Ivl::from(h_sig), phi1 * Ivl::from(h_tau)],
            [zero, phi2 * Ivl::from(h_tau)],
        );
        let own = if over_s {
            path_bend(&self.net, self.uv_box(sig, tau), vel, acc)
        } else {
            let [v0, v1] = vel;
            let [a0, a1] = acc;
            path_bend(&self.net, self.uv_box(tau, sig), [v1, v0], [a1, a0])
        };
        Some(GraphBend {
            gs,
            gt,
            phi1,
            h: [h_sig, h_tau],
            j_tau,
            k: own.map_or(cell_k, |b| cell_k.min(b)),
        })
    }

    /// The distance in space along a column (`tau` at fixed `sigma`) from a place where the
    /// graph square's field `p` (with `sigma` first, read by `bend`) computes to `g`, to the
    /// zero set: `eval_err` bounds both the 2D evaluation and the column's (research 74
    /// §53c).
    fn column_bound(&self, p: &Bounded, wk: Option<&Bounded>, bend: &GraphBend, g: f64) -> f64 {
        let (du, dv) = p.f.degrees();
        let eval_err = casteljau_err(p, du + dv);
        let wk_max = wk.map_or(0.0, |w| range(w).hi.max(0.0));
        let exact = self.rules.exact();
        let [_, h_tau] = bend.h;
        up((g.abs() + eval_err + exact * wk_max) / bend.gt.mig() * h_tau * bend.j_tau)
    }

    /// The largest of [`Self::column_bound`] at the crossings `ends` of a graph square read
    /// over `s` (`over_s`) or over `t`: how far an arc's end vertex may lie from the zero
    /// set, read along its column. Infinite where the square is no graph that way.
    fn ends_bound(&self, q: &Square, over_s: bool, ends: &[Crossing]) -> f64 {
        let side = q.side() as f64 / SCALE;
        let [s0, _, t0, _] = q.grid();
        let (s0, t0) = (s0 as f64 / SCALE, t0 as f64 / SCALE);
        let (p, origin) = if over_s {
            (q.g.clone(), [s0, t0])
        } else {
            (q.g.transpose_uv(), [t0, s0])
        };
        let Some(bend) = self.graph_bend(&p, over_s, side, origin) else {
            return f64::INFINITY;
        };
        let [o_sig, o_tau] = origin;
        ends.iter().fold(0.0_f64, |m, c| {
            let [s, t] = c.st;
            let (sig, tau) = if over_s { (s, t) } else { (t, s) };
            let at = (
                ((sig - o_sig) / side).clamp(0.0, 1.0),
                ((tau - o_tau) / side).clamp(0.0, 1.0),
            );
            m.max(self.column_bound(&p, q.wk.as_ref(), &bend, p.f.eval(at.0, at.1)))
        })
    }

    /// The arc of a graph square from crossing `a` to crossing `b`: vertices at column
    /// roots of `p` (the square's `g` with the graph's parameter first).
    fn arc(
        &self,
        p: &Bounded,
        wk: Option<&Bounded>,
        over_s: bool,
        side: f64,
        origin: [f64; 2],
        a: Crossing,
        b: Crossing,
    ) -> Option<ArcOut> {
        let [o_sig, o_tau] = origin;
        // A crossing's place in the square, (sigma, tau) in [0, 1]^2.
        let local = |c: &Crossing| {
            let [s, t] = c.st;
            let (sig, tau) = if over_s { (s, t) } else { (t, s) };
            (
                ((sig - o_sig) / side).clamp(0.0, 1.0),
                ((tau - o_tau) / side).clamp(0.0, 1.0),
            )
        };
        let ((sa, _), (sb, _)) = (local(&a), local(&b));
        let bend = self.graph_bend(p, over_s, side, origin)?;
        let GraphBend {
            gs,
            gt,
            phi1,
            h: [h_sig, h_tau],
            j_tau,
            k,
        } = bend;
        let target = 0.5 * self.bar;
        // The pieces' own target: a piece spaced by its own bend to the arc's whole target
        // has chords that stray from the arc by nearly all of it, and a branch's cubic,
        // certified as its chords' bound plus its distance from them, then passes the bar
        // and falls back to chords at the bar's edge. A tenth of it keeps the cubic's
        // distance from its chords near what the square's looser bend left it. No piece takes
        // more vertices than the square's bend spaces at the whole target.
        let fine = PIECE_TARGET * target;
        let count_to = |len: f64, k: f64, target: f64| {
            if k > 0.0 && len > 0.0 {
                (len * (k / (8.0 * target)).sqrt()).ceil()
            } else {
                1.0
            }
        };
        let k_sq = k;
        let count = |len: f64, k: f64| count_to(len, k, fine).min(count_to(len, k_sq, target));
        let (du, dv) = p.f.degrees();
        let eval_err = casteljau_err(p, du + dv);
        let m1 = gt.mig();
        let bound = |g: f64| self.column_bound(p, wk, &bend, g);
        let err_at = |sig: f64, tau: f64| bound(p.f.eval(sig, tau));
        // The same distance in tau, to the zero set of the square's polynomial.
        let off = |g: f64| up(up(g.abs() + eval_err) / m1);
        let to_st = |sig: f64, tau: f64| {
            let (x, y) = (o_sig + sig * side, o_tau + tau * side);
            if over_s { [x, y] } else { [y, x] }
        };
        let (la, lb) = (local(&a), local(&b));
        // Where the arc's ends lie (`sigma` and `tau` enclosures): a crossing of the left or
        // right edge at its `sigma`, off in `tau` by its field value; one of the bottom or
        // top edge at its `tau`, off in `sigma` by its field value over the least slope
        // along the edge (the whole edge where the slope may vanish).
        let gs_mig = gs.mig();
        let end_of = |c: &Crossing, (sig, tau): (f64, f64)| -> (Ivl, Ivl) {
            let g = p.f.eval(sig, tau);
            if c.key.horizontal == over_s {
                let m = if gs_mig > 0.0 {
                    up(up(g.abs() + eval_err) / gs_mig)
                } else {
                    1.0
                };
                (
                    Ivl::new((sig - m).max(0.0), (sig + m).min(1.0)),
                    Ivl::from(tau),
                )
            } else {
                let d = off(g);
                (Ivl::from(sig), Ivl::new(tau - d, tau + d))
            }
        };
        let mut cols = Columns::default();
        let mut root_at = |sig: f64| {
            let Columns { col, dc, w, wd } = &mut cols;
            at_first_in(&p.f, sig, col, w);
            root1(col, dc, w, wd)
        };
        let fit = Fit {
            p,
            phi1,
            over_s,
            side,
            origin,
            h: [h_sig, h_tau],
            j_tau,
        };
        // The arc in pieces along `sigma`, each spaced by its own bend (research 87 open
        // question (a)): a piece is halved where its halves' bends, bounded over their own
        // boxes, need fewer vertices than it does. A square whose arc needs too many by the
        // square's bend is still refused, so the squares traced stay those the spacing by
        // the square's bend took: a larger square's roots carry its larger bounds.
        let whole = count_to((sb - sa).abs(), k, target);
        if !whole.is_finite() || whole > MAX_VERTICES as f64 {
            return None;
        }
        let mut pieces: Vec<(f64, f64, f64)> = Vec::new();
        let mut stack = vec![(sa, sb, end_of(&a, la), end_of(&b, lb), k, SPLIT_DEPTH)];
        while let Some((s0, s1, e0, e1, k, depth)) = stack.pop() {
            let n = count((s1 - s0).abs(), k);
            if depth == 0 || n <= SPLIT_LEAST {
                pieces.push((s0, s1, k));
                continue;
            }
            let sm = 0.5 * (s0 + s1);
            let (tm, g) = root_at(sm);
            let d = off(g);
            let em = (Ivl::from(sm), Ivl::new(tm - d, tm + d));
            let k0 = self.piece_bend(&fit, e0, em).map_or(k, |b| b.min(k));
            let k1 = self.piece_bend(&fit, em, e1).map_or(k, |b| b.min(k));
            let half = 0.5 * (s1 - s0).abs();
            if count(half, k0) + count(half, k1) < n {
                // Popped first to last.
                stack.push((sm, s1, em, e1, k1, depth - 1));
                stack.push((s0, sm, e0, em, k0, depth - 1));
            } else {
                pieces.push((s0, s1, k));
            }
        }
        let mut total = 0.0;
        let mut sag = 0.0_f64;
        let mut plan = Vec::with_capacity(pieces.len());
        for &(s0, s1, k) in &pieces {
            let len = (s1 - s0).abs();
            let n = count(len, k);
            total += n;
            if !total.is_finite() || total > MAX_VERTICES as f64 {
                return None;
            }
            let n = (n as usize).max(1);
            let step = len / n as f64;
            sag = sag.max(up(k * step * step / 8.0));
            plan.push((s0, s1, n));
        }
        let mut verts = Vec::with_capacity(total as usize + 1);
        verts.push((self.uv_at(a.st), err_at(la.0, la.1)));
        let last = plan.len().saturating_sub(1);
        for (j, &(s0, s1, n)) in plan.iter().enumerate() {
            // A piece's last vertex is the next one's first (a root at the same place).
            let upto = if j == last { n } else { n + 1 };
            for i in 1..upto {
                let sig = if i == n {
                    s1
                } else {
                    s0 + (s1 - s0) * (i as f64 / n as f64)
                };
                let (tau, g) = root_at(sig);
                verts.push((self.uv_at(to_st(sig, tau)), bound(g)));
            }
        }
        verts.push((self.uv_at(b.st), err_at(lb.0, lb.1)));
        // The net bound holds for chords between points of the arc's uv path; an end vertex
        // lies off it by up to its distance bound (a crossing taken at an edge's end), so its
        // chord is held by the larger of the two, or by the chord's own sag from the
        // surface where that is smaller (PF3655).
        let mut net = sag;
        for pair in [
            verts.get(..2),
            verts.len().checked_sub(2).and_then(|i| verts.get(i..)),
        ] {
            if let Some(&[(p0, e0), (p1, e1)]) = pair {
                let off = e0.max(e1);
                if off > 0.0 {
                    net = net.max(chord_net(p0, p1, self.d2).min(up(sag + off)));
                }
            }
        }
        Some(ArcOut {
            verts,
            ports: [a.key, b.key],
            sag,
            net,
            d2: self.d2,
            cell: self.uv,
        })
    }

    /// A bound of the bend of the arc of `f`'s square between two places it passes
    /// through (each a `sigma` and a `tau` enclosure), over the box the arc lies in there:
    /// from each end the arc runs at a slope in `f.phi1`, so its `tau` over the piece's
    /// `sigma` lies in both ends' fans; the partials over that box bound its slope and
    /// curvature again, and the arc's bend follows as over the square (research 87 open
    /// question (a)). `None` where the box gives no bound.
    fn piece_bend(&self, f: &Fit<'_>, (s0, t0): (Ivl, Ivl), (s1, t1): (Ivl, Ivl)) -> Option<f64> {
        let sig = s0.hull(s1);
        let fan = |s: Ivl, t: Ivl| t + f.phi1 * (sig - s);
        let (fa, fb) = (fan(s0, t0), fan(s1, t1));
        let (lo, hi) = (fa.lo.max(fb.lo).max(0.0), fa.hi.min(fb.hi).min(1.0));
        if lo > hi {
            return None;
        }
        // Widened past the rounding of the restriction's split places, inside the square.
        let pad = |x: f64| 4.0 * f64::EPSILON * (1.0 + x.abs());
        let (u0, u1) = (
            (sig.lo - pad(sig.lo)).max(0.0),
            (sig.hi + pad(sig.hi)).min(1.0),
        );
        let (v0, v1) = ((lo - pad(lo)).max(0.0), (hi + pad(hi)).min(1.0));
        if !(u1 > u0 && v1 > v0) {
            return None;
        }
        let (du, dv) = f.p.f.degrees();
        let sub = Bounded {
            f: f.p.f.restrict(u0, u1, v0, v1),
            err: casteljau_err(f.p, 2 * (du + dv)),
        };
        // The box's sides, each held with its rounding: the restriction's derivatives are
        // the square's times them.
        let width = |w: f64| {
            Ivl::new(
                w * (1.0 - 4.0 * f64::EPSILON),
                w * (1.0 + 4.0 * f64::EPSILON),
            )
        };
        let (wu, wv) = (width(u1 - u0), width(v1 - v0));
        let ps = sub.deriv_u();
        let pt = sub.deriv_v();
        let gt = range(&pt) / wv;
        if !(gt.lo > 0.0 || gt.hi < 0.0) {
            return None;
        }
        let gs = range(&ps) / wu;
        let gss = range(&ps.deriv_u()) / (wu * wu);
        let gst = range(&ps.deriv_v()) / (wu * wv);
        let gtt = range(&pt.deriv_v()) / (wv * wv);
        let zero = Ivl::from(0.0);
        let phi1 = zero - gs / gt;
        let phi2 = zero - (gss + Ivl::from(2.0) * gst * phi1 + gtt * phi1 * phi1) / gt;
        let [h_sig, h_tau] = f.h;
        let lead = h_sig + phi1.mag() * h_tau;
        let cell_k = up(phi2.mag() * h_tau * f.j_tau + lead * lead * self.d2);
        let [o_sig, o_tau] = f.origin;
        let sig = [o_sig + u0 * f.side, o_sig + u1 * f.side];
        let tau = [o_tau + v0 * f.side, o_tau + v1 * f.side];
        let (vel, acc) = (
            [Ivl::from(h_sig), phi1 * Ivl::from(h_tau)],
            [zero, phi2 * Ivl::from(h_tau)],
        );
        let own = if f.over_s {
            path_bend(&self.net, self.uv_box(sig, tau), vel, acc)
        } else {
            let [v0, v1] = vel;
            let [a0, a1] = acc;
            path_bend(&self.net, self.uv_box(tau, sig), [v1, v0], [a1, a0])
        };
        let k = own.map_or(cell_k, |b| cell_k.min(b));
        k.is_finite().then_some(k)
    }
}

/// The root in `[0, 1]` of a monotone 1D polynomial; the end of the smaller value when its
/// ends have one sign. Newton's method from the chord's root, kept inside the bracket the
/// signs give (a step that would leave it bisects instead), run until a step would move
/// the place by no more than the rounding of `[0, 1]` or the bracket cannot shrink: as close as
/// bisection to the end, in a few evaluations. Any place is certified: the caller bounds
/// the distance at the place returned from the field's value there.
///
/// Returns the place and `c`'s value there as [`eval1`] computes it (research 74 §53c: with
/// the column computed by [`at_first`], that value is within the field's 2D evaluation
/// bound of the field). `dc`, `w` and `wd` are buffers (their contents are replaced).
fn root1(c: &[f64], dc: &mut Vec<f64>, w: &mut Vec<f64>, wd: &mut Vec<f64>) -> (f64, f64) {
    let (f0, f1) = (
        c.first().copied().unwrap_or(0.0),
        c.last().copied().unwrap_or(0.0),
    );
    // `eval1` at an end returns that end's coefficient exactly.
    if f0 == 0.0 {
        return (0.0, f0);
    }
    if f1 == 0.0 {
        return (1.0, f1);
    }
    if (f0 > 0.0) == (f1 > 0.0) {
        return if f0.abs() <= f1.abs() {
            (0.0, f0)
        } else {
            (1.0, f1)
        };
    }
    // The derivative's Bernstein coefficients: n (c_{i+1} - c_i).
    let n = c.len().saturating_sub(1) as f64;
    dc.clear();
    dc.extend(c.windows(2).filter_map(|pair| match pair {
        [a, b] => Some(n * (b - a)),
        _ => None,
    }));
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    let low_positive = f0 > 0.0;
    let mut x = f0 / (f0 - f1);
    if !(x > lo && x < hi) {
        x = 0.5;
    }
    for _ in 0..64 {
        // The derivative is not needed when `f` is zero; taking it alongside is cheaper.
        let (f, d) = eval1_pair(c, dc, x, w, wd);
        if f == 0.0 {
            return (x, f);
        }
        if (f > 0.0) == low_positive {
            lo = x;
        } else {
            hi = x;
        }
        let mut next = x - f / d;
        if (next - x).abs() <= f64::EPSILON {
            return (x, f);
        }
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
            if !(next > lo && next < hi) {
                return (next, eval1_in(c.iter().copied(), next, w));
            }
        }
        x = next;
    }
    let x = 0.5 * (lo + hi);
    (x, eval1_in(c.iter().copied(), x, w))
}

/// Traces one cell: classifies squares, splitting as needed, and assembles the graph
/// squares' arcs (module docs). `wk` is the weight power over the cell, when the rules
/// have one.
pub(super) fn trace_cell<R: Rules>(
    cell: &Cell<'_, R>,
    wk: Option<Bounded>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CellOut, Halt<R::Error>> {
    Trace::new(cell, wk).finish(cell, budget, stop)
}

/// A cell's trace, which may be paused between two squares and carried on.
#[derive(Default)]
pub(super) struct Trace {
    /// The squares still to classify.
    todo: Vec<Square>,
    graph: Vec<(Square, bool)>,
    boxes: Vec<Option<Extent3d>>,
    nodes: Vec<(Square, Extent3d)>,
    overlaps: Vec<Overlap>,
    touches: Vec<((u64, u64, u32), Near)>,
    rims: Vec<((u64, u64, u32), RimSpan)>,
    memo: Memo,
    /// A square the zero set may cross was proved a saddle of `g` ([`Square::saddle`]).
    saddle: bool,
    /// The squares made again about them ([`Class::About`]), in the surface's uv.
    abouts: Vec<Extent2d>,
    /// The most any of them says of the exact surfaces ([`CellOut::banded`]).
    banded: Band,
}

impl Trace {
    /// The trace of `cell` before its first square (`wk` as [`trace_cell`]'s).
    pub(super) fn new<R: Rules>(cell: &Cell<'_, R>, wk: Option<Bounded>) -> Self {
        Self {
            todo: vec![Square {
                i: 0,
                j: 0,
                level: 0,
                g: cell.g.clone(),
                wk,
                hess: None,
                in_loop: false,
                local: false,
            }],
            ..Self::default()
        }
    }

    /// Whether the trace has met a square, not dropped, whose Hessian of `g` is proved
    /// indefinite: the zero set there is branches that cross (or pass beside the crossing),
    /// which no tangency is (its Hessian is semi-definite along the contact).
    pub(super) fn met_saddle(&self) -> bool {
        self.saddle
    }

    /// Carries the trace on to its end.
    pub(super) fn finish<R: Rules>(
        &mut self,
        cell: &Cell<'_, R>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<CellOut, Halt<R::Error>> {
        loop {
            if let Some(out) = self.run(cell, usize::MAX, budget, stop)? {
                return Ok(out);
            }
        }
    }

    /// Carries the trace on by at most `squares` squares; `None` when it is not done.
    pub(super) fn run<R: Rules>(
        &mut self,
        cell: &Cell<'_, R>,
        squares: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<CellOut>, Halt<R::Error>> {
        let mut left = squares;
        loop {
            while let Some(q) = self.todo.pop() {
                if left == 0 {
                    self.todo.push(q);
                    return Ok(None);
                }
                left -= 1;
                self.take(cell, q, budget, stop)?;
            }
            if let Some(out) = self.close(cell, budget, stop)? {
                return Ok(Some(out));
            }
        }
    }

    /// Classifies one square.
    fn take<R: Rules>(
        &mut self,
        cell: &Cell<'_, R>,
        q: Square,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt<R::Error>> {
        let (class, bbox) = cell.classify(&q, budget, stop)?;
        if R::CRITICAL && matches!(class, Class::Node(_) | Class::Split) && q.saddle() {
            self.saddle = true;
        }
        match class {
            Class::Drop => {}
            Class::Coincident(o) => self.overlaps.extend(o),
            Class::Touch(n) => self.touches.push(((q.i, q.j, q.level), n)),
            Class::Node(b) => self.nodes.push((q, b)),
            // The carried Hessian bounds are of the field it replaces: dropped.
            Class::About(g, wk, banded) => {
                self.banded = self.banded.max(banded);
                self.memo.add_local(&q, g.clone());
                self.abouts.extend(cell.square_uv(&q));
                let q = Square {
                    g,
                    wk: Some(wk),
                    hess: None,
                    local: true,
                    ..q
                };
                return self.take(cell, q, budget, stop);
            }
            Class::Ring(g, wk) => {
                self.memo.add_local(&q, g.clone());
                let q = Square {
                    g,
                    wk: Some(wk),
                    hess: None,
                    in_loop: true,
                    local: true,
                    ..q
                };
                return self.take(cell, q, budget, stop);
            }
            Class::Graph(over_s) => {
                self.graph.push((q, over_s));
                self.boxes.push(bbox);
            }
            Class::Split => split_into(cell, &q, bbox, false, &mut self.todo)?,
            Class::Loop => split_into(cell, &q, bbox, true, &mut self.todo)?,
            Class::Rim(span) => {
                self.memo.add_rim_square(&q);
                self.rims.push(((q.i, q.j, q.level), span));
            }
            Class::Corner(spans) => {
                self.memo.add_rim_square(&q);
                self.rims
                    .extend(spans.map(|span| ((q.i, q.j, q.level), span)));
            }
        }
        Ok(())
    }

    /// Assembles the arcs, or splits the squares that do not fit together (`None`).
    fn close<R: Rules>(
        &mut self,
        cell: &Cell<'_, R>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<CellOut>, Halt<R::Error>> {
        // Squares in grid order, so the assembly does not depend on the work order.
        let mut order: Vec<usize> = (0..self.graph.len()).collect();
        order.sort_by_key(|&k| self.graph.get(k).map(|(q, _)| (q.i, q.j, q.level)));
        let sorted: Vec<(Square, bool)> = order
            .iter()
            .filter_map(|&k| self.graph.get(k).cloned())
            .collect();
        let sorted_boxes: Vec<Option<Extent3d>> = order
            .iter()
            .filter_map(|&k| self.boxes.get(k).copied())
            .collect();
        self.graph = sorted;
        self.boxes = sorted_boxes;
        self.nodes.sort_by_key(|(q, _)| (q.i, q.j, q.level));
        match cell.assemble(
            &self.graph,
            &self.boxes,
            &self.nodes,
            &mut self.memo,
            budget,
            stop,
        )? {
            Assembled::Arcs(arcs, ports, joins) => {
                self.touches.sort_by_key(|(k, _)| *k);
                self.rims.sort_by_key(|(k, _)| *k);
                return Ok(Some(CellOut {
                    arcs,
                    touches: std::mem::take(&mut self.touches)
                        .into_iter()
                        .map(|(_, n)| n)
                        .collect(),
                    overlaps: std::mem::take(&mut self.overlaps),
                    ports,
                    rims: std::mem::take(&mut self.rims)
                        .into_iter()
                        .map(|(_, r)| r)
                        .collect(),
                    abouts: std::mem::take(&mut self.abouts),
                    joins,
                    banded: self.banded,
                }));
            }
            Assembled::Refused(b) => {
                return Err(Halt::Stall(StallAt {
                    why: StallWhy::Unresolved,
                    uv: cell.uv.mid(),
                    size: b.max_length(),
                    bbox: Some(b),
                    knot: None,
                }));
            }
            Assembled::Failed(failed, failed_nodes) => {
                let mut keep_nodes = Vec::with_capacity(self.nodes.len());
                for (k, (sq, b)) in self.nodes.drain(..).enumerate() {
                    if failed_nodes.contains(&k) {
                        split_into(cell, &sq, Some(b), false, &mut self.todo)?;
                    } else {
                        keep_nodes.push((sq, b));
                    }
                }
                self.nodes = keep_nodes;
                let mut keep = Vec::with_capacity(self.graph.len());
                let mut keep_boxes = Vec::with_capacity(self.graph.len());
                for (k, (sq, b)) in self.graph.drain(..).zip(self.boxes.drain(..)).enumerate() {
                    if failed.contains(&k) {
                        split_into(cell, &sq.0, b, false, &mut self.todo)?;
                    } else {
                        keep.push(sq);
                        keep_boxes.push(b);
                    }
                }
                self.graph = keep;
                self.boxes = keep_boxes;
                // The segments the split squares cut change: decide them again.
                self.memo.segments.clear();
                self.memo.unproved.clear();
            }
        }
        Ok(None)
    }
}

/// Pushes the four quarters of `q` (to be classified), or refuses at the resolution.
fn split_into<R: Rules>(
    cell: &Cell<'_, R>,
    q: &Square,
    bbox: Option<Extent3d>,
    looped: bool,
    todo: &mut Vec<Square>,
) -> Result<(), Halt<R::Error>> {
    // A proved saddle has at most one critical point and no loop: one already within the
    // tolerance in space splits on past the floor towards a node square
    // ([`Cell::classify`]) while its rounding floor ([`Square::floor_span`]) is still
    // inside it (row `PT13f`: at a tangent node the floor comes before the node squares).
    // Below that the quarters, all saddles by the Hessian they inherit, resolve nothing
    // and would only multiply; a wider one is left to the floor, as before. "Within the
    // tolerance" is by the box's longest side, the measure the field rules' floor takes
    // (`FieldRules::at_floor`): by the diagonal, a saddle square whose sides had reached
    // the floor but whose diagonal had not (up to sqrt 3 times the side) stopped there,
    // short of its node squares (row `PF1938`: a plane tangent to a torus's inner equator,
    // whose section crosses itself there, refused at the corner of four of the torus's
    // pieces).
    let saddle = R::CRITICAL
        && bbox.as_ref().is_some_and(|b| {
            b.max_length() <= cell.tol && q.saddle() && q.floor_span(b, cell.sides(q)).is_some()
        });
    let apart = R::CRITICAL
        && q.local
        && bbox
            .as_ref()
            .is_some_and(|b| cell.rules.keeps_apart(cell, q, b));
    // A loop proved on a field made about it ([`Critical::Ring`]) has a slope everywhere but at its
    // least point, where the field is signed: its squares split on past the floor, to graphs.
    let ring = q.in_loop && q.local;
    if (!saddle && !apart && !ring && cell.rules.at_floor(cell.size(q), bbox.as_ref()))
        || q.level >= MAX_LEVEL
    {
        return Err(cell.stall(StallWhy::Unresolved, q, bbox));
    }
    let h = q.side() / 2;
    let hess = R::CRITICAL.then(|| {
        let quarter = |x: Ivl| Ivl::new(0.25 * x.lo, 0.25 * x.hi);
        q.hessian().map(quarter)
    });
    // Pushed in reverse, so they are taken lower-left first.
    for (hu, hv, di, dj) in [
        (Half::Upper, Half::Upper, h, h),
        (Half::Lower, Half::Upper, 0, h),
        (Half::Upper, Half::Lower, h, 0),
        (Half::Lower, Half::Lower, 0, 0),
    ] {
        todo.push(Square {
            i: q.i + di,
            j: q.j + dj,
            level: q.level + 1,
            g: q.g.quarter(hu, hv),
            wk: q.wk.as_ref().map(|w| w.quarter(hu, hv)),
            hess,
            in_loop: q.in_loop || looped,
            local: q.local,
        });
    }
    Ok(())
}

/// `|S_u|`, `|S_v|` and the largest second partial over `uv`, upper bounds
/// ([`scx_surface::no_width::partial_bounds`]), with the surface's NURBS form over `uv`
/// they were taken from.
pub(super) fn cell_bounds(s: &Surface, uv: &Extent2d) -> Option<(NurbsSurface<3>, [f64; 2], f64)> {
    let n = s.to_nurbs(uv).ok()?;
    let (j, d2) = scx_surface::no_width::partial_bounds(&n, uv)?;
    Some((n, j, d2))
}

/// A bound of `|x''|` for a curve `x(sigma) = S(u(sigma), v(sigma))` on the surface `n`
/// whose uv path lies in `uv`, with `d` enclosing `(u', v')` and `dd` enclosing
/// `(u'', v'')` along it: `x'' = S_uu u'^2 + 2 S_uv u' v' + S_vv v'^2 + S_u u'' + S_v v''`,
/// each coordinate enclosed from the partials over `uv`, also a bound of the second
/// derivative of the surface along any uv chord whose direction lies in `d` (the same sum
/// without the last two terms, which it holds as each coordinate's interval holds that
/// sum's). `None` where the partials have no finite enclosure over `uv` (research 87
/// "`QK3a` as built").
pub(super) fn path_bend(
    n: &NurbsSurface<3>,
    uv: [Ivl; 2],
    d: [Ivl; 2],
    dd: [Ivl; 2],
) -> Option<f64> {
    let jet = n.partials_over::<2>(uv, 0, About::Middle).ok()?;
    let [du, dv] = d;
    let [ddu, ddv] = dd;
    let two = Ivl::from(2.0);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
    let along = |i: usize| -> Option<(Ivl, Ivl)> {
        let dd2 = *suu.get(i)? * du * du + two * *suv.get(i)? * du * dv + *svv.get(i)? * dv * dv;
        Some((dd2, dd2 + *su.get(i)? * ddu + *sv.get(i)? * ddv))
    };
    let ((cx, x), (cy, y), (cz, z)) = (along(0)?, along(1)?, along(2)?);
    let bend = Vec3::new(x, y, z)
        .norm()
        .hi
        .max(Vec3::new(cx, cy, cz).norm().hi);
    bend.is_finite().then_some(up(bend))
}

// ---------------------------------------------------------------------------------------
// Linking and output.

/// How a chain ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Open {
    /// On the traced extent's boundary.
    Rim,
    /// Inside it, where no square beside it continued it: for the field path, a square
    /// dropped by its box (outside the field side's extent, which the clip must confirm).
    Loose,
    /// At a node, named by its port's root.
    Node(usize),
}

/// A chain of arcs: vertices in the surface's uv with their distance bounds, closed
/// (`ends` is `None`) or with its ends.
pub(super) struct Chain {
    pub(super) verts: Vec<(Point2, f64)>,
    pub(super) ends: Option<[Open; 2]>,
    pub(super) sag: f64,
    /// A bound of each chord's sag from the net surface along its uv chord, infinite when
    /// none is known beyond `d2`'s.
    pub(super) net: f64,
    pub(super) d2: f64,
}

/// Whether two points are the same bits.
pub(super) fn same_bits(p: Point2, q: Point2) -> bool {
    p.x.to_bits() == q.x.to_bits() && p.y.to_bits() == q.y.to_bits()
}

/// Whether two crossings of an edge, at `here` along it as one piece finds them and at
/// `across` as the piece across the edge does, are told apart (`link`'s dip, PF1542). The
/// two pieces find their crossings each on its own, so their disagreement measures how well
/// a crossing is placed: each crossing's two places, paired in order along the edge, must be
/// nearer each other than the two crossings lie apart on either side. Where both pieces give
/// both places at the same bits the finding was one (the crossings solved once, on the part
/// of the edge the two segments share), which measures nothing: not told apart.
fn told_apart(here: [f64; 2], across: [f64; 2]) -> bool {
    let (lo_h, hi_h) = (here[0].min(here[1]), here[0].max(here[1]));
    let (lo_a, hi_a) = (across[0].min(across[1]), across[0].max(across[1]));
    let one_finding = lo_h.to_bits() == lo_a.to_bits() && hi_h.to_bits() == hi_a.to_bits();
    let disagree = (lo_h - lo_a).abs().max((hi_h - hi_a).abs());
    !one_finding && disagree < (hi_h - lo_h).min(hi_a - lo_a)
}

/// One edge of a square: whether it is horizontal, its line, and its ends along it.
type EdgeSpan = (bool, u64, u64, u64);

/// The edges two node squares of one size share.
fn shared_edges(nodes: &[(Square, Extent3d)]) -> BTreeSet<EdgeSpan> {
    let mut once = BTreeSet::new();
    let mut twice = BTreeSet::new();
    for (q, _) in nodes {
        let [s0, s1, t0, t1] = q.grid();
        for e in [
            (true, t0, s0, s1),
            (true, t1, s0, s1),
            (false, s0, t0, t1),
            (false, s1, t0, t1),
        ] {
            if !once.insert(e) {
                twice.insert(e);
            }
        }
    }
    twice
}

/// The groups of `boxes` that meet within `tol` (two boxes not
/// [`Extent3d::are_disjoint`] within it are in one group, and so on through every chain of
/// such pairs), each ascending, the groups in the order of their first members. They
/// come from a box tree ([`BoxTree::groups`], the same test pair by pair), not from
/// every pair: a tangent stretch's node squares can number in the hundreds of thousands
/// (row PF1931: 161,840 on the six-thick shell's flare offset, whose all-pairs test was
/// half its run), and nearly all meet, so the pairs are not listed either (row PF2340).
pub(super) fn box_groups(boxes: &[Extent3d], tol: f64) -> Vec<Vec<usize>> {
    BoxTree::new(boxes).groups(tol)
}

/// How many ulps (of the extent's side, at least 1) a port may lie from the extent's rim
/// and still be on it ([`link`]).
pub(super) const RIM_ULPS: f64 = 64.0;

/// Links the arcs of every piece into chains through their ports: exactly within a piece,
/// by place (within the larger of both ports' slack) across pieces. Where that reaches one
/// port, it is the match. Where it reaches several (knots closer together than the slack
/// leave a piece's far edge within it too), the match is the one across the same edge, on
/// the neighbour's side of it: a curve leaves a piece only through the edge it shares with
/// the next. At a corner of four pieces, where that still leaves two, the match is the one
/// on a segment sharing a length of the port's own, where it is the only one there and either's
/// arc only turns the corner, its ends one place to their slack (a piece the curve only grazes
/// at its corner). No port is taken for being the nearest: where none, or more than one, is across
/// the edge, or the one that is has been matched already, the crossing is refused.
/// When only the cell across the other edge of a grazed corner is present, this
/// end stays loose. The caller must account for it before accepting the chain.
/// A port inside a box of `touched` (sliver floors proved touches) ends its chain there, as
/// one on the rim does. A refusal of `link` is [`StallWhy::Unresolved`] at a port (in uv)
/// with a size. With `halves` (a difference form's, whose node may lie on a net's own line), the
/// crossings of a cell's edge inside one node are closed on that node.
pub(super) fn link(
    ne: &Extent2d,
    arcs: &[ArcOut],
    ports: &BTreeMap<PortKey, Port>,
    touched: &[Extent2d],
    halves: bool,
) -> Result<Vec<Chain>, StallAt> {
    let paired = pair(ne, arcs, ports, touched, halves);
    match paired.crowds.first() {
        Some(c) => Err(c.stall),
        None => chains(ne, arcs, ports, touched, &paired),
    }
}

/// How [`link_at_nodes`] halts: at a refused port, or with the node proof's own error.
pub(super) enum LinkHalt<E> {
    Stall(StallAt),
    Rule(E),
}

/// A crossing node proved at a crowd of ports: its uv, a bound of how far in space the
/// crowd's points lie from its point there, and which of the proof's nodes it is.
#[derive(Clone, Copy, Debug)]
pub(super) struct ProvedNode {
    pub(super) uv: Point2,
    pub(super) far: f64,
    pub(super) id: usize,
}

/// What proves the nodes [`link_at_nodes`] joins crowds to.
pub(super) trait NodeProof {
    type Error;

    /// The crossing node whose reach holds the points `uvs`; `None` where none is proved.
    fn node(&mut self, uvs: &[Point2]) -> Result<Option<ProvedNode>, Self::Error>;

    /// `node` placed at `uv` instead, where the surface's point there is the node's to its
    /// rounding, `far` raised by the step; `None` where it is another point.
    fn placed(&self, node: &ProvedNode, uv: Point2) -> Option<ProvedNode>;

    /// Whether the chains that end at `node`, each its vertices outward from it, lie one in
    /// each of the four sectors about it that hold one branch each.
    fn one_each(
        &mut self,
        node: &ProvedNode,
        arms: &[Vec<(Point2, f64)>],
    ) -> Result<bool, Self::Error>;
}

/// [`link`], where the crossings no pairing tells apart may be a crossing node's (row
/// PF7503: Viviani's double point on a net's knot lines, where the pieces meet). Branches
/// that cross are not paired across an edge: as the pin joins each cell's branches to the
/// cell's own saddle point and ends the curves there by place (`trace2d::crossing`,
/// `intersect::join_arcs`), a crowd at which `proof` proves a crossing node, from the places
/// of the crowd's ports and of the pieces' node squares beside them, is joined to that one
/// node by chords, as [`Cell::node_arcs`] joins a group's crossings inside a piece. Every
/// point of a chord is within its port's distance from the node of the port, a point of the
/// zero set to its own bound: the chord's bound is the two together, and goes into the
/// branch's. A chord's sag from the surface is bounded by its own cell's second partials, so
/// the node must lie in the cell of every arc joined to it, their common corner or edge
/// where it is proved to its rounding there ([`NodeProof::placed`]): one past a cell's edge
/// keeps the crowd refused. The node must lie inside the extent, and the chains that end at it lie one in
/// each sector the proof gives ([`NodeProof::one_each`]): a missing branch, or a fifth end,
/// keeps the crowd refused, as does a node not proved.
///
/// The new nodes are added to `ports`, past every other, in place of the pieces' own there.
// perf: one node proof per crowd, asked only where the link was refused before.
pub(super) fn link_at_nodes<N: NodeProof>(
    ne: &Extent2d,
    arcs: &mut Vec<ArcOut>,
    ports: &mut BTreeMap<PortKey, Port>,
    touched: &[Extent2d],
    proof: &mut N,
) -> Result<Vec<Chain>, LinkHalt<N::Error>> {
    let paired = pair(ne, arcs, ports, touched, false);
    let mut made: Vec<(PortKey, ProvedNode, StallAt)> = Vec::new();
    for (k, crowd) in paired.crowds.iter().enumerate() {
        let places: Vec<Port> = (crowd.ports.iter())
            .chain(&crowd.nodes)
            .filter_map(|key| ports.get(key).copied())
            .collect();
        let points: Vec<Point2> = places.iter().map(|p| p.0).collect();
        let proved = proof.node(&points).map_err(LinkHalt::Rule)?;
        let placed = proved.and_then(|n| {
            let uv = shared_cell(arcs, crowd)?.clamp_point(n.uv);
            if uv == n.uv {
                Some(n)
            } else {
                proof.placed(&n, uv)
            }
        });
        let Some(at) = placed.filter(|n| !on_rim(ne, touched, n.uv)) else {
            return Err(LinkHalt::Stall(crowd.stall));
        };
        let reach = places.iter().fold(0.0_f64, |m, (p, s, _)| {
            m.max((p.x - at.uv.x).abs() + (p.y - at.uv.y).abs() + s)
        });
        let key = PortKey {
            cell: usize::MAX,
            horizontal: false,
            line: NODE_LINE,
            a: 0,
            b: 0,
            index: k,
        };
        join_crowd(arcs, crowd, key, &at);
        for n in &crowd.nodes {
            ports.remove(n);
        }
        ports.insert(key, (at.uv, reach, [f64::INFINITY; 2]));
        made.push((key, at, crowd.stall));
    }
    let out = chains(ne, arcs, ports, touched, &paired).map_err(LinkHalt::Stall)?;
    for (key, at, stall) in made {
        let root = ports.keys().position(|k| *k == key).map(Open::Node);
        let mut arms = Vec::new();
        for c in &out {
            let [first, last] = c.ends.map_or([None; 2], |e| e.map(Some));
            if first == root {
                arms.push(c.verts.clone());
            }
            if last == root {
                arms.push(c.verts.iter().rev().copied().collect());
            }
        }
        if !proof.one_each(&at, &arms).map_err(LinkHalt::Rule)? {
            return Err(LinkHalt::Stall(stall));
        }
    }
    Ok(out)
}

/// The vertices a chord to the crowd's node replaces or starts from at the end `end` of `a`:
/// the arc's tip there and the vertex beside it.
fn tip_of(a: &ArcOut, end: usize) -> (usize, usize) {
    let last = a.verts.len().saturating_sub(1);
    if end == 0 {
        (0, last.min(1))
    } else {
        (last, last.saturating_sub(1))
    }
}

/// The uv box, of no width where cells only share an edge or a corner, that lies in the cell
/// of every arc [`join_crowd`] draws a chord for; `None` where there is none, or where a
/// chord would start outside its arc's cell.
fn shared_cell(arcs: &[ArcOut], crowd: &Crowd) -> Option<Extent2d> {
    let mut shared: Option<Extent2d> = None;
    for a in arcs {
        for (end, port) in a.ports.iter().enumerate() {
            let (tip, near) = tip_of(a, end);
            let start = if crowd.nodes.contains(port) {
                near
            } else if crowd.ports.contains(port) {
                tip
            } else {
                continue;
            };
            let &(from, _) = a.verts.get(start)?;
            if !a.cell.contains_point(from, 0.0) {
                return None;
            }
            shared = Some(match shared {
                Some(s) => s.intersect(a.cell)?,
                None => a.cell,
            });
        }
    }
    shared
}

/// Joins the ports of `crowd` to the node `at`, named `key`, by chords, and ends the chords
/// of the pieces' own node squares there at it ([`link_at_nodes`]). Every chord lies in its
/// arc's cell ([`shared_cell`]).
fn join_crowd(arcs: &mut Vec<ArcOut>, crowd: &Crowd, key: PortKey, at: &ProvedNode) {
    let mut chords = Vec::new();
    for a in arcs.iter_mut() {
        for end in 0..2 {
            let (tip, near) = tip_of(a, end);
            let (Some(port), Some(&(uv, err)), Some(&(from, bound))) =
                (a.ports.get_mut(end), a.verts.get(tip), a.verts.get(near))
            else {
                continue;
            };
            if crowd.nodes.contains(port) {
                *port = key;
                a.net = a.net.max(chord_net(from, at.uv, a.d2));
                if let Some(v) = a.verts.get_mut(tip) {
                    *v = (at.uv, up(at.far + bound.max(err)));
                }
            } else if crowd.ports.contains(port) {
                let bound = up(at.far + err);
                chords.push(ArcOut {
                    verts: vec![(uv, bound), (at.uv, bound)],
                    ports: [*port, key],
                    sag: 0.0,
                    net: chord_net(uv, at.uv, a.d2),
                    d2: a.d2,
                    cell: a.cell,
                });
            }
        }
    }
    arcs.extend(chords);
}

/// Whether two numbers are one within the rim's rounding ([`RIM_ULPS`]).
fn at_ulps(x: f64, b: f64) -> bool {
    (x - b).abs() <= RIM_ULPS * f64::EPSILON * b.abs().max(1.0)
}

/// Whether a port is on the rim, or within its rounding: an extent a few ulps past a net
/// knot leaves a sliver piece beyond the knot, and a port on the knot is then where the curve
/// leaves the extent (`BO32b`); the sliver's own arc is of no length. A port inside the box of
/// a sliver floor proved a touch (row PF2606: a torus face's extent 1.6e-14 below its rim
/// circle's knot) ends there too; the caller answers or refuses its chain by that box.
fn on_rim(ne: &Extent2d, touched: &[Extent2d], uv: Point2) -> bool {
    at_ulps(uv.x, ne.x_min())
        || at_ulps(uv.x, ne.x_max())
        || at_ulps(uv.y, ne.y_min())
        || at_ulps(uv.y, ne.y_max())
        || touched.iter().any(|b| b.contains_point(uv, 0.0))
}

/// The refusal at the uv `uv` of a port, of size `size`.
const fn unresolved_at(uv: Point2, size: f64) -> StallAt {
    StallAt {
        why: StallWhy::Unresolved,
        uv,
        size,
        bbox: None,
        knot: None,
    }
}

/// The ports across the pieces' edges that are one crossing, and the crowds left.
struct Paired {
    pairs: Vec<[PortKey; 2]>,
    /// The ports whose arcs run inside a node, each with that node ([`link`]'s `halves`).
    inside: Vec<(PortKey, PortKey)>,
    crowds: Vec<Crowd>,
}

/// Ports within the slack of one another, by any chain of such pairs, that no rule pairs,
/// with the pieces' nodes beside them, and the refusal where they stay unpaired.
struct Crowd {
    ports: Vec<PortKey>,
    nodes: Vec<PortKey>,
    stall: StallAt,
}

/// Pairs the ports either side of the pieces' edges ([`link`]).
fn pair(
    ne: &Extent2d,
    arcs: &[ArcOut],
    ports: &BTreeMap<PortKey, Port>,
    touched: &[Extent2d],
    halves: bool,
) -> Paired {
    // The ports in key order, read by position: the pairings below compare every pair.
    let entries: Vec<(PortKey, Port)> = ports.iter().map(|(k, v)| (*k, *v)).collect();
    let keys: Vec<PortKey> = entries.iter().map(|(k, _)| *k).collect();
    let index: BTreeMap<PortKey, usize> = keys.iter().enumerate().map(|(i, k)| (*k, i)).collect();
    let mut degree = vec![0_usize; keys.len()];
    for a in arcs {
        for k in &a.ports {
            if let Some(d) = index.get(k).and_then(|&i| degree.get_mut(i)) {
                *d += 1;
            }
        }
    }
    let info = |i: usize| entries.get(i).copied();
    let at = at_ulps;
    let on_rim = |uv: Point2| on_rim(ne, touched, uv);
    let outer = |k: &PortKey| k.line == 0 || k.line == 1_u64 << MAX_LEVEL;
    let is_node = |i: usize| keys.get(i).is_some_and(PortKey::is_node);
    let nodes: Vec<usize> = (0..keys.len()).filter(|&i| is_node(i)).collect();
    // The port at an arc's other end, by port.
    let mut other: Vec<Option<usize>> = vec![None; keys.len()];
    for a in arcs {
        let [p, q] = a.ports.map(|k| index.get(&k).copied());
        if let (Some(p), Some(q)) = (p, q) {
            if let Some(o) = other.get_mut(p) {
                *o = Some(q);
            }
            if let Some(o) = other.get_mut(q) {
                *o = Some(p);
            }
        }
    }
    // The node at the other end of each port's arc, by its root.
    let mut parent = if halves {
        node_roots(&entries)
    } else {
        (0..keys.len()).collect()
    };
    let home: Vec<Option<usize>> = other
        .iter()
        .map(|o| {
            o.filter(|&k| is_node(k))
                .map(|k| union_find::root(&mut parent, k))
        })
        .collect();
    let mut bridged = vec![false; keys.len()];
    // The ports whose arcs run inside a node, with its root.
    let mut inside: Vec<(usize, usize)> = Vec::new();
    // The ports one arc ends at on a cell's outer edge: the only ones a bridge joins.
    let ends: Vec<usize> = (0..keys.len())
        .filter(|&i| degree.get(i) == Some(&1) && info(i).is_some_and(|(k, _)| outer(&k)))
        .collect();
    let shares = |a: [f64; 2], s: [f64; 2]| {
        let lo = a[0].min(a[1]).max(s[0].min(s[1]));
        let hi = a[0].max(a[1]).min(s[0].max(s[1]));
        lo < hi
    };
    // Whether the arc at port `i` only turns a corner of its cell: it runs from this edge to the
    // one beside it, and its ends are one place, to the bit or within the slack either is known
    // to. Where a curve touches a knot line at a knot the arc's length is the rounding of its
    // ends, nothing or some of that slack by the last digits (PF11615).
    let turns = |i: usize| {
        let (Some((ki, (pi, si, _))), Some((km, (pm, sm, _)))) =
            (info(i), other.get(i).copied().flatten().and_then(info))
        else {
            return false;
        };
        same_bits(pi, pm)
            || !km.is_node()
                && outer(&km)
                && km.horizontal != ki.horizontal
                && (pi.x - pm.x).abs() + (pi.y - pm.y).abs() <= si.max(sm)
    };
    let mut pairs: Vec<[usize; 2]> = Vec::new();
    let mut crowds: Vec<Crowd> = Vec::new();
    let mut crowded = vec![false; keys.len()];
    // The crowd of port `i`, refused there: its ports leave the pairing.
    let mut crowd_at = |i: usize, crowded: &mut [bool]| {
        let apart = |p: Point2, q: Point2| (p.x - q.x).abs() + (p.y - q.y).abs();
        let mut members = vec![i];
        let mut next = 0;
        while let Some((_, (p, s, _))) = members.get(next).and_then(|&m| info(m)) {
            next += 1;
            for &j in &ends {
                let near =
                    info(j).is_some_and(|(_, (q, t, _))| !on_rim(q) && apart(p, q) <= s.max(t));
                if near && !members.contains(&j) {
                    members.push(j);
                }
            }
        }
        // A piece's own node there: an arc of the crowd's ends at it, or it lies beside one.
        let beside = |n: usize| {
            let joined = |m: usize| other.get(m).copied().flatten() == Some(n);
            info(n).is_some_and(|(_, (pn, sn, _))| {
                members.iter().any(|&m| {
                    joined(m) || info(m).is_some_and(|(_, (p, s, _))| apart(p, pn) <= s + sn)
                })
            })
        };
        let key = |x: &usize| keys.get(*x).copied();
        crowds.push(Crowd {
            nodes: (nodes.iter().filter(|&&n| beside(n)))
                .filter_map(key)
                .collect(),
            ports: members.iter().filter_map(key).collect(),
            stall: info(i).map_or_else(
                || unresolved_at(ne.mid(), 0.0),
                |(_, (p, s, _))| unresolved_at(p, s),
            ),
        });
        for m in members {
            if let Some(c) = crowded.get_mut(m) {
                *c = true;
            }
        }
    };
    for &i in &ends {
        let Some((ki, (pi, si, span_i))) = info(i) else {
            continue;
        };
        if on_rim(pi) || bridged.get(i) == Some(&true) || crowded.get(i) == Some(&true) {
            continue;
        }
        let mut found = Vec::new();
        for &j in &ends {
            let Some((kj, (pj, sj, _))) = info(j) else {
                continue;
            };
            if kj.cell == ki.cell {
                continue;
            }
            let d = (pi.x - pj.x).abs() + (pi.y - pj.y).abs();
            if d <= si.max(sj) {
                found.push(j);
            }
        }
        if found.len() > 1 {
            found.retain(|&j| {
                info(j).is_some_and(|(kj, (pj, _, _))| {
                    let (x, y) = if ki.horizontal {
                        (pi.y, pj.y)
                    } else {
                        (pi.x, pj.x)
                    };
                    kj.horizontal == ki.horizontal && kj.line != ki.line && at(x, y)
                })
            });
            if found.is_empty() {
                crowd_at(i, &mut crowded);
                continue;
            }
            // Knots closer together than the slack (a net whose knot vector holds a few
            // distinct values within ulps of one knot, e.g. 0.2499999999999984 and
            // 0.25000000000000083, PF3607) leave cells of no width between them, each with an
            // arc of no length, and every one of their edges is within the slack and the rim
            // rounding of the port. The cell across this edge is the one whose edge lies on
            // the same line: two cells share an edge only at its value, bit for bit, so where
            // exactly one port is there that is the match, and the curve goes on through
            // the cells of no width one edge at a time.
            if found.len() > 1 {
                let line_of = |p: Point2| if ki.horizontal { p.y } else { p.x };
                let on_line: Vec<usize> = found
                    .iter()
                    .copied()
                    .filter(|&j| {
                        info(j).is_some_and(|(_, (pj, _, _))| {
                            line_of(pj).to_bits() == line_of(pi).to_bits()
                        })
                    })
                    .collect();
                if on_line.len() == 1 {
                    found = on_line;
                }
            }
            // At a corner of four cells the port lies on two edges, and the cell across
            // the corner has a port on the same line too. Where the curve only grazes a
            // cell at that corner (it touches a knot line at a knot), the cell holds an arc
            // of no length there, both its ends the one point, and the curve passes through
            // it from the cell across the edge the two share over a length. That one is the
            // match when it is the only one; at a node, where every arc leaves the corner,
            // the crossing is refused as before (PF1131).
            if found.len() > 1 {
                let grazes = |j: usize, pj: Point2| {
                    let end = other.get(j).copied().flatten().and_then(info);
                    end.is_some_and(|(_, (q, _, _))| same_bits(q, pj))
                };
                let through: Vec<usize> = found
                    .iter()
                    .copied()
                    .filter(|&j| {
                        info(j).is_some_and(|(_, (pj, _, s))| shares(span_i, s) && grazes(j, pj))
                    })
                    .collect();
                if through.len() == 1 {
                    found = through;
                } else {
                    // The port's own cell is the one grazed: the curve passes the corner
                    // from the cell across this edge, on the segment the two share over a
                    // length, to the cell across the other edge, never to the one across
                    // the corner (PF2456). The same from the other side, where the cell across is
                    // grazed by an arc with some length (`turns`): the one crossing on that
                    // segment, and no other there, is this one (PF11615).
                    let across: Vec<usize> = found
                        .iter()
                        .copied()
                        .filter(|&j| info(j).is_some_and(|(_, (_, _, s))| shares(span_i, s)))
                        .collect();
                    if let [j] = across.as_slice()
                        && (turns(i) || turns(*j))
                    {
                        found = across;
                    }
                }
            }
            // Two pieces sharing an edge see a crossing on it at the same bits, over the same
            // segment. Where the two ports still left beside a node are two crossings of one
            // segment of the edge, seen from the piece across it (the node's two branches
            // crossing the edge closer together than the slack), the one at the same point is
            // the match (PF1148), when the two are further apart than the node's rounding
            // floor: nearer, they are not told apart from one point of the node (the torus
            // figure eight's node inside a piece, 1.2e-6 floor at a 1e-6 coincidence). Only
            // a crowd that would be refused is decided so. A crowd at a corner of pieces,
            // its ports on different segments, stays refused.
            // The floor along the segment of the node the ports lie beside, the largest of
            // such nodes'; `None` beside no node.
            let floor = nodes
                .iter()
                .filter_map(|&n| info(n))
                .filter(|(_, (pn, sn, _))| (pi.x - pn.x).abs() + (pi.y - pn.y).abs() <= si + sn)
                .map(|(_, (_, _, [fu, fv]))| if ki.horizontal { fu } else { fv })
                .reduce(f64::max);
            let along = |p: Point2| if ki.horizontal { p.x } else { p.y };
            let points: Vec<f64> = found
                .iter()
                .filter_map(|&j| info(j).map(|(_, (pj, _, _))| along(pj)))
                .collect();
            let apart = match (floor, points.as_slice()) {
                (Some(f), [x, y]) => (x - y).abs() > f,
                _ => false,
            };
            let bits = |x: [f64; 2]| x.map(f64::to_bits);
            let segment = found.first().and_then(|&j| info(j)).map(|(kj, _)| kj.cell);
            let one_segment = found.iter().all(|&j| {
                info(j).is_some_and(|(kj, (_, _, span_j))| {
                    Some(kj.cell) == segment && bits(span_j) == bits(span_i)
                })
            });
            // Or two crossings of one edge on its two segments either side of a knot (the
            // node's branches crossing the edge either side of the knot it lies at): each
            // segment of the piece across that edge, one of them the port's own, the other
            // sharing its end at the same bits (PF1585).
            let line = found
                .first()
                .and_then(|&j| info(j))
                .map(|(kj, _)| (kj.line, kj.horizontal));
            let touching = |s: [f64; 2]| {
                let [a, b] = bits(s);
                let [c, d] = bits(span_i);
                a == c || a == d || b == c || b == d
            };
            let two_segments = found.iter().all(|&j| {
                info(j).is_some_and(|(kj, (_, _, span_j))| {
                    Some(kj.cell) == segment
                        && Some((kj.line, kj.horizontal)) == line
                        && (bits(span_j) == bits(span_i) || touching(span_j))
                })
            });
            if found.len() == 2 && (one_segment || two_segments) && apart {
                let exact: Vec<usize> = found
                    .iter()
                    .copied()
                    .filter(|&j| {
                        info(j).is_some_and(|(_, (pj, _, span_j))| {
                            same_bits(pi, pj) && bits(span_j) == bits(span_i)
                        })
                    })
                    .collect();
                if exact.len() == 1 {
                    found = exact;
                }
            }
            // A dip across the edge (PF1542): the curve passes into the piece across and
            // straight back, crossing the edge twice closer together than the slack, where
            // it touches the edge's line (its extreme there falls on a knot line). One piece
            // holds the dip, an arc whose two ends are both on this edge; the other sees the
            // same two crossings as the ends of two arcs. Either pairing of the two and two
            // makes the one chain (the arcs on this side, the dip between them), so the
            // pairing is no guess: the crossings are paired in their order along the edge,
            // which keeps the chain from doubling back. That holds only where the two
            // crossings are told apart ([`told_apart`]); otherwise, and for any other crowd,
            // the crossing stays refused.
            if found.len() == 2 {
                let mates: Vec<usize> = ends
                    .iter()
                    .copied()
                    .filter(|&m| {
                        m != i
                            && info(m).is_some_and(|(km, (pm, sm, _))| {
                                km.cell == ki.cell
                                    && km.horizontal == ki.horizontal
                                    && km.line == ki.line
                                    && (pi.x - pm.x).abs() + (pi.y - pm.y).abs() <= si.max(sm)
                            })
                    })
                    .collect();
                let ends_of_one = |p: usize, q: usize| other.get(p).copied().flatten() == Some(q);
                if let ([m], [j0, j1]) = (mates.as_slice(), found.as_slice())
                    && (ends_of_one(*j0, *j1) || ends_of_one(i, *m))
                {
                    let place = |x: usize| info(x).map(|(_, (p, _, _))| along(p));
                    if let (Some(a), Some(b), Some(c), Some(d)) =
                        (place(i), place(*m), place(*j0), place(*j1))
                        && told_apart([a, b], [c, d])
                    {
                        let first = if c < d { *j0 } else { *j1 };
                        let second = if c < d { *j1 } else { *j0 };
                        found = vec![if a < b { first } else { second }];
                    }
                }
            }
            // The halves of one node on the cells' common edge: its branches cross the edge
            // inside it, and each arc from a crossing here ends at that node on either side.
            // Whichever way they pair, each pair is a loop inside the node, dropped below
            // (PF7135: two equal spindles 45 degrees apart, the node on both widest circles,
            // the crossings 1.6e-9 apart).
            let own = home.get(i).copied().flatten();
            if halves
                && found.len() > 1
                && own.is_some()
                && found.iter().all(|&j| home.get(j).copied().flatten() == own)
            {
                found.retain(|&j| bridged.get(j) == Some(&false));
                found.truncate(1);
                if found.is_empty() {
                    crowd_at(i, &mut crowded);
                    continue;
                }
            }
        }
        // A cell just grazed at a knot has two ends at one place (`turns`).
        // If the cell across one side was screened out, the sole
        // candidate can belong to the other side of this same arc.
        // Leave this end loose for the field trim. A loose end on
        // the face still refuses the chain.
        if let [j] = found.as_slice()
            && let Some((kj, (pj, dj, sj))) = info(*j)
            && ki.horizontal != kj.horizontal
            && turns(i)
            && let Some((km, (pm, dm, sm))) = other.get(i).copied().flatten().and_then(info)
            && km.cell == ki.cell
            && km.horizontal == kj.horizontal
            && km.line != kj.line
            && outer(&km)
            && (pm.x - pj.x).abs() + (pm.y - pj.y).abs() <= dm.max(dj)
            && shares(sm, sj)
        {
            continue;
        }
        match found.as_slice() {
            [] => {
                // Both branches of a node on the cells' common edge cross that edge inside
                // the node, and only one of its halves reads them: the other's edge signs differ by
                // rounding (PF7135: a node on the net's middle line, the crossings 1.3e-14 apart).
                // Each such arc runs from the node to the node, inside it: its end here is
                // the node, and the loop is dropped below. Only for an even count, all inside
                // the half across the edge; any other end stays loose.
                let Some(own) = home.get(i).copied().flatten().filter(|_| halves) else {
                    continue;
                };
                let across = nodes.iter().any(|&n| {
                    info(n).is_some_and(|(kn, (pn, sn, _))| {
                        kn.cell != ki.cell && (pi.x - pn.x).abs() + (pi.y - pn.y).abs() <= sn
                    }) && union_find::root(&mut parent, n) == own
                });
                let alike = ends
                    .iter()
                    .filter(|&&m| {
                        home.get(m).copied().flatten() == Some(own)
                            && bridged.get(m) == Some(&false)
                            && info(m).is_some_and(|(km, _)| {
                                km.cell == ki.cell
                                    && km.horizontal == ki.horizontal
                                    && km.line == ki.line
                            })
                    })
                    .count();
                if across && alike % 2 == 0 {
                    inside.push((i, own));
                }
            }
            [j] if bridged.get(*j) != Some(&true) => {
                pairs.push([i, *j]);
                for x in [i, *j] {
                    if let Some(b) = bridged.get_mut(x) {
                        *b = true;
                    }
                }
            }
            _ => crowd_at(i, &mut crowded),
        }
    }
    // A pair made before its crowd was met is the crowd's.
    let pairs = (pairs.iter())
        .filter(|p| !p.iter().any(|&x| crowded.get(x) == Some(&true)))
        .filter_map(|&[i, j]| Some([keys.get(i).copied()?, keys.get(j).copied()?]))
        .collect();
    let inside = (inside.iter())
        .filter_map(|&(i, own)| Some((keys.get(i).copied()?, keys.get(own).copied()?)))
        .collect();
    Paired {
        pairs,
        inside,
        crowds,
    }
}

/// The ports, each a root, but the nodes of different cells within their reaches of one
/// another: one node seen from two cells (it lies on their common edge) is one node.
fn node_roots(entries: &[(PortKey, Port)]) -> Vec<usize> {
    let info = |i: usize| entries.get(i).copied();
    let mut parent: Vec<usize> = (0..entries.len()).collect();
    let nodes: Vec<usize> = (0..entries.len())
        .filter(|&i| info(i).is_some_and(|(k, _)| k.is_node()))
        .collect();
    for (at_i, &i) in nodes.iter().enumerate() {
        let Some((ki, (pi, si, _))) = info(i) else {
            continue;
        };
        for &j in nodes.iter().skip(at_i + 1) {
            let Some((kj, (pj, sj, _))) = info(j) else {
                continue;
            };
            let d = (pi.x - pj.x).abs() + (pi.y - pj.y).abs();
            if kj.cell != ki.cell && d <= si + sj {
                union_find::join(&mut parent, i, j);
            }
        }
    }
    parent
}

/// The chains of `arcs` joined through the ports `paired` pairs.
fn chains(
    ne: &Extent2d,
    arcs: &[ArcOut],
    ports: &BTreeMap<PortKey, Port>,
    touched: &[Extent2d],
    paired: &Paired,
) -> Result<Vec<Chain>, StallAt> {
    let entries: Vec<(PortKey, Port)> = ports.iter().map(|(k, v)| (*k, *v)).collect();
    let keys: Vec<PortKey> = entries.iter().map(|(k, _)| *k).collect();
    let index: BTreeMap<PortKey, usize> = keys.iter().enumerate().map(|(i, k)| (*k, i)).collect();
    let info = |i: usize| entries.get(i).copied();
    let on_rim = |uv: Point2| on_rim(ne, touched, uv);
    let is_node = |i: usize| keys.get(i).is_some_and(PortKey::is_node);
    let mut parent = node_roots(&entries);
    for [i, j] in &paired.pairs {
        let (Some(&i), Some(&j)) = (index.get(i), index.get(j)) else {
            continue;
        };
        let (ri, rj) = (
            union_find::root(&mut parent, i),
            union_find::root(&mut parent, j),
        );
        if let Some(slot) = parent.get_mut(rj) {
            *slot = ri;
        }
    }
    for (i, own) in &paired.inside {
        let (Some(&i), Some(&own)) = (index.get(i), index.get(own)) else {
            continue;
        };
        let own = union_find::root(&mut parent, own);
        // `i` is still a set of its own: `pair` lists a port here only where no other end is
        // within reach of it, so no pair holds it.
        if let Some(slot) = parent.get_mut(i) {
            *slot = own;
        }
    }
    // Incidence by root.
    let mut incident: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (ai, a) in arcs.iter().enumerate() {
        for (end, k) in a.ports.iter().enumerate() {
            let Some(&i) = index.get(k) else { continue };
            let r = union_find::root(&mut parent, i);
            incident.entry(r).or_default().push((ai, end));
        }
    }
    for (r, list) in &incident {
        // A node inside meets an even count of arcs; one on the rim may meet any (its
        // other branches leave the extent there).
        let rim_node = info(*r).is_some_and(|(_, (p, _, _))| on_rim(p));
        if is_node(*r) && list.len() % 2 == 1 && !rim_node {
            let at = info(*r).map_or_else(|| ne.mid(), |(_, (p, _, _))| p);
            return Err(unresolved_at(at, 0.0));
        }
        if list.len() > 2 && !is_node(*r) {
            let at = info(*r).map_or_else(|| ne.mid(), |(_, (p, _, _))| p);
            return Err(unresolved_at(at, 0.0));
        }
    }
    let port_root =
        |parent: &mut Vec<usize>, k: &PortKey| index.get(k).map(|&i| union_find::root(parent, i));
    let mut used = vec![false; arcs.len()];
    let mut chains = Vec::new();
    // The ends first (in port order), then the loops.
    let stops = |r: usize, l: &[(usize, usize)]| {
        if is_node(r) {
            l.len() != 2 || info(r).is_some_and(|(_, (p, _, _))| on_rim(p))
        } else {
            l.len() == 1
        }
    };
    let starts: Vec<(usize, usize, usize)> = incident
        .iter()
        .filter(|(r, l)| stops(**r, l))
        .flat_map(|(r, l)| l.iter().map(|&(a, e)| (*r, a, e)))
        .collect();
    let end_kind = |r: usize| {
        if is_node(r) {
            return Open::Node(r);
        }
        info(r).map_or(
            Open::Loose,
            |(_, (p, _, _))| if on_rim(p) { Open::Rim } else { Open::Loose },
        )
    };
    for (r, a0, e0) in starts {
        if used.get(a0) == Some(&true) {
            continue;
        }
        let mut verts: Vec<(Point2, f64)> = Vec::new();
        let (mut a, mut from_end) = (a0, e0);
        let (mut sag, mut net, mut d2) = (0.0_f64, 0.0_f64, 0.0_f64);
        let last_root;
        loop {
            let Some(arc) = arcs.get(a) else {
                return Err(unresolved_at(ne.mid(), 0.0));
            };
            if let Some(u) = used.get_mut(a) {
                *u = true;
            }
            sag = sag.max(arc.sag);
            let mut vs = arc.verts.clone();
            if from_end == 1 {
                vs.reverse();
            }
            net = joined_net(net.max(arc.net), &verts, &vs, d2.max(arc.d2));
            d2 = d2.max(arc.d2);
            let skip = usize::from(!verts.is_empty());
            verts.extend(vs.into_iter().skip(skip));
            let other = arc.ports.get(1 - from_end).copied();
            let Some(rn) = other.and_then(|k| port_root(&mut parent, &k)) else {
                return Err(unresolved_at(ne.mid(), 0.0));
            };
            let next = incident
                .get(&rn)
                .filter(|l| !(is_node(rn) && stops(rn, l)))
                .and_then(|l| l.iter().find(|&&(x, _)| x != a || l.len() == 1).copied());
            match next {
                Some((na, ne_)) if na != a && used.get(na) == Some(&false) => {
                    a = na;
                    from_end = ne_;
                }
                _ => {
                    last_root = rn;
                    break;
                }
            }
        }
        // A chain from a node back to it within the node's reach is inside the node.
        let inside_node = r == last_root
            && is_node(r)
            && info(r).is_some_and(|(_, (p, s, _))| {
                verts
                    .iter()
                    .all(|(v, _)| (v.x - p.x).abs() + (v.y - p.y).abs() <= 2.0 * s)
            });
        if !inside_node {
            chains.push(Chain {
                verts,
                ends: Some([end_kind(r), end_kind(last_root)]),
                sag,
                net,
                d2,
            });
        }
    }
    for a0 in 0..arcs.len() {
        if used.get(a0) != Some(&false) {
            continue;
        }
        let mut verts: Vec<(Point2, f64)> = Vec::new();
        let (mut a, mut from_end) = (a0, 0_usize);
        let (mut sag, mut net, mut d2) = (0.0_f64, 0.0_f64, 0.0_f64);
        while let Some(arc) = arcs.get(a) {
            if let Some(u) = used.get_mut(a) {
                *u = true;
            }
            sag = sag.max(arc.sag);
            let mut vs = arc.verts.clone();
            if from_end == 1 {
                vs.reverse();
            }
            net = joined_net(net.max(arc.net), &verts, &vs, d2.max(arc.d2));
            d2 = d2.max(arc.d2);
            let skip = usize::from(!verts.is_empty());
            verts.extend(vs.into_iter().skip(skip));
            let other = arc.ports.get(1 - from_end).copied();
            let Some(rn) = other.and_then(|k| port_root(&mut parent, &k)) else {
                break;
            };
            let next = incident.get(&rn).and_then(|l| {
                l.iter()
                    .find(|&&(x, e)| (x, e) != (a, 1 - from_end))
                    .copied()
            });
            match next {
                Some((na, ne_)) if used.get(na) == Some(&false) => {
                    a = na;
                    from_end = ne_;
                }
                _ => break,
            }
        }
        // The loop's last vertex is its first: where it is not quite, its chord to the first
        // joins the loop.
        if verts.len() > 1
            && let Some((l, _)) = verts.pop()
            && let (Some(&(f, _)), Some(&(p, _))) = (verts.first(), verts.last())
            && l != f
        {
            net = net.max(chord_net(p, f, d2));
        }
        chains.push(Chain {
            verts,
            ends: None,
            sag,
            net,
            d2,
        });
    }
    Ok(chains)
}

mod crease;

#[cfg(test)]
mod tests;
