// Written for solidcorex. Apache-2.0.
//! Edits of a surface's control net (row PT22): which control points are one point and move
//! together, within one surface ([`NurbsSurface::net_ties`]: a closed surface's seam, a pole)
//! and across an edge two surfaces share ([`seam_twins`]); points moved to places
//! ([`NurbsSurface::with_points_moved`]); and a soft move, picked points moved by one
//! displacement and the points about them by a falloff of it ([`NurbsSurface::displaced`],
//! [`net_weights`]).
//!
//! A port of the pin's kernel half of control-point editing (solidcore, not upstream):
//! `nurbs::srf_seam::seam_twins`, `nurbs::b_spline_surface::net_ties`,
//! `nurbs::srf_basic::{displace_cpts, falloff_weight}` and the net logic of
//! `solidcore-ops::surface_cvs` (`move_cvs`, `move_net`, `net_weights`), its method kept.
//! Every edit is exact: a moved point is where it was put (or moved by `t delta`, to
//! rounding of one addition), the knots, degrees and weights are kept, and nothing else
//! moves.
//!
//! **Twins across a seam.** Two B-spline curves of one degree on one knot vector (up to the
//! affine map between their parameters) and one set of weights are the same curve exactly
//! when their control points agree (The NURBS Book, 2nd ed., §10.3, the compatibility
//! skinning relies on). A surface's boundary curve is its boundary row of control points on
//! the knots along it when its knots across are clamped at that side (§3.4). So where two
//! surfaces' boundary rows along an edge are compatible and their points within the
//! tolerance of each other, moving a point of one row and its twin of the other to one place
//! keeps the two boundaries one curve: the seam stays shut by construction. Rows that are not
//! compatible have no twins, and why is returned as data ([`SeamMismatch`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `srf_seam::seam_twins(&Surface, Boundary, &Surface, Boundary, tol) -> Seam` | [`seam_twins`] |
//! | `srf_seam::{Seam, SeamMismatch}` | [`Seam`], [`SeamMismatch`] (`Unclamped { a }` is `Unclamped { first }`) |
//! | `BSplineSurface::net_ties(tol)` | [`NurbsSurface::net_ties`] |
//! | `Surface::displace_cpts(&mut self, moves, delta)` | [`NurbsSurface::displace`], a new surface |
//! | `srf_basic::falloff_weight(FalloffShape, radius, d)` | [`falloff_weight`] over an `Option<Falloff>` (the ops form) |
//! | ops `surface_cvs::{Picks, Shape, Falloff, net_weights}` | [`Picks`], [`FalloffShape`], [`Falloff`], [`net_weights`] |
//! | ops `move_cvs`, `move_net` (the net part) | [`NurbsSurface::with_points_moved`], [`NurbsSurface::displaced`] |
//! | `SolidError::invalid_input` with a reason string | [`NetEditError`], a typed cause each |

use std::collections::BTreeMap;

use core::fmt;

use scx_base::union_find::Sets;
use scx_num::error::ErrorKind;
use scx_num::math::EFF_ZERO_PARAM;

use crate::{Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// A control point by its u index (row) and v index (column).
pub type Index = (usize, usize);

/// The most points a net edit takes (rows times columns): the pin's `REBUILD_MAX_SAMPLES`.
pub const MAX_NET_POINTS: usize = 1 << 20;

/// Why a net edit was refused.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum NetEditError {
    /// A tolerance not finite or below zero.
    Tolerance {
        /// The tolerance given.
        tol: f64,
    },
    /// A control point past the net.
    IndexPast {
        /// Its u index.
        row: usize,
        /// Its v index.
        column: usize,
    },
    /// A place, a displacement or a fraction not finite.
    NotFinite,
    /// No picks, or a pick past the net.
    Picks,
    /// A net of no points or more than [`MAX_NET_POINTS`].
    NetSize {
        /// Its rows.
        rows: usize,
        /// Its columns.
        cols: usize,
    },
    /// A boundary row of fewer than two points, or knots along it with no span.
    ShortRow,
    /// The edited surface was refused (a moved point overflowed). A context frame over the
    /// error.
    Surface(NurbsSurfaceError),
}

impl NetEditError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Tolerance { .. } => "net_edit_tolerance",
            Self::IndexPast { .. } => "net_edit_index_past",
            Self::NotFinite => "net_edit_not_finite",
            Self::Picks => "net_edit_picks",
            Self::NetSize { .. } => "net_edit_net_size",
            Self::ShortRow => "net_edit_short_row",
            Self::Surface(_) => "net_edit_surface",
        }
    }
}

impl fmt::Display for NetEditError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Tolerance { tol } => write!(f, "a tolerance of {tol}: it is finite and >= 0"),
            Self::IndexPast { row, column } => {
                write!(f, "control point ({row}, {column}) is past the net")
            }
            Self::NotFinite => f.write_str("a place, displacement or fraction not finite"),
            Self::Picks => f.write_str("no picks, or a pick past the net"),
            Self::NetSize { rows, cols } => write!(
                f,
                "a net of {rows} by {cols}: at least one point and at most {MAX_NET_POINTS}"
            ),
            Self::ShortRow => {
                f.write_str("a boundary row of fewer than two points or knots with no span")
            }
            Self::Surface(_) => f.write_str("the edited surface was refused"),
        }
    }
}

impl std::error::Error for NetEditError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NurbsSurfaceError> for NetEditError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(e)
    }
}

type Result<T> = core::result::Result<T, NetEditError>;

const fn check_tol(tol: f64) -> Result<()> {
    if tol.is_finite() && tol >= 0.0 {
        Ok(())
    } else {
        Err(NetEditError::Tolerance { tol })
    }
}

/// Whether `x <= limit`, false when either is NaN.
fn within(x: f64, limit: f64) -> bool {
    x <= limit
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Whether the first (`start`) or last `degree + 1` of `knots` are one value.
fn clamped_at(knots: &[f64], degree: usize, start: bool) -> bool {
    let ends = if start {
        knots.get(..=degree)
    } else {
        knots
            .len()
            .checked_sub(degree.saturating_add(1))
            .and_then(|s| knots.get(s..))
    };
    ends.is_some_and(|e| e.first().is_some_and(|f| e.iter().all(|k| k == f)))
}

/// Why two boundary rows are not one curve's control polygon, so a seam along them has no
/// twins. The rows are the first surface's (`a`) and the second's (`b`); an `index` counts
/// along `a`'s row (or its knots) from its start.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum SeamMismatch {
    /// A surface's knots across the seam are not clamped at its side, so its boundary row is
    /// not its boundary curve: `first` for `a`'s, else `b`'s.
    Unclamped {
        /// Whether it is `a`'s side.
        first: bool,
    },
    /// The rows' degrees along the seam differ.
    Degree {
        /// `a`'s degree along the seam.
        a: usize,
        /// `b`'s.
        b: usize,
    },
    /// The rows have different numbers of knots (so of points) along the seam.
    KnotCount {
        /// `a`'s knots along the seam.
        a: usize,
        /// `b`'s.
        b: usize,
    },
    /// Knot `index` along the seam is at another place on the two rows (each mapped affinely
    /// onto `[0, 1]`, the way round the rows' ends pair).
    Knots {
        /// The knot's index along `a`'s knots.
        index: usize,
    },
    /// The weight of point `index` differs on the two rows (each over its row's first).
    Weights {
        /// The point's index along `a`'s row.
        index: usize,
    },
    /// Point `index` of `a`'s row and its twin are `gap` apart, past the tolerance. For
    /// `index` 0, no way round of `b`'s row pairs both of `a`'s first two points with it:
    /// `gap` is the nearer way round's larger distance.
    Points {
        /// The point's index along `a`'s row.
        index: usize,
        /// How far apart it and its twin are.
        gap: f64,
    },
}

impl fmt::Display for SeamMismatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Unclamped { first } => write!(
                f,
                "the {} surface's knots across it are not clamped",
                if first { "first" } else { "second" }
            ),
            Self::Degree { a, b } => write!(f, "its rows are of degree {a} and {b}"),
            Self::KnotCount { a, b } => write!(f, "its rows have {a} and {b} knots"),
            Self::Knots { index } => write!(f, "its rows' knot {index} differs"),
            Self::Weights { index } => write!(f, "its rows' weight {index} differs"),
            Self::Points { index, gap } => {
                write!(f, "its rows' point {index} is {gap} from its twin")
            }
        }
    }
}

/// The twins across a seam ([`seam_twins`]).
#[derive(Clone, Debug, PartialEq)]
pub enum Seam {
    /// The rows are one curve's: each point of `a`'s row with its twin on `b`'s, in the
    /// order of `a`'s row.
    Tied(Vec<(Index, Index)>),
    /// The rows are not one curve's, and why.
    Mismatched(SeamMismatch),
}

/// A surface's boundary row along `side`: its points' indices in order, the knots along it,
/// its degree along it, and whether the knots across are clamped at that side.
struct Row<'a> {
    at: Vec<Index>,
    knots: &'a [f64],
    degree: usize,
    clamped: bool,
}

fn row(s: &NurbsSurface<3>, side: Boundary) -> Row<'_> {
    let (rows, cols) = (s.points().nrows(), s.points().ncols());
    let across = match side.along() {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let start = matches!(side, Boundary::UMin | Boundary::VMin);
    let clamped = clamped_at(s.knots(across), s.degree(across), start);
    let at = match side {
        Boundary::UMin | Boundary::UMax => {
            let i = if start { 0 } else { rows.saturating_sub(1) };
            (0..cols).map(|j| (i, j)).collect()
        }
        Boundary::VMin | Boundary::VMax => {
            let j = if start { 0 } else { cols.saturating_sub(1) };
            (0..rows).map(|i| (i, j)).collect()
        }
    };
    Row {
        at,
        knots: s.knots(side.along()),
        degree: s.degree(side.along()),
        clamped,
    }
}

/// Point `at` of `s`, Euclidean, with its weight (1 for a polynomial surface).
fn point(s: &NurbsSurface<3>, (i, j): Index) -> Result<([f64; 3], f64)> {
    let p = *s
        .points()
        .get(i, j)
        .ok_or(NetEditError::IndexPast { row: i, column: j })?;
    let w = s
        .weights()
        .and_then(|w| w.get(i, j))
        .copied()
        .unwrap_or(1.0);
    Ok((p, w))
}

/// Knot `k` of `knots` mapped affinely onto `[0, 1]`, counted from the end when `reversed`
/// (and then measured from it).
fn unit(knots: &[f64], k: usize, reversed: bool) -> Result<f64> {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Err(NetEditError::ShortRow);
    };
    let span = last - first;
    if !within(f64::MIN_POSITIVE, span) {
        return Err(NetEditError::ShortRow);
    }
    let at = |i: usize| knots.get(i).copied().ok_or(NetEditError::ShortRow);
    if reversed {
        let i = knots
            .len()
            .checked_sub(k.saturating_add(1))
            .ok_or(NetEditError::ShortRow)?;
        Ok((last - at(i)?) / span)
    } else {
        Ok((at(k)? - first) / span)
    }
}

/// The twins of `a`'s boundary row along `side_a` on `b`'s along `side_b`, the two meeting
/// along one edge: each point of `a`'s row with the point of `b`'s that is the same control
/// point of the edge's curve, or why the rows are not one curve's control polygon (the module
/// notes).
///
/// The rows pair the way round their ends meet: `a`'s first two points within `tol` of `b`'s
/// first two, or of its last two (two, not only the ends, so a closed row pairs the way it
/// runs). Then the knots along both rows, mapped affinely onto `[0, 1]` that way round, must
/// agree to [`EFF_ZERO_PARAM`], as must each point's weight over its row's first, and every
/// pair of points must be within `tol` (a distance in model units: the body's tolerance).
///
/// # Errors
///
/// [`NetEditError::Tolerance`] for a `tol` not finite or below zero;
/// [`NetEditError::ShortRow`] for a row of fewer than two points or knots with no span.
pub fn seam_twins(
    a: &NurbsSurface<3>,
    side_a: Boundary,
    b: &NurbsSurface<3>,
    side_b: Boundary,
    tol: f64,
) -> Result<Seam> {
    check_tol(tol)?;
    let (ra, rb) = (row(a, side_a), row(b, side_b));
    let mismatch = |m| Ok(Seam::Mismatched(m));
    if !ra.clamped {
        return mismatch(SeamMismatch::Unclamped { first: true });
    }
    if !rb.clamped {
        return mismatch(SeamMismatch::Unclamped { first: false });
    }
    if ra.degree != rb.degree {
        return mismatch(SeamMismatch::Degree {
            a: ra.degree,
            b: rb.degree,
        });
    }
    if ra.knots.len() != rb.knots.len() || ra.at.len() != rb.at.len() {
        return mismatch(SeamMismatch::KnotCount {
            a: ra.knots.len(),
            b: rb.knots.len(),
        });
    }
    let len = ra.at.len();
    let last = len
        .checked_sub(1)
        .filter(|&l| l > 0)
        .ok_or(NetEditError::ShortRow)?;
    let pa = |k: usize| point(a, *ra.at.get(k).ok_or(NetEditError::ShortRow)?);
    let pb = |k: usize| point(b, *rb.at.get(k).ok_or(NetEditError::ShortRow)?);
    let gap = |i: usize, j: usize| -> Result<f64> { Ok(distance(pa(i)?.0, pb(j)?.0)) };
    let forward = gap(0, 0)?.max(gap(1, 1)?);
    let backward = gap(0, last)?.max(gap(1, last - 1)?);
    let reversed = if forward <= tol {
        false
    } else if backward <= tol {
        true
    } else {
        return mismatch(SeamMismatch::Points {
            index: 0,
            gap: forward.min(backward),
        });
    };
    let twin = |k: usize| if reversed { last - k } else { k };
    for k in 0..ra.knots.len() {
        let d = unit(ra.knots, k, false)? - unit(rb.knots, k, reversed)?;
        if !within(d.abs(), EFF_ZERO_PARAM) {
            return mismatch(SeamMismatch::Knots { index: k });
        }
    }
    let (wa0, wb0) = (pa(0)?.1, pb(twin(0))?.1);
    let mut pairs = Vec::with_capacity(len);
    for (k, &ia) in ra.at.iter().enumerate() {
        let ((p, wa), (q, wb)) = (pa(k)?, pb(twin(k))?);
        if !within((wa / wa0 - wb / wb0).abs(), EFF_ZERO_PARAM) {
            return mismatch(SeamMismatch::Weights { index: k });
        }
        let d = distance(p, q);
        if !within(d, tol) {
            return mismatch(SeamMismatch::Points { index: k, gap: d });
        }
        let ib = *rb.at.get(twin(k)).ok_or(NetEditError::ShortRow)?;
        pairs.push((ia, ib));
    }
    Ok(Seam::Tied(pairs))
}

/// The points tied to `p` in `ties` (its group), or `p` alone.
#[must_use]
pub fn tied(ties: &[Vec<Index>], p: Index) -> Vec<Index> {
    ties.iter()
        .find(|g| g.contains(&p))
        .cloned()
        .unwrap_or_else(|| vec![p])
}

/// What [`NurbsSurface::displaced`] moves: whole rows (u indices), whole columns (v indices)
/// or single control points.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Picks {
    /// Every point of these u indices.
    Rows(Vec<usize>),
    /// Every point of these v indices.
    Columns(Vec<usize>),
    /// These points.
    Points(Vec<Index>),
}

/// How a soft move's share falls over the index distance `d` from the picks, with
/// `s = d / (radius + 1)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FalloffShape {
    /// `1 - s`.
    Linear,
    /// `1 - (3 s² - 2 s³)`: flat at the picks and at the radius's edge.
    Smooth,
}

/// A soft selection: the points within `radius` index steps of the picks move too, by the
/// share [`FalloffShape`] gives their distance.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Falloff {
    /// The most index steps from a pick a point moves at: 0 moves the picks alone.
    pub radius: u32,
    /// How the share falls from 1 at the picks.
    pub shape: FalloffShape,
}

/// The share of a soft move taken by a point `d` index steps from the nearest pick: 1 at a
/// pick, falling by the falloff's shape, 0 past its radius (and for every point off the picks
/// without a falloff).
#[must_use]
pub fn falloff_weight(falloff: Option<Falloff>, d: usize) -> f64 {
    let Some(f) = falloff else {
        return if d == 0 { 1.0 } else { 0.0 };
    };
    let Ok(d) = u32::try_from(d) else {
        return 0.0;
    };
    if d > f.radius {
        return 0.0;
    }
    let s = f64::from(d) / (f64::from(f.radius) + 1.0);
    match f.shape {
        FalloffShape::Linear => 1.0 - s,
        FalloffShape::Smooth => 1.0 - s * s * (3.0 - 2.0 * s),
    }
}

/// The share table of a `rows` by `cols` net: each point's [`falloff_weight`] at its index
/// distance from the nearest pick. A row pick's distance is along u (`|i - row|`), a column
/// pick's along v (`|j - column|`), a point pick's the larger of the two (the square ring of
/// the net around it).
///
/// # Errors
///
/// [`NetEditError::NetSize`] for a net of no points or more than [`MAX_NET_POINTS`];
/// [`NetEditError::Picks`] for no picks or a pick past the net.
pub fn net_weights(
    rows: usize,
    cols: usize,
    picks: &Picks,
    falloff: Option<Falloff>,
) -> Result<Net<f64>> {
    rows.checked_mul(cols)
        .filter(|&n| n > 0 && n <= MAX_NET_POINTS)
        .ok_or(NetEditError::NetSize { rows, cols })?;
    let (empty, inside) = match picks {
        Picks::Rows(p) => (p.is_empty(), p.iter().all(|&i| i < rows)),
        Picks::Columns(p) => (p.is_empty(), p.iter().all(|&j| j < cols)),
        Picks::Points(p) => (p.is_empty(), p.iter().all(|&(i, j)| i < rows && j < cols)),
    };
    if empty || !inside {
        return Err(NetEditError::Picks);
    }
    let nearest = |i: usize, j: usize| -> usize {
        let d = match picks {
            Picks::Rows(p) => p.iter().map(|&r| i.abs_diff(r)).min(),
            Picks::Columns(p) => p.iter().map(|&c| j.abs_diff(c)).min(),
            Picks::Points(p) => p
                .iter()
                .map(|&(a, b)| i.abs_diff(a).max(j.abs_diff(b)))
                .min(),
        };
        d.unwrap_or(usize::MAX)
    };
    let table = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| falloff_weight(falloff, nearest(i, j)))
        .collect();
    Net::new(rows, cols, table).map_err(NetEditError::Surface)
}

impl NurbsSurface<3> {
    /// The control points that move together, each group in index order and the groups in
    /// the order of their first member; no group for a point that moves alone.
    ///
    /// - **A seam:** in a clamped direction, when the net's first and last lines are one
    ///   curve (each point of one within `tol` of the same point of the other), each point is
    ///   tied to its twin: a cylinder's, a cone's or a sphere's sweep, a torus's two ways.
    /// - **A pole:** a boundary line of a clamped direction whose points all lie within `tol`
    ///   of its first is one point, and all of it is tied: a sphere's poles, a cone's apex.
    ///
    /// Groups that share a point are one group (a torus's four corners). A direction that is
    /// not clamped has no boundary line in its net, so nothing is tied across it. `tol` is a
    /// distance in model units (the body's tolerance).
    ///
    /// # Errors
    ///
    /// [`NetEditError::Tolerance`] for a `tol` not finite or below zero.
    pub fn net_ties(&self, tol: f64) -> Result<Vec<Vec<Index>>> {
        check_tol(tol)?;
        let net = self.points();
        let (nu, nv) = (net.nrows(), net.ncols());
        let at = |(i, j): Index| net.get(i, j).copied().unwrap_or([f64::NAN; 3]);
        let same = |a: Index, b: Index| distance(at(a), at(b)) <= tol;
        let clamped = |axis: ParamAxis| {
            let (k, d) = (self.knots(axis), self.degree(axis));
            clamped_at(k, d, true) && clamped_at(k, d, false)
        };
        let u_line = |i: usize| (0..nv).map(move |j| (i, j)).collect::<Vec<_>>();
        let v_line = |j: usize| (0..nu).map(move |i| (i, j)).collect::<Vec<_>>();
        let mut seams: Vec<(Vec<Index>, Vec<Index>)> = Vec::new();
        let mut boundaries: Vec<Vec<Index>> = Vec::new();
        if let (true, Some(last)) = (clamped(ParamAxis::U), nu.checked_sub(1).filter(|&l| l > 0)) {
            seams.push((u_line(0), u_line(last)));
            boundaries.push(u_line(0));
            boundaries.push(u_line(last));
        }
        if let (true, Some(last)) = (clamped(ParamAxis::V), nv.checked_sub(1).filter(|&l| l > 0)) {
            seams.push((v_line(0), v_line(last)));
            boundaries.push(v_line(0));
            boundaries.push(v_line(last));
        }
        // each group is named by its least member, as in the pin's `Ties`
        let mut ties = Sets::default();
        for (first, last) in &seams {
            if first.iter().zip(last).all(|(&a, &b)| same(a, b)) {
                for (&a, &b) in first.iter().zip(last) {
                    ties.join(a, b);
                }
            }
        }
        for line in &boundaries {
            let Some((&head, rest)) = line.split_first() else {
                continue;
            };
            if !rest.is_empty() && rest.iter().all(|&p| same(head, p)) {
                for &p in rest {
                    ties.join(head, p);
                }
            }
        }
        let mut by_name: BTreeMap<Index, Vec<Index>> = BTreeMap::new();
        for p in ties.keys() {
            by_name.entry(ties.root(p)).or_default().push(p);
        }
        Ok(by_name.into_values().collect())
    }

    /// The surface with control points moved by shares of one displacement: each
    /// `((i, j), t)` of `moves` moves point `(i, j)` by `t delta`, its weight kept. A point
    /// listed twice moves by the sum of its shares. The pin's `Surface::displace_cpts`.
    ///
    /// # Errors
    ///
    /// [`NetEditError::NotFinite`] for a share or `delta` not finite;
    /// [`NetEditError::IndexPast`] for a point past the net; [`NetEditError::Surface`] for a
    /// moved point not finite.
    pub fn displace(&self, moves: &[(Index, f64)], delta: [f64; 3]) -> Result<Self> {
        if !delta.iter().all(|x| x.is_finite()) {
            return Err(NetEditError::NotFinite);
        }
        let mut net = self.points().clone();
        for &((i, j), t) in moves {
            if !t.is_finite() {
                return Err(NetEditError::NotFinite);
            }
            let p = net
                .row_mut(i)
                .and_then(|r| r.get_mut(j))
                .ok_or(NetEditError::IndexPast { row: i, column: j })?;
            for (x, d) in p.iter_mut().zip(delta) {
                *x += t * d;
            }
        }
        Ok(self.with_points(net)?)
    }

    /// The surface with the control points `moves` names moved: `((i, j), to)` puts point
    /// `(i, j)` at `to`, its weight kept, and every point tied to it ([`Self::net_ties`]
    /// within `tol`) there too, so a closed surface stays closed and a pole a point (a later
    /// move wins). A point left where it was, named or not, keeps its homogeneous point bit
    /// for bit ([`Self::with_points`]). The pin's ops `move_cvs`, on the surface.
    ///
    /// # Errors
    ///
    /// As [`Self::net_ties`]; [`NetEditError::NotFinite`] for a place not finite;
    /// [`NetEditError::IndexPast`] for a point past the net.
    pub fn with_points_moved(&self, moves: &[(Index, [f64; 3])], tol: f64) -> Result<Self> {
        let ties = self.net_ties(tol)?;
        let mut net = self.points().clone();
        for &((i, j), to) in moves {
            if !to.iter().all(|x| x.is_finite()) {
                return Err(NetEditError::NotFinite);
            }
            for (a, b) in tied(&ties, (i, j)) {
                *net.row_mut(a)
                    .and_then(|r| r.get_mut(b))
                    .ok_or(NetEditError::IndexPast { row: a, column: b })? = to;
            }
        }
        Ok(self.with_points(net)?)
    }

    /// The surface with the picked control points moved by `delta`, and with a `falloff` the
    /// points about them by their share of it ([`net_weights`]): each point of share `t`
    /// moves by `t delta`, the points tied together ([`Self::net_ties`] within `tol`) each by
    /// the largest share among them, so a closed surface stays closed and a pole a point. The
    /// knots, degrees and weights are kept. The pin's ops `move_net`, on the surface.
    ///
    /// # Errors
    ///
    /// As [`net_weights`], [`Self::net_ties`] and [`Self::displace`].
    pub fn displaced(
        &self,
        picks: &Picks,
        delta: [f64; 3],
        falloff: Option<Falloff>,
        tol: f64,
    ) -> Result<Self> {
        if !delta.iter().all(|x| x.is_finite()) {
            return Err(NetEditError::NotFinite);
        }
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let shares = net_weights(rows, cols, picks, falloff)?;
        let ties = self.net_ties(tol)?;
        let mut shares = shares.into_points();
        let place = |(i, j): Index| i.checked_mul(cols).and_then(|r| r.checked_add(j));
        for group in &ties {
            let most = group
                .iter()
                .filter_map(|&p| place(p).and_then(|n| shares.get(n)))
                .copied()
                .fold(0.0, f64::max);
            for &p in group {
                if let Some(t) = place(p).and_then(|n| shares.get_mut(n)) {
                    *t = most;
                }
            }
        }
        let moves: Vec<(Index, f64)> = (0..rows)
            .flat_map(|i| (0..cols).map(move |j| (i, j)))
            .zip(shares)
            .filter(|&(_, t)| t > 0.0)
            .collect();
        self.displace(&moves, delta)
    }
}

#[cfg(test)]
mod tests;
