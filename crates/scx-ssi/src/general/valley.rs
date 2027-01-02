// Written for solidcorex. Apache-2.0.
//! Tangent curves on the field path (research 73 row `SM6b`, §38): a net piece whose trace
//! refuses or runs long, where the surfaces run tangent (a contact of order 2 along a curve),
//! is cut into valley squares and squares with no exact zero.
//!
//! The proof does not lean on the trace: it holds whether the trace was refused, or only
//! paused (row `PF692`). Along the floor `|g| < coincident W^k`, so the floor is within the
//! tolerance of the field side; the columns' least value is above `-coincident W^k`, so in a
//! valley square the net side passes the field side by no more than the tolerance; and no
//! exact zero lies outside the band about the floor given below. Two crossings may lie inside
//! that band: they are a contact here, the surfaces between them being within the tolerance.
//! That is the depth rule (docs/04 11-27, SS4; confirmed for row PF8689) and nothing is owed for
//! it: two lines 0.01 apart with 4e-7 between the surfaces are one tangency, as in the closed
//! forms. A debt there was tried: every answer of the corpora it marked was a fitted wall
//! tangent to a cylinder or plane, 1e-13 to 2e-5 into it, and none a pair of lines.
//!
//! In a *valley square* one second partial of `sigma g` (say `g_dd`, `d` the square's
//! second parameter after orienting it) is proved at least `lambda > 0`, and
//! `h = sigma g_d` is negative along the edge `d = 0` and positive along `d = 1` over a
//! span `[u_a, u_b]` of `u`: along each of those edges `h` is either strictly of that sign
//! or strictly monotone with one root (by its coefficients), which cuts the span there.
//! Each column `u = const` of `sigma g` in the span is then strictly convex with its least
//! point inside the square: the *floor* `h = 0` is one graph `d = t*(u)` over the span,
//! entering and leaving through any two edges, and the least value `m(u)` of the column is
//! taken on it.
//!
//! A floor *on* an edge (`h` zero within its rounding along the whole edge, as where the
//! tangency runs along a knot line of the net side, between two pieces) belongs to the
//! square below it: a square answers a floor along its upper edge `d = 1`, and a square
//! whose lower edge `d = 0` holds the floor is a *shoulder*, dropped once its least value,
//! within `h^2 / (2 lambda)` of that edge's, is proved above `-coincident W^k`; except on
//! the net side's rim, where no square lies below and the square answers the floor on its
//! lower edge (unless that rim is glued to the opposite one, a closed side's seam, whose
//! square across answers it). A floor whose image in space has no length (along a pole's
//! row) is a touch.
//!
//! The floor is answered as a tangent branch when the surfaces are proved within the
//! coincidence along it: vertices `(u_i, d_i)` on the floor (bisection on `h`), and
//! - along each chord `phi(u) = g(u, l(u))` (`l` the chord in uv) with
//!   `|phi''| <= |g_uu| + 2 |g_ud| |l'| + |g_dd| l'^2`, so
//!   `|phi| <= max(|g_i|, |g_{i+1}|) + |phi''| du^2 / 8 <= coincident W^k`: every point of
//!   the chord's image on the net side lies within the tolerance of the field side;
//! - below the floor, `m(u) >= g_i - h_i^2 / (2 lambda)` at each vertex and
//!   `|m''| = |g_uu - g_ud^2 / g_dd| <= |g_uu| + g_ud^2 / lambda` between, so
//!   `m >= -coincident W^k`: no pair of crossings deeper than the coincidence hides under
//!   the floor. A vertex past it (`g_i < -coincident W^k`) is a crossing, not a tangency:
//!   outside the field side's face, or in a square too large for a trace of its own
//!   (`Margins::traceable`), the square is split (PF815), inside it the square is a
//!   *crossing square* (below). So is a column outside the span whose least value, on the edge
//!   the floor leaves by, is past it; one not proved within it splits the square (row PF7767).
//!
//! A *crossing square* (row PF1829: a tangent line beside a crossing line in one net piece)
//! is one with a deep floor vertex inside the face, or a graph square (`g_s` or `g_t`
//! strictly signed) with two corners proved past the coincidence on opposite sides: its zeros
//! are a crossing, never a contact within the tolerance. It is answered by neither floor nor
//! split; the piece returns it beside its floors, and the field path traces each crossing
//! square as a piece of its own (`field::traced`), its arcs linked with the others' by place.
//! The squares are decided once, by their own proofs, before any is traced.
//!
//! Every exact zero of the square lies where `sigma g <= exact W^k`, so within
//! `sqrt(2 (exact W^k - m) / lambda)` of the floor across it: the band of the tangency,
//! which is wider than the tolerance in space (`sqrt(tol R)`), as the closed forms' tangent
//! lines are. A square whose field is signed past the exact threshold holds no zero and is
//! dropped. Any other square is split, and a piece with a square at the depth limit is
//! refused (its trace's own refusal stands).
//!
//! A *rim strip* answers a square on the net side's rim (not a closed side's seam) that
//! is neither, where a crossing leaves the tangent rim outside the field side's face (row
//! `PT13g`): the square lies within the coincidence whole, and past a strip along its rim
//! edge `tol / (8 |S_d|)` wide in uv (`|S_d|` the piece's bound across the edge) its box is
//! apart from every box of the field side's face the piece meets. Every exact common point
//! of the faces in the square then lies within an eighth of the tolerance of the edge in
//! space, and the edge, within the tolerance of the field side, is the square's floor. It is
//! tried only on a square at the depth floor, which would otherwise refuse the piece.
//!
//! *Rim contact* (row `PF1753`): a net side that meets the field side along its rim to a
//! higher order than two (a curvature section's net on its support plane, `g = c d^3` across
//! the rim) has `g_dd` zero along the rim, so no square on it is a valley square either way.
//! Such a square, when neither orientation is one, is answered by its rim edge from its
//! Bernstein rows across the rim: the first `k >= 2` within the coincidence together, and
//! every coefficient of the rest of one strict sign, at least `beta > 0`. Then `sigma g >=
//! beta d^k - flat` (`flat` the first rows' largest coefficient against `sigma`: a first row
//! of `sigma`'s sign only lifts the field, row PF2438), so no crossing deeper than the
//! coincidence lies in the square, and every exact zero lies within
//! `((exact W^k + flat) / beta)^(1/k)` of the rim across it: the band of a contact of order
//! `k`. The rim, on the net side exactly, is the square's floor; its chords' sag is the net
//! side's bend along the rim alone. A patch on the field side (every row within the
//! coincidence, or rows signed only by their rounding) has no band inside the square and is
//! not answered. Order-2 squares are valley squares and never reach it.
//!
//! *Contact curves* of order 3 and 4 (row `SM12`; the pin's `trace2d::contact_curve`): a
//! square neither orientation takes, where along `d` the `k`-th derivative `d_k` of `g` is of
//! one strict sign (`k` = 3, then 4; at least `kappa > 0`, at most `kappa_max`) and `g_dd` is
//! not. Each column then holds at most `k` zeros, and `d_(k-1) = 0` is one root on each column:
//! the *contact curve* `m`, taken only where it crosses every column of the square (the pin's
//! whole-cell rule), or lies along an edge (`d_(k-1)` zero within its rounding there; the
//! edge's ownership is the order-2 floor's). By Taylor's theorem about `m`, with
//! `|d_j(m)| <= B_j` for `j <= k - 2`, no zero of a column lies farther than `r` from `m` when
//! `sum_j B_j / (j! r^(k-j)) < kappa / k!`, `r` the pin's resolution (1e-5 of the pair's
//! size, [`Margins::res`]) across the square; or every `B_j` is zero to its rounding (a
//! contact to the input's own precision). `B_j` is proved on chords of `m`: `A_i` bounds
//! `|d_i|` along the chord, `m` lies within `delta = A_(k-1) / kappa` of it along each
//! column, and `|d_j(m)| <= sum_(i=j..k-1) A_i delta^(i-j) / (i-j)! + kappa_max
//! delta^(k-j) / (k-j)!`. Each chord's `A_0` is within the coincidence, so the chord's image
//! is within the tolerance of the field side. The curve is the square's floor; a square
//! where it is not proved is split, as before.
//!
//! *Partial floors* (row PF2035): a curve slanted across the squares leaves some through an
//! edge `d = 0` or `d = 1` as well as a side, so it crosses only part of their columns, in
//! either orientation, and no depth removes such squares (a curve through a grid vertex
//! leaves four squares at their corners). Such a *corner square*, crossed along one whole
//! edge's columns and not the other's, is widened by one of its own heights across the
//! edge the curve leaves through (inside the piece, its form restricted from the piece's),
//! and the widened box is proved by the whole-cell rule above: every zero of the box, so
//! of the square, lies within `r` of the curve. The square answers the curve's part inside
//! it, from its side to its end on the edge, an end joined along the edge to the floor of
//! the square across; a square the curve only meets at a corner answers nothing itself
//! (its zeros lie within the band of the curve its neighbours answer), as a shoulder. A
//! corner floor's end that meets no other floor's end refuses the floors, as any end does.
//!
//! The floors of neighbouring squares meet on their common edge, each end at its own root
//! (two squares, or two pieces, see the edge in their own Bernstein forms, and a floor
//! across `t` and one across `s` differ off an exact tangency). They are joined when one
//! lies within the other's *slack*: the stretch of the edge about the end where the convex
//! column is proved within the coincidence, `sigma g(d) <= g_e + |h_e| delta + G delta^2 / 2`
//! with `G` the largest `g_dd`. The joining chord runs along the edge inside it.

use std::cell::OnceCell;
use std::collections::BTreeSet;

use scx_algo::bernstein::{Bernstein2, Bounded, Half, binomial};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};

use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::feet::{Feet, Meter, Stretch};
use super::field::{along, bounds, signed_past};
use super::implicit::Implicit;
use super::net::{Net, up};
use super::pieces::boxes_apart;
use super::zeros::{
    Chain, Open, at_first, casteljau_err, column, diagonal, eval1, lerp, path_bend, range,
    restrict1, strict_sign,
};
use crate::error::SsiError;

/// The deepest square of a valley piece (a piece split this far is refused).
const MAX_DEPTH: u32 = 14;

/// The most chords a valley square's floor is cut into before the square is split.
const MAX_CHORDS: usize = 256;

/// The most chords a square's floor takes for the field side ([`divided`]).
const MAX_STATIONS: usize = 1 << 14;

/// The bisection steps of a column's least point in [`likely`]: its value there is off by the
/// square of the step.
const LIKELY_STEPS: usize = 24;

/// The bisection steps of a floor vertex.
const ROOT_STEPS: usize = 64;

/// One end of a floor: on a line of constant `u` of the net side (`axis` 0) or of constant
/// `v` (`axis` 1), at `along` on it, its square's edge spanning `span`, joinable within
/// `slack`, the exact floor's end within `reach` of `along` (all in the net side's uv).
#[derive(Clone, Copy, Debug)]
pub(super) struct FloorEnd {
    axis: usize,
    fixed: f64,
    along: f64,
    span: [f64; 2],
    slack: f64,
    /// Half the width, along the line, of the certified enclosure of where the exact floor
    /// meets the line (infinite where none is known): the node join's test ([`chains`],
    /// row PF2415).
    reach: f64,
}

/// One valley square's floor: its vertices in the net side's uv (each within the
/// tolerance of the field side), its ends, and its chords' bounds.
#[derive(Clone, Debug)]
pub(super) struct Floor {
    verts: Vec<(Point2, f64)>,
    ends: [FloorEnd; 2],
    sag: f64,
    d2: f64,
    /// The net square the floor was proved in, where known: every exact zero of the floor
    /// lies in it ([`Floor::sliver_at`]).
    square: Option<Extent2d>,
    /// The half-widths in `u` and `v` of the band about the floor holding every exact zero
    /// of its square (module docs), where known: infinite where not.
    band: [f64; 2],
    /// Whether its square is too large to be left to a trace ([`Margins::traceable`]): only its
    /// own direction's bend kept its chords few enough to prove it there.
    long: bool,
}

/// The field bounds a valley piece is proved against: the piece's, and each square's own
/// from its box (a piece's box may hold a point where the form's gradient vanishes, where
/// its coincidence bound is 0, while its squares' boxes do not).
#[derive(Clone)]
pub(super) struct Margins<'a> {
    pub(super) form: &'a Implicit,
    pub(super) ns: &'a Surface,
    /// `|g| <= coincident W^k` is within the tolerance (over the piece).
    pub(super) coincident: f64,
    /// `|g| > exact W^k` holds no exact zero (over the piece).
    pub(super) exact: f64,
    /// The tolerance.
    pub(super) tol: f64,
    /// The chords' sag is kept within half of it.
    pub(super) bar: f64,
    /// The net side's largest second partial over the piece.
    pub(super) d2: f64,
    /// Bounds of `|S_uu|`, `|S_uv|` (`d2` itself) and `|S_vv|` of the net side over the piece, each
    /// at most `d2`: a chord's sag is by its own direction's ([`Margins::sag`]).
    pub(super) bends: [f64; 3],
    /// The field side's bend along the same chords, a bound where one is proved: a curve and its two
    /// pcurves share one parameter, so a chord is to be short enough for both sides
    /// ([`Margins::stretches`]).
    pub(super) feet: Feet<'a>,
    /// The net side over the piece, for its bend along one parameter alone: made on first
    /// use, by [`rim_rise`] only, so pieces that never reach it pay nothing.
    pub(super) net: OnceCell<Option<NurbsSurface<3>>>,
    /// The net side's extent.
    pub(super) rim: Extent2d,
    /// `|S_u|` and `|S_v|` of the net side over the piece, upper bounds.
    pub(super) j: [f64; 2],
    /// The field side's boxes the piece meets: a square apart from all of them is no part
    /// of the faces' intersection, as the field path's screen drops it.
    pub(super) partners: Vec<Extent3d>,
    /// The band of a contact curve of higher order ([`contact`]), in mm: the pin's resolution,
    /// [`CONTACT_RES`] of the pair's size; 0 where the pair has no box (no contact curve is
    /// then taken). Worked out when first asked: it boxes both faces whole.
    pub(super) res: &'a dyn Fn() -> f64,
}

impl Margins<'_> {
    /// A bound of the net side's sag from its uv chord of the steps `on` along the floor and
    /// `off` across it (`across_t`: the floor runs along `u`). A surface bent across a floor alone
    /// leaves the floor's chords straight.
    fn sag(&self, across_t: bool, on: f64, off: f64) -> f64 {
        sag_by(self.bends, across_t, on, off)
    }

    /// How many chords of equal steps over `len` of uv along a floor keep each one's sag from the
    /// net side within half of `bar`: the sag goes as the square of the step.
    fn chords(&self, across_t: bool, len: f64) -> usize {
        self.chords_by(self.bends, across_t, len)
    }

    /// [`Margins::chords`], with the net side's second partials bounded by `net`.
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "a count past the range saturates, and is refused as too many"
    )]
    fn chords_by(&self, net: [f64; 3], across_t: bool, len: f64) -> usize {
        let k = (sag_by(net, across_t, len, 0.0) / (0.5 * self.bar)).sqrt();
        (k.ceil() as usize).max(1)
    }

    /// The parts of `span` along a floor, in the units `along` is `[0, 1]` in, each with the
    /// chords the field side asks for ([`Feet::stretches`]); `across` holds the floor.
    fn stretches(
        &self,
        across_t: bool,
        (along, across): ([f64; 2], [f64; 2]),
        span: [f64; 2],
        work: &mut Meter<'_>,
    ) -> Result<Vec<Stretch>, SsiError> {
        let line = (along, across);
        self.feet
            .stretches(across_t, line, span, self.bar, self.d2, work)
    }

    /// The chords' ends along the net side's rim edge over `along`, and a bound of their sag from
    /// that side, its second partials there bounded by `net`.
    fn on_rim(
        &self,
        across_t: bool,
        (along, across): ([f64; 2], [f64; 2]),
        net: [f64; 3],
        work: &mut Meter<'_>,
    ) -> Result<Option<(Vec<f64>, f64)>, SsiError> {
        let len = (Ivl::from(along[1]) - Ivl::from(along[0])).hi;
        let n = self.chords_by(net, across_t, len);
        if n > MAX_CHORDS {
            return Ok(None);
        }
        #[allow(clippy::cast_precision_loss)]
        let sag = sag_by(net, across_t, len / n as f64, 0.0);
        if sag > 0.5 * self.bar {
            return Ok(None);
        }
        let parts = self.stretches(across_t, (along, across), [0.0, 1.0], work)?;
        let Some(at) = stations([0.0, 1.0], n, &parts, 1, work)? else {
            return Ok(None);
        };
        let last = at.len() - 1;
        let x = |(i, u): (usize, f64)| {
            if i == last {
                along[1]
            } else {
                lerp(along[0], along[1], u)
            }
        };
        Ok(Some((at.into_iter().enumerate().map(x).collect(), sag)))
    }

    /// Whether a crossing over `len` of uv may be left to a trace of its square: it may leave in
    /// any direction, so [`MAX_CHORDS`] chords are to keep the sag of the largest bend, not the
    /// floor's own, within half of `bar`. A larger square is split first.
    fn traceable(&self, len: f64) -> bool {
        #[allow(clippy::cast_precision_loss)]
        let step = Ivl::from(len) / Ivl::from(MAX_CHORDS as f64);
        (Ivl::from(0.125) * step * step * Ivl::from(self.d2)).hi <= 0.5 * self.bar
    }
}

/// A bound of a side's sag from its uv chord of the steps `on` along a floor and `off` across it,
/// `bends` the bounds of its second partials ([`along`]).
fn sag_by(bends: [f64; 3], across_t: bool, on: f64, off: f64) -> f64 {
    let d = if across_t {
        Vec2::new(on, off)
    } else {
        Vec2::new(off, on)
    };
    (Ivl::from(0.125) * Ivl::from(along(d, bends))).hi
}

/// The ends of `n` chords of equal steps over `span`.
#[allow(clippy::cast_precision_loss)]
fn even(span: [f64; 2], n: usize) -> Vec<f64> {
    let at = |i: usize| {
        if i == n {
            span[1]
        } else {
            lerp(span[0], span[1], i as f64 / n as f64)
        }
    };
    (0..=n).map(at).collect()
}

/// The ends of `n` chords of equal steps over `span`, [`divided`] for the field side where `times` is
/// not zero; each is paid for before it is made, and so is its reading.
fn stations(
    span: [f64; 2],
    n: usize,
    parts: &[Stretch],
    times: usize,
    work: &mut Meter<'_>,
) -> Result<Option<Vec<f64>>, SsiError> {
    work.pay(n.saturating_add(1))?;
    let at = even(span, n);
    if times == 0 {
        return Ok(Some(at));
    }
    divided(&at, parts, times, work)
}

/// The chords between the ends `at`, each divided for the field side: cut where a stretch ends in
/// it, and each part into at least `times` as many as its stretch asks for over its length.
/// `None` past [`MAX_STATIONS`].
///
/// The proof of a floor is on its own chords, and whether a square is split is told by them alone.
/// Chords made shorter for the field side before it proved squares whole that are else split, and
/// a floor read across the other parameter beside its neighbours, which the chain then joined by a
/// step sideways.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    reason = "a count past the range saturates, and is refused as too many"
)]
fn divided(
    at: &[f64],
    mut parts: &[Stretch],
    times: usize,
    work: &mut Meter<'_>,
) -> Result<Option<Vec<f64>>, SsiError> {
    work.pay(parts.len())?;
    let mut out: Vec<f64> = at.first().copied().into_iter().collect();
    for w in at.windows(2) {
        let [a, b] = w else {
            continue;
        };
        let mut from = *a;
        for p in asked(&mut parts, [*a, *b]) {
            let to = if b - p.to > 1e-9 * (b - a) { p.to } else { *b };
            let own = (to - from) / (p.to - p.from) * p.chords as f64;
            let k = ((own - 1e-9).ceil() as usize).max(1).saturating_mul(times);
            if k > MAX_STATIONS - out.len().min(MAX_STATIONS) {
                return Ok(None);
            }
            work.pay(k)?;
            out.extend((1..k).map(|i| lerp(from, to, i as f64 / k as f64)));
            out.push(to);
            from = to;
            if from >= *b {
                break;
            }
        }
        if from < *b {
            out.push(*b);
        }
    }
    Ok(Some(out))
}

/// The stretches the chord from `u0` to `u1` lies on, by more than the rounding of their ends,
/// which a stretch's bends hold past them. Chords are asked for in order along the floor, as the
/// stretches lie: those that end before `u0` are taken off `parts`, so a whole floor reads each
/// stretch and each chord a few times.
fn asked<'a>(
    parts: &mut &'a [Stretch],
    [u0, u1]: [f64; 2],
) -> impl Iterator<Item = &'a Stretch> + use<'a> {
    let past = parts.iter().take_while(|p| p.to <= u0).count();
    *parts = parts.get(past..).unwrap_or_default();
    let near = parts.iter().take_while(move |p| p.from < u1);
    near.filter(move |p| {
        let over = u1.min(p.to) - u0.max(p.from);
        over > 1e-9 * (u1 - u0).min(p.to - p.from)
    })
}

/// The field side's largest sag over the chords between `verts` (`u` along a floor, `d` across
/// it), in a square of `la` by `lc` in uv.
fn foot_sag(
    mut parts: &[Stretch],
    across_t: bool,
    [la, lc]: [f64; 2],
    verts: impl Iterator<Item = (f64, f64)> + Clone,
    work: &mut Meter<'_>,
) -> Result<f64, SsiError> {
    work.pay(parts.len().saturating_add(verts.clone().count()))?;
    let mut most = 0.0_f64;
    for ((u0, d0), (u1, d1)) in verts.clone().zip(verts.skip(1)) {
        let on = (Ivl::from(la) * (Ivl::from(u1) - Ivl::from(u0))).mag();
        let off = (Ivl::from(lc) * (Ivl::from(d1) - Ivl::from(d0))).mag();
        for p in asked(&mut parts, [u0, u1]) {
            most = most.max(sag_by(p.bends, across_t, on, off));
        }
    }
    Ok(most)
}

/// The pin's resolution per unit of a pair's size (its `Options::resolution`,
/// patches/intersect.rs, over the diagonal of both patches' bounds): the band within which a
/// contact curve of higher order holds every zero ([`contact`]).
pub(super) const CONTACT_RES: f64 = 1e-5;

/// What a square's valley test found.
enum Test {
    /// Not a valley square in this orientation.
    No,
    /// A valley square whose floor is not yet proved: split.
    Split,
    /// A crossing below the floor, past the coincidence, beside these floor vertices (in the
    /// net side's uv): no tangency there.
    Deep(Vec<Point2>),
    /// A square whose floor lies on its lower edge, which the square below holds: the part of
    /// the square holding its exact zeros (the band above that edge, where known; else the
    /// whole square, `None`), which a sliver touch over that floor must hold too (row PF2606).
    Shoulder(Option<Extent2d>),
    Floor(Floor),
}

/// A square of the piece: its unit extent and its field.
struct Sq {
    s: [f64; 2],
    t: [f64; 2],
    depth: u32,
    g: Bounded,
    wk: Bounded,
}

/// What a valley piece came to: its floors, and the squares (in the net side's uv) proved to
/// hold a crossing inside the field side's face, which are left to the trace.
pub(super) struct Valleys {
    pub(super) floors: Vec<Floor>,
    pub(super) crossings: Vec<Extent2d>,
    /// Each shoulder's zone in the net side's uv: where its exact zeros lie, which the floor
    /// below answers ([`Test::Shoulder`]).
    pub(super) shoulders: Vec<Extent2d>,
}

/// The floors of the piece over `uv` with field `g` (weights `wk`), or `None` when the
/// piece is not cut into valley squares, squares with no exact zero and crossing squares,
/// or holds no floor and borders none (module docs).
pub(super) fn piece(
    uv: &Extent2d,
    g: &Bounded,
    wk: &Bounded,
    m: &Margins<'_>,
    knot: Option<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Valleys>, SsiError> {
    // A square on the knot side the trace stalled on (row PF2444) is split on where it would
    // be left to the trace as a crossing: the trace could not follow the crossings there.
    let on_knot = |q: &Sq| match knot {
        Some(0) => q.s[0] == 0.0,
        Some(1) => q.s[1] == 1.0,
        Some(2) => q.t[0] == 0.0,
        Some(3) => q.t[1] == 1.0,
        _ => false,
    };
    let mut todo = vec![Sq {
        s: [0.0, 1.0],
        t: [0.0, 1.0],
        depth: 0,
        g: g.clone(),
        wk: wk.clone(),
    }];
    let mut floors = Vec::new();
    let mut crossings = Vec::new();
    let mut shoulders = Vec::new();
    let work = &mut Meter { budget, stop };
    while let Some(q) = todo.pop() {
        work.pay(1)?;
        let qbox = q_uv(uv, &q).and_then(|r| Some((m.ns.box_over(r)?, r)));
        if let Some((b, _)) = &qbox
            && m.partners.iter().all(|p| boxes_apart(b, p, m.tol))
        {
            continue;
        }
        let (coincident, exact) = own_bounds(qbox, m);
        if signed_past(&q.g, &q.wk, exact) {
            continue;
        }
        if coincident > 0.0 && range(&q.wk).lo > 0.0 {
            let mut settled = false;
            let mut neither = true;
            for across_t in [true, false] {
                match test(uv, &q, across_t, coincident, m, work)? {
                    Test::No => {}
                    Test::Split => neither = false,
                    // A crossing outside the field side's face (row PF815: the net piece
                    // also crosses the field side's extended surface) is no part of the
                    // faces' intersection: the square is split, so the parts outside go by
                    // their boxes. One inside the face ends the piece as before.
                    // perf: SD52 (PF815): the wide wall builds at 0.58G against the
                    // pin's 0.15G op (3.7x), the deep squares split down until their boxes leave
                    // the window; it was refused at 0.10G.
                    Test::Deep(at) if q.depth < MAX_DEPTH && outside(&at, m) => {
                        neither = false;
                        break;
                    }
                    Test::Deep(_) if q.depth < MAX_DEPTH && on_knot(&q) => {
                        neither = false;
                        break;
                    }
                    // A crossing inside the face, in a valley square (row PF1829: a
                    // tangent line beside a crossing line in one net piece): the square is
                    // left to the trace, which follows the crossing; its floor, deep below
                    // the coincidence, is no contact. A crossing square only, never a floor
                    // beside it: the floor's other squares still answer the floor.
                    Test::Deep(_) => match q_uv(uv, &q) {
                        Some(r) => {
                            crossings.push(r);
                            settled = true;
                            break;
                        }
                        None => return Ok(None),
                    },
                    Test::Shoulder(zone) => {
                        let Some(z) = zone.or_else(|| q_uv(uv, &q)) else {
                            return Ok(None);
                        };
                        shoulders.push(z);
                        settled = true;
                        break;
                    }
                    Test::Floor(f) => {
                        floors.push(f);
                        settled = true;
                        break;
                    }
                }
            }
            if settled {
                continue;
            }
            // No orientation's floor proved: a contact curve of order 3 or 4 across the square
            // (row SM12; the pin tries it on each orientation whose `g_dd` is not of one sign).
            match contact_either(uv, &q, coincident, m, (g, wk), work)? {
                Some(Test::Floor(f)) => {
                    floors.push(f);
                    continue;
                }
                Some(Test::Shoulder(zone)) => {
                    let Some(z) = zone.or_else(|| q_uv(uv, &q)) else {
                        return Ok(None);
                    };
                    shoulders.push(z);
                    continue;
                }
                _ => {}
            }
            // Neither orientation a valley square (no second partial strictly signed): a
            // contact of higher order along the net side's rim (row PF1753).
            if neither && let Some(f) = rim_rise(uv, &q, coincident, exact, m, work)? {
                floors.push(f);
                continue;
            }
        }
        // A graph square across which the field is proved to change sign past the
        // coincidence (row PF1829): a crossing, not a tangency, left to the trace.
        if crossing(&q, coincident) && !(q.depth < MAX_DEPTH && on_knot(&q)) {
            let Some(r) = q_uv(uv, &q) else {
                return Ok(None);
            };
            crossings.push(r);
            continue;
        }
        if q.depth >= MAX_DEPTH {
            // A square on the rim whose exact common points all lie in a strip along it;
            // tried only where the square would otherwise refuse, so other pieces pay nothing.
            let Some(f) = rim_strip(uv, &q, coincident, m, work)? else {
                return Ok(None);
            };
            floors.push(f);
            continue;
        }
        {
            let (sm, tm) = (0.5 * (q.s[0] + q.s[1]), 0.5 * (q.t[0] + q.t[1]));
            // Pushed in reverse, so they are taken lower-left first.
            for (hu, hv, s, t) in [
                (Half::Upper, Half::Upper, [sm, q.s[1]], [tm, q.t[1]]),
                (Half::Lower, Half::Upper, [q.s[0], sm], [tm, q.t[1]]),
                (Half::Upper, Half::Lower, [sm, q.s[1]], [q.t[0], tm]),
                (Half::Lower, Half::Lower, [q.s[0], sm], [q.t[0], tm]),
            ] {
                todo.push(Sq {
                    s,
                    t,
                    depth: q.depth + 1,
                    g: q.g.quarter(hu, hv),
                    wk: q.wk.quarter(hu, hv),
                });
            }
        }
    }
    // Every square went by its box or by its sign: no exact zero lies in the piece (row PF13152).
    if floors.is_empty() && shoulders.is_empty() && crossings.is_empty() {
        floors.extend(clear_floor(uv, g, wk, m, work)?);
    }
    // A piece with no floor of its own and none beside it is left to its trace.
    Ok(
        (!floors.is_empty() || !shoulders.is_empty()).then_some(Valleys {
            floors,
            crossings,
            shoulders,
        }),
    )
}

/// The floor along the net side's rim of a piece with no exact zero, where the surfaces are still
/// within the coincidence all along it (row PF13152).
///
/// A round that starts on a flat side touches its plane along its rim. Stored away from the origin, or
/// turned, its numbers are rounded, and a piece of it may stand off the plane by a rounding more than
/// the exact bound: nothing of it crosses the plane, yet it runs along the plane within the coincidence,
/// as it does where the rounding falls the other way and [`piece`] answers a floor. So it is the same
/// contact, and [`rim_rise`] proves it the same way, over the piece as one square.
///
/// perf: one square, only in a piece whose trace refused or ran long and that gave no floor.
fn clear_floor(
    uv: &Extent2d,
    g: &Bounded,
    wk: &Bounded,
    m: &Margins<'_>,
    work: &mut Meter<'_>,
) -> Result<Option<Floor>, SsiError> {
    work.pay(1)?;
    let q = Sq {
        s: [0.0, 1.0],
        t: [0.0, 1.0],
        depth: 0,
        g: g.clone(),
        wk: wk.clone(),
    };
    let qbox = q_uv(uv, &q).and_then(|r| Some((m.ns.box_over(r)?, r)));
    if let Some((b, _)) = &qbox
        && m.partners.iter().all(|p| boxes_apart(b, p, m.tol))
    {
        return Ok(None);
    }
    let (coincident, exact) = own_bounds(qbox, m);
    if coincident <= 0.0 || range(&q.wk).lo <= 0.0 || signed_past(&q.g, &q.wk, coincident) {
        return Ok(None);
    }
    rim_rise(uv, &q, coincident, exact, m, work)
}

/// Whether `at`, in the net side's uv, lies within `tol` of a side of its extent `rim`: the surface's
/// stretch straight from there to the side lies in a box no wider than that (row PF13152).
///
/// A side whose own point is farther off than that is passed by on the two points alone. The stretch to
/// any other is read one knot span at a time, each paid for before it is read, up to the span that
/// takes the box past `tol`.
pub(super) fn beside_rim(
    ns: &Surface,
    rim: &Extent2d,
    at: Point2,
    tol: f64,
    work: &mut Meter<'_>,
) -> Result<bool, SsiError> {
    beside_rim_by(ns, rim, at, tol, work, |cell| ns.box_over(cell))
}

/// [`beside_rim`], the box of each stretch read by `read`.
pub(super) fn beside_rim_by(
    ns: &Surface,
    rim: &Extent2d,
    at: Point2,
    tol: f64,
    work: &mut Meter<'_>,
    mut read: impl FnMut(Extent2d) -> Option<Extent3d>,
) -> Result<bool, SsiError> {
    work.pay(1)?;
    let here = ns.point(at);
    for (axis, side) in [
        (ParamAxis::U, Point2::new(rim.x_min(), at.y)),
        (ParamAxis::U, Point2::new(rim.x_max(), at.y)),
        (ParamAxis::V, Point2::new(at.x, rim.y_min())),
        (ParamAxis::V, Point2::new(at.x, rim.y_max())),
    ] {
        work.pay(1)?;
        if (ns.point(side) - here).length() > tol {
            continue;
        }
        if within_box(ns, axis, [at, side], tol, work, &mut read)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the surface's line along `axis` between `ends` lies in a box with a diagonal of at most
/// `tol`.
fn within_box(
    ns: &Surface,
    axis: ParamAxis,
    ends: [Point2; 2],
    tol: f64,
    work: &mut Meter<'_>,
    read: &mut impl FnMut(Extent2d) -> Option<Extent3d>,
) -> Result<bool, SsiError> {
    let Some(way) = Extent2d::hull(ends) else {
        return Ok(false);
    };
    let Surface::Nurbs(n) = ns else {
        work.pay(ns.box_work(way).max(1))?;
        return Ok(read(way).is_some_and(|b| diagonal(&b) <= tol));
    };
    let (lo, hi) = match axis {
        ParamAxis::U => (way.x_min(), way.x_max()),
        ParamAxis::V => (way.y_min(), way.y_max()),
    };
    let Some(lines) = n.knot_lines(axis, lo, hi) else {
        return Ok(false);
    };
    let mut from = lo;
    let mut held: Option<Extent3d> = None;
    for to in lines.map(|l| l.at).chain([hi]) {
        let cell = match axis {
            ParamAxis::U => Extent2d::from_bounds(from, way.y_min(), to, way.y_max()),
            ParamAxis::V => Extent2d::from_bounds(way.x_min(), from, way.x_max(), to),
        };
        let Some(cell) = cell else {
            return Ok(false);
        };
        if !work.pay_read(ns, cell)? {
            return Ok(false);
        }
        let Some(b) = read(cell) else {
            return Ok(false);
        };
        let b = held.map_or(b, |h| h.union(b));
        if diagonal(&b) > tol {
            return Ok(false);
        }
        held = Some(b);
        from = to;
    }
    Ok(held.is_some())
}

/// A square's own coincidence and exact bounds from its box in space and its part of the net
/// side (`qbox`), else the piece's.
fn own_bounds(qbox: Option<(Extent3d, Extent2d)>, m: &Margins<'_>) -> (f64, f64) {
    qbox.and_then(|(b, r)| Some((b, Net::of(m.ns, &r)?)))
        .and_then(|(b, net)| bounds(m.form, &b, &net, m.tol))
        .map_or((m.coincident, m.exact), |b| (b.coincident, b.exact))
}

/// Whether the piece with field `g` (weights `wk`) may hold one floor from side to side:
/// the least value of three of its columns (the two ends and the middle), or rows, within
/// the coincidence. It only says whether [`piece`] is worth trying before the trace is done;
/// it proves nothing.
pub(super) fn likely(g: &Bounded, wk: &Bounded, coincident: f64) -> bool {
    let cw = coincident * range(wk).lo;
    let across = |g: &Bounded| {
        let h = g.deriv_v();
        [0.0, 0.5, 1.0].iter().all(|&u| {
            let (c, hc) = (at_first(&g.f, u), at_first(&h.f, u));
            let rising = eval1(&hc, 1.0) > eval1(&hc, 0.0);
            let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
            for _ in 0..LIKELY_STEPS {
                let mid = 0.5 * (lo + hi);
                if (eval1(&hc, mid) < 0.0) == rising {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            eval1(&c, 0.5 * (lo + hi)).abs() < cw
        })
    };
    across(g) || across(&g.transpose_uv())
}

/// Whether every point `at` of the net side lies apart from all the field side's boxes the
/// piece meets: a deep crossing beside it is outside the faces' intersection. It only picks
/// splitting over refusing; what is dropped is dropped by its own box.
fn outside(at: &[Point2], m: &Margins<'_>) -> bool {
    at.iter().all(|p| {
        Extent2d::from_corners(*p, *p)
            .and_then(|r| m.ns.box_over(r))
            .is_some_and(|b| m.partners.iter().all(|f| boxes_apart(&b, f, m.tol)))
    })
}

/// Whether the square is one the trace takes as a graph square of a crossing: `g` strictly
/// monotone along one parameter, and two of its corners proved past the coincidence on
/// either side (`|g| > coincident W^k` with opposite signs), so its zeros cross the square
/// from side to side and none is a contact within the tolerance.
fn crossing(q: &Sq, coincident: f64) -> bool {
    let graph = strict_sign(&q.g.deriv_u()).is_some() || strict_sign(&q.g.deriv_v()).is_some();
    if !graph {
        return false;
    }
    let cw = (Ivl::from(coincident) * Ivl::from(range(&q.wk).lo)).lo;
    if cw.is_nan() || cw <= 0.0 {
        return false;
    }
    let corners = [false, true]
        .iter()
        .flat_map(|&last| {
            let e = edge_d(&q.g, last);
            [e.first().copied(), e.last().copied()]
        })
        .flatten();
    let (mut above, mut below) = (false, false);
    for c in corners {
        above |= (Ivl::from(c) - Ivl::from(q.g.err)).lo > cw;
        below |= (Ivl::from(c) + Ivl::from(q.g.err)).hi < -cw;
    }
    above && below
}

/// The square's extent in the net side's uv.
fn q_uv(uv: &Extent2d, q: &Sq) -> Option<Extent2d> {
    Extent2d::from_bounds(
        lerp(uv.x_min(), uv.x_max(), q.s[0]),
        lerp(uv.y_min(), uv.y_max(), q.t[0]),
        lerp(uv.x_min(), uv.x_max(), q.s[1]),
        lerp(uv.y_min(), uv.y_max(), q.t[1]),
    )
}

/// The coefficients of `h` along its edge `d = 0` (`last` false) or `d = 1`, a polynomial
/// in `u` (no arithmetic: `h`'s own coefficients).
fn edge_d(h: &Bounded, last: bool) -> Vec<f64> {
    let (_, dv) = h.f.degrees();
    column(&h.f, if last { dv } else { 0 })
}

/// Where along an edge `h` has the sign `want` (`-1` or `+1`): `Some([0, 1])` when it is
/// strictly of that sign along the whole edge; `Some([0, r])` or `Some([r, 1])` when it is
/// strictly monotone with one root `r` (by bisection); `None` when it is strictly of the
/// other sign, or neither holds.
fn edge_span(c: &[f64], err: f64, want: f64) -> Option<[f64; 2]> {
    let lo = c.iter().fold(f64::INFINITY, |a, &x| a.min(want * x));
    if (Ivl::from(lo) - Ivl::from(err)).lo > 0.0 {
        return Some([0.0, 1.0]);
    }
    let rising = c.windows(2).all(|w| match w {
        [a, b] => (Ivl::from(*b) - Ivl::from(*a)).lo > 2.0 * err,
        _ => true,
    });
    let falling = c.windows(2).all(|w| match w {
        [a, b] => (Ivl::from(*b) - Ivl::from(*a)).hi < -2.0 * err,
        _ => true,
    });
    if !(rising || falling) || c.len() < 2 {
        return None;
    }
    let (first, last) = (*c.first()?, *c.last()?);
    if want * first * want * last >= 0.0 || first * last >= 0.0 {
        return None;
    }
    let (mut a, mut b) = (0.0_f64, 1.0_f64);
    let first_sign = first < 0.0;
    for _ in 0..ROOT_STEPS {
        let mid = 0.5 * (a + b);
        if mid <= a || mid >= b {
            break;
        }
        if (eval1(c, mid) < 0.0) == first_sign {
            a = mid;
        } else {
            b = mid;
        }
    }
    let r = 0.5 * (a + b);
    // The part of the edge with the sign `want`.
    Some(if want * first > 0.0 {
        [0.0, r]
    } else {
        [r, 1.0]
    })
}

/// Whether the net side's rims across `t` (`across_t`) or across `s` are glued along `q`
/// (a closed side's seam): the square below one is across the seam.
fn glued(uv: &Extent2d, q: &Sq, across_t: bool, m: &Margins<'_>) -> bool {
    let ext = if across_t {
        [m.rim.y_min(), m.rim.y_max()]
    } else {
        [m.rim.x_min(), m.rim.x_max()]
    };
    let along = if across_t {
        [uv.x_min(), uv.x_max()]
    } else {
        [uv.y_min(), uv.y_max()]
    };
    let a = if across_t { q.s } else { q.t };
    [0.0, 0.5, 1.0].iter().all(|&f| {
        let x = lerp(along[0], along[1], lerp(a[0], a[1], f));
        let at = |d: f64| {
            m.ns.point(if across_t {
                Point2::new(x, d)
            } else {
                Point2::new(d, x)
            })
        };
        (at(ext[0]) - at(ext[1])).length() <= m.tol
    })
}

/// A floor along `q`'s edge on the net side's rim when every exact common point of the
/// faces in `q` lies within an eighth of the tolerance of that edge in space (module
/// docs, "rim strips"), else `None`.
///
/// `q` must lie within the coincidence whole, so its rim edge is within the tolerance of
/// the field side. The strip along the edge `w = tol / (8 |S_d|)` wide in uv (`|S_d|` the
/// piece's bound across it) holds its points within `tol / 8` of the edge; the rest of
/// `q`, its box apart from every box of the field side's face the piece meets, holds no
/// common point of the faces.
fn rim_strip(
    uv: &Extent2d,
    q: &Sq,
    coincident: f64,
    m: &Margins<'_>,
    work: &mut Meter<'_>,
) -> Result<Option<Floor>, SsiError> {
    let Some(Strip {
        across_t,
        along,
        across,
        fixed,
    }) = strip_at(uv, q, coincident, m)
    else {
        return Ok(None);
    };
    let to_uv = |x: f64| {
        if across_t {
            Point2::new(x, fixed)
        } else {
            Point2::new(fixed, x)
        }
    };
    // Chords along the edge with their sag within half of `bar`.
    let Some((at, sag)) = m.on_rim(across_t, (along, across), m.bends, work)? else {
        return Ok(None);
    };
    let verts: Vec<(Point2, f64)> = at.into_iter().map(|x| (to_uv(x), m.tol)).collect();
    // Each end on `q`'s side across the rim; the whole side is within the coincidence.
    let end = |at: f64| -> FloorEnd {
        let p = to_uv(at);
        FloorEnd {
            axis: usize::from(!across_t),
            fixed: if across_t { p.x } else { p.y },
            along: fixed,
            span: across,
            slack: (Ivl::from(across[1]) - Ivl::from(across[0])).lo.max(0.0),
            reach: f64::INFINITY,
        }
    };
    Ok(Some(Floor {
        verts,
        ends: [end(along[0]), end(along[1])],
        sag,
        d2: m.d2,
        square: None,
        band: [f64::INFINITY; 2],
        long: !m.traceable((Ivl::from(along[1]) - Ivl::from(along[0])).hi),
    }))
}

/// Where [`rim_strip`]'s floor runs: along the net side's uv `along` at `fixed`, a side of
/// `across`.
struct Strip {
    across_t: bool,
    along: [f64; 2],
    across: [f64; 2],
    fixed: f64,
}

/// The edge of `q` on the rim whose strip holds all of the faces' common points in `q`
/// ([`rim_strip`]).
fn strip_at(uv: &Extent2d, q: &Sq, coincident: f64, m: &Margins<'_>) -> Option<Strip> {
    let cw = (Ivl::from(coincident) * Ivl::from(range(&q.wk).lo)).lo;
    if !(cw > 0.0 && range(&q.g).mag() < cw) {
        return None;
    }
    let r = q_uv(uv, q)?;
    // (across_t, rim on the upper side) for each edge of `q` on the rim, unglued.
    let on = [
        (true, false, q.t[0] == 0.0 && uv.y_min() <= m.rim.y_min()),
        (true, true, q.t[1] == 1.0 && uv.y_max() >= m.rim.y_max()),
        (false, false, q.s[0] == 0.0 && uv.x_min() <= m.rim.x_min()),
        (false, true, q.s[1] == 1.0 && uv.x_max() >= m.rim.x_max()),
    ];
    let (across_t, upper, _) = on
        .into_iter()
        .find(|&(t, _, at)| at && !glued(uv, q, t, m))?;
    let (along, across, jd) = if across_t {
        ([r.x_min(), r.x_max()], [r.y_min(), r.y_max()], m.j[1])
    } else {
        ([r.y_min(), r.y_max()], [r.x_min(), r.x_max()], m.j[0])
    };
    let w = (Ivl::from(m.tol) / (Ivl::from(8.0) * Ivl::from(jd))).lo;
    if w.is_nan() || w <= 0.0 {
        return None;
    }
    let fixed = if upper { across[1] } else { across[0] };
    // The rest of `q` past the strip, unless the strip is all of it.
    if (Ivl::from(across[1]) - Ivl::from(across[0])).hi > w {
        let cut = if upper {
            [across[0], (Ivl::from(across[1]) - Ivl::from(w)).lo]
        } else {
            [(Ivl::from(across[0]) + Ivl::from(w)).hi, across[1]]
        };
        let rest = if across_t {
            Extent2d::from_bounds(along[0], cut[0], along[1], cut[1])
        } else {
            Extent2d::from_bounds(cut[0], along[0], cut[1], along[1])
        }?;
        let b = m.ns.box_over(rest)?;
        if !m.partners.iter().all(|p| boxes_apart(&b, p, 0.0)) {
            return None;
        }
    }
    Some(Strip {
        across_t,
        along,
        across,
        fixed,
    })
}

/// A floor along `q`'s edge on the net side's rim where the net side runs tangent to the
/// field side along that rim to any order (module docs, "rim contact"; row PF1753), else
/// `None`.
///
/// The square's Bernstein rows across the rim answer it ([`rim_order`]): the first `k >= 2`
/// within the coincidence together, so `g` and `g_d` are within it along the rim (a
/// tangency, not a crossing), and every coefficient of the others of one strict sign
/// `sigma`, at least `beta > 0`. Then `sigma g >= -(flat + e) > -cw` over the square (`flat`
/// the first rows' largest, `e` the evaluation's rounding), so no crossing deeper than the
/// coincidence lies in it, and `sigma g >= beta d^k - flat - e` (the rows past the `k`-th
/// weigh at least `d^k` together), so every exact zero lies within
/// `((exact W^k + flat + e) / beta)^(1/k)` of the rim across the square, which is asked to
/// be less than the square's width: the band of the tangency, as a valley's about its floor. The floor is the rim edge, on the net side
/// exactly and within the tolerance of the field side. A square whose rows are all within
/// the coincidence (a patch lying on the field side) has no such band and is not answered.
fn rim_rise(
    uv: &Extent2d,
    q: &Sq,
    coincident: f64,
    exact: f64,
    m: &Margins<'_>,
    work: &mut Meter<'_>,
) -> Result<Option<Floor>, SsiError> {
    let wr = range(&q.wk);
    let w_lo = wr.lo;
    let cw = (Ivl::from(coincident) * Ivl::from(w_lo)).lo;
    // `|g| <= ex` at every exact zero of the square
    let ex = (Ivl::from(exact) * Ivl::from(wr.hi)).hi;
    if cw.is_nan() || cw <= 0.0 {
        return Ok(None);
    }
    let Some(r) = q_uv(uv, q) else {
        return Ok(None);
    };
    // (across_t, rim on the upper side) for each edge of `q` on the rim, unglued.
    let on = [
        (true, false, q.t[0] == 0.0 && uv.y_min() <= m.rim.y_min()),
        (true, true, q.t[1] == 1.0 && uv.y_max() >= m.rim.y_max()),
        (false, false, q.s[0] == 0.0 && uv.x_min() <= m.rim.x_min()),
        (false, true, q.s[1] == 1.0 && uv.x_max() >= m.rim.x_max()),
    ];
    for (across_t, upper, at) in on {
        if !at || glued(uv, q, across_t, m) {
            continue;
        }
        // Oriented: `u` along the rim, `d` across it.
        let g = if across_t {
            q.g.clone()
        } else {
            q.g.transpose_uv()
        };
        let (du, dv) = g.f.degrees();
        let eg = casteljau_err(&g, du + dv);
        // The rows of `g` across the rim, from the rim inwards.
        let rows: Vec<Vec<f64>> = (0..=dv)
            .map(|j| column(&g.f, if upper { dv - j } else { j }))
            .collect();
        let Some(mag) = rows
            .first()
            .map(|e| e.iter().fold(0.0_f64, |a, x| a.max(x.abs())))
        else {
            continue;
        };
        if rim_order(&rows, eg, cw, ex).is_none() {
            continue;
        }
        // `|g_d|` over the square: `g` leaves the rim's value by at most `hi` per unit of it.
        let hi = range(&g.deriv_v()).mag();
        let (along, across) = if across_t {
            ([r.x_min(), r.x_max()], [r.y_min(), r.y_max()])
        } else {
            ([r.y_min(), r.y_max()], [r.x_min(), r.x_max()])
        };
        let fixed = if upper { across[1] } else { across[0] };
        let to_uv = |x: f64| {
            if across_t {
                Point2::new(x, fixed)
            } else {
                Point2::new(fixed, x)
            }
        };
        // Chords along the edge with their sag `h^2 d2 / 8` within half of `bar`, `d2`
        // the net side's bend along the edge alone (`S_uu` or `S_vv` over it): the
        // floor's chords run on the edge, the net side's own curve.
        let (box_, dir) = if across_t {
            (
                [Ivl::new(along[0], along[1]), Ivl::from(fixed)],
                [Ivl::from(1.0), Ivl::from(0.0)],
            )
        } else {
            (
                [Ivl::from(fixed), Ivl::new(along[0], along[1])],
                [Ivl::from(0.0), Ivl::from(1.0)],
            )
        };
        let net = m.net.get_or_init(|| m.ns.to_nurbs(uv).ok()).as_ref();
        let Some(d2) = net.and_then(|n| path_bend(n, box_, dir, [Ivl::from(0.0); 2])) else {
            return Ok(None);
        };
        let bends = if across_t {
            [d2, 0.0, 0.0]
        } else {
            [0.0, 0.0, d2]
        };
        let Some((at, sag)) = m.on_rim(across_t, (along, across), bends, work)? else {
            return Ok(None);
        };
        let verts: Vec<(Point2, f64)> = at.into_iter().map(|x| (to_uv(x), m.tol)).collect();
        // Each end's slack across the rim: `sigma g` rises from the rim by at most `hi`
        // per unit of the square, so it stays within the coincidence for
        // `(cw - |g_e| - eg) / hi` of it.
        let room = (Ivl::from(cw) - Ivl::from(mag) - Ivl::from(eg)).lo.max(0.0);
        let frac = if hi > 0.0 {
            (Ivl::from(room) / Ivl::from(hi)).lo.clamp(0.0, 1.0)
        } else {
            1.0
        };
        let width = (Ivl::from(across[1]) - Ivl::from(across[0])).lo.max(0.0);
        let slack = (Ivl::from(frac) * Ivl::from(width)).lo.max(0.0);
        let end = |at: f64| -> FloorEnd {
            let p = to_uv(at);
            FloorEnd {
                axis: usize::from(!across_t),
                fixed: if across_t { p.x } else { p.y },
                along: fixed,
                span: across,
                slack,
                reach: f64::INFINITY,
            }
        };
        return Ok(Some(Floor {
            verts,
            ends: [end(along[0]), end(along[1])],
            sag,
            d2: m.d2,
            square: None,
            band: [f64::INFINITY; 2],
            long: false,
        }));
    }
    Ok(None)
}

/// The order of a rim contact from `rows`, a square's Bernstein rows across the rim from the
/// rim inwards ([`rim_rise`]): the least `k >= 2` whose first `k` rows are within the
/// coincidence `cw` with the rounding `e`, and every coefficient of the rest of one strict
/// sign, at least `beta` with the band of the exact zeros (`|g| <= ex` there) inside the
/// square, `beta > ex + below + e` (`below` the first rows' largest coefficient against
/// `sigma`); else `None`.
fn rim_order(rows: &[Vec<f64>], e: f64, cw: f64, ex: f64) -> Option<usize> {
    let mut flat = 0.0_f64;
    for (k, row) in rows.iter().enumerate() {
        let sigma = row.first().copied().unwrap_or(0.0).signum();
        if k >= 2 && row.first().is_some_and(|x| *x != 0.0) {
            let beta = rows
                .iter()
                .skip(k)
                .flatten()
                .fold(f64::INFINITY, |a, &x| a.min(sigma * x));
            // The first rows pull `sigma g` down by at most their largest coefficient
            // against `sigma` (row PF2438: a rim whose slope across it falls to nothing
            // along it has a first row of that sign, which only lifts `sigma g`).
            let below = rows
                .iter()
                .take(k)
                .flatten()
                .fold(0.0_f64, |a, &x| a.max(-sigma * x));
            // the band `((ex + below + e) / beta)^(1/k)` inside the square
            let band = (Ivl::from(ex) + Ivl::from(below) + Ivl::from(e)).hi;
            if beta > band {
                return Some(k);
            }
        }
        flat = row.iter().fold(flat, |a, x| a.max(x.abs()));
        let most = (Ivl::from(flat) + Ivl::from(e)).hi;
        if most.is_nan() || most >= cw {
            return None;
        }
    }
    None
}

/// The valley test of `q` with its floor across `t` (`across_t`) or across `s`.
#[allow(clippy::too_many_lines)]
fn test(
    uv: &Extent2d,
    q: &Sq,
    across_t: bool,
    coincident: f64,
    m: &Margins<'_>,
    work: &mut Meter<'_>,
) -> Result<Test, SsiError> {
    // Oriented: `u` along the floor, `d` across it (the second parameter).
    let (g, wk) = oriented(q, across_t);
    let gdd = g.deriv_v().deriv_v();
    let sigma = match strict_sign(&gdd) {
        Some(s) => f64::from(s),
        None => return Ok(Test::No),
    };
    let g = if sigma > 0.0 { g } else { g.scale(-1.0) };
    let h = g.deriv_v();
    // The floor is a graph over `u` where `h < 0` on `d = 0` and `h > 0` on `d = 1`.
    let (e0, e1) = (edge_d(&h, false), edge_d(&h, true));
    // An edge along which `h` is zero within its rounding holds the floor: the square's
    // when it is the upper edge `d = 1`, the square below's when it is the lower one
    // (unless that edge is the net side's rim, which no square lies below).
    let level = |c: &[f64]| c.iter().all(|x| x.abs() <= h.err);
    let (on0, on1) = (level(&e0), level(&e1));
    let fixed = match (on0, on1) {
        (true, true) => return Ok(Test::No),
        (false, true) => Some(1.0),
        (true, false) if lower_is_rim(uv, q, across_t, m) => Some(0.0),
        (_, false) => None,
    };
    let whole = |c: Option<[f64; 2]>| c.filter(|s| *s == [0.0, 1.0]);
    let (Some(s0), Some(s1)) = (
        if on0 {
            Some([0.0, 1.0])
        } else if on1 {
            whole(edge_span(&e0, h.err, -1.0))
        } else {
            edge_span(&e0, h.err, -1.0)
        },
        if on1 {
            Some([0.0, 1.0])
        } else if on0 {
            whole(edge_span(&e1, h.err, 1.0))
        } else {
            edge_span(&e1, h.err, 1.0)
        },
    ) else {
        return Ok(Test::No);
    };
    let (ua, ub) = (s0[0].max(s1[0]), s0[1].min(s1[1]));
    if ua >= ub || ua.is_nan() || ub.is_nan() {
        return Ok(Test::No);
    }
    let hd = h.deriv_v();
    let rd = range(&hd);
    let lambda = rd.lo;
    let gmax = rd.mag();
    let gu = g.deriv_u();
    let a2 = range(&gu.deriv_u()).mag();
    let b2 = range(&gu.deriv_v()).mag();
    let w_lo = range(&wk).lo;
    if !(lambda > 0.0 && w_lo > 0.0 && a2.is_finite() && b2.is_finite() && gmax.is_finite()) {
        return Ok(Test::Split);
    }
    let cw = (Ivl::from(coincident) * Ivl::from(w_lo)).lo;
    let (du, dv) = g.f.degrees();
    let eg = casteljau_err(&g, du + dv);
    if on0 && fixed.is_none() {
        // The square's least `g` is within `h^2 / (2 lambda)` of its lower edge's.
        let low = edge_d(&g, false)
            .iter()
            .fold(f64::INFINITY, |a, &x| a.min(x));
        let sink = Ivl::from(h.err) * Ivl::from(h.err) / (Ivl::from(2.0) * Ivl::from(lambda));
        if (Ivl::from(low) - Ivl::from(eg) - sink).lo <= -cw {
            return Ok(Test::Split);
        }
        // Its zone (row PF2606): along each column `sigma g >= g_0 - H d + lambda d^2 / 2`,
        // `g_0 >= low - eg` the lower edge's value and `|h| <= H = 2 err` there (its
        // coefficients within `err`, and `err` more for the form's own), so every exact zero
        // (`sigma g <= exact W^k`) has `d <= (H + sqrt(H^2 + 2 lambda (exact W^k - low +
        // eg))) / lambda`.
        let hh = Ivl::from(2.0) * Ivl::from(h.err);
        let x = Ivl::from(m.exact) * Ivl::from(range(&wk).hi) - Ivl::from(low) + Ivl::from(eg);
        let lam = Ivl::from(lambda);
        let disc = hh * hh + Ivl::from(2.0) * lam * x;
        let reach = if disc.hi < 0.0 {
            0.0
        } else {
            ((hh + Ivl::new(disc.lo.max(0.0), disc.hi).sqrt()) / lam).hi
        };
        // In the net side's uv: the square's lower edge `d = 0` (`across[0]`) to `reach` of its
        // height above it, rounded outward; the whole square where that is not below 1.
        let (su, sv) = square_uv(uv, q);
        let (along, across) = if across_t { (su, sv) } else { (sv, su) };
        let top = (Ivl::from(across[0])
            + Ivl::from(reach) * (Ivl::from(across[1]) - Ivl::from(across[0])))
        .hi;
        let zone = if reach.is_finite() && reach < 1.0 && top.is_finite() {
            square_box(along, [across[0], top.min(across[1])], across_t)
        } else {
            None
        };
        return Ok(Test::Shoulder(zone));
    }
    // A column outside the span has `h` of one sign, so its least value on one edge: `d = 0`
    // where that edge's root cut the span, else `d = 1`. Past the coincidence there the column
    // is crossed, not touched, and the floor beside it says nothing of it (row PF7767: a floor
    // 1.3 um long about a crossing node answered a piece 800 mm wide, both branches lost).
    // perf: two restrictions of an edge's row, only for a floor that leaves by an edge `d = 0`
    // or `d = 1`.
    let mut unproved = false;
    for (cut, low, high, on_low) in [
        (ua > 0.0, 0.0, ua, ua == s0[0]),
        (ub < 1.0, ub, 1.0, ub == s0[1]),
    ] {
        if !cut {
            continue;
        }
        let d = if on_low { 0.0 } else { 1.0 };
        let c = restrict1(&edge_d(&g, !on_low), low, high);
        // The polynomial takes its end coefficients there.
        let deep: Vec<f64> = [(c.first(), low), (c.last(), high)]
            .into_iter()
            .filter(|(x, _)| x.is_some_and(|x| (Ivl::from(*x) + Ivl::from(eg)).hi < -cw))
            .map(|(_, u)| u)
            .collect();
        if !deep.is_empty() {
            let (su, sv) = square_uv(uv, q);
            let (along, across) = if across_t { (su, sv) } else { (sv, su) };
            let at = deep
                .into_iter()
                .map(|u| oriented_uv(along, across, across_t, u, d));
            return Ok(Test::Deep(at.collect()));
        }
        unproved |= c.iter().any(|x| (Ivl::from(*x) - Ivl::from(eg)).lo <= -cw);
    }
    if unproved {
        return Ok(Test::Split);
    }
    let (hu, hv) = h.f.degrees();
    let eh = casteljau_err(&h, hu + hv);
    let (uu, uv_) = gu.f.degrees();
    let egu = casteljau_err(&gu, uu + uv_);
    // The square in the net side's uv, oriented: `along` spans `u`, `across` spans `d`.
    let (su, sv) = square_uv(uv, q);
    let (along, across) = if across_t { (su, sv) } else { (sv, su) };
    let (la, lc) = (along[1] - along[0], across[1] - across[0]);
    let to_uv = |u: f64, d: f64| oriented_uv(along, across, across_t, u, d);
    // The floor's `d` at `u`: an end of the span on an edge `d = 0` or `d = 1` is on it.
    let root = |u: f64, i: usize, n: usize| -> f64 {
        // A span end cut by an edge's root: `h` is zero there on that edge.
        if i == 0 && ua > 0.0 {
            return if ua == s0[0] { 0.0 } else { 1.0 };
        }
        if i == n && ub < 1.0 {
            return if ub == s0[1] { 0.0 } else { 1.0 };
        }
        if let Some(d) = fixed {
            return d;
        }
        let c = at_first(&h.f, u);
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..ROOT_STEPS {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if eval1(&c, mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let span = ub - ua;
    let mut n = m.chords(across_t, la * span).max(2);
    let (mut parts, mut times) = (None::<Vec<Stretch>>, 0);
    let lam = Ivl::from(lambda);
    let m2 = (Ivl::from(a2) + Ivl::from(b2) * Ivl::from(b2) / lam).hi;
    while n <= MAX_CHORDS {
        // The proof's own chords first, then those divided for the field side.
        let own = parts.as_deref().unwrap_or_default();
        let Some(at) = stations([ua, ub], n, own, times, work)? else {
            break;
        };
        let last = at.len() - 1;
        // (u, d, g, |h| bound)
        let verts: Vec<(f64, f64, f64, f64)> = at
            .into_iter()
            .enumerate()
            .map(|(i, u)| {
                work.stop.check()?;
                let d = root(u, i, last);
                let gv = g.f.eval(u, d);
                let hv = up(h.f.eval(u, d).abs() + eh);
                Ok((u, d, gv, hv))
            })
            .collect::<Result<_, SsiError>>()?;
        let deep: Vec<Point2> = verts
            .iter()
            .filter(|v| (Ivl::from(v.2) + Ivl::from(eg)).hi < -cw)
            .map(|v| to_uv(v.0, v.1))
            .collect();
        if !deep.is_empty() {
            return Ok(if m.traceable(la * span) {
                Test::Deep(deep)
            } else {
                Test::Split
            });
        }
        let mut ok = true;
        let mut sag = 0.0_f64;
        // The least `m` below the floor, a lower bound.
        let mut least = f64::INFINITY;
        for w in verts.windows(2) {
            let [(u0, d0, g0, h0), (u1, d1, g1, h1)] = w else {
                continue;
            };
            let dx = (Ivl::from(*u1) - Ivl::from(*u0)).mag();
            let dd = (Ivl::from(*d1) - Ivl::from(*d0)).mag();
            let slope = if dx > 0.0 {
                (Ivl::from(dd) / Ivl::from(dx)).hi
            } else {
                f64::INFINITY
            };
            let p2 = (Ivl::from(a2)
                + Ivl::from(2.0) * Ivl::from(b2) * Ivl::from(slope)
                + Ivl::from(gmax) * Ivl::from(slope) * Ivl::from(slope))
            .hi;
            let curv = (Ivl::from(dx) * Ivl::from(dx) * Ivl::from(0.125)).hi;
            let phi = (Ivl::from(g0.abs().max(g1.abs()))
                + Ivl::from(eg)
                + Ivl::from(p2) * Ivl::from(curv))
            .hi;
            let two_lam = Ivl::from(2.0) * lam;
            let m0 = Ivl::from(*g0) - Ivl::from(eg) - Ivl::from(*h0) * Ivl::from(*h0) / two_lam;
            let m1 = Ivl::from(*g1) - Ivl::from(eg) - Ivl::from(*h1) * Ivl::from(*h1) / two_lam;
            let floor = (Ivl::from(m0.lo.min(m1.lo)) - Ivl::from(m2) * Ivl::from(curv)).lo;
            if !(phi < cw && floor > -cw) {
                ok = false;
                break;
            }
            least = least.min(floor);
            let (on, off) = (Ivl::from(la) * Ivl::from(dx), Ivl::from(lc) * Ivl::from(dd));
            sag = sag.max(m.sag(across_t, on.hi, off.hi));
        }
        if ok && sag <= 0.5 * m.bar {
            let own = match &mut parts {
                Some(own) => own,
                none => none.insert(m.stretches(across_t, (along, across), [ua, ub], work)?),
            };
            let line = verts.iter().map(|v| (v.0, v.1));
            if foot_sag(own, across_t, [la, lc], line, work)? > 0.5 * m.bar {
                times = (2 * times).max(1);
                continue;
            }
            // An end's slack along its edge: `|g| + |g'| delta + G delta^2 / 2 <= cw`, with
            // `G` the second partial's bound along that edge.
            let end = |v: &(f64, f64, f64, f64)| -> FloorEnd {
                let (u, d, gv, hv) = *v;
                let on_d_edge = (d == 0.0 || d == 1.0) && u > 0.0 && u < 1.0;
                let (slope, second, len) = if on_d_edge {
                    (up(gu.f.eval(u, d).abs() + egu), a2, la)
                } else {
                    (hv, gmax, lc)
                };
                let slack = end_slack(cw, gv.abs(), eg, slope, second, len);
                // The exact floor's end where it meets the end's line (row PF2415): across
                // the floor at a `u` end the exact `h` rises by at least `lambda` per unit of
                // `d` and is within `hv` of zero at the vertex, so its zero is within
                // `hv / lambda` of the vertex; at a `d` edge `h` runs along it with a slope
                // of one sign, at least `mu` per unit of `u`, else no reach is known.
                let reach = if on_d_edge {
                    let r = range(&h.deriv_u());
                    let mu = if r.lo > 0.0 { r.lo } else { -r.hi };
                    if mu > 0.0 {
                        (Ivl::from(hv) / Ivl::from(mu) * Ivl::from(la)).hi
                    } else {
                        f64::INFINITY
                    }
                } else {
                    (Ivl::from(hv) / lam * Ivl::from(lc)).hi
                };
                end_on(to_uv(u, d), across_t != on_d_edge, su, sv, slack, reach)
            };
            let (Some(first), Some(last)) = (verts.first(), verts.last()) else {
                return Ok(Test::Split);
            };
            // The band across the floor's vertices holding every exact zero (module docs):
            // `sqrt(2 (exact W^k - m) / lambda)` in `d` about the exact floor; which is within
            // `|h| / lambda` of a vertex at its `u` and moves at most `|h_u| / lambda` per unit
            // of `u` between, a chord's length at most from the nearest vertex. Times the
            // square's length across; along it, the whole square.
            let hv_max = verts.iter().fold(0.0_f64, |a, v| a.max(v.3));
            let dx_max = verts
                .iter()
                .zip(verts.iter().skip(1))
                .fold(0.0_f64, |a, (v0, v1)| {
                    a.max((Ivl::from(v1.0) - Ivl::from(v0.0)).mag())
                });
            let hu = range(&h.deriv_u()).mag();
            // A floor on an edge (`fixed`) has its vertices there, the exact floor on either
            // side: `|h| / lambda` counted twice.
            let off = if fixed.is_some() {
                Ivl::from(2.0) * Ivl::from(hv_max)
            } else {
                Ivl::from(hv_max)
            };
            // The vertices' uv (`to_uv`, a `lerp`) rounded: a few ulps of the square's bound.
            let ulps = 4.0 * f64::EPSILON * across[0].abs().max(across[1].abs());
            let reach = (((Ivl::from(m.exact) * Ivl::from(range(&wk).hi) - Ivl::from(least))
                * Ivl::from(2.0)
                / lam)
                .sqrt()
                + (off + Ivl::from(hu) * Ivl::from(dx_max)) / lam)
                * Ivl::from((Ivl::from(across[1]) - Ivl::from(across[0])).mag())
                + Ivl::from(ulps);
            // Only where the floor crosses every column of the square (`[ua, ub]` the whole
            // side): a column outside the span has its least value on an edge, which `least`
            // does not bound, and its zeros are not banded here.
            let band = if reach.hi.is_finite() && ua == 0.0 && ub == 1.0 {
                reach.hi
            } else {
                f64::INFINITY
            };
            let band = if !band.is_finite() {
                [f64::INFINITY; 2]
            } else if across_t {
                [f64::INFINITY, band]
            } else {
                [band, f64::INFINITY]
            };
            return Ok(Test::Floor(Floor {
                verts: verts
                    .iter()
                    .map(|&(u, d, _, _)| (to_uv(u, d), m.tol))
                    .collect(),
                ends: [end(first), end(last)],
                sag,
                d2: m.d2,
                square: square_box(along, across, across_t),
                band,
                long: !m.traceable(la * span),
            }));
        }
        n *= 2;
        times = 0;
    }
    Ok(Test::Split)
}

/// The square of oriented spans `along` and `across` (as [`oriented_uv`] reads them) in the
/// net side's uv.
fn square_box(along: [f64; 2], across: [f64; 2], across_t: bool) -> Option<Extent2d> {
    let (su, sv) = if across_t {
        (along, across)
    } else {
        (across, along)
    };
    Extent2d::from_bounds(
        su[0].min(su[1]),
        sv[0].min(sv[1]),
        su[0].max(su[1]),
        sv[0].max(sv[1]),
    )
}

/// `q`'s field and weights oriented: `u` along a floor, `d` across it (the second parameter),
/// exchanged when the floor runs across `s`.
fn oriented(q: &Sq, across_t: bool) -> (Bounded, Bounded) {
    if across_t {
        (q.g.clone(), q.wk.clone())
    } else {
        (q.g.transpose_uv(), q.wk.transpose_uv())
    }
}

/// The square's extent along `s` and along `t` in the net side's uv.
fn square_uv(uv: &Extent2d, q: &Sq) -> ([f64; 2], [f64; 2]) {
    (
        [
            lerp(uv.x_min(), uv.x_max(), q.s[0]),
            lerp(uv.x_min(), uv.x_max(), q.s[1]),
        ],
        [
            lerp(uv.y_min(), uv.y_max(), q.t[0]),
            lerp(uv.y_min(), uv.y_max(), q.t[1]),
        ],
    )
}

/// The net side's uv of the oriented square's `(u, d)`, `along` and `across` its spans.
fn oriented_uv(along: [f64; 2], across: [f64; 2], across_t: bool, u: f64, d: f64) -> Point2 {
    let (x, y) = (lerp(along[0], along[1], u), lerp(across[0], across[1], d));
    if across_t {
        Point2::new(x, y)
    } else {
        Point2::new(y, x)
    }
}

/// Whether `q`'s lower edge across `t` (`across_t`) or across `s` is the net side's rim, which
/// no square lies below (unless glued to the opposite rim).
fn lower_is_rim(uv: &Extent2d, q: &Sq, across_t: bool, m: &Margins<'_>) -> bool {
    let d0 = if across_t { q.t[0] } else { q.s[0] };
    let (lo, ext) = if across_t {
        (uv.y_min(), [m.rim.y_min(), m.rim.y_max()])
    } else {
        (uv.x_min(), [m.rim.x_min(), m.rim.x_max()])
    };
    d0 == 0.0 && lo <= ext[0] && !glued(uv, q, across_t, m)
}

/// An end's slack along its edge, in uv: the reach `delta` of the edge (in the square's units,
/// `len` of uv) where `|g| + eg + slope delta + second delta^2 / 2 <= cw`, `slope` and
/// `second` bounds of `g`'s first and second derivatives along the edge.
fn end_slack(cw: f64, g: f64, eg: f64, slope: f64, second: f64, len: f64) -> f64 {
    let room = (Ivl::from(cw) - Ivl::from(g) - Ivl::from(eg)).lo.max(0.0);
    let gi = Ivl::from(second.max(f64::MIN_POSITIVE));
    let si = Ivl::from(slope);
    let delta = ((si * si + Ivl::from(2.0) * gi * Ivl::from(room)).sqrt() - si) / gi;
    (delta * Ivl::from(len.abs())).lo.max(0.0)
}

/// A floor's end at `p` (the net side's uv) on a line of constant `u` (`line_is_u`) or of
/// constant `v`, the square spanning `su` by `sv`.
fn end_on(
    p: Point2,
    line_is_u: bool,
    su: [f64; 2],
    sv: [f64; 2],
    slack: f64,
    reach: f64,
) -> FloorEnd {
    let (axis, fixed, at, span) = if line_is_u {
        (0, p.x, p.y, sv)
    } else {
        (1, p.y, p.x, su)
    };
    FloorEnd {
        axis,
        fixed,
        along: at,
        span: [span[0].min(span[1]), span[0].max(span[1])],
        slack,
        reach,
    }
}

/// [`contact`] across `t`, else across `s`; `root` is the piece's field and weights.
fn contact_either(
    uv: &Extent2d,
    q: &Sq,
    coincident: f64,
    m: &Margins<'_>,
    root: (&Bounded, &Bounded),
    work: &mut Meter<'_>,
) -> Result<Option<Test>, SsiError> {
    for across_t in [true, false] {
        if let Some(t) = contact(uv, q, across_t, coincident, m, Reach::Square(root), work)? {
            return Ok(Some(t));
        }
    }
    Ok(None)
}

/// What [`contact`] is asked to prove: a square's own curve (with the piece's field and
/// weights, to widen a corner square from), or the curve over a corner square widened by
/// the square across the edge the curve leaves through, of which only the corner square's
/// part is answered.
#[derive(Clone, Copy)]
enum Reach<'a> {
    Square((&'a Bounded, &'a Bounded)),
    Corner(Corner),
}

/// A corner square inside its widened box (module docs, "Partial floors"), in the box's
/// oriented units: the span of `u` along which the curve crosses the square and its end
/// `cut` on the square's edge `d = edge` (the box's middle line), if it has one there; and
/// the square's own extent in the net side's uv.
#[derive(Clone, Copy)]
struct Corner {
    /// `None`: the square holds the curve at a corner only.
    span: Option<([f64; 2], Option<f64>)>,
    edge: f64,
    /// The square's edge in its own units, `d = 0` (the curve below) or `d = 1`.
    own_edge: f64,
    su: [f64; 2],
    sv: [f64; 2],
}

/// The partial floor of a corner square `q` (module docs, "Partial floors"): the curve, the
/// zero set of `c = sigma d_(k-1)` (rising across), crosses the edge `d = 0` on part of it
/// (`c` negative on `e0`'s span and positive past one root) and the whole edge `d = 1`, or
/// the other way round. The square is widened by one of its own heights across the edge the
/// curve leaves through, inside the piece, where the curve crosses every column, and
/// [`contact`] proves the widened box whole and answers the square's part.
#[allow(clippy::too_many_arguments)]
fn corner(
    uv: &Extent2d,
    q: &Sq,
    across_t: bool,
    c: &Bounded,
    root: (&Bounded, &Bounded),
    m: &Margins<'_>,
    work: &mut Meter<'_>,
) -> Result<Option<Test>, SsiError> {
    let (e0, e1) = (edge_d(c, false), edge_d(c, true));
    let (s0, s1) = (edge_span(&e0, c.err, -1.0), edge_span(&e1, c.err, 1.0));
    let whole = Some([0.0, 1.0]);
    // `below`: the curve leaves through the edge `d = 0`, so the columns it does not cross
    // hold it below the square; `want` is `c`'s sign along that edge where it crosses.
    let (below, open, e, want) = match (s0, s1) {
        (a, w) if w == whole && a != whole => (true, a, &e0, -1.0),
        (w, b) if w == whole && b != whole => (false, b, &e1, 1.0),
        _ => return Ok(None),
    };
    // The columns the curve crosses the square on: past the edge's one root, every column
    // (`c` of the crossing sign to its rounding along the edge: the curve meets the edge
    // only at a corner), or none (`c` of the other sign to its rounding: the square holds
    // the curve at a corner only).
    let span = match open {
        Some(span) => {
            let cut = if span[0] > 0.0 { span[0] } else { span[1] };
            if !(cut > 0.0 && cut < 1.0) {
                return Ok(None);
            }
            Some((span, Some(cut)))
        }
        None if e.iter().all(|&x| want * x >= -c.err) => Some(([0.0, 1.0], None)),
        None if e.iter().all(|&x| want * x <= c.err) => None,
        None => return Ok(None),
    };
    let [lo, hi] = if across_t { q.t } else { q.s };
    let h = hi - lo;
    let (lo, hi) = if below { (lo - h, hi) } else { (lo, hi + h) };
    if lo < 0.0 || hi > 1.0 {
        return Ok(None);
    }
    let (s, t) = if across_t {
        (q.s, [lo, hi])
    } else {
        ([lo, hi], q.t)
    };
    // The widened box restricted from the piece's own form: `2 (du + dv)` levels of convex
    // combinations.
    let widen = |b: &Bounded| {
        let (du, dv) = b.f.degrees();
        Bounded {
            f: b.f.restrict(s[0], s[1], t[0], t[1]),
            err: casteljau_err(b, 2 * (du + dv)),
        }
    };
    let wide = Sq {
        s,
        t,
        depth: q.depth,
        g: widen(root.0),
        wk: widen(root.1),
    };
    let qbox = q_uv(uv, &wide).and_then(|r| Some((m.ns.box_over(r)?, r)));
    let (coincident, _) = own_bounds(qbox, m);
    if coincident <= 0.0 || range(&wide.wk).lo <= 0.0 {
        return Ok(None);
    }
    let (su, sv) = square_uv(uv, q);
    let reach = Reach::Corner(Corner {
        span,
        edge: 0.5,
        own_edge: if below { 0.0 } else { 1.0 },
        su,
        sv,
    });
    contact(uv, &wide, across_t, coincident, m, reach, work)
}

/// The 1D Bernstein form of `f` along the chord from `(u0, d0)` to `(u1, d1)` (inside the
/// square, `u0 < u1`), of degree `du + dv`: `f` restricted to the chord's box, whose diagonal
/// the chord is, then taken along it (`B_i^m(t) B_j^n(t) = C(m, i) C(n, j) / C(m + n, i + j)
/// B_(i+j)^(m+n)(t)`, each coefficient a convex combination). Its rounding is within
/// `casteljau_err(_, 3 (du + dv))`: the restriction's `2 (du + dv)` levels, and a sum of at
/// most `du + 1` terms.
fn on_chord(f: &Bernstein2, u0: f64, u1: f64, d0: f64, d1: f64) -> Vec<f64> {
    let b = f.restrict(u0, u1, d0.min(d1), d0.max(d1));
    let (m, n) = b.degrees();
    let c = b.coefficients();
    let mut out = vec![0.0; m + n + 1];
    for i in 0..=m {
        for j in 0..=n {
            // Rising along the chord: the diagonal; falling: the other one.
            let jj = if d1 >= d0 { j } else { n - j };
            let (Some(x), Some(o)) = (c.get(i * (n + 1) + jj), out.get_mut(i + j)) else {
                continue;
            };
            *o += binomial(m, i) * binomial(n, j) / binomial(m + n, i + j) * x;
        }
    }
    out
}

/// `n!` for the small orders of a contact curve.
fn factorial(n: usize) -> f64 {
    (2..=n).fold(1.0, |a, i| {
        #[allow(clippy::cast_precision_loss)]
        let x = i as f64;
        a * x
    })
}

/// `x^n` in outward arithmetic.
fn ipow(x: Ivl, n: usize) -> Ivl {
    (0..n).fold(Ivl::from(1.0), |a, _| a * x)
}

/// The contact curve of order 3 or 4 of `q` across `t` (`across_t`) or across `s` (module
/// docs, "Contact curves"; the pin's `trace2d::contact_curve`): a floor, or a shoulder where
/// the curve is `q`'s lower edge and a square lies below; `None` where none is proved.
#[allow(clippy::too_many_lines)]
fn contact(
    uv: &Extent2d,
    q: &Sq,
    across_t: bool,
    coincident: f64,
    m: &Margins<'_>,
    reach: Reach<'_>,
    work: &mut Meter<'_>,
) -> Result<Option<Test>, SsiError> {
    let (g, wk) = oriented(q, across_t);
    let (du, dv) = g.f.degrees();
    if dv < 3 {
        return Ok(None);
    }
    let res = (m.res)();
    if res.is_nan() || res <= 0.0 {
        return Ok(None);
    }
    let gd = g.deriv_v();
    let gdd = gd.deriv_v();
    // The order-2 test's own squares: `g_dd` of one sign.
    if strict_sign(&gdd).is_some() {
        return Ok(None);
    }
    let cw = (Ivl::from(coincident) * Ivl::from(range(&wk).lo)).lo;
    if cw.is_nan() || cw <= 0.0 {
        return Ok(None);
    }
    let (su, sv) = square_uv(uv, q);
    let (along, across) = if across_t { (su, sv) } else { (sv, su) };
    let (la, lc) = (along[1] - along[0], across[1] - across[0]);
    // The band in the square's units across it: the resolution over the square's largest
    // length across (`|S_d|` bounded over the piece).
    let jd = if across_t { m.j[1] } else { m.j[0] };
    let r = (Ivl::from(res) / (Ivl::from(jd) * Ivl::from(lc))).lo;
    if r.is_nan() || r <= 0.0 || r.is_infinite() {
        return Ok(None);
    }
    // `d_0 = g` to `d_4` across (to `g`'s degree there).
    let mut ds = vec![g.clone(), gd.clone(), gdd.clone()];
    while ds.len() <= dv.min(4) {
        let Some(next) = ds.last().map(Bounded::deriv_v) else {
            break;
        };
        ds.push(next);
    }
    let levels = du + dv;
    let eg = casteljau_err(&g, levels);
    let egd = casteljau_err(&gd, levels);
    let second = range(&gdd).mag();
    for k in 3..ds.len() {
        let Some(sk) = ds.get(k).and_then(strict_sign) else {
            continue;
        };
        let sigma = f64::from(sk);
        let Some(rk) = ds.get(k).map(range) else {
            continue;
        };
        let (kappa, kappa_max) = (if sk > 0 { rk.lo } else { -rk.hi }, rk.mag());
        // `sigma d_(k-1)`, rising across each column: the curve is its zero set.
        let Some(c) = ds.get(k - 1).map(|d| d.scale(sigma)) else {
            continue;
        };
        let (e0, e1) = (edge_d(&c, false), edge_d(&c, true));
        let level = |e: &[f64]| e.iter().all(|x| x.abs() <= c.err);
        let whole = |e: &[f64], want: f64| edge_span(e, c.err, want) == Some([0.0, 1.0]);
        // The whole-cell rule: the curve crosses every column, or lies along an edge; or a
        // corner square's part of a widened box's curve (row PF2035).
        let clip = match reach {
            Reach::Corner(k) => Some(k),
            Reach::Square(_) => None,
        };
        let (fixed, shoulder) = match (level(&e0), level(&e1)) {
            (false, true) if clip.is_none() && whole(&e0, -1.0) => (Some(1.0), false),
            (true, false) if clip.is_none() && whole(&e1, 1.0) => {
                (Some(0.0), !lower_is_rim(uv, q, across_t, m))
            }
            (false, false) if whole(&e0, -1.0) && whole(&e1, 1.0) => (None, false),
            // perf: PF2035: the slanted third-order walls build at about 3.0G each (they
            // refused on main; the straight wall is 0.34G), and the straight SM12 cubic
            // costs 1.0% more, the corner squares each running the widened proof.
            (false, false) => {
                if let Reach::Square(root) = reach
                    && let Some(t) = corner(uv, q, across_t, &c, root, m, work)?
                {
                    return Ok(Some(t));
                }
                continue;
            }
            _ => continue,
        };
        let root = |u: f64| -> f64 {
            if let Some(d) = fixed {
                return d;
            }
            let col = at_first(&c.f, u);
            let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
            for _ in 0..ROOT_STEPS {
                let mid = 0.5 * (lo + hi);
                if mid <= lo || mid >= hi {
                    break;
                }
                if eval1(&col, mid) < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        // The rounding of each `d_j` (`j <= k - 2`) along a chord ([`on_chord`]).
        let rounding: Vec<f64> = ds
            .iter()
            .take(k - 1)
            .map(|d| casteljau_err(d, 3 * levels))
            .collect();
        let kf = (Ivl::from(kappa) / Ivl::from(factorial(k))).lo;
        let ri = Ivl::from(r);
        // `b` (bounds) and `bf` (the same of the computed values, for "zero to the rounding"),
        // `j = 0` to `k - 2`.
        let enough = |b: &[f64], bf: &[f64]| -> bool {
            if bf.iter().zip(&rounding).all(|(x, e)| x <= e) {
                return true;
            }
            let sum = b.iter().enumerate().fold(Ivl::from(0.0), |a, (j, &bj)| {
                a + Ivl::from(bj) / (Ivl::from(factorial(j)) * ipow(ri, k - j))
            });
            sum.hi < kf
        };
        // At the curve's ends and middle first, where it lies exactly (`delta = 0`).
        let near = [0.0, 0.5, 1.0].iter().all(|&u| {
            let x = root(u);
            let bf: Vec<f64> = ds
                .iter()
                .take(k - 1)
                .map(|d| d.f.eval(u, x).abs())
                .collect();
            let b: Vec<f64> = bf
                .iter()
                .zip(ds.iter())
                .map(|(v, d)| up(v + casteljau_err(d, levels)))
                .collect();
            b.first().is_some_and(|&g0| g0 < cw) && enough(&b, &bf)
        });
        if !near {
            continue;
        }
        let ki = Ivl::from(kappa);
        let kmax = Ivl::from(kappa_max);
        // `B_j` from the chord's `A_i` (`i = 0` to `k - 1`).
        let bounds = |a: &[f64], j: usize| -> f64 {
            let delta = Ivl::from(a.get(k - 1).copied().unwrap_or(f64::INFINITY)) / ki;
            let sum = a
                .iter()
                .enumerate()
                .skip(j)
                .fold(Ivl::from(0.0), |s, (i, &ai)| {
                    s + Ivl::from(ai) * ipow(delta, i - j) / Ivl::from(factorial(i - j))
                });
            (sum + kmax * ipow(delta, k - j) / Ivl::from(factorial(k - j))).hi
        };
        let mut n = m.chords(across_t, la).max(2);
        let (mut parts, mut times) = (None::<Vec<Stretch>>, 0);
        while n <= MAX_CHORDS {
            let own = parts.as_deref().unwrap_or_default();
            let Some(at) = stations([0.0, 1.0], n, own, times, work)? else {
                break;
            };
            let mut verts: Vec<(f64, f64)> = at
                .into_iter()
                .map(|u| {
                    work.stop.check()?;
                    Ok((u, root(u)))
                })
                .collect::<Result<_, SsiError>>()?;
            // A corner square's end on its edge is a vertex, on the edge exactly.
            if let Some(Corner {
                span: Some((_, Some(cut))),
                edge,
                ..
            }) = clip
            {
                let at = verts.partition_point(|&(u, _)| u < cut);
                if verts.get(at).is_some_and(|&(u, _)| u == cut) {
                    verts.remove(at);
                }
                verts.insert(at, (cut, edge));
            }
            let mut ok = true;
            let mut sag = 0.0_f64;
            for w in verts.windows(2) {
                let [(u0, d0), (u1, d1)] = w else {
                    continue;
                };
                work.stop.check()?;
                // `A_i`: `|d_i|` along the chord, and the computed coefficients' largest.
                let (a, af): (Vec<f64>, Vec<f64>) = ds
                    .iter()
                    .take(k)
                    .map(|d| {
                        let f = on_chord(&d.f, *u0, *u1, *d0, *d1)
                            .iter()
                            .fold(0.0_f64, |a, x| a.max(x.abs()));
                        (up(f + casteljau_err(d, 3 * levels)), f)
                    })
                    .unzip();
                let b: Vec<f64> = (0..k - 1).map(|j| bounds(&a, j)).collect();
                let bf: Vec<f64> = (0..k - 1).map(|j| bounds(&af, j)).collect();
                if !(a.first().is_some_and(|&g0| g0 < cw) && enough(&b, &bf)) {
                    ok = false;
                    break;
                }
                let dx = (Ivl::from(*u1) - Ivl::from(*u0)).mag();
                let dd = (Ivl::from(*d1) - Ivl::from(*d0)).mag();
                let (on, off) = (Ivl::from(la) * Ivl::from(dx), Ivl::from(lc) * Ivl::from(dd));
                sag = sag.max(m.sag(across_t, on.hi, off.hi));
            }
            if ok && sag <= 0.5 * m.bar {
                if shoulder {
                    return Ok(Some(Test::Shoulder(None)));
                }
                let own = match &mut parts {
                    Some(own) => own,
                    none => {
                        none.insert(m.stretches(across_t, (along, across), [0.0, 1.0], work)?)
                    }
                };
                let line = verts.iter().copied();
                if foot_sag(own, across_t, [la, lc], line, work)? > 0.5 * m.bar {
                    times = (2 * times).max(1);
                    continue;
                }
                if let Some(k) = clip {
                    let boxed = (along, across);
                    return Ok(corner_floor(
                        &k,
                        &verts,
                        (&g, &gd),
                        across_t,
                        cw,
                        boxed,
                        sag,
                        m,
                    ));
                }
                let end = |&(u, d): &(f64, f64)| -> FloorEnd {
                    let slope = up(gd.f.eval(u, d).abs() + egd);
                    let slack = end_slack(cw, g.f.eval(u, d).abs(), eg, slope, second, lc);
                    // The floor is the zero set of `c`, which rises across by at least
                    // `kappa` per unit of `d` and is within `|c| + err` of zero at the
                    // vertex: the exact floor's end is within their ratio of it (PF2415).
                    let ce = up(c.f.eval(u, d).abs() + casteljau_err(&c, levels));
                    let reach = (Ivl::from(ce) / ki * Ivl::from(lc)).hi;
                    end_on(
                        oriented_uv(along, across, across_t, u, d),
                        across_t,
                        su,
                        sv,
                        slack,
                        reach,
                    )
                };
                let (Some(first), Some(last)) = (verts.first(), verts.last()) else {
                    return Ok(None);
                };
                return Ok(Some(Test::Floor(Floor {
                    verts: verts
                        .iter()
                        .map(|&(u, d)| (oriented_uv(along, across, across_t, u, d), m.tol))
                        .collect(),
                    ends: [end(first), end(last)],
                    sag,
                    d2: m.d2,
                    square: square_box(along, across, across_t),
                    band: [f64::INFINITY; 2],
                    long: !m.traceable(la),
                })));
            }
            n *= 2;
            times = 0;
        }
    }
    Ok(None)
}

/// The floor of a corner square from its widened box's proved curve `verts` (in the box's
/// oriented units; module docs, "Partial floors"): the vertices of `k`'s span, one end on
/// the square's edge at `k.cut` (joinable along the edge, `u`), the other on its side.
#[allow(clippy::too_many_arguments)]
fn corner_floor(
    k: &Corner,
    verts: &[(f64, f64)],
    (g, gd): (&Bounded, &Bounded),
    across_t: bool,
    cw: f64,
    (along, across): ([f64; 2], [f64; 2]),
    sag: f64,
    m: &Margins<'_>,
) -> Option<Test> {
    let (du, dv) = g.f.degrees();
    let levels = du + dv;
    let eg = casteljau_err(g, levels);
    let gu = g.deriv_u();
    let egu = casteljau_err(&gu, levels);
    let (egd, second_d) = (casteljau_err(gd, levels), range(&gd.deriv_v()).mag());
    let second_u = range(&gu.deriv_u()).mag();
    let own_across = if across_t { k.sv } else { k.su };
    let (la, lc) = (along[1] - along[0], across[1] - across[0]);
    // A square that holds the curve at a corner only: its zeros lie within the band of the
    // curve in the squares beside it, which answer it.
    let Some((span, cut)) = k.span else {
        return Some(Test::Shoulder(Extent2d::from_bounds(
            k.su[0].min(k.su[1]),
            k.sv[0].min(k.sv[1]),
            k.su[0].max(k.su[1]),
            k.sv[0].max(k.sv[1]),
        )));
    };
    let is_cut = |u: f64| cut == Some(u);
    let kept: Vec<(f64, f64)> = verts
        .iter()
        .copied()
        .filter(|&(u, _)| u >= span[0] && u <= span[1])
        .collect();
    // The end on the edge at the square's own edge line exactly, its neighbour's too.
    let at = |u: f64, d: f64| {
        if is_cut(u) {
            oriented_uv(along, own_across, across_t, u, k.own_edge)
        } else {
            oriented_uv(along, across, across_t, u, d)
        }
    };
    let end = |&(u, d): &(f64, f64)| -> FloorEnd {
        let gv = g.f.eval(u, d).abs();
        if is_cut(u) {
            // Along the edge: `g`'s slope and bend in `u`.
            let slope = up(gu.f.eval(u, d).abs() + egu);
            let slack = end_slack(cw, gv, eg, slope, second_u, la);
            end_on(at(u, d), !across_t, k.su, k.sv, slack, f64::INFINITY)
        } else {
            // Along the side: in `d`.
            let slope = up(gd.f.eval(u, d).abs() + egd);
            let slack = end_slack(cw, gv, eg, slope, second_d, lc);
            end_on(at(u, d), across_t, k.su, k.sv, slack, f64::INFINITY)
        }
    };
    let (first, last) = (kept.first()?, kept.last()?);
    if kept.len() < 2 {
        return None;
    }
    Some(Test::Floor(Floor {
        verts: kept.iter().map(|&(u, d)| (at(u, d), m.tol)).collect(),
        ends: [end(first), end(last)],
        sag,
        d2: m.d2,
        square: square_box(along, across, across_t),
        band: [f64::INFINITY; 2],
        long: !m.traceable(la),
    }))
}

/// Whether two coordinates name one grid line (a piece's bound is shared bit for bit; a
/// rounding's slack besides).
pub(super) fn same_line(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * (1.0 + a.abs() + b.abs())
}

/// Whether floor ends `a` and `b` meet: on one grid line, each within the other's slack
/// and its square's edge ([`chains`]).
fn ends_meet(a: &FloorEnd, b: &FloorEnd) -> bool {
    let inside = |x: f64, s: [f64; 2]| x >= s[0] && x <= s[1];
    a.axis == b.axis && same_line(a.fixed, b.fixed) && {
        let d = (a.along - b.along).abs();
        (d <= a.slack && inside(b.along, a.span)) || (d <= b.slack && inside(a.along, b.span))
    }
}

/// Whether floor end `e` lies on a grid line one with a side of the net side's extent `ne`.
fn end_on_rim(ne: &Extent2d, e: &FloorEnd) -> bool {
    let on = |x: f64, lo: f64, hi: f64| x <= lo || x >= hi || same_line(x, lo) || same_line(x, hi);
    if e.axis == 0 {
        on(e.fixed, ne.x_min(), ne.x_max())
    } else {
        on(e.fixed, ne.y_min(), ne.y_max())
    }
}

/// What [`chains`] joins the floors into.
#[derive(Default)]
pub(super) struct Joined {
    pub(super) chains: Vec<Chain>,
    /// The nodes that end an open chain with a long floor in it ([`Floor::long`]).
    pub(super) long_nodes: BTreeSet<usize>,
}

/// The floors joined into chains through their ends (module docs): an end on the net
/// side's rim is [`Open::Rim`]; any other end must meet exactly one other floor's end, or
/// be one `node` names (row PF2415: given the certified enclosure of where the exact floor
/// meets its line, the node it is proved to end at, [`Open::Node`]), or be one `past`
/// proves past a side of the field side's face (row PF5311: given that enclosure, every
/// point of the net side over it lies past the face, [`Open::Loose`], as a crossing's end
/// beside a square dropped by its box: the floor is clipped at the face's side, which the
/// clip confirms), or lie at a point `beside` finds within the coincidence of the rim (row PF13152:
/// a round's rim on its support's plane, whose rounded numbers put the floor a rounding inside the
/// rim), open at the rim as one on it is, else `None` (refused).
///
/// A floor whose two ends lie on one grid line ([`same_line`]) at one point is a sliver a
/// rounding wide (a square cut between a net side's bound and a knot a rounding from it,
/// 23492 #6 and #10): it holds no length and is dropped, and an end on a grid line one with
/// the rim's is on the rim. With nothing left the floors are refused.
///
/// Each floor's end is paid for as its partner is looked for, and each floor as it is joined; the
/// caller's budget and stop are the error.
pub(super) fn chains(
    ne: &Extent2d,
    floors: &[Floor],
    mut node: impl FnMut(&Extent2d) -> Option<usize>,
    mut past: impl FnMut(&Extent2d) -> bool,
    beside: impl Fn(Point2, &mut Meter<'_>) -> Result<bool, SsiError>,
    work: &mut Meter<'_>,
) -> Result<Option<Joined>, SsiError> {
    joined(ne, floors, (&mut node, &mut past, &beside), work).transpose()
}

/// [`chains`], a refusal outermost.
fn joined(
    ne: &Extent2d,
    floors: &[Floor],
    (node, past, beside): (
        &mut impl FnMut(&Extent2d) -> Option<usize>,
        &mut impl FnMut(&Extent2d) -> bool,
        &impl Fn(Point2, &mut Meter<'_>) -> Result<bool, SsiError>,
    ),
    work: &mut Meter<'_>,
) -> Option<Result<Joined, SsiError>> {
    let floors: Vec<&Floor> = floors.iter().filter(|f| !f.sliver()).collect();
    if floors.is_empty() {
        return None;
    }
    let on_rim = |e: &FloorEnd| end_on_rim(ne, e);
    let ends: Vec<(usize, usize, FloorEnd)> = floors
        .iter()
        .enumerate()
        .flat_map(|(k, f)| f.ends.iter().enumerate().map(move |(e, x)| (k, e, *x)))
        .collect();
    // PF1280: an end that meets no other floor where it lies along the net side's rim (its
    // point on the side, not its grid line across it: a touch at the side's edge, 23062 #7)
    // is open at the rim too.
    let along_rim = |e: &FloorEnd| {
        if e.axis == 0 {
            e.along <= ne.y_min() || e.along >= ne.y_max()
        } else {
            e.along <= ne.x_min() || e.along >= ne.x_max()
        }
    };
    let mut rim: Vec<bool> = ends.iter().map(|(_, _, x)| on_rim(x)).collect();
    // The node an end with no partner is proved to end at.
    let mut at_node: Vec<Option<usize>> = vec![None; ends.len()];
    // An end with no partner proved past the field side's face (row PF5311).
    let mut loose: Vec<bool> = vec![false; ends.len()];
    // The ends by axis and grid line, so each end asks only those near its own line: a
    // window holding every line `same_line` can call one with it, then the exact test.
    // Asking every other end made the pass quadratic in the floors (PF1503: half of a
    // 100 s check on a corner patch's thousands of floors).
    let line = |k: usize| {
        ends.get(k)
            .map_or((0, f64::NAN), |(_, _, e)| (e.axis, e.fixed))
    };
    let cmp = |x: (usize, f64), y: (usize, f64)| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1));
    let mut by_line: Vec<usize> = (0..ends.len()).collect();
    by_line.sort_by(|&i, &j| cmp(line(i), line(j)));
    // The partner of each end, by its index in `ends`.
    let mut partner: Vec<Option<usize>> = vec![None; ends.len()];
    for (i, (fi, _, a)) in ends.iter().enumerate() {
        if let Err(e) = work.pay(1) {
            return Some(Err(e));
        }
        if on_rim(a) {
            continue;
        }
        // same_line(x, y) bounds |x - y| by 1e-12 (1 + |x| + |y|), so by
        // 1.000_000_1e-12 (1 + 2 |x|): twice that is a superset.
        let w = 2e-12 * (1.0 + 2.0 * a.fixed.abs());
        let lo = by_line.partition_point(|&k| cmp(line(k), (a.axis, a.fixed - w)).is_lt());
        let hi = by_line.partition_point(|&k| cmp(line(k), (a.axis, a.fixed + w)).is_le());
        let found: Vec<usize> = by_line
            .get(lo..hi)
            .unwrap_or_default()
            .iter()
            .copied()
            .filter(|&j| {
                ends.get(j)
                    .is_some_and(|(fj, _, b)| fj != fi && ends_meet(a, b))
            })
            .collect();
        match found.as_slice() {
            [j] => *partner.get_mut(i)? = Some(*j),
            // A lone end along the rim; or (row PF5311) floors meeting at one point along the
            // net side's rim (rig 1207's corner fill, whose floors fan out from its pole row),
            // with no one partner there: each ends at the rim, as a lone end along it does.
            [] | [_, _, ..] if along_rim(a) => *rim.get_mut(i)? = true,
            [] => {
                // Row PF5311 (rig 1207's corner fill along its pole row): a floor running
                // off the face past its side, where the net beyond its line is proved apart
                // from the face, ends there as a rim end does: open, and clipped at the side.
                // Where no reach is known, the floor still leaves its square through the end's
                // edge: the past test reads that whole edge.
                let enclosure = a.enclosure();
                let at = enclosure.as_ref().and_then(&mut *node);
                if at.is_some() {
                    *at_node.get_mut(i)? = at;
                } else if past(&enclosure.or_else(|| a.edge())?) {
                    *loose.get_mut(i)? = true;
                } else {
                    match beside(a.point(), work) {
                        Ok(true) => *rim.get_mut(i)? = true,
                        Ok(false) => return None,
                        Err(e) => return Some(Err(e)),
                    }
                }
            }
            _ => return None,
        }
    }
    for i in 0..partner.len() {
        if let Some(j) = partner.get(i).copied().flatten()
            && partner.get(j).copied().flatten() != Some(i)
        {
            // An end whose one partner meets several floors at the rim (the fan above) ends
            // at the rim with them, within that partner's slack and span as any join; any
            // other mismatch is refused.
            if !rim.get(j).copied()? {
                return None;
            }
            *partner.get_mut(i)? = None;
            *rim.get_mut(i)? = true;
        }
    }
    let index = |f: usize, e: usize| 2 * f + e;
    let mut used = vec![false; floors.len()];
    let mut out = Joined::default();
    // How an end with no partner is open: at the rim, or at a node.
    let open_at = |i: usize| -> Option<Open> {
        if rim.get(i).copied()? {
            Some(Open::Rim)
        } else if loose.get(i).copied()? {
            Some(Open::Loose)
        } else {
            at_node.get(i).copied()?.map(Open::Node)
        }
    };
    // Open chains from their open ends first, then the loops.
    let starts: Vec<(usize, usize)> = ends
        .iter()
        .enumerate()
        .filter(|&(i, _)| open_at(i).is_some())
        .map(|(_, &(f, e, _))| (f, e))
        .chain((0..floors.len()).map(|f| (f, 0)))
        .collect();
    for (f0, e0) in starts {
        if used.get(f0) != Some(&false) {
            continue;
        }
        let first = open_at(index(f0, e0));
        let mut last = None;
        let (mut f, mut from) = (f0, e0);
        let mut verts: Vec<(Point2, f64)> = Vec::new();
        let (mut sag, mut d2) = (0.0_f64, 0.0_f64);
        let mut long = false;
        let closed;
        loop {
            if let Err(e) = work.pay(1) {
                return Some(Err(e));
            }
            let fl = floors.get(f)?;
            *used.get_mut(f)? = true;
            sag = sag.max(fl.sag);
            d2 = d2.max(fl.d2);
            long |= fl.long;
            let mut vs = fl.verts.clone();
            if from == 1 {
                vs.reverse();
            }
            verts.extend(vs);
            let out_end = 1 - from;
            if let Some(j) = partner.get(index(f, out_end)).copied().flatten() {
                let (nf, ne_, _) = *ends.get(j)?;
                if nf == f0 && ne_ == e0 {
                    closed = true;
                    break;
                }
                if used.get(nf) != Some(&false) {
                    return None;
                }
                f = nf;
                from = ne_;
            } else {
                closed = false;
                last = open_at(index(f, out_end));
                break;
            }
        }
        if closed {
            if first.is_some() {
                return None;
            }
            out.chains.push(Chain {
                verts,
                ends: None,
                sag,
                net: f64::INFINITY,
                d2,
            });
        } else {
            let ends = [first?, last?];
            if long {
                out.long_nodes.extend(ends.iter().filter_map(|e| match e {
                    Open::Node(n) => Some(*n),
                    _ => None,
                }));
            }
            out.chains.push(Chain {
                verts,
                ends: Some(ends),
                sag,
                net: f64::INFINITY,
                d2,
            });
        }
    }
    Some(Ok(out))
}

/// A floor that leaves a knot line beside the crossings it forks into (row PF2444, ruled
/// 12-09, `offset_tube_flare`): its near end meets one other floor's end on the knot line,
/// and its far end meets no floor but lies on the line where exactly two traced crossings end
/// loose, within its square's edge. Between the floor's far end and each crossing's the field
/// is within the coincidence: across the floor's square the field is strictly convex
/// ([`test`]: its second partial across strictly signed), so along that edge it is no more
/// than the greater of its values at the two ends (the floor's vertex, within the
/// coincidence, and the crossing's, a zero of the trace) and no less than its least across,
/// at the floor, which the floor's proof keeps above the coincidence's negative. The surfaces
/// lie within the coincidence all along the floor, so the crossings, which the trace could not
/// follow into it, run along it to the knot line.
pub(super) struct Fork {
    /// The knot line: its axis and coordinate, as a [`FloorEnd`]'s.
    pub(super) axis: usize,
    pub(super) fixed: f64,
    /// The stretch of the knot line the node's proof is taken over: both floors' squares'
    /// edges there, met.
    pub(super) span: [f64; 2],
    /// The certified enclosures of where the two exact floors meet the knot line.
    pub(super) meets: [Extent2d; 2],
    /// The far end's line (its axis is the knot line's).
    pub(super) far: f64,
    /// The floor's vertices from the knot line to its far end, and its chords' bounds.
    pub(super) verts: Vec<(Point2, f64)>,
    pub(super) sag: f64,
    pub(super) d2: f64,
    /// The two crossings' loose ends, by their index in the list asked with.
    pub(super) loose: [usize; 2],
    /// The floor's index in the floors asked with.
    pub(super) floor: usize,
}

/// The [`Fork`] among `floors` whose far end's square edge holds exactly two of the `loose`
/// crossing ends (points in the net side's uv); `None` when no floor is one, or more than
/// one is. Asked only where [`chains`] refused the floors, so other answers are unchanged.
pub(super) fn fork(ne: &Extent2d, floors: &[Floor], loose: &[Point2]) -> Option<Fork> {
    let on_rim = |e: &FloorEnd| end_on_rim(ne, e);
    let inside = |x: f64, s: [f64; 2]| x >= s[0] && x <= s[1];
    let partners = |k: usize, a: &FloorEnd| -> Vec<FloorEnd> {
        floors
            .iter()
            .enumerate()
            .filter(|(j, f)| *j != k && !f.sliver())
            .flat_map(|(_, f)| f.ends.iter().copied())
            .filter(|b| ends_meet(a, b))
            .collect()
    };
    let mut found = None;
    for (k, f) in floors.iter().enumerate() {
        if f.sliver() {
            continue;
        }
        for e in 0..2 {
            let (Some(far), Some(near)) = (f.ends.get(e), f.ends.get(1 - e)) else {
                continue;
            };
            if far.axis != near.axis || on_rim(far) || on_rim(near) || !partners(k, far).is_empty()
            {
                continue;
            }
            let partner = partners(k, near);
            let [other] = partner.as_slice() else {
                continue;
            };
            let at: Vec<usize> = loose
                .iter()
                .enumerate()
                .filter(|(_, p)| {
                    let (fixed, along) = if far.axis == 0 {
                        (p.x, p.y)
                    } else {
                        (p.y, p.x)
                    };
                    same_line(fixed, far.fixed) && inside(along, far.span)
                })
                .map(|(i, _)| i)
                .collect();
            let [a, b] = at.as_slice() else { continue };
            let (Some(m0), Some(m1)) = (near.enclosure(), other.enclosure()) else {
                continue;
            };
            let span = [
                near.span[0].max(other.span[0]),
                near.span[1].min(other.span[1]),
            ];
            if span[0] >= span[1] || found.is_some() {
                return None;
            }
            let mut verts = f.verts.clone();
            if e == 0 {
                verts.reverse();
            }
            found = Some((
                k,
                Fork {
                    axis: near.axis,
                    fixed: near.fixed,
                    span,
                    meets: [m0, m1],
                    far: far.fixed,
                    verts,
                    sag: f.sag,
                    d2: f.d2,
                    loose: [*a, *b],
                    floor: k,
                },
            ));
        }
    }
    found.map(|(_, f)| f)
}

impl FloorEnd {
    /// The end's square's edge on its line, in the net side's uv: the floor leaves its square
    /// there ([`chains`], row PF5311).
    fn edge(&self) -> Option<Extent2d> {
        let [lo, hi] = self.span;
        if self.axis == 0 {
            Extent2d::from_bounds(self.fixed, lo, self.fixed, hi)
        } else {
            Extent2d::from_bounds(lo, self.fixed, hi, self.fixed)
        }
    }

    /// The certified enclosure of where the exact floor meets the end's line: the line's
    /// stretch within [`FloorEnd::reach`] of the end, in the net side's uv; `None` where
    /// no reach is known.
    fn enclosure(&self) -> Option<Extent2d> {
        if !self.reach.is_finite() {
            return None;
        }
        let lo = (Ivl::from(self.along) - Ivl::from(self.reach)).lo;
        let hi = (Ivl::from(self.along) + Ivl::from(self.reach)).hi;
        if self.axis == 0 {
            Extent2d::from_bounds(self.fixed, lo, self.fixed, hi)
        } else {
            Extent2d::from_bounds(lo, self.fixed, hi, self.fixed)
        }
    }
}

impl Floor {
    /// When it is a sliver ([`Self::sliver`]) with a known band: the part of its square
    /// within the band of its vertices, which holds every exact zero of the square, and its
    /// end's point (row PF2606: [`super::field`]'s sliver touch).
    pub(super) fn sliver_at(&self) -> Option<(Extent2d, Point2)> {
        let [a, _] = &self.ends;
        self.sliver().then_some(())?;
        Some((self.band_hull()?, a.point()))
    }

    /// The part of its square within the band of its vertices, which holds every exact zero
    /// of the square (module docs), where the band is known.
    pub(super) fn band_hull(&self) -> Option<Extent2d> {
        let [bu, bv] = self.band;
        // No band known.
        if bu.is_infinite() && bv.is_infinite() {
            return None;
        }
        let square = self.square?;
        // The floor's vertices widened by the band, met with the square.
        self.verts.iter().try_fold(None::<Extent2d>, |h, &(v, _)| {
            let e = Extent2d::from_bounds(
                (Ivl::from(v.x) - Ivl::from(bu)).lo.max(square.x_min()),
                (Ivl::from(v.y) - Ivl::from(bv)).lo.max(square.y_min()),
                (Ivl::from(v.x) + Ivl::from(bu)).hi.min(square.x_max()),
                (Ivl::from(v.y) + Ivl::from(bv)).hi.min(square.y_max()),
            )?;
            Some(Some(h.map_or(e, |h| h.union(e))))
        })?
    }
}

impl FloorEnd {
    /// Its point in the net side's uv.
    fn point(&self) -> Point2 {
        if self.axis == 0 {
            Point2::new(self.fixed, self.along)
        } else {
            Point2::new(self.along, self.fixed)
        }
    }
}

impl Floor {
    /// Both ends on one grid line at one point: no width ([`chains`]).
    fn sliver(&self) -> bool {
        let [a, b] = &self.ends;
        a.axis == b.axis
            && same_line(a.fixed, b.fixed)
            && (a.along - b.along).abs() <= a.slack.min(b.slack)
    }

    /// Where every exact zero of its square lies, where known: the band about its vertices
    /// ([`Self::band_hull`]), a sliver's or not, else the square. A floor's band is known
    /// only where it crosses every column of its square, and the band's derivation (module
    /// docs) does not ask for a sliver: row PF5311, rig 1207's corner fill, whose floor runs
    /// along its pole row 5e-4 deep in a square 1.6e-2 deep, past the side of its round's
    /// strip, while the rest of that square reaches over the strip's face. Proved off by the
    /// square, the floor was kept and refused unjoined. The floor also answers its shoulders' zeros
    /// ([`Valleys::shoulders`]), which lie outside this zone and are proved off separately
    /// (PF2850, `FieldRules::shoulder_apart`).
    pub(super) fn zone(&self) -> Option<Extent2d> {
        self.band_hull().or(self.square)
    }

    /// Its vertices, in the net side's uv.
    pub(super) fn vertices(&self) -> impl Iterator<Item = Point2> + '_ {
        self.verts.iter().map(|v| v.0)
    }

    /// Its first vertex.
    pub(super) fn first(&self) -> Option<Point2> {
        self.verts.first().map(|v| v.0)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{Floor, FloorEnd, Joined, MAX_STATIONS, Margins, asked};
    use crate::error::SsiError;
    use crate::general::feet::{Feet, Meter, Stretch};
    use crate::general::field::long_node;
    use crate::general::implicit::Implicit;
    use crate::general::zeros::{Chain, Open};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Surface};
    use std::cell::OnceCell;

    /// [`super::chains`] with no limit of work.
    fn chains(
        ne: &Extent2d,
        floors: &[Floor],
        node: impl FnMut(&Extent2d) -> Option<usize>,
        past: impl FnMut(&Extent2d) -> bool,
    ) -> Option<Joined> {
        let mut work = Meter {
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        super::chains(ne, floors, node, past, |_, _| Ok(false), &mut work).unwrap()
    }

    /// Row PF13152: a lone end inside the side is open at the rim where it is found within the
    /// coincidence of it, and only there.
    #[test]
    fn a_lone_end_a_rounding_inside_the_rim_is_open_there() {
        let ne = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        let f = floor([0.0, 0.25]);
        let join = |near: bool| {
            let mut work = Meter {
                budget: &mut Budget::unlimited(),
                stop: &Stop::new(),
            };
            let beside = |p: Point2, _: &mut Meter<'_>| Ok(near && p.x == 0.25);
            let one = std::slice::from_ref(&f);
            super::chains(&ne, one, |_| None, |_| false, beside, &mut work).unwrap()
        };
        assert!(join(false).is_none());
        let out = join(true).unwrap().chains;
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].ends, Some([Open::Rim, Open::Rim]));
    }

    fn floor(u: [f64; 2]) -> Floor {
        let end = |fixed| FloorEnd {
            axis: 0,
            fixed,
            along: 0.0,
            span: [0.0, 0.003_906_25],
            slack: 2.5e-2,
            reach: f64::INFINITY,
        };
        Floor {
            verts: u.iter().map(|&x| (Point2::new(x, 0.0), 1e-6)).collect(),
            ends: u.map(end),
            sag: 0.0,
            d2: 0.0,
            square: None,
            band: [f64::INFINITY; 2],
            long: false,
        }
    }

    /// PF1280 (23062 #7): a touch along the net side's edge, two floors on the side `v = 0`
    /// meeting at `u = 0.25`; their outer ends lie on the side, not across it, and are open
    /// at the rim, so the floors make one chain.
    #[test]
    fn floors_ending_along_the_rim_chain_as_open_at_the_rim() {
        let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let floors = [floor([0.248_046_875, 0.25]), floor([0.25, 0.251_953_125])];
        let out = chains(&ne, &floors, |_| None, |_| false).unwrap().chains;
        assert_eq!(out.len(), 1);
        let c = out.first().unwrap();
        assert!(matches!(c.ends, Some([Open::Rim, Open::Rim])));
        assert_eq!(c.verts.len(), 4);
    }

    /// 23492 #6: a net side whose bound is a rounding below a knot at 0.5 holds sliver
    /// floors between them, whose ends all lie on one grid line; they are dropped, and the
    /// floor from the knot on is open at the rim there.
    #[test]
    fn sliver_floors_at_the_rim_are_dropped() {
        let lo = 0.499_999_999_999_997_45;
        let ne = Extent2d::from_bounds(lo, -1.0, 0.501_953_125, 1.0).unwrap();
        let floors = [
            floor([lo, 0.499_999_999_999_998_7]),
            floor([0.499_999_999_999_998_7, 0.5]),
            floor([0.5, 0.501_953_125]),
        ];
        let out = chains(&ne, &floors, |_| None, |_| false).unwrap().chains;
        let [c] = &out[..] else {
            panic!("{}", out.len())
        };
        assert!(matches!(c.ends, Some([Open::Rim, Open::Rim])));
        assert_eq!(c.verts.len(), 2);
        assert!(chains(&ne, &floors[..2], |_| None, |_| false).is_none());
    }

    /// PF1503: ends meet through a grid line read a rounding apart (`same_line`), and a
    /// row of thousands of floors chains into one in about linear time (the partner search
    /// asks only the ends near each end's line).
    #[test]
    fn a_long_row_of_floors_chains_through_lines_a_rounding_apart() {
        let ne = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        let n = 4096;
        let step = 1.0 / f64::from(n);
        let floors: Vec<Floor> = (0..n)
            .map(|k| {
                let (a, b) = (f64::from(k) * step, f64::from(k + 1) * step);
                // the far end a rounding off the next floor's near end
                floor([a, if k + 1 < n { b * (1.0 + 2e-16) } else { b }])
            })
            .collect();
        let out = chains(&ne, &floors, |_| None, |_| false).unwrap().chains;
        let [c] = &out[..] else {
            panic!("{}", out.len())
        };
        assert!(matches!(c.ends, Some([Open::Rim, Open::Rim])));
        assert_eq!(c.verts.len(), 2 * 4096);
    }

    /// Row PF2415: an end inside the side that meets no other floor ends at the node the
    /// caller proves its enclosure lies at, and is refused without one or without a known
    /// reach.
    #[test]
    fn a_lone_end_with_a_proved_node_ends_there() {
        let ne = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        let mut f = floor([0.0, 0.25]);
        let [_, end] = &mut f.ends;
        end.reach = 1e-9;
        let out = chains(
            &ne,
            std::slice::from_ref(&f),
            |e| (e.x_min() <= 0.25 && e.x_max() >= 0.25).then_some(7),
            |_| false,
        )
        .unwrap()
        .chains;
        let [c] = &out[..] else {
            panic!("{}", out.len())
        };
        assert!(matches!(c.ends, Some([Open::Rim, Open::Node(7)])));
        assert!(chains(&ne, std::slice::from_ref(&f), |_| None, |_| false).is_none());
        let [_, end] = &mut f.ends;
        end.reach = f64::INFINITY;
        assert!(chains(&ne, &[f], |_| Some(7), |_| false).is_none());
    }

    /// An end inside the side that meets no other floor is still refused.
    #[test]
    fn a_loose_end_inside_the_side_is_refused() {
        let ne = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        assert!(chains(&ne, &[floor([0.248_046_875, 0.25])], |_| None, |_| false).is_none());
    }

    /// Row PF5311: three floors on the line `u = 0.25` meeting at its point on the rim
    /// `v = 1` (floors fanning out from a pole row): no end there has one partner, so each
    /// is open at the rim, three chains. Away from the rim the same meeting is refused.
    #[test]
    fn floors_meeting_at_a_rim_point_end_there() {
        let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let fan = |along: f64| {
            let mut f = floor([0.0, 0.25]);
            for e in &mut f.ends {
                e.along = along;
                e.span = [along - 0.015_625, along];
            }
            f
        };
        let mut down = floor([0.25, 0.5]);
        for e in &mut down.ends {
            e.along = 1.0;
            e.span = [0.984_375, 1.0];
        }
        let floors = [fan(1.0), fan(1.0), down.clone()];
        let out = chains(&ne, &floors, |_| None, |_| false).unwrap().chains;
        assert_eq!(out.len(), 3);
        assert!(
            out.iter()
                .all(|c| matches!(c.ends, Some([Open::Rim, Open::Rim])))
        );
        let inner = |f: &Floor| {
            let mut f = f.clone();
            for e in &mut f.ends {
                e.along = 0.5;
                e.span = [0.484_375, 0.5];
            }
            f
        };
        let floors = [inner(&fan(1.0)), inner(&fan(1.0)), inner(&down)];
        assert!(chains(&ne, &floors, |_| None, |_| false).is_none());
    }

    /// Row PF5311: an end inside the side that meets no other floor and no node, whose
    /// enclosure the caller proves past the field side's face, is open there
    /// ([`Open::Loose`]: the output clips the floor at the face's side and refuses it if
    /// its end is not outside); without a known reach it is still refused.
    #[test]
    fn a_lone_end_proved_past_the_face_is_open_there() {
        let ne = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        let mut f = floor([0.0, 0.25]);
        let [_, end] = &mut f.ends;
        end.reach = 1e-9;
        let past = |e: &Extent2d| e.x_min() >= 0.25 - 1e-6 && e.x_max() <= 0.25 + 1e-6;
        let out = chains(&ne, std::slice::from_ref(&f), |_| None, past)
            .unwrap()
            .chains;
        let [c] = &out[..] else {
            panic!("{}", out.len())
        };
        assert!(matches!(c.ends, Some([Open::Rim, Open::Loose])));
        // A node proved there is the end's, before the face's side.
        let out = chains(&ne, std::slice::from_ref(&f), |_| Some(3), past)
            .unwrap()
            .chains;
        assert!(matches!(
            out.first().map(|c| c.ends),
            Some(Some([Open::Rim, Open::Node(3)]))
        ));
        // Without a known reach the floor still leaves its square through the end's edge,
        // which the caller's test then reads.
        let [_, end] = &mut f.ends;
        end.reach = f64::INFINITY;
        let edge = |e: &Extent2d| e.y_min() <= 0.0 && e.y_max() >= 0.003_906_25;
        assert!(chains(&ne, std::slice::from_ref(&f), |_| None, edge).is_some());
        assert!(chains(&ne, &[f], |_| None, |_| false).is_none());
    }

    /// A crossing's chain, from the node `n` to the rim.
    fn from_node(n: usize) -> Chain {
        let at = |x: f64| (Point2::new(x, 0.5), 1e-9);
        Chain {
            verts: vec![at(0.25), at(0.5)],
            ends: Some([Open::Node(n), Open::Rim]),
            sag: 0.0,
            net: 0.0,
            d2: 0.0,
        }
    }

    /// Row PF10239: a touch line keeps whether one of its floors is long as they are joined, wherever
    /// in it that floor lies and whichever way it is read, and a crossing run that leaves its node
    /// is found by it. With short floors alone the same line and the same run are let through.
    #[test]
    fn a_run_from_the_node_of_a_long_floor_is_found_and_of_a_short_one_not() {
        let ne = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        let line = |long: Option<usize>, back: bool| {
            let mut floors = [[0.0, 0.125], [0.125, 0.25], [0.25, 0.375]].map(floor);
            floors[2].ends[1].reach = 1e-9;
            for (k, f) in floors.iter_mut().enumerate() {
                f.long = long == Some(k);
                if back {
                    f.verts.reverse();
                    f.ends.reverse();
                }
            }
            let joined = chains(&ne, &floors, |_| Some(7), |_| false).unwrap();
            assert_eq!(joined.chains.len(), 1);
            joined.long_nodes
        };
        let runs = [from_node(3), from_node(7)];
        let found = |nodes: &_| {
            let mut budget = Budget::unlimited();
            let mut work = Meter {
                budget: &mut budget,
                stop: &Stop::new(),
            };
            long_node(&runs, nodes, &mut work).unwrap()
        };
        for back in [false, true] {
            for long in 0..3 {
                let nodes = line(Some(long), back);
                assert_eq!(nodes.iter().copied().collect::<Vec<_>>(), [7]);
                assert_eq!(found(&nodes), Some(Point2::new(0.25, 0.5)));
            }
            let nodes = line(None, back);
            assert!(nodes.is_empty());
            assert_eq!(found(&nodes), None);
        }
    }

    /// Row PF10239: thousands of touch lines, each a long floor between two nodes, and as many
    /// crossing runs of which the last alone leaves one of those nodes. Each run is paid for once, as
    /// it is come to: a hit on the first takes one unit. The lines' joining is paid for too, three
    /// units a line, and leaves at a short grant and at a stop.
    #[test]
    fn a_late_run_among_thousands_is_found_in_one_pass() {
        let ne = Extent2d::from_bounds(-1.0, -1.0, 2.0, 1.0).unwrap();
        let n = 4096_usize;
        let floors: Vec<Floor> = (0..n)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let at = |x: f64| (k as f64 + x) / n as f64;
                let mut f = floor([at(0.25), at(0.75)]);
                for e in &mut f.ends {
                    e.reach = 1e-9;
                }
                f.long = true;
                f
            })
            .collect();
        let join = |grant: u64, stop: &Stop| {
            let mut next = 0;
            let node = |_: &Extent2d| {
                next += 1;
                Some(next - 1)
            };
            let mut budget = Budget::new(grant);
            let mut work = Meter {
                budget: &mut budget,
                stop,
            };
            let got = super::chains(&ne, &floors, node, |_| false, |_, _| Ok(false), &mut work);
            // The nodes asked for are the ends come to.
            (got, next, budget.used())
        };
        let all = u64::try_from(3 * n).unwrap();
        let (joined, _, used) = join(all, &Stop::new());
        let joined = joined.unwrap().unwrap();
        assert_eq!(used, all);
        for grant in [0, 1, 100, all / 2, all - 1] {
            let (got, asked, used) = join(grant, &Stop::new());
            assert!(matches!(got, Err(SsiError::Budget(_))), "{grant}");
            assert_eq!(used, grant + 1);
            assert!(u64::try_from(asked).unwrap() <= grant, "{grant}: {asked}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, asked, _) = join(all, &stop);
        assert!(matches!(got, Err(SsiError::Stopped)));
        assert_eq!(asked, 0);
        assert_eq!((joined.chains.len(), joined.long_nodes.len()), (n, 2 * n));
        let look = |runs: &[Chain], grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let mut work = Meter {
                budget: &mut budget,
                stop,
            };
            let got = long_node(runs, &joined.long_nodes, &mut work);
            (got, budget.used())
        };
        let go = Stop::new();
        let paid = u64::try_from(n).unwrap();
        // No run at any of those nodes, then the last one at the last node.
        let mut runs: Vec<Chain> = (0..n).map(|k| from_node(2 * n + k)).collect();
        assert_eq!(look(&runs, paid, &go), (Ok(None), paid));
        *runs.last_mut().unwrap() = from_node(2 * n - 1);
        let hit = Some(Point2::new(0.25, 0.5));
        assert_eq!(look(&runs, paid, &go), (Ok(hit), paid));
        assert!(matches!(
            look(&runs, paid - 1, &go).0,
            Err(SsiError::Budget(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert_eq!(look(&runs, paid, &stop), (Err(SsiError::Stopped), 1));
        // The first run a hit: one unit buys it, and the rest are not come to.
        *runs.first_mut().unwrap() = from_node(0);
        assert_eq!(look(&runs, 1, &go), (Ok(hit), 1));
        assert!(matches!(look(&runs, 0, &go).0, Err(SsiError::Budget(_))));
    }

    /// The stretches a chord lies on, read in one pass over the chords, are those of the whole list.
    #[test]
    fn chords_in_order_read_the_same_stretches_as_the_whole_list() {
        let n = 1000_u32;
        let at = |k: u32| {
            let x = f64::from(k) / f64::from(n);
            x * x
        };
        let parts: Vec<Stretch> = (0..n)
            .map(|k| Stretch {
                from: at(k),
                to: at(k + 1),
                chords: 1,
                bends: [0.0; 3],
            })
            .collect();
        for chords in [1, 7, 1000, 4096] {
            let mut left = &parts[..];
            let mut read = 0;
            for i in 0..chords {
                let u = [i, i + 1].map(|i| f64::from(i) / f64::from(chords));
                let got: Vec<f64> = asked(&mut left, u).map(|p| p.from).collect();
                let want: Vec<f64> = parts
                    .iter()
                    .filter(|p| {
                        let over = u[1].min(p.to) - u[0].max(p.from);
                        over > 1e-9 * (u[1] - u[0]).min(p.to - p.from)
                    })
                    .map(|p| p.from)
                    .collect();
                assert_eq!(got, want, "{chords}: {i}");
                read += got.len();
            }
            assert!(read <= parts.len() + chords as usize, "{chords}: {read}");
        }
    }

    /// Row PF10239: the stations of a floor on the net side's rim are paid for as they are made: a
    /// line that asks for thousands of them ends as out of budget at a short grant and as stopped at a
    /// stop, and only past the most a square takes is there none.
    #[test]
    fn a_dense_line_on_the_rim_is_paid_for_and_stops() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let radius = Length::from_mm(2.0);
        let tube = Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).unwrap());
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let form = Implicit::of(&tube).unwrap();
        // No bound is proved with no field side's net: `d2` is taken for its bend.
        let line = |d2: f64, budget: &mut Budget, stop: &Stop| {
            let m = Margins {
                form: &form,
                ns: &tube,
                coincident: 0.0,
                exact: 0.0,
                tol: 1e-6,
                bar: 1e-6,
                d2,
                bends: [0.0; 3],
                feet: Feet::new((&tube, uv), None, uv, 1e-6),
                net: OnceCell::new(),
                rim: uv,
                j: [1.0; 2],
                partners: Vec::new(),
                res: &|| 0.0,
            };
            let mut work = Meter { budget, stop };
            m.on_rim(false, ([0.0, 1.0], [0.0, 0.0]), [0.0; 3], &mut work)
                .map(|x| x.map(|x| x.0.len()))
        };
        let go = Stop::new();
        let mut all = Budget::unlimited();
        // `sqrt(d2 / (4 bar))` chords.
        let made = line(400.0, &mut all, &go).unwrap().unwrap();
        assert!((10_000..=MAX_STATIONS).contains(&made), "{made}");
        let used = all.used();
        assert!(used >= u64::try_from(made).unwrap(), "{used}");
        for k in 0..16 {
            let mut budget = Budget::new(used * k / 16);
            let got = line(400.0, &mut budget, &go);
            assert!(matches!(got, Err(SsiError::Budget(_))), "{k}: {got:?}");
        }
        assert_eq!(line(400.0, &mut Budget::new(used), &go), Ok(Some(made)));
        let stop = Stop::new();
        stop.set();
        let got = line(400.0, &mut Budget::unlimited(), &stop);
        assert_eq!(got, Err(SsiError::Stopped));
        // More than a square takes: none is made.
        let mut none = Budget::unlimited();
        assert_eq!(line(4000.0, &mut none, &go), Ok(None));
        assert!(none.used() < 100, "{}", none.used());
    }
}
