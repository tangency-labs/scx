// Written for solidcorex. Apache-2.0.
//! The field path (research 73 §4.5, row SM6a): where one side has an implicit form `f`
//! ([`Implicit`]), the intersection is the zero set of `g = f(x(s, t))` over the other
//! side's pieces, a polynomial in rational Bernstein form ([`Net`], [`Implicit::field`]),
//! traced in that side's uv; the field side's uv comes from its own closed-form chart
//! inverse ([`Surface::invert`]).
//!
//! # The two proofs and the tolerance
//!
//! With `L` and `m` bounds of `|grad f|` above and below over the region (the piece's box
//! grown by twice the distance below) and `d = tol + shift + delta` (the coincidence, the
//! form's [`Implicit::shift`] and the net's [`Net::delta`](Net)):
//!
//! - **Apart** ([`apart`]): a net point within `d` of the form's zero set has `|g| <= L d
//!   W^k` (mean value along the segment), so `g - c W^k > 0` or `g + c W^k < 0` with `c =
//!   L d` (every Bernstein coefficient past its rounding bound) proves no point of the piece
//!   within the coincidence of the field side's surface.
//! - **Coincident**: `|g| <= m (tol - shift - delta) W^k` puts every point of the piece within
//!   the coincidence of that surface (`|f| / m` bounds the distance to the zero set where
//!   the gradient is at least `m` along the way).
//!
//! # The trace
//!
//! Each net piece (a Bézier cell of the other side that a surviving pair names) is cut into
//! dyadic squares of its unit square. A square is dropped by its box (more than the
//! coincidence from every box of the field side it was paired with, or its feet on the field
//! side proved past a side of its extent by more than that: PF2419, PF5059 for an angle) or by the sign proof,
//! taken whole when coincident (only a whole piece is), taken as a **critical cell** (below)
//! when its Hessian is proved definite or indefinite, kept as a
//! **graph cell** when `g_t` (or `g_s`) is strictly
//! signed (the zero set is then a graph over the other parameter: one root per column), and
//! otherwise split. A square at the resolution that must still split is
//! [`SsiError::Unresolved`] where it lies.
//!
//! The crossings of the zero set with the squares' edges are found once per **edge
//! segment** (the finest pieces the squares on both sides cut the line into), from the
//! piece's polynomial restricted to the segment ([`bernstein_roots`]), and their parity is
//! made to agree with one sign per grid point (zero counted positive), so the squares on the
//! two sides of a segment see the same crossings at the same bits. A graph cell's arcs then
//! follow from a sweep along the graph's parameter: each crossing of the bottom or top edge
//! toggles whether the arc is present. Roots within the coincidence of an edge's end, or a
//! cluster of roots no wider than that (an edge the curve touches), are taken at the end or
//! as one root per the parity: topology is claimed up to the coincidence (04 R73, Q3).
//!
//! Each arc is a polyline in the net side's uv: its vertices are column roots, as many as
//! the chord's sag needs to stay within half the caller's bar, at most the coincidence (a
//! bound of the curve's second derivative from those of `g` and of the surface). The polylines link through their
//! crossings into chains, and the chains are cut where the field side's inverse leaves its
//! extent (bisection on the chord: [`Rim`]) and where it crosses a periodic seam
//! ([`NodeKind::Seam`]).
//!
//! # Proved branches
//!
//! The trace spaces its vertices so a chord's sag meets the bar (`O(h^2)`), many times more
//! than a cubic needs. A crossing run's branch is first written as the march writes its own
//! (row PF968): its vertices thinned to the march's step (`O(h^4)`, `kappa^3 h^4 / 384`
//! within an eighth of the coincidence), each kept one solved onto both surfaces (an open
//! run's ends on the extent edge they lie on), and every span proved by the march's
//! certificate, its residual on each surface and its distance to the intersection, at an
//! eighth of the bar ([`super::march::through`]); where a NURBS side is only continuous
//! across a knot line the curve turns there at a triple knot. A run ending at a crossing
//! node or a pole (a seam node is solved on its seam line, as a rim end), a point that will not solve, a span that will not prove, or residuals over the bar
//! leave the run to the cubic branch below, as before. The distance to the intersection is
//! held to the larger of the bar and the run's rounding floor (row PF5303,
//! [`super::march::rounding_floor`]): at a small crossing angle the enclosures' rounding over
//! the angle floors every proof of it, which no split shrinks.
//!
//! # Cubic branches
//!
//! A branch is a cubic B-spline through the polyline's vertices, as the march builds its
//! branches (research 82, "TR-cubic as built"): each span is the cubic Hermite arc between
//! its two vertices. A vertex's slopes are Bessel's: those of the parabola through it and its
//! neighbours on the chord-length parameter (through it and the next two at a free end), in
//! space (the unit tangent) and in each side's uv (the same parameter's velocities), all
//! scaled by the span's length. No surface is evaluated for them: the slopes are within
//! `O(h^2)` of the curve's, the span within `O(h^3)` of it, and the certificate below holds
//! for any slopes. A chord sits on
//! the inner side of a convex arc, so a polyline loses about two thirds of its sag in area
//! along every face it bounds, always the same way; the cubic follows the arc.
//!
//! The certificate stays the chord's: with `e1, e2` the offsets of a span's inner control
//! points from its chord's thirds, the span is `3 t (1-t) ((1-t) e1 + t e2)` from the chord
//! at the same parameter, so within `0.75 max(|e1|, |e2|)` of it (in space, and along each
//! axis of each pcurve, scaled by its side's bound of that axis's first partial). That adds to
//! the chord's bound to the intersection and to each surface, span by span ([`spans_off`]). A span is cubic only when this offset is within
//! twice the chord's sag and the span's ends' error, and within what the bar leaves, and its
//! pcurve controls lie in both extents; otherwise it stays a chord (a triple knot). Between
//! two cubic spans the vertex is a double knot (the curve is C1 there). If the bounds still
//! pass the bar, the branch is rebuilt all chords, the degree-1 bound as before.
//! A crossing run is first given points of the curve where a span would stay a chord at a
//! vertex the run turns at past the curve check's degree ([`bent_through`], row PF4051).
//!
//! # Critical cells
//!
//! The depth rule (04 R73 Q3): a contact within the coincidence is a touch, a loop within
//! the coincidence a touch, two branches within it a node; past it the zero set is traced.
//!
//! - **Touch.** When the Hessian of `sigma g` (`sigma = +/-1`) is proved positive definite
//!   over a square, with `lambda` a lower bound of its least eigenvalue (`det / trace`),
//!   then about any point `y` of the square `sigma g >= a0 + grad . d + lambda |d|^2 / 2`
//!   (`a0` the value at `y` less the rounding of the gradient's middle). The exact zeros
//!   (where `|g| <= exact W^k`) lie in a disc about `y - grad / lambda`; `y` is the least
//!   point by Newton, kept in the square. No disc: the square is dropped, or is a touch at
//!   `y` when `|g(y)| < coincident W^k(y)` is proved. The disc's 3D reach is the radius
//!   about `y` of its part inside the square (the normal cone at `y` cuts off what lies
//!   past a side `y` is clamped to) times the square's `|S_u|, |S_v|` bound. A reach within
//!   half the coincidence is a touch at `y` when the coincidence at `y` is proved, else
//!   split. A wider reach where the coincidence at `y` is proved and `g` is not proved past
//!   it the other way (no loop deeper than `g`'s rounding) is a **wide** touch once the
//!   reach is a quarter of the square's box, else split: `g`'s rounding is fixed while its
//!   signal shrinks as `|d|^2`, so an exact tangency is located only to about
//!   `sqrt(rounding / lambda)`, wider than the coincidence. A wide square whose depth at `y`
//!   is neither proved within the coincidence nor past it joins the touch unproved. A
//!   square with `g_s` or `g_t` strictly signed is never split by this test (its least point
//!   is in a neighbour): it is traced as a graph. Anything else is traced as any square.
//!   `coincident` is the piece's or, where that does not prove `y` within it, the square's own
//!   ([`FieldRules::margin_at`]): the piece's is by the least gradient over its box, which is 0
//!   where the box reaches the form's axis (issue #4792).
//!   The touches of the cells whose boxes lie within the coincidence of each other are one,
//!   answered at the deepest proved member, else (where `W^k` vanishes at `y`, a collapsed
//!   corner of the net, so the field cannot decide) at the member whose point's foot on
//!   the field side is nearest, within half the coincidence; one with neither, whose zeros
//!   span more than the coincidence (unless a member is wide), that a traced arc enters, or
//!   whose point lies outside the field side's extent is refused.
//! - **Loop.** Where `sigma g` is proved below `-exact W^k` at `y`, a loop goes round it, and it is
//!   traced; one no deeper than the coincidence is a touch in the end ([`super::lens`]). A loop so
//!   small that the piece's field cannot show it, by its rounding or by the trace's floor
//!   ([`ROUNDED`], [`SMALL`]), is traced on the field made again about it ([`Critical::Ring`]).
//! - **Rim touch.** A graph square on the rim whose Hessian is not proved definite, where
//!   `sigma g` rises strictly inward from a rim side (row PF2531): the field over the square is
//!   at least its restriction `h` to that side plus the slope's bound times the distance from
//!   it, so the exact zeros lie in a strip of the side about `h`'s least point (a disc as
//!   above where `h` is convex; from a corner of the extent where `h` rises from it) and the
//!   zero set touches the rim at most there. Proved within the coincidence there, it is a
//!   touch on the rim, as a definite square's least point on the rim is (PF2112); both
//!   slopes strictly signed, rising inward from a corner of the extent, put it at that corner.
//!   The side's double root is no crossing of the edge by the parity of its ends, so the
//!   graph's sweep alone finds nothing there. The strip's width in space does not narrow as
//!   the square halves, so one wider than half the coincidence is a wide touch at once.
//!   Where the surfaces may stay within the coincidence along the whole side (the side lies
//!   on the other surface) or across the whole square (they run a hair apart over it), the
//!   least point is no touch of its own and the square is traced as a graph, as before.
//! - **Inherited Hessian.** A square carries its parent's bounds of `g_ss, g_st, g_tt`,
//!   quartered (halving the sides quarters them exactly), and meets them with its own: the
//!   own bounds of a deep square are swamped by rounding, so without this a definite or
//!   indefinite proof would be lost at depth and the square split to the resolution.
//! - **Node.** When the Hessian is proved indefinite (`det < 0` for every symmetric matrix in
//!   the entries' ranges), the gradient is one to one on the square: at most one critical
//!   point, a saddle, and no loop. Such a square is split, even within the coincidence, until
//!   its box's diagonal is within half the coincidence; it is then a **node cell**. The node
//!   cells whose boxes meet are one node (a group of more than the coincidence is refused):
//!   every crossing of the group's outer edges is joined to the middle of its first cell by
//!   a chord, both ends within the group's box of the intersection, and four or more such
//!   ends are a [`NodeKind::Crossing`] the branches end at (two pass through; an odd number,
//!   or crossings inside the group and none out, is refused). A node on the common edge of
//!   two pieces is one node, matched by place as the crossings are.
//! - **Pole.** Where the field side's uv steps more than an eighth of a period over a chord
//!   whose distance from a pole or apex of the field side ([`Pole`]) is within the chord's
//!   bound to the intersection, the branch is cut at the pole ([`NodeKind::Pole`]), each side
//!   keeping its own `u` at the pole's `v`. A seam crossing with so large a step and no pole
//!   near is refused.
//! - **Ends at a node.** The squares about a crossing that no curve could be read in are one
//!   node, and the branches end at those squares' edges, each at its own place. They are ends at
//!   one point only where each lies within the coincidence of the node's. Far from the origin a
//!   net's rounding widens the squares (1000 mm out, Viviani's four branches ended up to 1.2e-5 mm
//!   from each other about the touch), and a branch that ends further off is refused at
//!   its end (row PF4788): a caller that joins ends by place would be left with a cut that ends
//!   inside a face.
//! - **Net pole.** A side of the net that is one point `P` on the field side (a NURBS net's
//!   collapsed side, or an analytic side's extent ending on its pole line, a cone's apex on
//!   the field side: row PF1824) is a row of zeros
//!   of `g` in uv and no curve in space. Where a curve runs to `P` in some piece, every piece
//!   at that side is traced by `g` over the distance from the side ([`off_pole`]): the curve
//!   is the quotient's zero set and ends on the rim at the pole. Where none does, `P` is a
//!   touch, and `g` is read as it is so that the touch is not lost. The quotient is at least `|g|`, the side's uv
//!   length being 1, so what it proves within a margin `g` is too.
//!   Such a piece is first decided on `g` itself, before any trace (row PF5474): the valley
//!   proofs ([`valley::piece`]) read the field's depth against the coincidence on `g`, so a
//!   convex column across the pole's direction holding the pole's zero and a second one
//!   within the coincidence is a contact, answered by its floor, as any valley square's two
//!   zeros are. The quotient alone would read that second zero as a crossing (rig 1207's
//!   corner fill beside F10's pole). Where the proofs do not certify the piece, it is traced
//!   by the quotient as above, its ends proved or refused; the route is chosen once, by the
//!   proofs, never after a trace. Eligibility is [`zero_edge`], a conservative check of an
//!   edge's row against the settled field's error, decided before tracing: the piece takes
//!   this route only where its pole edges are the only edges zero to that error. A square
//!   with another such edge (a net side's rim or meridian that may lie in the field side, as
//!   a revolution cut by a plane through its axis along a meridian) is not eligible: a
//!   collapsed pole row is one point in space, but such an edge may carry a curve of both
//!   surfaces with length, which needs the ordinary boundary treatment and face clipping
//!   (row PF1859); the valley proofs would read it as a strip along a rim, at the depth
//!   limit, collapsed into the pole. The check does not prove that edge coincident, of
//!   positive length or inside the other face: the square keeps the ordinary pole quotient
//!   where it applies and then considers a rim quotient, so a second zero edge does not by
//!   itself emit a rim curve.
//!
//! Every other square within the coincidence that is not a graph (the surfaces run tangent
//! within it, or touch to a higher order) is [`SsiError::Unresolved`].
//!
//! A coincident piece is clipped to the field side's extent in the net side's uv, as the
//! closed forms clip an overlap: with positive area when the extents overlap, else a
//! zero-width piece along the edge where they abut (the field side's extent grown by the
//! uv distance its derivative bound gives the coincidence, then clamped back into it).

use std::cell::OnceCell;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::iter;
use std::ops::Range;
use std::sync::Arc;

use scx_algo::bernstein::Bounded;
use scx_curve::{Curve, Curve2, CurveError, INNER_POLE_ZONE};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::ParamDomain;
use scx_num::eft::two_sum;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::invert::{Foot, Inversion};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::bezier::{patches_within, restriction_error};
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::{About, Boundary, NurbsSurface, ParamAxis};
use scx_surface::trace_refit::image_speed;
use scx_surface::{Pole, Sector, Surface, SurfaceError};

use super::coincide;
use super::difference::SpindlePair;
use super::feet::{Feet, Meter, as_net};
use super::flat::FlatEdges;
use super::form_runs::FormRun;
use super::implicit::Implicit;
use super::lens::{Around, Lenses, open_lens, rim_loops, seam_loops, seams, shallow};
use super::march::Rule;
use super::net::{Net, up};
use super::pieces::{Candidates, Keep, boxes_apart, kept_plane};
use super::spindle_arc::{Ask, Fold, Lost, NECK, Saddle, Seat, Side as ArcSide, Tip, Writer};
use super::touch_end::{self, Contact as NodeContact, TouchEnd, touch_end};
use super::traced::{
    Away, Branch, Certificate, CurveBound, End, Ends, Node, NodeKind, OnSurface, Rim, SharedRegion,
    Touch, Traced,
};
use super::valley::{self, Margins};
use super::zeros::{
    ArcOut, Band, Cell, CellOut, Chain, Claim, Critical, Halt, Join, LinkHalt, Near, NodeProof,
    Open, Port, PortKey, ProvedNode, Remade, RimSpan, Rules, Screen, Square, StallAt, StallWhy,
    Trace, beside_rim, box_groups, casteljau_err, cell_bounds, chord_net, diagonal, lerp, link,
    link_at_nodes, off_pole, off_rim, path_bend, range, rim, same_bits, strict_sign, strip_off,
    zero_edge, zero_off_rim,
};
use crate::analytic::Overlap;
use crate::error::SsiError;

/// The Newton steps that put a clip point on the intersection ([`Out::on_rim`]).
const RIM_STEPS: usize = 6;

/// The steps of the bisection that places a clip point on a chord.
const CLIP_STEPS: usize = 40;

/// The Newton steps of the critical test's least point (module docs, "Critical cells").
const NEWTON_STEPS: usize = 8;

/// The part of the tolerance a critical cell's zero box is grown by, for the rounding of
/// the surface point it is centred at.
const ROUNDING: f64 = 1e-6;

/// The most times a valley floor's or shoulder's zone, or a rim contact's square, is halved on
/// each side to prove it off the field side's face ([`FieldRules::zone_apart`], [`zeros_miss`]): parts 256 times smaller across than the
/// zone. A work cap only: a floor not proved off by then is kept and chained as before. Only
/// the parts not yet proved are cut, each charged to the budget.
const FLOOR_CUT_DEPTH: u32 = 8;

/// The most parts of the field side's face tried to prove one rim contact's zeros off it
/// ([`zeros_miss`]). A work cap only: past it the zeros are not proved off.
const MISS_PARTS: u32 = 4096;

fn unresolved(b: &Extent3d) -> SsiError {
    SsiError::Unresolved {
        at: b.mid(),
        size: Length::from_mm(b.max_length()),
    }
}

fn unresolved_at(p: Point3, size: f64) -> SsiError {
    SsiError::Unresolved {
        at: p,
        size: Length::from_mm(size),
    }
}

/// The refusal of a foot search from `p`: out of budget and stopped stay the caller's own, and any
/// other cause leaves the point undecided.
fn no_foot(e: &SurfaceError, p: Point3) -> SsiError {
    match *e {
        SurfaceError::Exhausted(e) => e.into(),
        SurfaceError::Stopped => SsiError::Stopped,
        _ => unresolved_at(p, 0.0),
    }
}

// ---------------------------------------------------------------------------------------
// The constants of one net piece against the form.

/// The bounds the proofs of one piece use (module docs).
pub(super) struct Bounds {
    /// `c` of the apart proof: `L (tol + shift + delta)`.
    drop: f64,
    /// `m (tol - shift - delta)`, or 0 when the coincidence is no larger than the shifts.
    pub(super) coincident: f64,
    /// `L (shift + delta)`: how far `g` of the exact surfaces may be from the computed one's
    /// zero, in units of `W^k`.
    pub(super) exact: f64,
    /// `L`, the gradient bound over the piece's widened box, and the form's `shift` there,
    /// with the piece net's `delta`: [`Self::exact_over`] bounds a net made again over part
    /// of the piece by them.
    l: f64,
    shift: f64,
    delta: f64,
}

impl Bounds {
    /// [`Self::exact`] for a net made again over part of the piece, whose own bound is
    /// `delta` (row PF2450): `L (shift + delta)` with the piece's `L` and `shift` (bounds
    /// over a box holding the part) and the larger of the two nets' `delta`, so never below
    /// the piece's own.
    pub(super) fn exact_over(&self, delta: f64) -> f64 {
        up(self.l * up(self.shift + self.delta.max(delta)))
    }
}

/// The bounds over a piece with box `bbox` of `net` (module docs). The gradient's bounds are
/// over the piece's box met with its control hull in the form's frame
/// ([`Implicit::local_hull`]), so a piece turned against the world's axes is bounded as
/// tightly as one along them (74 §85.3).
pub(super) fn bounds(form: &Implicit, bbox: &Extent3d, net: &Net, tol: f64) -> Option<Bounds> {
    let delta = net.delta;
    let (wide, shift, d) = reached(form, bbox, delta, tol)?;
    let hull = form.local_hull(net, up(4.0 * up(tol + delta) + delta));
    let (l, m) = form.gradient(&wide, hull)?;
    // A difference form's size says nothing of the distance from the field side: its margins
    // are the two tori's own ([`super::difference::Difference::margins`]).
    let (drop, coincident) = match form.divided() {
        Some(f) => f.margins(form.spread(&wide, hull), tol, delta),
        None => (up(l * d), coincidence(m, shift, delta, tol)),
    };
    Some(Bounds {
        drop,
        coincident,
        exact: up(l * up(shift + delta)),
        l,
        shift,
        delta,
    })
}

/// The box the apart proof of the points in `bbox` takes the gradient over, the form's shift
/// there, and the distance `tol + shift + delta` it proves; `None` when the shift is past the
/// proof's room.
fn reached(form: &Implicit, bbox: &Extent3d, delta: f64, tol: f64) -> Option<(Extent3d, f64, f64)> {
    let pre = up(tol + delta);
    let wide = bbox.grown(4.0 * pre)?;
    let shift = form.shift(form.reach(&wide));
    (shift <= pre).then(|| (wide, shift, up(pre + shift)))
}

/// [`Bounds::drop`] and [`Bounds::coincident`] of a part of a piece, by the part's box alone.
fn part_bounds(form: &Implicit, bbox: &Extent3d, delta: f64, tol: f64) -> Option<(f64, f64)> {
    let (wide, shift, d) = reached(form, bbox, delta, tol)?;
    if let Some(f) = form.divided() {
        return Some(f.margins(form.spread(&wide, None), tol, delta));
    }
    let (l, m) = form.gradient(&wide, None)?;
    Some((up(l * d), coincidence(m, shift, delta, tol)))
}

/// `m (tol - shift - delta)`, or 0 when the coincidence is no larger than the shifts.
fn coincidence(m: f64, shift: f64, delta: f64, tol: f64) -> f64 {
    let margin = (Ivl::from(tol) - Ivl::from(shift) - Ivl::from(delta)).lo;
    if margin > 0.0 {
        (Ivl::from(m) * Ivl::from(margin)).lo * (1.0 - gamma(2))
    } else {
        0.0
    }
}

/// Whether the piece whose net is `net` ([`Net::of`] of its surface over its uv; box `bbox`)
/// is proved more than `tol` from the zero set of `form` by the sign of the field (module
/// docs). `false` is "not proved".
pub(crate) fn apart(form: &Implicit, net: &Net, bbox: &Extent3d, tol: f64) -> bool {
    let proved = || -> Option<bool> {
        let g = form.field(net)?;
        let wk = net.weight_power(form.degree())?;
        let b = bounds(form, bbox, net, tol)?;
        Some(signed_past(&g, &wk, b.drop))
    };
    proved().unwrap_or(false)
}

/// The box `B` of a sliver floor's touch (row PF2606): the floor's `zone` (the part of its
/// square within its band, which holds every exact zero of the square: [`valley::Floor`]'s
/// `sliver_at`) a rounding wide in one parameter `t` (a strip between a knot and the net
/// side's bound, as a torus face's extent 1.6e-14 below its rim circle's knot), its point
/// `p` in it. `B` spans the zone in `t` and `p.s +- w` in the other parameter `s`, cut to
/// the net side's extent, with `|S_s| w + |S_t| w_t <= tol` over `B` (`w_t` the zone's
/// width from `p`): every point of `B` lies within `tol` of `S(p)` in space (the mean value
/// theorem along the two legs of a uv path from `p`, the partials' certified bounds over
/// `B`). `B` must hold the zone, so every exact zero of the floor is within `tol` of
/// `S(p)`. `None` when any of that is not proved (a larger part whose zone reaches past
/// `w`: the floor stays, and refuses). `shoulders` are the zones of the shoulders the floor
/// answers that meet its zone ([`valley::Valleys`]): their exact zeros are the floor's too,
/// so `B` spans them in `t` as well and must hold them.
///
/// `w` is `(tol - |S_t| w_t) / |S_s|` with the partials over the zone, then again with
/// them over the box that gives: a box inside that one, whose bounds are no larger, so the
/// sum holds; it is checked over the box all the same.
fn sliver_box(
    ns: &Surface,
    ne: &Extent2d,
    zone: &Extent2d,
    shoulders: &[Extent2d],
    p: Point2,
    tol: f64,
) -> Option<Extent2d> {
    // `s_axis` 0: `s` is `u` and the zone is thin in `v` (one grid line, as floors read).
    let s_axis = if valley::same_line(zone.y_min(), zone.y_max()) {
        0
    } else if valley::same_line(zone.x_min(), zone.x_max()) {
        1
    } else {
        return None;
    };
    let zone = &shoulders.iter().fold(*zone, |z, x| z.union(*x));
    let ((t_lo, t_hi), (q_lo, q_hi), (s_lo, s_hi), ps, pt) = if s_axis == 0 {
        (
            (zone.y_min(), zone.y_max()),
            (zone.x_min(), zone.x_max()),
            (ne.x_min(), ne.x_max()),
            p.x,
            p.y,
        )
    } else {
        (
            (zone.x_min(), zone.x_max()),
            (zone.y_min(), zone.y_max()),
            (ne.y_min(), ne.y_max()),
            p.y,
            p.x,
        )
    };
    let wt = (Ivl::from(t_hi) - Ivl::from(pt))
        .mag()
        .max((Ivl::from(pt) - Ivl::from(t_lo)).mag());
    let make = |a: f64, b: f64| {
        if s_axis == 0 {
            Extent2d::from_bounds(a, t_lo, b, t_hi)
        } else {
            Extent2d::from_bounds(t_lo, a, t_hi, b)
        }
    };
    let span = |w: f64| {
        (
            (Ivl::from(ps) - Ivl::from(w)).lo.max(s_lo),
            (Ivl::from(ps) + Ivl::from(w)).hi.min(s_hi),
        )
    };
    // `|S_s|` and `|S_t|` over a box.
    let partials = |b: Extent2d| -> Option<(Ivl, Ivl)> {
        let j = ns.jet1_over(b)?;
        Some(if s_axis == 0 {
            (j.su.norm(), j.sv.norm())
        } else {
            (j.sv.norm(), j.su.norm())
        })
    };
    // Less the rounding of `p.s +- w` (a few ulps of `p.s`), so the box's actual reach from
    // `p` stays within it.
    let ulps = 4.0 * f64::EPSILON * ps.abs();
    let reach = |b: Extent2d| -> Option<f64> {
        let (js, jt) = partials(b)?;
        let w = ((Ivl::from(tol) - jt * Ivl::from(wt)) / js - Ivl::from(ulps)).lo;
        (w > 0.0 && w.is_finite()).then_some(w)
    };
    let w1 = reach(*zone)?;
    let (a, b) = span(w1);
    let w = reach(make(a, b)?)?.min(w1);
    let (a, b) = span(w);
    let bx = make(a, b)?;
    let (js, jt) = partials(bx)?;
    // The box's actual reach from `p` in `s`, its bounds rounded outward past `w`.
    let ws = (Ivl::from(ps) - Ivl::from(a))
        .mag()
        .max((Ivl::from(b) - Ivl::from(ps)).mag());
    let within = (js * Ivl::from(ws) + jt * Ivl::from(wt)).hi <= tol;
    (within && bx.contains_point(p, 0.0) && a <= q_lo && q_hi <= b).then_some(bx)
}

/// The strip along a side of [`FieldRules::rim_graph_test`] where the side's restriction `h`
/// is convex, `h'' >= lambda > 0`, from its least point `x` found (`h` and `h'` there, with
/// their rounding): `h <= t` only on `|x' - c| <= r`, `c = x - h' / lambda`, as the disc of
/// the critical test. Where `x` is on an end with the centre past it, the parabola that bounds `h`
/// from below grows from `x` over the whole side (`h` itself need not: the sign of `h'` at `x` may be
/// within its rounding), so `h` is at least that parabola's value at `x`, and the strip costs only
/// `sqrt q` (read as the parabola's own least value, past the side, the bound put zeros in a gap: row
/// PF7317). The
/// strip's half-width about `x`, a lower bound of `h` over the side, and whether no point of the
/// side is at or below `t`.
fn along_convex(x: f64, h: Ivl, h1: Ivl, lambda: f64, t: Ivl) -> (f64, Ivl, bool) {
    // `h'` at its middle, the rest `eps` over the side's unit length.
    let m1 = h1.mid();
    let eps = (Ivl::from(h1.hi) - Ivl::from(m1))
        .hi
        .max((Ivl::from(m1) - Ivl::from(h1.lo)).hi);
    let lam = Ivl::from(lambda);
    let a0 = Ivl::from(h.lo) - Ivl::from(eps);
    let m1i = Ivl::from(m1);
    let q2 = (Ivl::from(2.0) * (t - a0) / lam).hi.max(0.0);
    let d = Ivl::from(0.0) - m1i / lam;
    if (x >= 1.0 && d.lo >= 0.0) || (x <= 0.0 && d.hi <= 0.0) {
        let empty = (t - a0).hi < 0.0;
        let rho = if empty { 0.0 } else { Ivl::from(q2).sqrt().hi };
        return (rho, a0, empty);
    }
    let dr = d.mag();
    let r2 = m1i * m1i / (lam * lam) + Ivl::from(2.0) * (t - a0) / lam;
    let rho = if r2.hi < 0.0 {
        0.0
    } else {
        (Ivl::from(dr) + (Ivl::from(dr) * Ivl::from(dr) + Ivl::from(q2)).sqrt()).hi
    };
    // `min h >= a0 - h'^2 / (2 lambda)`.
    let floor = a0 - m1i * m1i / (Ivl::from(2.0) * lam);
    (rho, floor, r2.hi < 0.0)
}

/// Whether `g - c W^k > 0` or `g + c W^k < 0` over the square.
pub(super) fn signed_past(g: &Bounded, wk: &Bounded, c: f64) -> bool {
    g.add_scaled(wk, -c)
        .is_ok_and(|p| strict_sign(&p) == Some(1))
        || g.add_scaled(wk, c)
            .is_ok_and(|p| strict_sign(&p) == Some(-1))
}

/// The coincidence `tol` in the uv of `s` over `e`: the slack of a part of no width
/// ([`scx_surface::no_width::slack`] of its NURBS form there; 0 where there is none).
pub(super) fn slack(s: &Surface, e: &Extent2d, tol: f64) -> f64 {
    s.to_nurbs(e)
        .map_or(0.0, |n| scx_surface::no_width::slack(&n, e, tol))
}

/// Whether the net side `ns` over `uv` (its box `bbox`) is proved to lean from the form's
/// surface, everywhere over `uv`, by more than the angle two directions are read as parallel
/// within ([`PARALLEL_ANGLE_RAD`], row PF7642): the net side's normals lie in a cone, and every
/// gradient of the form over the box is farther than that angle from the cone and from its
/// reverse. `false` is "not proved".
///
/// Asked only of a piece already proved within the coincidence. Past the angle a flat piece
/// wider across the lean than 230 coincidences (two over the angle's sine) leaves it, so only
/// smaller ones are told apart by this. Under the angle a piece within the coincidence is
/// coincident, as it was: its sheets part by no more than the coincidence anywhere over it.
/// perf: one normal cone and one gradient box a piece, only for a whole piece within the
/// coincidence.
pub(super) fn leans(
    ns: &Surface,
    form: &Implicit,
    uv: Extent2d,
    bbox: &Extent3d,
    tol: f64,
) -> bool {
    let Some((axis, half)) = ns.normal_cone_over(uv) else {
        return false;
    };
    let least = PARALLEL_ANGLE_RAD + half;
    let Some(wide) = bbox
        .grown(tol)
        .filter(|_| least < core::f64::consts::FRAC_PI_2)
    else {
        return false;
    };
    let grad = form.grad(Vec3::new(
        Ivl::new(wide.x_min(), wide.x_max()),
        Ivl::new(wide.y_min(), wide.y_max()),
        Ivl::new(wide.z_min(), wide.z_max()),
    ));
    let axis = axis.map(Ivl::from);
    let sine = up(fmath::sin(least) * (1.0 + gamma(4)));
    axis.cross(grad).norm().lo > (axis.norm() * grad.norm() * Ivl::from(sine)).hi
}

/// Whether `|g| < c W^k` over the square.
pub(super) fn within(g: &Bounded, wk: &Bounded, c: f64) -> bool {
    c > 0.0
        && wk.scale(c).sub(g).is_ok_and(|p| strict_sign(&p) == Some(1))
        && g.add_scaled(wk, c)
            .is_ok_and(|p| strict_sign(&p) == Some(1))
}

// ---------------------------------------------------------------------------------------
// The side choice.

/// The field side and its form: of the sides with an implicit form, the one whose field
/// has the least degree (`k` times the other side's degrees); on a tie the form of least
/// degree `k`, then the side whose partner, the net side, has the smaller box (its longest
/// side), so the choice depends on the pair, not on the order of the operands (row PF1148);
/// on boxes whose sizes are within `zone` of each other, the first. A side's form is its
/// analytic kind's; for a pair of NURBS patches, a patch's proved plane
/// ([`Implicit::planar`], row PF2114). `None` when neither side has a form (whatever `zone`).
pub(crate) fn field_side(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    zone: f64,
) -> Option<(usize, Implicit)> {
    field_side_kept(s, e, zone, &mut None)
}

/// [`field_side`], each side's proved plane taken from `keep` and kept there: the same bits.
pub(super) fn field_side_kept(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    zone: f64,
    keep: &mut Keep<'_>,
) -> Option<(usize, Implicit)> {
    let [a, b] = s;
    let [ae, be] = e;
    // A planar NURBS patch's plane, proved (row PF2114), is a form only where neither side
    // has an analytic one: as the pin fits forms to a pair of NURBS patches alone
    // (`patches::algebraic`), and an analytic side's form is exact.
    let (fa, fb) = match (Implicit::of(a), Implicit::of(b)) {
        (None, None) => (kept_plane(keep, 0, a, ae), kept_plane(keep, 1, b, be)),
        forms => forms,
    };
    match (fa, fb) {
        (Some(f), Some(g)) => {
            // Only competing forms need ranking. Restricting the other
            // surface to a box just to read its degrees can split a
            // dense net several times per cell of a traced intersection.
            let cost = |form: &Implicit, other: &Surface, ext: &Extent2d| {
                let degrees = other.to_nurbs(ext).map_or(usize::MAX / 8, |n| {
                    n.degree(ParamAxis::U) + n.degree(ParamAxis::V)
                });
                form.degree().saturating_mul(degrees)
            };
            let (x, y) = (cost(&f, b, be), cost(&g, a, ae));
            let order = (y, g.degree()).cmp(&(x, f.degree()));
            let second = order == Ordering::Less
                || (order == Ordering::Equal && net_before((a, ae), (b, be), zone));
            Some(if second { (1, g) } else { (0, f) })
        }
        (Some(f), None) => Some((0, f)),
        (None, Some(g)) => Some((1, g)),
        (None, None) => None,
    }
}

/// The extents `e` of the pair `s`, the net side's with each strip past its outermost knot lines
/// left out where all of it may be that line to the pair (row PF8496): every coefficient of the field
/// along the line is within the field's own rounding, and the strip's certified
/// width is within an eighth of the coincidence `tol`, the depth to which a zero beside a rim that
/// lies on both sides is the rim's already ([`super::zeros`], `rim_span`). So every zero left out
/// is that near the line, the window's rim then. It is not shown that the line is answered there,
/// nor that the other face holds the line where it holds the zero: an answer over these
/// extents is taken only where [`represented`] says so. Kept, such a strip
/// may hold a field that is rounding, all of it or its near part, with no sign to trace by: a face
/// that runs 6.7e-16 past a knot line the other side holds was refused for it.
///
/// Both are asked. A strip past a line that is told from the other side is kept however thin, as
/// a curve may cross it alone, and so is a wide one however flat. Without a form nothing is left
/// out.
pub(super) fn off_rounding(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    tol: f64,
    keep: &mut Keep<'_>,
) -> [Extent2d; 2] {
    let kept = [*e[0], *e[1]];
    let near = 0.125 * tol;
    // perf: two points a strip rule out all but the thinnest, before any form or field.
    let strips = |s: &Surface, e: &Extent2d| -> Vec<(ParamAxis, bool, f64, Extent2d)> {
        let Surface::Nurbs(n) = s else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (lo, hi) = match axis {
                ParamAxis::U => (e.x_min(), e.x_max()),
                ParamAxis::V => (e.y_min(), e.y_max()),
            };
            let ks: Vec<f64> = (n.knot_lines(axis, lo, hi).into_iter().flatten())
                .map(|k| k.at)
                .collect();
            let (Some(&first), Some(&last)) = (ks.first(), ks.last()) else {
                continue;
            };
            for (low, at, x, y) in [(true, first, lo, first), (false, last, last, hi)] {
                let strip = match axis {
                    ParamAxis::U => Extent2d::from_bounds(x, e.y_min(), y, e.y_max()),
                    ParamAxis::V => Extent2d::from_bounds(e.x_min(), x, e.x_max(), y),
                };
                let Some(strip) = strip else { continue };
                let across = match axis {
                    ParamAxis::U => Point2::new(x, strip.y_max()),
                    ParamAxis::V => Point2::new(strip.x_max(), x),
                };
                if (s.point(strip.max()) - s.point(across)).length() <= near {
                    out.push((axis, low, at, strip));
                }
            }
        }
        out
    };
    let asked = [strips(s[0], e[0]), strips(s[1], e[1])];
    if asked.iter().all(Vec::is_empty) {
        return kept;
    }
    let Some((f, form)) = field_side_kept(s, e, tol, keep) else {
        return kept;
    };
    let side = 1 - f;
    let (Some(strips), Some(&ns), Some(ne)) = (asked.get(side), s.get(side), e.get(side)) else {
        return kept;
    };
    let Surface::Nurbs(n) = ns else { return kept };
    let one_line = |axis: ParamAxis, low: bool, strip: &Extent2d| -> Option<bool> {
        let jet = ns.jet1_over(*strip)?;
        let (across, width, over, lo, hi) = match axis {
            ParamAxis::U => {
                let w = Ivl::from(strip.x_max()) - Ivl::from(strip.x_min());
                (jet.su, w, ParamAxis::V, strip.y_min(), strip.y_max())
            }
            ParamAxis::V => {
                let w = Ivl::from(strip.y_max()) - Ivl::from(strip.y_min());
                (jet.sv, w, ParamAxis::U, strip.x_min(), strip.x_max())
            }
        };
        let wide = (across.norm() * width).hi;
        if wide.is_nan() || wide > near {
            return Some(false);
        }
        for w in super::pieces::breaks(n, over, lo, hi)?.windows(2) {
            let &[from, to] = w else { continue };
            let cell = match axis {
                ParamAxis::U => Extent2d::from_bounds(strip.x_min(), from, strip.x_max(), to),
                ParamAxis::V => Extent2d::from_bounds(from, strip.y_min(), to, strip.y_max()),
            }?;
            let g = form.field(&Net::of(ns, &cell)?)?;
            // The strip's edge on the knot line, in the order of a cell's edges.
            let edge = usize::from(low) + if axis == ParamAxis::U { 0 } else { 2 };
            if !zero_edge(&g, edge) {
                return Some(false);
            }
        }
        Some(true)
    };
    let (mut lo, mut hi) = (ne.min(), ne.max());
    for (axis, low, at, strip) in strips {
        if one_line(*axis, *low, strip) != Some(true) {
            continue;
        }
        let end = if *low { &mut lo } else { &mut hi };
        match axis {
            ParamAxis::U => end.x = *at,
            ParamAxis::V => end.y = *at,
        }
    }
    // A window all of whose length is two such strips stays as it is.
    let left = (lo.x < hi.x && lo.y < hi.y)
        .then(|| Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y))
        .flatten();
    let mut out = kept;
    if let (Some(left), Some(slot)) = (left, out.get_mut(side)) {
        *slot = left;
    }
    out
}

/// The stretches of a line of the net `ns` along which a branch with the pcurve `p`, its points
/// within `err` of the curve, stands for a strip beside the line: `(axis, line, [from, to])`, the
/// strip's way across, the line's parameter that way and the strip's sides. One for each of the
/// pcurve's spans whose control points hold it so near the line that any point of the strip, the
/// surface's point at the pcurve's place level with it and the curve's there are within `tol`,
/// first to last: the span lies in the hull of its control points, and passes every parameter along
/// the line between its two ends'. Its ends alone say nothing of the way between them (t2 1276S).
fn along_line(
    ns: &Surface,
    p: &Curve2,
    err: f64,
    (axis, line, [from, to]): (ParamAxis, f64, [f64; 2]),
    tol: f64,
) -> Vec<[f64; 2]> {
    let Curve2::Nurbs(c) = p else {
        return Vec::new();
    };
    let turn = |q: Point2| match axis {
        ParamAxis::U => (q.x, q.y),
        ParamAxis::V => (q.y, q.x),
    };
    let d = c.degree();
    let spans = c.knot_vector().knots().windows(2).skip(d);
    (spans.zip(c.points().windows(d + 1)))
        .filter_map(|(w, held)| {
            let &[a, b] = w else { return None };
            if a >= b {
                return None;
            }
            let held = held.iter().map(|&[x, y]| turn(Point2::new(x, y)));
            let (mut left, mut right) = (from.min(line), to.max(line));
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for (x, y) in held {
                (left, right) = (left.min(x), right.max(x));
                (lo, hi) = (lo.min(y), hi.max(y));
            }
            // The rounding of the two ends' own places along the line, taken into the hull.
            let round = point_rounding(d, lo.abs().max(hi.abs()));
            let jet = ns.jet1_over(match axis {
                ParamAxis::U => Extent2d::from_bounds(left, lo, right, hi),
                ParamAxis::V => Extent2d::from_bounds(lo, left, hi, right),
            }?)?;
            let (across, along) = match axis {
                ParamAxis::U => (jet.su, jet.sv),
                ParamAxis::V => (jet.sv, jet.su),
            };
            let wide = Ivl::from(right) - Ivl::from(left);
            let off = (across.norm() * wide + along.norm() * Ivl::from(round)).hi;
            if off.is_nan() || up(off + err) > tol {
                return None;
            }
            let ends = [a, b].map(|t| turn(p.point(t)).1.max(lo).min(hi));
            Some([ends[0].min(ends[1]), ends[0].max(ends[1])])
        })
        .collect()
}

/// Whether the answer `t` of the pair `s` over the extents `cut` ([`off_rounding`]) has a
/// representative for all that the strips left out of the extents `e` may hold in the other face
/// (row PF8496, t2 1275K). A strip is read piece by piece along its line, halved until each is one
/// of these, else `false`, and the strip is to be kept:
/// - along a stretch where a branch is proved to run on the line, within `tol` of every point of
///   the piece ([`along_line`]);
/// - proved past a side of the other face ([`past_side`]), so that nothing in it is on the face;
/// - within `tol` of one point of the answer, a branch's vertex, a touch or a shared region's.
///
/// Read from the answer as the other face has cut it, so a line the face does not reach, beside a
/// strip it does, represents nothing.
pub(super) fn represented(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    cut: [&Extent2d; 2],
    t: &Traced,
    tol: f64,
) -> bool {
    let mut points: Vec<Point3> = t.touches.iter().map(|x| x.point).collect();
    for region in &t.coincident {
        match region {
            SharedRegion::Polygon(o) => points.extend(o.on_a.iter().map(|q| s[0].point(*q))),
            SharedRegion::InBothFaces(ps) => points.extend(ps.iter().map(|q| s[0].point(q[0]))),
        }
    }
    for b in &t.branches {
        let ks = b.curve.knot_vector().breakpoints();
        points.extend(ks.filter_map(|(k, _)| {
            let [x, y, z] = b.curve.point(k, Approach::Below).ok()?;
            Some(Point3::new(x, y, z))
        }));
    }
    (0..2).all(|k| {
        let (Some(&ns), Some(&fs), Some(&whole), Some(&left), Some(&fe)) =
            (s.get(k), s.get(1 - k), e.get(k), cut.get(k), e.get(1 - k))
        else {
            return false;
        };
        let sector = fs.sector(fe);
        // Each strip left out: its way across, the line it lies past and its two sides.
        [
            (ParamAxis::U, left.x_min(), whole.x_min(), left.x_min()),
            (ParamAxis::U, left.x_max(), left.x_max(), whole.x_max()),
            (ParamAxis::V, left.y_min(), whole.y_min(), left.y_min()),
            (ParamAxis::V, left.y_max(), left.y_max(), whole.y_max()),
        ]
        .into_iter()
        .filter(|(_, _, from, to)| from < to)
        .all(|(axis, line, from, to)| {
            let strip = (axis, line, [from, to]);
            let mut on: Vec<[f64; 2]> = (t.branches.iter())
                .filter_map(|b| Some((b.pcurves.get(k)?, b.certificate.on_surface.get(k)?)))
                .flat_map(|(c, on)| {
                    let err = match on {
                        OnSurface::Exact => 0.0,
                        OnSurface::Within(l) => l.mm(),
                    };
                    along_line(ns, c, err, strip, tol)
                })
                .collect();
            on.sort_by(|p, q| p[0].total_cmp(&q[0]));
            let mut joined: Vec<[f64; 2]> = Vec::new();
            for [lo, hi] in on {
                match joined.last_mut() {
                    Some(l) if lo <= l[1] => l[1] = l[1].max(hi),
                    _ => joined.push([lo, hi]),
                }
            }
            let (lo, hi) = match axis {
                ParamAxis::U => (whole.y_min(), whole.y_max()),
                ParamAxis::V => (whole.x_min(), whole.x_max()),
            };
            let mut pieces = vec![[lo, hi]];
            let mut asked = 0_u32;
            while let Some([lo, hi]) = pieces.pop() {
                if joined.iter().any(|j| j[0] <= lo && hi <= j[1]) {
                    continue;
                }
                let uv = match axis {
                    ParamAxis::U => Extent2d::from_bounds(from, lo, to, hi),
                    ParamAxis::V => Extent2d::from_bounds(lo, from, hi, to),
                };
                let Some(b) = uv.and_then(|uv| ns.box_over(uv)) else {
                    return false;
                };
                if past_side(ns, fs, fe, sector.as_ref(), &b, 0.0).is_some() {
                    continue;
                }
                let size = up(diagonal(&b));
                if size <= tol {
                    let mid = b.min() + (b.max() - b.min()) * 0.5;
                    if points.iter().any(|p| up((*p - mid).length() + size) <= tol) {
                        continue;
                    }
                }
                let mid = lo + (hi - lo) * 0.5;
                asked += 1;
                if size <= 0.125 * tol || asked > 1 << 12 || mid <= lo || mid >= hi {
                    return false;
                }
                pieces.extend([[lo, mid], [mid, hi]]);
            }
            true
        })
    })
}

/// Whether `a` is the better net side than `b`, on a tie of the field's cost: the side of
/// the smaller box (its longest side, a side with no box the larger). Sizes within `zone`
/// of each other keep the operands' order (`b` the net side): two equal cylinders, say,
/// whose boxes differ only by rounding, where neither side is the better net.
fn net_before((a, ae): (&Surface, &Extent2d), (b, be): (&Surface, &Extent2d), zone: f64) -> bool {
    let size = |s: &Surface, e: &Extent2d| s.box_over(*e).map_or(f64::INFINITY, |x| x.max_length());
    let (x, y) = (size(a, ae), size(b, be));
    y - x > zone
}

// ---------------------------------------------------------------------------------------
// One net piece: the field path's rules for the shared trace ([`super::zeros`]).

/// The field path's side of one piece's trace: the screen by boxes and the sign proofs,
/// the coincident patch, and the margins of the rim test and the vertex bounds.
struct FieldRules<'a> {
    ns: &'a Surface,
    fs: &'a Surface,
    /// The net side's extent.
    ne: &'a Extent2d,
    fe: &'a Extent2d,
    /// The field side's sector over `fe` ([`Surface::sector`]), read once per trace.
    sector: Option<&'a Sector>,
    partners: Vec<Extent3d>,
    tol: f64,
    floor: f64,
    b: Bounds,
    /// The coincidence in the field side's uv (over an upper bound of its first partials),
    /// the slack of a piece of no width; 0 when no bound is found.
    field_slack: f64,
    form: &'a Implicit,
    /// The piece's net.
    net: &'a Net,
    /// The piece's field is `form`'s over `net` as made, not a quotient off a pole or a rim
    /// nor settled on a flat edge: a square's may be made again about it ([`Rules::about`]).
    plain: bool,
}

impl Rules for FieldRules<'_> {
    type Error = SsiError;

    fn screen(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Screen, Halt<SsiError>> {
        let Some(uv) = cell.square_uv(q) else {
            return Ok(Screen::Split(None));
        };
        let Some(bbox) = self.ns.box_over(uv) else {
            return Ok(Screen::Split(None));
        };
        let Some(wk) = &q.wk else {
            return Ok(Screen::Split(Some(bbox)));
        };
        if self.drops(&bbox, &q.g, wk) {
            return Ok(Screen::Drop);
        }
        // On a difference form (`Implicit::difference`) no square is read as lying within the
        // coincidence: two spindles a hair apart are within it over whole pieces, and the form
        // still tells their sides. Whether the pair is one surface is decided for the whole pair
        // before any trace, never patch by patch.
        if self.form.divided().is_none() && within(&q.g, wk, self.b.coincident) {
            // A whole piece within the coincidence is a coincident patch; a part of one is
            // a touch or a node (the critical tests), else where the surfaces run tangent
            // within it or touch to a higher order, refused.
            // A piece small against the coincidence lies within it at any angle, so a whole
            // piece proved to stand at an angle to the form is no patch of it (row PF7642): its
            // crossing, if it has one, is traced as any square's within the margin.
            if q.level == 0
                && !leans(self.ns, self.form, uv, &bbox, self.tol)
                && let Some(o) = self.overlap(&uv, budget, stop).map_err(Halt::Rule)?
            {
                return Ok(Screen::Take(o));
            }
            // A square within the coincidence whose feet reach past two sides of the field
            // side's extent, though not all of them past either ([`sides_reached`], row
            // PF5311), lies astride a corner of the face: it is split while above the floor,
            // its parts past a side are dropped as a whole square past it is (PF2419), and
            // only the parts over the face are read as within the coincidence. A net running
            // tangent to the field side's surface along a joint just past the face's corner
            // (rig 1207's corner fill, within 7e-7 of its round's cylinder along their smooth
            // joint, against the round's strip beside its tube) is otherwise refused for
            // points that are not the face's. A square astride one side only is read whole,
            // as before: split, a coincidence sliver running to the face's rim (17118's
            // wedge w1) is cut into crossings the trace reads as two curves where it is one.
            // perf: such squares are split down toward the floor where they stay astride a
            // corner, where they were refused at once.
            if !self.at_floor(0.0, Some(&bbox))
                && sides_reached(self.ns, self.fs, self.fe, self.sector, &bbox, self.tol) >= 2
            {
                return Ok(Screen::Split(Some(bbox)));
            }
            return Ok(Screen::Band(Some(bbox)));
        }
        Ok(Screen::Keep(Some(bbox)))
    }

    const CRITICAL: bool = true;
    const RIM: bool = true;

    fn critical(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        bbox: &Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Critical>, Halt<SsiError>> {
        let Some(uv) = cell.square_uv(q) else {
            return Ok(None);
        };
        self.critical_test(cell, q, &uv, bbox, &mut Meter { budget, stop })
            .transpose()
            .map_err(Halt::Rule)
    }

    fn exact(&self) -> f64 {
        self.b.exact
    }

    fn rim_within(&self, g: &Bounded, wk: Option<&Bounded>) -> bool {
        // An edge signed past the exact threshold holds no zero, so no curve runs along
        // it however close the surfaces come there (beside a touch on the rim). On a difference
        // form a curve runs along an edge only where the form does not tell the sides there.
        if self.form.divided().is_some() {
            return wk.is_some_and(|wk| within(g, wk, self.b.exact));
        }
        wk.is_some_and(|wk| within(g, wk, self.b.coincident) && !signed_past(g, wk, self.b.exact))
    }

    fn rim_zero(&self, g: &Bounded, wk: Option<&Bounded>) -> bool {
        // The coincidence takes the least gradient over the piece's box, and that is 0 where
        // the box reaches the form's axis: a quarter turn of a wall round a cylinder's axis,
        // whose side on the cylinder was then no rim run but a graph of its rounding, its
        // curve lost without a word (row PF8460). [`off_rim`] reads a whole side the same
        // way, and the pin a zero edge (`zero_edges`).
        //
        // Only the piece's field as made is read so. One divided off a pole or a side has
        // dropped that edge's row, so its zeros need not be the field's: `e + s t` over `s`
        // is zero on `t = 0`, where the field is `e`. [`Bounds::exact`] is in the units of the
        // field as made too.
        self.plain
            && wk.is_some_and(|wk| {
                g.f.coefficients().iter().all(|x| x.abs() <= g.err)
                    && !signed_past(g, wk, self.b.exact)
            })
    }

    /// A plane's field along the piece's edge `k`, summed exactly over the net's control
    /// points there ([`Implicit::plane_edge`]), where the cell carries the piece's field as
    /// made.
    fn edge_exact(&self, k: usize) -> Option<f64> {
        if !self.plain {
            return None;
        }
        self.form.plane_edge(self.net, k)
    }

    fn at_floor(&self, _: f64, bbox: Option<&Extent3d>) -> bool {
        bbox.is_none_or(|b| b.max_length() <= self.floor)
    }

    /// The common tangency [`touch_end`] proves from the group's box (its middle and its
    /// diagonal, at the floor), where the surfaces cross there and the point lies in the
    /// box: its parameters on the net side, moved onto the cell's edge where they lie past it
    /// and the surface's point there is the same to its rounding.
    fn wide_node(
        &self,
        cell: &Cell<'_, Self>,
        uv: &Extent2d,
        bbox: &Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point2, f64)>, Halt<SsiError>> {
        if self.form.divided().is_some() {
            let f = self.fold(uv.mid(), bbox);
            return Ok(f.filter(|f| f.neck <= NECK * self.tol).map(|f| {
                let at = cell.uv.clamp_point(f.uv);
                (at, up(bbox.min_distance_to_point(self.ns.point(at))))
            }));
        }
        let found = self.crossing(bbox, budget, stop)?;
        Ok(found
            .filter(|t| bbox.contains_point(t.point, 0.0))
            .and_then(|t| {
                let [uv, _] = t.uv;
                let at = cell.uv.clamp_point(uv);
                let p = self.ns.point(at);
                if at != uv && (p - self.ns.point(uv)).length() > touch_end::rounding(p) {
                    return None;
                }
                let past = if bbox.contains_point(p, 0.0) {
                    0.0
                } else {
                    up((p - t.point).length() + touch_end::rounding(p))
                };
                Some((at, past))
            }))
    }

    /// On a difference form: a saddle square of a node's size with no saddle within the
    /// coincidence of it, or by one whose neck is wider than one node's ([`NECK`]). The zero set
    /// there is one branch, or two a distance apart the form resolves, and a square no larger
    /// than a part of it is a graph; `false` at the floor ([`FINEST`]).
    fn keeps_apart(&self, cell: &Cell<'_, Self>, q: &Square, bbox: &Extent3d) -> bool {
        let Some(d) = self.form.divided() else {
            return false;
        };
        let net = ArcSide {
            s: self.ns,
            e: self.ne,
        };
        let size = diagonal(bbox);
        let node = cell
            .square_uv(q)
            .and_then(|uv| Fold::by(d, self.form.origin(), net, uv.mid()))
            .filter(|f| f.neck <= NECK * self.tol && bbox.contains_point(f.p, self.tol));
        // A node square is a small part of the coincidence, so that a node on a square's edge,
        // read by the ring about its squares, stays within it; but wide enough beside the neck
        // that the two branches meet its edges.
        match node {
            Some(f) => size > ball(f.neck, self.tol),
            None => size > FINEST * self.tol,
        }
    }

    fn node_beside(&self, uv: &Extent2d, bbox: &Extent3d) -> bool {
        self.form.divided().is_some()
            && self.fold(uv.mid(), bbox).is_some_and(|f| {
                f.neck <= NECK * self.tol && bbox.contains_point(f.p, diagonal(bbox) + f.neck)
            })
    }

    fn remakes(&self, bbox: &Extent3d) -> bool {
        self.form.divided().is_some() && diagonal(bbox) <= 2.0 * self.tol
    }

    fn reads_shared_edges(&self) -> bool {
        self.form.divided().is_none()
    }

    /// The common tangency [`touch_end`] proves from the square's box, where the surfaces
    /// cross there: its reach covers the box by its construction.
    fn node_covers(
        &self,
        _cell: &Cell<'_, Self>,
        bbox: &Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt<SsiError>> {
        Ok(self.crossing(bbox, budget, stop)?.is_some())
    }

    /// The edge is off the field side's face ([`FieldRules::zone_apart`]).
    fn edge_apart(
        &self,
        edge: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt<SsiError>> {
        self.zone_apart(*edge, budget, stop).map_err(Halt::Rule)
    }

    /// The field over the square's own net about its middle ([`Implicit::field_about`]):
    /// the same surfaces' field, its rounding of the square's size. The net is the
    /// surface's over the square, within its own `delta` of it, as a piece's is; its exact
    /// band is [`Bounds::exact_over`] that `delta` (row PF2450).
    fn about(&self, _cell: &Cell<'_, Self>, uv: &Extent2d) -> Option<Remade> {
        if !self.plain {
            return None;
        }
        let net = Net::of(self.ns, uv)?;
        let w = net.w.eval(0.5, 0.5);
        let p = net.h.each_ref().map(|h| h.eval(0.5, 0.5) / w);
        let g = self.form.field_about(&net, p)?;
        let wk = net.weight_power(self.form.degree())?;
        let exact = self.b.exact_over(net.delta);
        Some(Remade { g, wk, exact })
    }
}

/// A loop less deep than this many exact bounds of its piece, or whose zeros reach less than
/// [`SMALL`] tolerances from its least point, is traced on a field made about it
/// ([`Critical::Ring`]). On the piece's own, loops up to about 300 bounds deep were refused
/// (issue #4792): beside their zeros the field's slope is within its rounding at every size of
/// square.
const ROUNDED: f64 = 1024.0;

/// See [`ROUNDED`]: the squares of a loop not much wider than the tolerance reach the trace's floor
/// before its slope has one sign over them.
const SMALL: f64 = 64.0;

/// The squares a piece's trace takes before its floors are tried. A piece the trace answers
/// is nearly always done by then; one it will refuse may take thousands of times as many.
const SHARE: usize = 256;

/// What a piece came to.
enum PieceOut {
    Cell(CellOut),
    Floors(valley::Valleys),
}

/// Traces `cell`, or finds its floors where it is a tangency (research 73 §38): tried when
/// the trace has taken [`SHARE`] squares and the piece looks like one
/// ([`valley::likely`]), else when the trace refuses. A piece whose trace has met a proved
/// saddle of the field by then (a square it splits or takes as a node whose Hessian is
/// indefinite, where branches cross) is no tangency there: its floors would take a crossing
/// pair for one contact, off the branches by the band's width, so it is traced on (row
/// `PF1148`: a sliver piece beside a knot through a crossing node). The floors are proved by themselves
/// (`valley`'s docs), so they answer the piece whatever the trace would have come to: two
/// crossings it might have followed to their ends are then one contact, the surfaces being
/// within the tolerance between them. Where they are not proved, the trace goes on from
/// where it paused.
fn trace_or_floors<'a>(
    cell: &Cell<'_, FieldRules<'_>>,
    wk: &Bounded,
    margins: impl Fn() -> Margins<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PieceOut, Halt<SsiError>> {
    let mut trace = Trace::new(cell, Some(wk.clone()));
    // Two crossings within the coincidence are two on a difference form, whose sign tells the
    // sides between them: no floor stands for both.
    if cell.rules.form.divided().is_some() {
        return trace.finish(cell, budget, stop).map(PieceOut::Cell);
    }
    let first = trace.run(cell, SHARE, budget, stop);
    let paused = matches!(first, Ok(None));
    let floors = |budget: &mut Budget, knot: Option<usize>| {
        valley::piece(&cell.uv, &cell.g, wk, &margins(), knot, budget, stop).map_err(Halt::Rule)
    };
    let tried =
        paused && !trace.met_saddle() && valley::likely(&cell.g, wk, cell.rules.b.coincident);
    if tried && let Some(f) = floors(budget, None)? {
        return Ok(PieceOut::Floors(f));
    }
    let traced = match first {
        Ok(Some(o)) => Ok(o),
        Ok(None) => trace.finish(cell, budget, stop),
        Err(h) => Err(h),
    };
    match traced {
        Ok(o) => Ok(PieceOut::Cell(o)),
        Err(Halt::Stall(at)) if !tried => match floors(budget, None)? {
            Some(f) => Ok(PieceOut::Floors(f)),
            // A piece that stalls within the exact bound on or beside a knot line (row
            // PF2444; the cell's nearest side that is no rim): its valley squares on that
            // side are not left to the trace as crossings, which it could not follow there,
            // but split on to floors where the surfaces are within the coincidence
            // ([`valley::piece`]); the floors' fork on the knot line is proved at the end
            // ([`knot_fork`]).
            None if at.why == StallWhy::EdgeOn && at.knot.is_some() => {
                match floors(budget, at.knot)? {
                    Some(f) => Ok(PieceOut::Floors(f)),
                    None => Err(Halt::Stall(at)),
                }
            }
            None => Err(Halt::Stall(at)),
        },
        Err(h) => Err(h),
    }
}

/// The crossing nodes of the crowds where the net side's pieces meet (row PF7503), proved as
/// a piece's node squares are ([`touch_end`]).
struct CrowdNodes<'a> {
    /// The net side and the field side, with their extents.
    s: [&'a Surface; 2],
    e: [&'a Extent2d; 2],
    floor: f64,
    /// The common tangencies of the nodes proved.
    ends: Vec<TouchEnd>,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl NodeProof for CrowdNodes<'_> {
    type Error = SsiError;

    /// A common tangency whose relative curvature is indefinite, whose reach holds the
    /// points.
    fn node(&mut self, uvs: &[Point2]) -> Result<Option<ProvedNode>, SsiError> {
        let [ns, _] = self.s;
        let points: Vec<Point3> = uvs.iter().map(|&uv| ns.point(uv)).collect();
        let Some(hull) = Extent3d::hull(points.iter().copied()) else {
            return Ok(None);
        };
        let found = touch_end(
            self.s,
            self.e,
            hull.mid(),
            diagonal(&hull),
            self.floor,
            self.budget,
            self.stop,
        )?;
        let Some((t, NodeContact::Crossing)) = found else {
            return Ok(None);
        };
        let far = (points.iter()).fold(0.0_f64, |m, p| m.max((*p - t.point).length()));
        let id = self.ends.len();
        self.ends.push(t);
        let [uv, _] = t.uv;
        // From the net's own point there, where the chords end; the computed points stand for
        // the surface's to the march's rounding of them.
        let own = (ns.point(uv) - t.point).length();
        let far = up(far + own + touch_end::rounding(t.point));
        Ok(Some(ProvedNode { uv, far, id }))
    }

    fn placed(&self, node: &ProvedNode, uv: Point2) -> Option<ProvedNode> {
        let [ns, _] = self.s;
        let p = ns.point(uv);
        let step = (p - ns.point(node.uv)).length();
        let slack = touch_end::rounding(p);
        (step <= slack).then(|| ProvedNode {
            uv,
            far: up(node.far + step + slack),
            ..*node
        })
    }

    fn one_each(
        &mut self,
        node: &ProvedNode,
        arms: &[Vec<(Point2, f64)>],
    ) -> Result<bool, SsiError> {
        let [ns, _] = self.s;
        let arms: Vec<Vec<touch_end::ArmPoint>> = (arms.iter())
            .map(|a| a.iter().map(|&(uv, err)| (uv, ns.point(uv), err)).collect())
            .collect();
        let Some(end) = self.ends.get(node.id) else {
            return Ok(false);
        };
        touch_end::one_each(self.s, self.e, end, node.far, &arms, self.budget, self.stop)
    }
}

/// The error of a halted piece: a stall at its box when it has one, else at the piece's
/// middle at the piece's size.
fn piece_error(h: Halt<SsiError>, ns: &Surface, uv: &Extent2d) -> SsiError {
    match h {
        Halt::Stall(StallAt { bbox: Some(b), .. }) => unresolved(&b),
        Halt::Stall(StallAt { bbox: None, .. }) => {
            unresolved_at(ns.point(uv.mid()), uv.x_length().max(uv.y_length()))
        }
        Halt::Exhausted(e) => e.into(),
        Halt::Stopped => SsiError::Stopped,
        Halt::Rule(e) => e,
    }
}

/// The smallest square of a difference form split to tell two branches apart, over the
/// coincidence ([`Rules::keeps_apart`]): a small part of the narrowest neck kept ([`NECK`]).
const FINEST: f64 = 0.01;

/// The sag the chords of a difference form's arcs are spaced for, over the coincidence. A choice
/// of work: a branch is written on the form itself, and its span is halved where it leaves its
/// arc by more than the arc's own sag.
const SPACING: f64 = 64.0;

/// The widest node square of a difference form, over the coincidence, where its neck
/// asks for no wider one ([`NECKS`]).
pub(super) const NODE: f64 = 0.125;

/// The size of a node square over the half-width of its neck: a smaller one may lie between the
/// two branches and meet neither. A larger one's ring, about four squares wide, passes the
/// coincidence sooner. Either way the trace is refused, never read without a branch
/// ([`node_arms`]).
const NECKS: f64 = 4.0;

impl FieldRules<'_> {
    /// The saddle of a difference form by the box `bbox` of the net side, from the uv `from`:
    /// within a few of the box's sizes and coincidences of it.
    fn fold(&self, from: Point2, bbox: &Extent3d) -> Option<Fold> {
        let d = self.form.divided()?;
        let net = ArcSide {
            s: self.ns,
            e: self.ne,
        };
        let f = Fold::by(d, self.form.origin(), net, from)?;
        let reach = 4.0 * (diagonal(bbox) + self.tol);
        bbox.contains_point(f.p, reach).then_some(f)
    }

    /// The crossing node [`touch_end`] proves from the box `bbox` (its middle and its
    /// diagonal, at the floor): a common tangency whose relative curvature is indefinite,
    /// whose reach holds the box; `None` where it proves none.
    fn crossing(
        &self,
        bbox: &Extent3d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<TouchEnd>, Halt<SsiError>> {
        let found = touch_end(
            [self.ns, self.fs],
            [self.ne, self.fe],
            bbox.mid(),
            diagonal(bbox),
            self.floor,
            budget,
            stop,
        )
        .map_err(Halt::Rule)?;
        Ok(found.and_then(|(t, c)| (c == NodeContact::Crossing).then_some(t)))
    }

    /// The screen's drop of a square with box `bbox` and field `g` (weights `wk`): every
    /// partner's box is apart from `bbox`, or `g` is signed past the apart proof's margin, over
    /// the whole piece or, where that is not enough, over the square. A piece long beside the
    /// form (a quarter of a thin ring, 800 long, against a hole 0.06 across) has gradients
    /// thousands of times the ones near the form, and by the piece's margin alone nothing
    /// there could be told from a zero.
    /// Nothing in such a square needs the surface's partials: no zero, touch or critical
    /// point is reported from it.
    ///
    /// A square whose feet on the field side all lie past a side of its extent by more than
    /// the tolerance ([`past_side`]) is dropped too (PF2419): the form's zero set runs on past
    /// the face, and a net side that meets or runs tangent to it only there (a NURBS strip
    /// along a cylinder beyond the cylinder's box, or a torus beyond its neighbour's angle,
    /// PF5059) holds no point within the tolerance of the face, as the partners' boxes, which
    /// hold more than the face, cannot show.
    fn drops(&self, bbox: &Extent3d, g: &Bounded, wk: &Bounded) -> bool {
        self.partners.iter().all(|p| boxes_apart(bbox, p, self.tol))
            || signed_past(g, wk, self.b.drop)
            || (strict_sign(g).is_some()
                && part_bounds(self.form, bbox, self.net.delta, self.tol)
                    .is_some_and(|(c, _)| c < self.b.drop && signed_past(g, wk, c)))
            || self.form.divided().is_some_and(|f| {
                f.by_other_part(self.form.spread(bbox, None), self.tol, self.net.delta)
            })
            || past_side(self.ns, self.fs, self.fe, self.sector, bbox, self.tol).is_some()
    }

    /// The margin that puts a point of a square with box `bbox` within the coincidence, and whether
    /// the field `h` at one of its points, the weight power `w` there, is proved within it: the whole
    /// piece's or, where that is not enough, the square's own, as [`Self::drops`] reads the other
    /// margin. The piece's is by the least gradient over its box, and that is 0 where the box
    /// reaches the form's axis: a quarter of a ring beside a rod that touches it from outside. By
    /// it alone no touch there was told from a crossing, nor a square beside the touch from either
    /// (issue #4792).
    ///
    /// One unit for the second look, paid before it, by the squares the piece's margin does not
    /// settle alone.
    // perf: the gradient over one box, for a critical square whose field at its least point is within
    // the apart proof's margin and not proved within the piece's.
    fn margin_at(
        &self,
        bbox: &Extent3d,
        h: Ivl,
        w: Ivl,
        meter: &mut Meter<'_>,
    ) -> Result<(f64, bool), SsiError> {
        let holds =
            |c: f64| w.lo > 0.0 && c > 0.0 && (Ivl::from(h.mag()) - Ivl::from(c) * w).hi < 0.0;
        let piece = self.b.coincident;
        if holds(piece) {
            return Ok((piece, true));
        }
        if (Ivl::from(h.mig()) - Ivl::from(self.b.drop) * w).lo > 0.0 {
            return Ok((piece, false));
        }
        meter.pay(1)?;
        let own = part_bounds(self.form, bbox, self.net.delta, self.tol)
            .map_or(piece, |(_, c)| c.max(piece));
        Ok((own, holds(own)))
    }

    /// Whether the box `b` of the net side holds no point within the tolerance of the field
    /// side's face, as the screen's geometric drops read it ([`Self::drops`]): apart from
    /// every partner's box or past a side of the extent ([`past_side`]).
    fn apart(&self, b: &Extent3d) -> bool {
        self.partners.iter().all(|p| boxes_apart(b, p, self.tol))
            || past_side(self.ns, self.fs, self.fe, self.sector, b, self.tol).is_some()
    }

    /// Whether the valley floor `f` lies off the field side's face (PF2850): its zone
    /// ([`valley::Floor::zone`]: its square, or a sliver's band in it) is proved
    /// [`zone_apart`](Self::zone_apart). Every exact zero of the floor's square lies there, so
    /// such a floor holds no common point of the faces: the net side runs tangent to the
    /// field side's whole surface there (a NURBS patch along a cylinder's rim against a strip
    /// of the face beside that rim, whose box meets the square's but whose points are not near
    /// it). Tried only where every vertex of the floor is apart alone, so a floor on the face
    /// pays one test per vertex. The trace drops its floors only when every one, and every
    /// shoulder they answer ([`Self::shoulder_apart`]), is proved off, and stops testing at
    /// the first that is not: a floor kept beside a dropped one would end unjoined on their
    /// common edge (the drafted kink's walls, `scx-taper` general tests).
    ///
    /// # Errors
    ///
    /// The budget's exhaustion and the stop's.
    fn floor_apart(
        &self,
        f: &valley::Floor,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let Some(zone) = f.zone() else {
            return Ok(false);
        };
        if !f.vertices().all(|v| self.point_apart(v)) {
            return Ok(false);
        }
        self.zone_apart(zone, budget, stop)
    }

    /// Whether the shoulder zone `z` ([`valley::Valleys::shoulders`]: where the exact zeros
    /// of a square whose floor lies on its lower edge are, answered by that floor) lies off
    /// the field side's face (PF2850, review F1): [`zone_apart`](Self::zone_apart). Dropping
    /// the floors drops the shoulders' answer too, so a shoulder holding a common point of the
    /// faces (a tangency along an interior grid line, the face on the shoulder's side) keeps
    /// them. Tried only where the zone's corners are apart alone.
    ///
    /// # Errors
    ///
    /// The budget's exhaustion and the stop's.
    fn shoulder_apart(
        &self,
        z: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let corners = [
            z.min(),
            Point2::new(z.x_max(), z.y_min()),
            Point2::new(z.x_min(), z.y_max()),
            z.max(),
        ];
        if !corners.into_iter().all(|v| self.point_apart(v)) {
            return Ok(false);
        }
        self.zone_apart(*z, budget, stop)
    }

    /// Whether the net side's point at `v` is [`apart`](Self::apart) alone: a sample, used
    /// only to decide whether to try the certified cut ([`Self::zone_apart`]).
    fn point_apart(&self, v: Point2) -> bool {
        Extent3d::from_point(self.ns.point(v)).is_some_and(|b| self.apart(&b))
    }

    /// Whether the net side over `zone` holds no point within the tolerance of the field
    /// side's face (PF2850): the zone, cut in halves along each side of non-zero width up to
    /// [`FLOOR_CUT_DEPTH`] times (only along its length where it is one grid line), has every
    /// part's certified box ([`Surface::box_over`]) proved [`apart`](Self::apart). Each part
    /// tested is charged.
    ///
    /// # Errors
    ///
    /// The budget's exhaustion and the stop's.
    fn zone_apart(
        &self,
        zone: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let mut parts = vec![(zone, 0)];
        while let Some((q, depth)) = parts.pop() {
            budget.charge(1)?;
            stop.check()?;
            if self.ns.box_over(q).is_some_and(|b| self.apart(&b)) {
                continue;
            }
            if depth == FLOOR_CUT_DEPTH {
                return Ok(false);
            }
            let m = q.mid();
            // A side of no width (a sliver on one grid line) is not halved: its halves would
            // be the same part twice (review N1).
            let xs: &[(f64, f64)] = if q.x_min() < q.x_max() {
                &[(q.x_min(), m.x), (m.x, q.x_max())]
            } else {
                &[(q.x_min(), q.x_max())]
            };
            let ys: &[(f64, f64)] = if q.y_min() < q.y_max() {
                &[(q.y_min(), m.y), (m.y, q.y_max())]
            } else {
                &[(q.y_min(), q.y_max())]
            };
            if xs.len() * ys.len() == 1 {
                return Ok(false);
            }
            for &(x0, x1) in xs {
                for &(y0, y1) in ys {
                    let Some(e) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                        return Ok(false);
                    };
                    parts.push((e, depth + 1));
                }
            }
        }
        Ok(true)
    }

    /// The critical test (module docs, "Critical cells"): when the Hessian of `g` (or of
    /// `-g`) is proved positive definite over the square, with `lambda` a bound of its
    /// least eigenvalue, `g >= a + grad . d + lambda |d|^2 / 2` about any point `y` of the
    /// square, so the exact zeros (where `g <= exact W^k`) lie in a disc about `y - grad /
    /// lambda`. `None`: the Hessian is not proved definite, or the zeros are not small.
    fn critical_test(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        uv: &Extent2d,
        bbox: &Extent3d,
        meter: &mut Meter<'_>,
    ) -> Option<Result<Critical, SsiError>> {
        let g = &q.g;
        let wk = q.wk.as_ref()?;
        // In a loop's square (`g` convex there, `Critical::Loop`): no contact, only arcs
        // of the loop, so a square with no exact zero is dropped and a square that is no
        // graph is split.
        if q.in_loop {
            let graph = strict_sign(&g.deriv_u()).is_some() || strict_sign(&g.deriv_v()).is_some();
            return if graph {
                None
            } else if signed_past(g, wk, self.b.exact) || (q.local && strict_sign(g).is_some()) {
                // A field made about the loop is read by its own sign: by the exact threshold,
                // the squares between the two are split until they are graphs, thousands of
                // them round a loop hardly deeper than it.
                Some(Ok(Critical::Signed))
            } else {
                Some(Ok(Critical::Loop))
            };
        }
        let (gs, gt) = (g.deriv_u(), g.deriv_v());
        let (gss, gst, gtt) = (gs.deriv_u(), gs.deriv_v(), gt.deriv_v());
        let [a, b, c] = q.hessian();
        let sigma = if a.lo > 0.0 && c.lo > 0.0 {
            1.0
        } else if a.hi < 0.0 && c.hi < 0.0 {
            -1.0
        } else {
            return self.rim_graph_test(cell, q, uv, bbox, [&gs, &gt, &gss, &gtt], meter);
        };
        let flip = |x: Ivl| {
            if sigma > 0.0 {
                x
            } else {
                Ivl::new(-x.hi, -x.lo)
            }
        };
        let (a, b, c) = (flip(a), flip(b), flip(c));
        let det = a * c - b * b;
        if det.lo <= 0.0 {
            return self.rim_graph_test(cell, q, uv, bbox, [&gs, &gt, &gss, &gtt], meter);
        }
        let lambda = (det / (a + c)).lo;
        if !(lambda > 0.0 && lambda.is_finite()) {
            return None;
        }
        // The least point of `sigma g` over the square by Newton from the middle, kept in it: any
        // point serves the bound, the least one says whether the zero set crosses the square's
        // side. On a side `sigma g` falls out across, the step is taken along the side alone: a
        // step of both parameters, cut back to the square, stops at a corner the side's own
        // least point is not at (row PF7317).
        let at = |b: &Bounded, y: [f64; 2]| b.f.eval(y[0], y[1]);
        let mut y = [0.5_f64, 0.5];
        for _ in 0..NEWTON_STEPS {
            let (fs, ft) = (at(&gs, y), at(&gt, y));
            let (fss, fst, ftt) = (at(&gss, y), at(&gst, y), at(&gtt, y));
            let held = |y: f64, slope: f64| {
                (y <= 0.0 && sigma * slope > 0.0) || (y >= 1.0 && sigma * slope < 0.0)
            };
            let (ds, dt) = match (held(y[0], fs), held(y[1], ft)) {
                (true, true) => break,
                (true, false) => (0.0, ft / ftt),
                (false, true) => (fs / fss, 0.0),
                (false, false) => {
                    let d = fss * ftt - fst * fst;
                    ((ftt * fs - fst * ft) / d, (fss * ft - fst * fs) / d)
                }
            };
            let next = [(y[0] - ds).clamp(0.0, 1.0), (y[1] - dt).clamp(0.0, 1.0)];
            if !(next[0].is_finite() && next[1].is_finite()) || next == y {
                break;
            }
            y = next;
        }
        let ivl_at = |b: &Bounded| -> Ivl {
            let (du, dv) = b.f.degrees();
            let e = casteljau_err(b, du + dv);
            flip(Ivl::from(at(b, y)) + Ivl::new(-e, e))
        };
        let (h, hs, ht) = (ivl_at(g), ivl_at(&gs), ivl_at(&gt));
        // `grad` is taken at the middles of its intervals; the rest of each is `eps`, which
        // costs at most `eps |d| <= eps sqrt 2` over the unit square.
        let (ms, mt) = (hs.mid(), ht.mid());
        let spread = |x: Ivl, m: f64| {
            (Ivl::from(x.hi) - Ivl::from(m))
                .hi
                .max((Ivl::from(m) - Ivl::from(x.lo)).hi)
        };
        let eps =
            ((Ivl::from(spread(hs, ms)) + Ivl::from(spread(ht, mt))) * Ivl::from(2.0).sqrt()).hi;
        let lam = Ivl::from(lambda);
        let a0 = Ivl::from(h.lo) - Ivl::from(eps);
        let wk_hi = range(wk).hi;
        let t = Ivl::from(self.b.exact) * Ivl::from(wk_hi);
        // The disc: centre `y - grad / lambda`, radius^2 `|grad|^2 / lambda^2 + 2 (t - a0) / lambda`.
        let (ms_i, mt_i) = (Ivl::from(ms), Ivl::from(mt));
        let r2 = (ms_i * ms_i + mt_i * mt_i) / (lam * lam) + Ivl::from(2.0) * (t - a0) / lam;
        let cs = Ivl::from(y[0]) - ms_i / lam;
        let ct = Ivl::from(y[1]) - mt_i / lam;
        // The coincidence at `y`: `|g| <= coincident W^k`.
        let w = {
            let (du, dv) = wk.f.degrees();
            let e = casteljau_err(wk, du + dv);
            Ivl::from(at(wk, y)) - Ivl::from(e)
        };
        let depth = (Ivl::from(h.mag()) / w).hi;
        let (coincident, proved) = match self.margin_at(bbox, h, w, meter) {
            Ok(m) => m,
            Err(e) => return Some(Err(e)),
        };
        let to_uv = |st: [f64; 2]| {
            Point2::new(
                lerp(uv.x_min(), uv.x_max(), st[0]),
                lerp(uv.y_min(), uv.y_max(), st[1]),
            )
        };
        let near = |zeros, wide, proved, rim| Near {
            claim: Claim::Contact,
            rect: *uv,
            bbox: *bbox,
            uv: to_uv(y),
            depth,
            zeros,
            wide,
            proved,
            rim,
        };
        // Whether `y` is on a side on the rim of the traced extent that `sigma g` is proved to fall
        // out across: the least point over the closed extent then has no neighbour (`Near::rim`,
        // row PF2112), whether or not a slope is strictly signed over the whole square.
        let sides = cell.rim_sides(q);
        let past_rim = [(hs, y[0], 0), (ht, y[1], 2)].iter().any(|(d, at, lo)| {
            (*at <= 0.0 && d.lo > 0.0 && sides.get(*lo) == Some(&true))
                || (*at >= 1.0 && d.hi < 0.0 && sides.get(lo + 1) == Some(&true))
        });
        if r2.hi < 0.0 {
            return Some(Ok(if proved {
                Critical::Touch(near(None, false, true, past_rim))
            } else {
                Critical::Clear
            }));
        }
        // Every zero in the square lies within `rho` of `y`. With `d = centre - y` split
        // into `d_n`, the part pointing out of the square where `y` is on its side (so
        // `(x - y) . d_n <= 0` for every `x` of the square), and the rest `d_r`:
        // `|x - c|^2 >= |x - y|^2 - 2 |x - y| |d_r| + |d|^2`, and the disc gives
        // `|x - y| <= |d_r| + sqrt(|d_r|^2 + q)` with `q = 2 (t - a0) / lambda`. A least
        // point on the square's side, where the disc's centre lies outside, so costs only
        // `sqrt q`.
        let q2 = (Ivl::from(2.0) * (t - a0) / lam).hi.max(0.0);
        let part = |c: Ivl, y: f64| -> Ivl {
            let d = c - Ivl::from(y);
            if (y >= 1.0 && d.lo >= 0.0) || (y <= 0.0 && d.hi <= 0.0) {
                Ivl::from(0.0)
            } else {
                Ivl::from(d.mag())
            }
        };
        let (pr, qr) = (part(cs, y[0]), part(ct, y[1]));
        let dr = Ivl::from((pr * pr + qr * qr).sqrt().hi);
        let rho = dr + (dr * dr + Ivl::from(q2)).sqrt();
        // In 3D: `|S(x) - S(z)| <= k |x - z|` over the square, with `k` from the piece's
        // bounds of `|S_u|` and `|S_v|` and the square's sides in uv.
        let (hu, hv) = (
            Ivl::from(uv.x_max()) - Ivl::from(uv.x_min()),
            Ivl::from(uv.y_max()) - Ivl::from(uv.y_min()),
        );
        let (ju, jv) = (Ivl::from(cell.j[0]) * hu, Ivl::from(cell.j[1]) * hv);
        let k = (ju * ju + jv * jv).sqrt();
        let reach = (rho * k).hi;
        let p = self.ns.point(to_uv(y));
        let zeros = |r: f64| {
            Extent3d::from_corners(p, p)?
                .grown(up(r + self.tol * ROUNDING))
                .and_then(|z| z.intersect(*bbox))
        };
        // A strictly signed derivative puts the least point outside the square, so halving
        // it cannot locate one: where it would be split, it is traced as a graph instead.
        let (su, sv) = (strict_sign(&q.g.deriv_u()), strict_sign(&q.g.deriv_v()));
        let graph = su.is_some() || sv.is_some();
        // At the rim of the traced extent the least point has no neighbour to lie in (row
        // PF2112): where every strictly signed derivative of `sigma g` falls toward a side of
        // the square on the rim, the least point over the closed extent is on that side, at
        // `y` (Newton clamps it there). The zero set then touches the rim at most there,
        // and a touch proved within the coincidence at `y` is the answer, as inside.
        let rim_least = graph && {
            // `sigma g` falls toward `s = 0` where its `s` slope is positive. One of no strict
            // sign over the square may still be proved to fall from `y` into it: `y` is then not
            // the least point (row PF7317).
            let falls = |sign: Option<i8>, lo: usize, at: f64, slope: Ivl| match sign {
                None => !((at < 1.0 && slope.hi < 0.0) || (at > 0.0 && slope.lo > 0.0)),
                Some(k) if f64::from(k) * sigma > 0.0 => sides.get(lo) == Some(&true) && at <= 0.0,
                Some(_) => sides.get(lo + 1) == Some(&true) && at >= 1.0,
            };
            falls(su, 0, y[0], hs) && falls(sv, 2, y[1], ht)
        };
        if !(reach.is_finite() && 2.0 * reach <= self.tol) {
            // Wider than the tolerance. When the field is not proved below the exact
            // threshold at the deepest point (no loop proved around it), halving narrows
            // the reach until it is the rounding of `g`; once it is a quarter of the
            // square's box or more, halving no longer helps, any loop there is shallower
            // than the rounding, and within the coincidence it is a touch (73 §18.5 rule
            // 5, as the survey takes it).
            // A depth that is neither proved within the coincidence nor past it is left to
            // the proved squares of the same touch, if any (`touches`).
            // Past the exact threshold at the least point: a loop of the exact field is
            // proved around it, deeper than the rounding, so it is traced however close
            // the surfaces run (a band square is not refused as a region of zeros).
            let below = h.hi < -t.hi;
            if below && !graph {
                // One too small for the piece's own field: split to its size, then made again
                // about it ([`Critical::Ring`]).
                let small = -h.lo < ROUNDED * t.hi || reach < SMALL * self.tol;
                return Some(Ok(if !small || q.local {
                    Critical::Loop
                } else if 4.0 * reach < diagonal(bbox) {
                    Critical::Refine
                } else {
                    Critical::Ring
                }));
            }
            let outside = (Ivl::from(h.lo) - Ivl::from(coincident) * w).lo > 0.0;
            if below || outside || (graph && !(rim_least && proved)) || !reach.is_finite() {
                return None;
            }
            if 4.0 * reach >= diagonal(bbox) {
                return Some(Ok(Critical::Touch(near(zeros(reach), true, proved, graph))));
            }
            if !proved {
                return None;
            }
            return Some(Ok(Critical::Refine));
        }
        let zeros = zeros(reach);
        // A square whose least point `y` is clamped to a side off the rim, where `sigma g` is
        // proved still falling out across that side (every graph square off the rim: its
        // strictly signed derivative), holds no least point of `sigma g` over the extent: its
        // claim at `y` is the slope of a contact in a neighbour (row PF2874). A
        // least point on the side itself (a contact on the grid line) leaves the slope
        // unproved there, and both squares claim it outright, as before.
        let out = |d: Ivl, at: f64, lo: usize| {
            (at <= 0.0 && d.lo > 0.0 && sides.get(lo) != Some(&true))
                || (at >= 1.0 && d.hi < 0.0 && sides.get(lo + 1) != Some(&true))
        };
        let claim = if (graph && !rim_least) || out(hs, y[0], 0) || out(ht, y[1], 2) {
            Claim::Slope
        } else {
            Claim::Contact
        };
        Some(Ok(match zeros {
            Some(z) if proved => Critical::Touch(Near {
                claim,
                ..near(Some(z), false, true, past_rim)
            }),
            Some(_) if graph => return None,
            Some(_) => Critical::Refine,
            None if proved => Critical::Touch(Near {
                claim,
                ..near(None, false, true, past_rim)
            }),
            None => Critical::Clear,
        }))
    }

    /// The critical test of a graph square on the rim whose Hessian is not proved definite
    /// (row PF2531): where `g` is strictly monotone across the square (`g_s`, say, strictly
    /// signed) and rises inward from a side on the rim of the traced extent (`sigma g`, `sigma
    /// = +/-1`, grows away from that side), the field over the square is at least its value
    /// on that side, `sigma g(s, t) >= h(t) + m |s - e|` with `h` the side's restriction, `e`
    /// the side and `m` a lower bound of the slope. Where `h` is proved convex (`sigma g_tt`
    /// positive), the exact zeros lie in a strip of the side about the least point `y` of `h`,
    /// `h >= a0 + h' d + lambda d^2 / 2` as in [`Self::critical_test`], and within
    /// `(T - min h) / m` of the side. The zero set then touches the rim there and runs into
    /// no neighbour: a touch at `y` when the coincidence there is proved, as a definite
    /// square's least point on the rim is (row PF2112). The side's double root is no
    /// crossing of the edge (the parity of its ends), so without this the graph's sweep finds
    /// nothing and the touch is lost (a certified empty: a saddle's rim parabola resting on a
    /// plane).
    ///
    /// `None` (the square goes on as a graph, as before) where no derivative is strictly
    /// signed, both are, the side is no rim, `h` is not proved convex, the coincidence at `y`
    /// is not proved, or `h` is proved below the exact threshold at `y` (the zero set crosses
    /// the side: arcs, traced as before).
    fn rim_graph_test(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        uv: &Extent2d,
        bbox: &Extent3d,
        [gs, gt, gss, gtt]: [&Bounded; 4],
        meter: &mut Meter<'_>,
    ) -> Option<Result<Critical, SsiError>> {
        let sides = cell.rim_sides(q);
        if !sides.contains(&true) {
            return None;
        }
        let g = &q.g;
        let wk = q.wk.as_ref()?;
        // `across`: the axis `g` is monotone along (0: `s`), with its slope's sign.
        let (across, k) = match (strict_sign(gs), strict_sign(gt)) {
            (Some(k), None) => (0_usize, k),
            (None, Some(k)) => (1, k),
            (Some(ks), Some(kt)) => {
                return self.rim_corner_test(cell, q, uv, bbox, [ks, kt], [gs, gt], meter);
            }
            (None, None) => return None,
        };
        let (slope, d1, d2) = if across == 0 {
            (gs, gt, gtt)
        } else {
            (gt, gs, gss)
        };
        // The curvature along the side: the Hessian's entry, narrowed by the parent's.
        let [ha, _, hc] = q.hessian();
        let curv = if across == 0 { hc } else { ha };
        let kf = f64::from(k);
        // The slope inward, at least `m` over the square: `k g_across` from either side.
        let m = (Ivl::from(kf) * range(slope)).lo;
        if !(m > 0.0 && m.is_finite()) {
            return None;
        }
        let eval = |b: &Bounded, y: [f64; 2]| b.f.eval(y[0], y[1]);
        let wk_hi = range(wk).hi;
        let t = Ivl::from(self.b.exact) * Ivl::from(wk_hi);
        for (lo_side, e) in [(true, 0.0_f64), (false, 1.0)] {
            if sides.get(2 * across + usize::from(!lo_side)) != Some(&true) {
                continue;
            }
            // `sigma g` grows inward from the side `e`.
            let sigma = if lo_side { kf } else { -kf };
            let flip = |x: Ivl| {
                if sigma > 0.0 {
                    x
                } else {
                    Ivl::new(-x.hi, -x.lo)
                }
            };
            let lambda = flip(curv).lo;
            if !lambda.is_finite() {
                continue;
            }
            let point = |x: f64| if across == 0 { [e, x] } else { [x, e] };
            // The least point of `h`: by Newton along the side, kept in it, where `h` is
            // convex; else the lower of the side's ends.
            let mut x = 0.5_f64;
            if lambda > 0.0 {
                for _ in 0..NEWTON_STEPS {
                    let (f1, f2) = (eval(d1, point(x)), eval(d2, point(x)));
                    let next = (x - f1 / f2).clamp(0.0, 1.0);
                    if !(f2.abs() > 0.0 && next.is_finite()) || next == x {
                        break;
                    }
                    x = next;
                }
            } else {
                x = if sigma * eval(g, point(0.0)) <= sigma * eval(g, point(1.0)) {
                    0.0
                } else {
                    1.0
                };
            }
            let y = point(x);
            let ivl_at = |b: &Bounded| -> Ivl {
                let (bu, bv) = b.f.degrees();
                let err = casteljau_err(b, bu + bv);
                flip(Ivl::from(eval(b, y)) + Ivl::new(-err, err))
            };
            let (h, h1) = (ivl_at(g), ivl_at(d1));
            // A least point on an end of the side that is no corner of the traced extent has
            // a neighbour along the side: where `h` is proved to fall on into it (a crossing
            // of the rim beside the end, or a lower point there), it is left to the
            // neighbour. A slope there within its rounding of zero is a least point on the
            // grid line, which both squares find, as one touch.
            if (x <= 0.0 || x >= 1.0)
                && sides.get(2 * (1 - across) + usize::from(x > 0.5)) != Some(&true)
            {
                let outward = if x > 0.5 {
                    h1
                } else {
                    Ivl::new(-h1.hi, -h1.lo)
                };
                if outward.hi < 0.0 {
                    continue;
                }
            }
            // The zero set crosses the side: arcs, traced as before.
            if h.hi < -t.hi {
                return None;
            }
            let w = {
                let (wu, wv) = wk.f.degrees();
                let err = casteljau_err(wk, wu + wv);
                Ivl::from(eval(wk, y)) - Ivl::from(err)
            };
            let (coincident, proved) = match self.margin_at(bbox, h, w, meter) {
                Ok(m) => m,
                Err(e) => return Some(Err(e)),
            };
            if !proved {
                return None;
            }
            // The strip of the side where `h <= thr`: its half-width about `y`, a lower bound
            // of `h` over the side, and whether it is empty; `None` where `h` is not proved
            // to rise from `y` along the side.
            let strip = |thr: Ivl| -> Option<(f64, Ivl, bool)> {
                if lambda > 0.0 {
                    return Some(along_convex(x, h, h1, lambda, thr));
                }
                // Concave or flat along the side, from its corner `y`: `h(y + d) >= a0 + (h'
                // inward + lambda / 2) d` over the side's unit length, rising where that
                // slope is positive, so `h <= thr` only within `(thr - a0) / slope` of `y`.
                let inward = if x > 0.5 {
                    Ivl::new(-h1.hi, -h1.lo)
                } else {
                    h1
                };
                let slope = (inward + Ivl::from(0.5) * Ivl::from(lambda)).lo;
                if !(slope > 0.0 && slope.is_finite()) {
                    return None;
                }
                let a0 = Ivl::from(h.lo);
                let room = thr - a0;
                Some(((room / Ivl::from(slope)).hi.max(0.0), a0, room.hi < 0.0))
            };
            let (rho_along, floor, empty) = strip(t)?;
            // Across: `m |s - e| <= T - min h`.
            let rho_across = ((t - floor) / Ivl::from(m)).hi.max(0.0);
            // Where the surfaces may stay within the coincidence along the whole side, or
            // across the whole square, the contact is no touch at `y`: the side lies on the
            // other surface (an edge of a sweep along a wall, the cusp cut in scx-rig), or
            // the surfaces run a hair apart over the square, and `y` is only their nearest
            // point. Traced as a graph, as before; a lying edge is the caller's.
            let c = Ivl::from(coincident) * Ivl::from(wk_hi);
            let (rho_c, floor_c, _) = strip(c)?;
            if (x - rho_c <= 0.0 && x + rho_c >= 1.0) || ((c - floor_c) / Ivl::from(m)).hi >= 1.0 {
                return None;
            }
            let (hu, hv) = (
                Ivl::from(uv.x_max()) - Ivl::from(uv.x_min()),
                Ivl::from(uv.y_max()) - Ivl::from(uv.y_min()),
            );
            let (ju, jv) = (Ivl::from(cell.j[0]) * hu, Ivl::from(cell.j[1]) * hv);
            let (rs, rt) = if across == 0 {
                (rho_across, rho_along)
            } else {
                (rho_along, rho_across)
            };
            let (es, et) = (Ivl::from(rs) * ju, Ivl::from(rt) * jv);
            let reach = (es * es + et * et).sqrt().hi;
            if !reach.is_finite() {
                return None;
            }
            let at = Point2::new(
                lerp(uv.x_min(), uv.x_max(), y[0]),
                lerp(uv.y_min(), uv.y_max(), y[1]),
            );
            let p = self.ns.point(at);
            let zeros = (!empty)
                .then(|| {
                    Extent3d::from_corners(p, p)?
                        .grown(up(reach + self.tol * ROUNDING))
                        .and_then(|z| z.intersect(*bbox))
                })
                .flatten();
            let near = |wide| Near {
                claim: Claim::Contact,
                rect: *uv,
                bbox: *bbox,
                uv: at,
                depth: (Ivl::from(h.mag()) / w).hi,
                zeros,
                wide,
                proved: true,
                rim: true,
            };
            // The strip does not narrow as the square halves: its parts in space are the
            // rounding of `g` and the exact band over the slope and curvature, each of the
            // square's scale already (`sqrt(T / lambda)`, `T / m`, `h' / lambda` in space).
            // Wider than half the coincidence, the touch is wide at once, as a definite
            // square's once halving no longer helps.
            return Some(Ok(Critical::Touch(near(2.0 * reach > self.tol))));
        }
        None
    }

    /// [`Self::rim_graph_test`] where both slopes are strictly signed (`ks`, `kt`): where
    /// `sigma g` grows inward from two sides on the rim that meet at a corner of the traced
    /// extent, `sigma g >= sigma g(corner) + m_s |s - e_s| + m_t |t - e_t|` over the square, so
    /// the exact zeros lie within `(T - sigma g(corner)) / m` of the corner along each side,
    /// and the zero set touches the extent at most there (a patch's corner resting on the
    /// other surface). A touch at the corner when the coincidence there is proved; `None`
    /// otherwise, or where `sigma g` is proved below the exact threshold at the corner.
    fn rim_corner_test(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        uv: &Extent2d,
        bbox: &Extent3d,
        [ks, kt]: [i8; 2],
        [gs, gt]: [&Bounded; 2],
        meter: &mut Meter<'_>,
    ) -> Option<Result<Critical, SsiError>> {
        let g = &q.g;
        let wk = q.wk.as_ref()?;
        let sides = cell.rim_sides(q);
        // The corner `sigma g` grows inward from along `s` and along `t`: `s = 0` where
        // `sigma g_s > 0`, else `s = 1`. With `sigma = +1` the two sides are fixed by the
        // slopes' signs, with `-1` they are the opposite two.
        for sigma in [1_i8, -1] {
            let lo_s = ks * sigma > 0;
            let lo_t = kt * sigma > 0;
            let on_rim = |lo: bool, k: usize| sides.get(k + usize::from(!lo)) == Some(&true);
            if !(on_rim(lo_s, 0) && on_rim(lo_t, 2)) {
                continue;
            }
            let sf = f64::from(sigma);
            let y = [if lo_s { 0.0 } else { 1.0 }, if lo_t { 0.0 } else { 1.0 }];
            let (gu, gw) = g.f.degrees();
            let err = casteljau_err(g, gu + gw);
            let h = Ivl::from(sf) * (Ivl::from(g.f.eval(y[0], y[1])) + Ivl::new(-err, err));
            let wk_hi = range(wk).hi;
            let t = Ivl::from(self.b.exact) * Ivl::from(wk_hi);
            if h.hi < -t.hi {
                return None;
            }
            let w = {
                let (wu, wv) = wk.f.degrees();
                let err = casteljau_err(wk, wu + wv);
                Ivl::from(wk.f.eval(y[0], y[1])) - Ivl::from(err)
            };
            let (coincident, proved) = match self.margin_at(bbox, h, w, meter) {
                Ok(m) => m,
                Err(e) => return Some(Err(e)),
            };
            if !proved {
                return None;
            }
            // The inward slopes, at least `m_s` and `m_t`.
            let ms = (Ivl::from(f64::from(ks)) * range(gs)).lo;
            let mt = (Ivl::from(f64::from(kt)) * range(gt)).lo;
            if !(ms > 0.0 && mt > 0.0 && ms.is_finite() && mt.is_finite()) {
                return None;
            }
            let room = (t - Ivl::from(h.lo)).hi.max(0.0);
            // Within the coincidence across the whole square along either side: a band, not
            // a touch at the corner (as in [`Self::rim_graph_test`]).
            let band = Ivl::from(coincident) * Ivl::from(wk_hi) - Ivl::from(h.lo);
            if (band / Ivl::from(ms)).hi >= 1.0 || (band / Ivl::from(mt)).hi >= 1.0 {
                return None;
            }
            let (hu, hv) = (
                Ivl::from(uv.x_max()) - Ivl::from(uv.x_min()),
                Ivl::from(uv.y_max()) - Ivl::from(uv.y_min()),
            );
            let es = Ivl::from(room) / Ivl::from(ms) * Ivl::from(cell.j[0]) * hu;
            let et = Ivl::from(room) / Ivl::from(mt) * Ivl::from(cell.j[1]) * hv;
            let reach = (es * es + et * et).sqrt().hi;
            if !reach.is_finite() {
                return None;
            }
            let at = Point2::new(
                lerp(uv.x_min(), uv.x_max(), y[0]),
                lerp(uv.y_min(), uv.y_max(), y[1]),
            );
            let p = self.ns.point(at);
            let zeros = Extent3d::from_corners(p, p)?
                .grown(up(reach + self.tol * ROUNDING))
                .and_then(|z| z.intersect(*bbox));
            let near = |wide| Near {
                claim: Claim::Contact,
                rect: *uv,
                bbox: *bbox,
                uv: at,
                depth: (Ivl::from(h.mag()) / w).hi,
                zeros,
                wide,
                proved: true,
                rim: true,
            };
            // `(T - h) / m` in space does not narrow as the square halves: wide at once.
            return Some(Ok(Critical::Touch(near(2.0 * reach > self.tol))));
        }
        None
    }

    /// The coincident region over the square `uv` in both surfaces' uv, clipped to the
    /// field side's extent: the field side's uv is affine in the net side's over the square
    /// (checked at the corners, the edges' middles and the centre to half the coincidence),
    /// else as [`Self::beside`] has it. An empty list: the square lies beside the extent.
    fn overlap(
        &self,
        uv: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Overlap>>, SsiError> {
        let (lo, hi) = (uv.min(), uv.max());
        let foot = |p: Point2, budget: &mut Budget| -> Result<Point2, SsiError> {
            let x = self.ns.point(p);
            let inv = self
                .fs
                .invert(x, None, None, budget, stop)
                .map_err(|e| no_foot(&e, x))?;
            Ok(inv.into_foot().at)
        };
        let periods = periods(self.fs, self.fe, self.tol);
        let unwrap = |q: Point2, near: Point2| {
            let fix =
                |x: f64, n: f64, p: Option<f64>| p.map_or(x, |p| x - p * fmath_round((x - n) / p));
            let [pu, pv] = periods;
            Point2::new(fix(q.x, near.x, pu), fix(q.y, near.y, pv))
        };
        let q0 = foot(lo, budget)?;
        let q1 = unwrap(foot(Point2::new(hi.x, lo.y), budget)?, q0);
        let q3 = unwrap(foot(Point2::new(lo.x, hi.y), budget)?, q0);
        let (e1, e3) = (q1 - q0, q3 - q0);
        let map = |s: f64, t: f64| q0 + e1 * s + e3 * t;
        for (s, t) in [
            (1.0, 1.0),
            (0.5, 0.0),
            (1.0, 0.5),
            (0.5, 1.0),
            (0.0, 0.5),
            (0.5, 0.5),
        ] {
            let p = self
                .ns
                .point(Point2::new(lerp(lo.x, hi.x, s), lerp(lo.y, hi.y, t)));
            if (self.fs.point(map(s, t)) - p).length() > 0.5 * self.tol {
                return self.beside(uv, budget, stop);
            }
        }
        let det = e1.x * e3.y - e1.y * e3.x;
        if det == 0.0 || !det.is_finite() {
            return Ok(None);
        }
        let to_n = |q: Point2| {
            let d = q - q0;
            let s = (d.x * e3.y - d.y * e3.x) / det;
            let t = (e1.x * d.y - e1.y * d.x) / det;
            Point2::new(
                lerp(lo.x, hi.x, s.clamp(0.0, 1.0)),
                lerp(lo.y, hi.y, t.clamp(0.0, 1.0)),
            )
        };
        let poly = [q0, map(1.0, 0.0), map(1.0, 1.0), map(0.0, 1.0)];
        let shifts =
            |p: Option<f64>| -> Vec<f64> { p.map_or_else(|| vec![0.0], |p| vec![-p, 0.0, p]) };
        let [pu, pv] = periods;
        let (su, sv) = (shifts(pu), shifts(pv));
        let moved = |du: f64, dv: f64| -> Vec<Point2> {
            poly.iter()
                .map(|q| Point2::new(q.x + du, q.y + dv))
                .collect()
        };
        let piece = |clipped: &[Point2], du: f64, dv: f64| Overlap {
            on_a: clipped
                .iter()
                .map(|q| to_n(Point2::new(q.x - du, q.y - dv)))
                .collect(),
            on_b: clipped.to_vec(),
        };
        let mut out = Vec::new();
        for &du in &su {
            for &dv in &sv {
                let clipped = clip_rect(&moved(du, dv), self.fe);
                if clipped.len() >= 3 && polygon_area(&clipped) > 0.0 {
                    out.push(piece(&clipped, du, dv));
                }
            }
        }
        // No overlap of positive area: where the square's image touches the extent within
        // the coincidence (a neighbour on the same surface), a piece of no width there, as
        // the closed forms give (its vertices clamped into the extent).
        if out.is_empty() && self.field_slack > 0.0 {
            let r = self.field_slack;
            let fe = self.fe;
            if let Some(grown) = fe.expanded(r) {
                for &du in &su {
                    for &dv in &sv {
                        let clipped = clip_rect(&moved(du, dv), &grown);
                        if clipped.len() >= 3 {
                            let flat: Vec<Point2> =
                                clipped.iter().map(|q| fe.clamp_point(*q)).collect();
                            out.push(piece(&flat, du, dv));
                        }
                    }
                }
            }
        }
        Ok(Some(out))
    }

    /// The region over the piece `uv`, coincident with a plane and not affine in its uv,
    /// where the piece only lies beside the plane's extent (research 88 `N1a`): an empty
    /// list, or one part of no width where it touches a side. `None` otherwise (an overlap
    /// with width, which is not answered here).
    ///
    /// The weights are positive, so the piece lies in the hull of its control points, whose
    /// plane uv are [`Implicit::local_points`] within [`Net::delta`]. With `r` the slack of a
    /// part of no width ([`Self::field_slack`], as [`Self::overlap`] takes it):
    ///
    /// - The points' box more than `r` clear of the extent: empty.
    /// - A side of the extent that no point passes inward by more than `r`, the points within
    ///   `r` of it being one row of the net's rim, or one corner: a touch along that row. The
    ///   row's points run between its ends along the side, so the row covers the stretch
    ///   between them, and no point of the piece within `r` of the side lies further than `r`
    ///   past them ([`keeps_to`]).
    fn beside(
        &self,
        uv: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Overlap>>, SsiError> {
        let (r, fe) = (self.field_slack, self.fe);
        if !matches!(self.fs, Surface::Plane(_)) || r <= 0.0 {
            return Ok(None);
        }
        let Some(points) = self.form.local_points(self.net) else {
            return Ok(None);
        };
        let grow = self.form.local_length(self.net.delta);
        let points: Vec<[Ivl; 2]> = points
            .into_iter()
            .map(|[x, y, _]| [x, y].map(|c| c + Ivl::new(-grow, grow)))
            .collect();
        let at = |p: &[Ivl; 2], k: usize| p.get(k).copied().unwrap_or(Ivl::whole());
        let sides = [
            (0, fe.x_min(), 1.0),
            (0, fe.x_max(), -1.0),
            (1, fe.y_min(), 1.0),
            (1, fe.y_max(), -1.0),
        ];
        // How far each control point reaches past the side into the extent.
        let reach = |(k, c, sign): (usize, f64, f64)| -> Vec<Ivl> {
            points
                .iter()
                .map(|p| (at(p, k) - Ivl::from(c)) * Ivl::from(sign))
                .collect()
        };
        if sides.iter().any(|&s| reach(s).iter().all(|d| d.hi < -r)) {
            return Ok(Some(Vec::new()));
        }
        let (nu, nv) = self.net.w.degrees();
        let (lo, hi) = (uv.min(), uv.max());
        let id = |i: usize, j: usize| i * (nv + 1) + j;
        let rows: [(Vec<usize>, [Point2; 2]); 4] = [
            (
                (0..=nv).map(|j| id(0, j)).collect(),
                [lo, Point2::new(lo.x, hi.y)],
            ),
            (
                (0..=nv).map(|j| id(nu, j)).collect(),
                [Point2::new(hi.x, lo.y), hi],
            ),
            (
                (0..=nu).map(|i| id(i, 0)).collect(),
                [lo, Point2::new(hi.x, lo.y)],
            ),
            (
                (0..=nu).map(|i| id(i, nv)).collect(),
                [Point2::new(lo.x, hi.y), hi],
            ),
        ];
        for side in sides {
            let depth = reach(side);
            if depth.iter().any(|d| d.hi > r) {
                continue;
            }
            let near: Vec<usize> = (0..depth.len())
                .filter(|&i| depth.get(i).is_some_and(|d| d.hi >= -r))
                .collect();
            let (k, c, _) = side;
            let along = |i: usize| points.get(i).map_or(Ivl::whole(), |p| at(p, 1 - k));
            for (row, corners) in &rows {
                let (Some(&first), Some(&last)) = (row.first(), row.last()) else {
                    continue;
                };
                let mut ends = vec![(first, corners[0]), (last, corners[1])];
                let over = if near == *row {
                    along(first).hull(along(last))
                } else if let [corner] = near.as_slice() {
                    ends.retain(|(i, _)| i == corner);
                    along(*corner)
                } else {
                    continue;
                };
                if ends.is_empty() {
                    continue;
                }
                let places: Vec<Ivl> = (0..depth.len()).map(along).collect();
                if !keeps_to(over, &near, &depth, &places, self.net.w.coefficients(), r) {
                    continue;
                }
                let ends: Vec<(f64, Point2)> =
                    ends.iter().map(|&(i, q)| (along(i).mid(), q)).collect();
                return self.touch(uv, (k, c), &ends, budget, stop);
            }
        }
        Ok(None)
    }

    /// The part of no width along the side `x_k = c` of a plane's extent between `ends`, each
    /// a place along the side and its uv on the piece `uv`, cut to the extent: `None` where
    /// they lie past the side's end, or a vertex is not one point on both surfaces within the
    /// coincidence.
    fn touch(
        &self,
        uv: &Extent2d,
        (k, c): (usize, f64),
        ends: &[(f64, Point2)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Overlap>>, SsiError> {
        let (r, fe) = (self.field_slack, self.fe);
        let (from, to) = if k == 0 {
            (fe.y_min(), fe.y_max())
        } else {
            (fe.x_min(), fe.x_max())
        };
        if ends.iter().all(|e| e.0 < from - r) || ends.iter().all(|e| e.0 > to + r) {
            return Ok(None);
        }
        let mut part = Overlap {
            on_a: Vec::new(),
            on_b: Vec::new(),
        };
        for &(x, corner) in ends {
            let cut = x.clamp(from, to);
            let q = if k == 0 {
                Point2::new(c, cut)
            } else {
                Point2::new(cut, c)
            };
            let p = self.fs.point(q);
            let on = if (x - cut).abs() <= r {
                corner
            } else {
                self.ns
                    .invert(p, None, Some(uv), budget, stop)
                    .map_err(|e| no_foot(&e, p))?
                    .into_foot()
                    .at
            };
            if self.ns.point(on).distance(p) > self.tol {
                return Ok(None);
            }
            if part.on_b.last() != Some(&q) {
                part.on_a.push(on);
                part.on_b.push(q);
            }
        }
        Ok(Some(vec![part]))
    }
}

/// Whether every point within `r` of a side, of a patch whose control points reach `depth`
/// past it and lie at `along` it, is within `r` of the stretch `over` along it, the control
/// points `near` being those within `r` of the side.
///
/// A point of the patch is a mean of its control points with positive shares `s_i` (the
/// weights are positive). Say the near ones reach at most `e` past the side and the others
/// stop `d_i > r` short of it: at a point within `r` of the side the sum of `s_i d_i` is at
/// most `r + e`. Its excess past `over` is at most the sum of `s_i x_i`, `x_i` the excess of
/// control point `i`, so at most `(r + e) max(x_i / d_i)`. The shares hold the weights
/// already; the bound is taken times their ratio all the same, which only refuses more.
fn keeps_to(
    over: Ivl,
    near: &[usize],
    depth: &[Ivl],
    along: &[Ivl],
    weights: &[f64],
    r: f64,
) -> bool {
    let (lo, hi) = weights
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(l, h), &w| (l.min(w), h.max(w)));
    let e = near
        .iter()
        .filter_map(|&i| depth.get(i))
        .fold(0.0_f64, |e, d| e.max(d.hi));
    let share = (Ivl::from(r) + Ivl::from(e)) * Ivl::from(hi) / Ivl::from(lo);
    depth.iter().zip(along).enumerate().all(|(i, (d, a))| {
        let excess = (over.lo - a.lo).max(a.hi - over.hi).max(0.0);
        if near.contains(&i) {
            excess <= 0.0
        } else {
            (share * Ivl::from(up(excess))).hi <= (Ivl::from(r) * -*d).lo
        }
    })
}

/// `x` rounded to the nearest integer (half away from zero), in plain arithmetic.
fn fmath_round(x: f64) -> f64 {
    x.round()
}

/// The convex polygon `poly` clipped to the rectangle `r` (Sutherland-Hodgman).
fn clip_rect(poly: &[Point2], r: &Extent2d) -> Vec<Point2> {
    let mut out = poly.to_vec();
    let sides: [(usize, f64, bool); 4] = [
        (0, r.x_min(), true),
        (0, r.x_max(), false),
        (1, r.y_min(), true),
        (1, r.y_max(), false),
    ];
    for (axis, c, keep_above) in sides {
        let coord = |p: &Point2| if axis == 0 { p.x } else { p.y };
        let inside = |p: &Point2| {
            if keep_above {
                coord(p) >= c
            } else {
                coord(p) <= c
            }
        };
        let input = std::mem::take(&mut out);
        let n = input.len();
        for k in 0..n {
            let (Some(&a), Some(&b)) = (input.get(k), input.get((k + 1) % n)) else {
                continue;
            };
            let (ia, ib) = (inside(&a), inside(&b));
            if ia {
                out.push(a);
            }
            if ia != ib {
                let t = (c - coord(&a)) / (coord(&b) - coord(&a));
                let mut p = a + (b - a) * t;
                if axis == 0 {
                    p.x = c;
                } else {
                    p.y = c;
                }
                out.push(p);
            }
        }
    }
    out
}

fn polygon_area(p: &[Point2]) -> f64 {
    let n = p.len();
    let mut a = 0.0;
    for k in 0..n {
        if let (Some(x), Some(y)) = (p.get(k), p.get((k + 1) % n)) {
            a += x.x * y.y - y.x * x.y;
        }
    }
    0.5 * a.abs()
}

// ---------------------------------------------------------------------------------------
// Placing and output.

/// A vertex of a chain with the field side placed.
#[derive(Clone, Copy, Debug)]
struct Placed {
    uv: Point2,
    p: Point3,
    q: Point2,
    inside: bool,
    /// Where outside, the sides of the field side's extent it lies past, as [`rim_sides`]'
    /// bits (a NURBS field side's: [`past_end`]'s); none where inside.
    past: u8,
    /// The distance bound to the intersection (3D); at a seam cut, which lies on a chord,
    /// that chord's ends' bound (the vertex itself within it plus the chain's sag, which
    /// every span adds).
    err: f64,
    /// The foot's distance from the point on the field side: no less than the point's own
    /// distance from it, but for its rounding, and more by as much as the foot's search left
    /// open. What a claim of nearness is read from.
    residual: f64,
    /// A proved lower bound on the point's distance from the field side: what shows that the
    /// point is off it ([`Out::beside`], [`off_the_field`]). A NURBS side's, the foot's
    /// distance less the gap its search certified ([`Surface::invert_gapped`]); 0 where none is
    /// known, an analytic side's or a point moved since (row PF7015).
    apart: f64,
}

impl Placed {
    /// What [`Self::apart`] proves of `p`: the distance to a surface changes by no more than
    /// the way gone.
    fn apart_at(&self, p: Point3) -> f64 {
        let way = up((p - self.p).length());
        below(self.apart - up(way + gamma(16) * p.max_dimension().max(self.p.max_dimension())))
    }
}

/// `x`, a difference just rounded, down to what it is at least, and to 0 where that is not
/// above it (or not a number).
fn below(x: f64) -> f64 {
    if x > 0.0 { x.next_down() } else { 0.0 }
}

/// How an output branch ends before it is oriented.
#[derive(Clone, Copy, Debug)]
enum Cut {
    RimNet,
    RimField,
    /// At a seam or a pole of the field side, by its node; with the turn the seam was cut over
    /// where the extent is wider than one ([`seam_cut`]).
    Seam(usize, Option<Turn>),
    /// At a crossing node ([`NodeKind::Crossing`]), by its index.
    Node(usize),
}

/// The turn of the field side between the two places a seam cut names, one period apart: which
/// parameter goes round, and its values there (row PF9743).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Turn {
    along_u: bool,
    lo: f64,
    hi: f64,
}

/// The context of the output stage.
struct Out<'a> {
    ns: &'a Surface,
    fs: &'a Surface,
    /// The surface a point's foot on the field side is sought on: `fs`, or its part over `fe`
    /// alone ([`feet_on`]). The same parameters either way.
    feet: &'a Surface,
    /// How far at most `feet` lies from `fs` over `fe`, proved ([`restriction_error`]): what is
    /// proved of a distance from `feet` holds of the face but for this. 0 where it is `fs`.
    cut: f64,
    ne: &'a Extent2d,
    fe: &'a Extent2d,
    /// The field side's sector over `fe` ([`Surface::sector`]), read once per trace.
    sector: Option<&'a Sector>,
    nside: usize,
    /// The bar every branch's certificate must meet.
    bar: f64,
    /// The resolution: points nearer are one point.
    floor: f64,
    /// The coincidence: how far a branch may end from the point of the node it ends at.
    tol: f64,
    /// How the march proves a run's spans ([`proved`]): the decision site
    /// `DecisionSite::MarchCert`'s rule (row PF3302).
    rule: Rule,
    /// Whether a foot past the field side's extent was read inside by the pin's margin
    /// ([`trace_margin`], the sampled arm only): the answer owes `Owed::TraceMargin`.
    margined: std::sync::OnceLock<()>,
    /// Set where a span past the face's corner was left unsettled ([`nearest_cross`]): the
    /// answer owes `Owed::CornerPass`.
    unsettled: std::sync::OnceLock<()>,
    /// The nodes of a difference form with their balls ([`node_arms`]), empty for any other: one
    /// that stands in its ball of the field side's extent is on it, on its rim where the foot
    /// falls past it.
    nodes: &'a [(Fold, f64)],
    /// Whether the form is a difference form, whose points' feet are taken from a start by them
    /// ([`Out::foot_beside`]).
    beside: bool,
}

/// The part of a NURBS field side `fs` over its extent `fe` alone, where the rest of the net may
/// come back to it (row PF7639): the foot of a point is the nearest place of the whole net, and
/// a net that crosses itself, asked against itself over two extents, has every point of the
/// crossing on both, so the foot was found in the other extent and the crossing read as past
/// this one. `None` where the whole net will do: any other kind, an extent that is the net's
/// domain, and a net proved planar over all of it ([`Implicit::planar`]: its normals within a
/// cone and not wound round), which has one place at a point. Chosen from the net before the
/// trace, never after a foot.
///
/// The cut is made in floating point, so it is another net than the face's: with it comes how
/// far it lies from the face at most ([`restriction_error`]). Where that is not proved to be
/// within the rounding of the part's own points ([`point_rounding`]), the whole net serves: an
/// extent across a closed net's seam, whose two lines there are made one, or a sliver of a net
/// whose far points are of another size than the sliver.
/// perf: a net asked over part of its domain is read for its plane once a trace, and one not
/// planar is cut and compared with itself once.
fn feet_on(fs: &Surface, fe: &Extent2d) -> Option<(Surface, f64)> {
    let Surface::Nurbs(n) = fs else {
        return None;
    };
    let whole = n.domain();
    if whole.is_contained_by(fe, 0.0) || Implicit::planar(fs, &whole).is_some() {
        return None;
    }
    let part = fs.to_nurbs(fe).ok()?;
    let off = restriction_error(n, fe, &part)?;
    let size = part.points().points().iter().flatten();
    let size = size.fold(0.0_f64, |m, x| m.max(x.abs()));
    let steps = n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 2;
    if off > point_rounding(steps, size) {
        return None;
    }
    Some((Surface::Nurbs(Arc::new(part)), off))
}

/// The extent `fe` of the field side `fs`, no longer than one period along each axis a net closes
/// on itself: from its low end where it is longer (row PF10451). Every place of the net then has
/// one parameter in it, so two feet beside each other jump by a period at its two ends alone, where
/// a run is cut ([`seam_cut`]). Of a longer extent, two copies of one place are both in it, and
/// which one a foot is given turned over somewhere inside. An extent longer by rounding is a turn.
fn one_turn(fs: &Surface, fe: &Extent2d) -> Extent2d {
    let Surface::Nurbs(n) = fs else {
        return *fe;
    };
    let end = |axis, lo: f64, hi: f64| match n.period(axis) {
        Some(p) if hi - lo > p + gamma(4) * p.max(lo.abs()).max(hi.abs()) => lo + p,
        _ => hi,
    };
    let (u, v) = (
        end(ParamAxis::U, fe.x_min(), fe.x_max()),
        end(ParamAxis::V, fe.y_min(), fe.y_max()),
    );
    Extent2d::from_bounds(fe.x_min(), fe.y_min(), u, v).unwrap_or(*fe)
}

/// A foot on a net, on the copy of it an extent lies on ([`on_copy`]).
struct Copied {
    /// The parameter as it is stored: the foot's, moved by whole periods and rounded.
    at: Point2,
    /// Whether it was moved: then `at` names another point than the foot was measured at.
    moved: bool,
    /// Whether it is in the extent.
    inside: bool,
}

/// The foot `at` of a point on the net `fs`, on the copy of a closed net that lies in the extent
/// `fe`, a turn long at most ([`one_turn`]), else the copy nearest it. The search of a net's foot
/// answers on the net's own copy, the one its knots are written on, and a face may lie on another,
/// or over the cut between two (row PF10451: a spindle's half over `u` in -1..0 has every foot in
/// 0..1, so each crossing of it was read as past its side and left out with nothing said). A foot
/// in the extent and one on a surface that is no closed net stay as they are, bit for bit.
///
/// Which side of the extent's ends the moved foot is on is told exactly, before the sum is rounded.
/// `None` where the stored parameter is on another side of an end than that: there it does not say
/// whether the foot is in the extent.
fn on_copy(fs: &Surface, fe: &Extent2d, at: Point2) -> Option<Copied> {
    let own = |inside| Copied {
        at,
        moved: false,
        inside,
    };
    let (true, Surface::Nurbs(n)) = (at.x.is_finite() && at.y.is_finite(), fs) else {
        return Some(own(fe.contains_point(at, 0.0)));
    };
    // The parameter, whether it is moved and whether it is within the ends.
    let moved = |axis, t: f64, lo: f64, hi: f64| -> Option<(f64, bool, bool)> {
        let within = |x: f64| lo <= x && x <= hi;
        let (Some(p), false) = (n.period(axis), within(t)) else {
            return Some((t, false, within(t)));
        };
        // The side of the two ends `t` is on `k` periods over: below, in, above.
        let side = |k: f64| {
            let x = Expansion::of(k)
                .mul(&Expansion::of(p))
                .add(&Expansion::of(t));
            let past = |end: f64| x.sub(&Expansion::of(end)).sign();
            if past(lo) < 0 {
                -1
            } else {
                i32::from(past(hi) > 0)
            }
        };
        let near = ((lerp(lo, hi, 0.5) - t) / p).round();
        let k = [near, near - 1.0, near + 1.0]
            .into_iter()
            .find(|k| side(*k) == 0)
            .unwrap_or(near);
        if k == 0.0 {
            return Some((t, false, false));
        }
        let x = t + k * p;
        let stored = if x < lo { -1 } else { i32::from(x > hi) };
        (stored == side(k)).then_some((x, true, stored == 0))
    };
    let (u, over_u, in_u) = moved(ParamAxis::U, at.x, fe.x_min(), fe.x_max())?;
    let (v, over_v, in_v) = moved(ParamAxis::V, at.y, fe.y_min(), fe.y_max())?;
    Some(Copied {
        at: Point2::new(u, v),
        moved: over_u || over_v,
        inside: in_u && in_v,
    })
}

/// How near the field side a point is taken as its own foot there ([`Out::foot_beside`]), over the bar.
const BESIDE: f64 = 1.0 / 64.0;

/// The margin of `at` inside `e`, as the pin's `PatchSide::margin` measures it: the least
/// distance to a side of the extent, each over the extent's width that way; below 0 past it.
fn trace_margin(at: Point2, e: &Extent2d) -> f64 {
    let (su, sv) = (e.x_max() - e.x_min(), e.y_max() - e.y_min());
    ((at.x - e.x_min()) / su)
        .min((e.x_max() - at.x) / su)
        .min((at.y - e.y_min()) / sv)
        .min((e.y_max() - at.y) / sv)
}

impl Out<'_> {
    /// Notes on the answer each debt this stage took on, beside what it owes already.
    fn owe(&self, traced: &mut Traced) {
        for (set, owed) in [
            (&self.margined, Owed::TraceMargin),
            (&self.unsettled, Owed::CornerPass),
        ] {
            if set.get().is_some() {
                traced.owe(owed);
            }
        }
    }

    /// The foot of `p`, a point of a difference form's zero set and so of the field side, by
    /// Newton from `near`, the foot of a point by it, and whether it is in the extent. `None`
    /// without a start, where Newton does not find a point of the field side within a small part of
    /// the bar, or finds one by the extent's rim, and on any other form. The caller searches the
    /// whole side then.
    ///
    /// perf: a foot is a dozen evaluations and not a search of the net; the searches were nine
    /// tenths of a join of two spindles.
    fn foot_beside(
        &self,
        p: Point3,
        near: Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point2, bool)>, SurfaceError> {
        let Some(from) = near.filter(|_| self.beside) else {
            return Ok(None);
        };
        let Some(at) = self.fs.point_near(p, from, budget, stop)? else {
            return Ok(None);
        };
        let Some(Copied { at, inside, .. }) = on_copy(self.fs, self.fe, at) else {
            return Ok(None);
        };
        // Measured at the parameter as it is stored, on whichever copy.
        let near = |q: Point2, d: f64| (self.fs.point(q) - p).length() <= d;
        if !near(at, BESIDE * self.bar) {
            return Ok(None);
        }
        Ok((inside || !near(self.fe.clamp_point(at), self.bar)).then_some((at, inside)))
    }

    fn place(
        &self,
        uv: Point2,
        err: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, SsiError> {
        self.place_near(uv, None, err, budget, stop)
    }

    /// [`Self::place`], on a difference form from the foot of `from`, a vertex by this one
    /// ([`Self::foot_beside`]); on any other form `from` is not read.
    fn place_from(
        &self,
        uv: Point2,
        from: Option<&Placed>,
        err: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, SsiError> {
        let near = from.filter(|_| self.beside).map(|v| v.q);
        self.place_near(uv, near, err, budget, stop)
    }

    /// [`Self::place`], a NURBS field side's foot searched from `near` first: a start for the
    /// search, which changes its work and not what it certifies ([`Surface::invert`]).
    fn place_near(
        &self,
        uv: Point2,
        near: Option<Point2>,
        err: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, SsiError> {
        let p = self.ns.point(uv);
        let refused = |e| no_foot(&e, p);
        let beside = self.foot_beside(p, near, budget, stop).map_err(refused)?;
        let (inv, gap) = if let Some((at, inside)) = beside {
            let point = self.fs.point(at);
            let foot = Foot {
                at,
                point,
                distance: (point - p).length(),
            };
            let inv = if inside {
                Inversion::Inside(foot)
            } else {
                Inversion::Outside(foot)
            };
            // The step to a near foot certifies no gap.
            (inv, None)
        } else if let Some((inv, gap)) = self
            .feet
            .invert_gapped(p, near, Some(self.fe), budget, stop)
            .map_err(refused)?
        {
            (inv, Some(gap))
        } else {
            let inv = self
                .feet
                .invert(p, near, Some(self.fe), budget, stop)
                .map_err(refused)?;
            (inv, None)
        };
        // How far the point is at least from the field side, by the search that found the foot: a
        // bound of the point's own, whichever copy its foot is named on (row PF10451).
        let apart = gap.map_or(0.0, |gap| {
            let off = inv.foot().distance;
            // The foot and its distance are evaluated, each to the rounding of the size.
            below(off - up(gap + self.cut + gamma(64) * p.max_dimension()))
        });
        // A net's foot comes on the net's own copy, the face may lie on another (row PF10451). A
        // moved foot is the point at its stored parameter, as far off as that is: far out, the sum's
        // rounding is a step on the surface.
        let inv = match inv {
            Inversion::Outside(f) => {
                let c = on_copy(self.fs, self.fe, f.at).ok_or_else(|| unresolved_at(p, 0.0))?;
                let f = if c.moved {
                    let point = self.fs.point(c.at);
                    Foot {
                        at: c.at,
                        point,
                        distance: (point - p).length(),
                    }
                } else {
                    f
                };
                if c.inside {
                    Inversion::Inside(f)
                } else {
                    Inversion::Outside(f)
                }
            }
            inside @ Inversion::Inside(_) => inside,
        };
        // A cone's implicit form has the other nappe too. The foot of a point there is the
        // apex, which the cone's extent may end at, so it reads as inside; it is not on the
        // surface (#24728).
        // A NURBS side ends at its domain, so the foot of a point past a side is on that
        // side and reads as inside, though the point is not on the surface: the field side's
        // implicit form goes on past the face's end, and so do the curves traced against it,
        // a valley floor's (PF1280) and a crossing's (PF1818) alike. The pin's inversion runs
        // on past the domain and its margin clips them there (`trace2d::point_at`).
        // Under the march's sampled arm, a foot just past an analytic field side's extent
        // is on the face as the pin reads it (`trace2d::Emit::point_at`): its margin in the
        // extent, as a share of the extent's width, is at least -1e-12. A rim the curve runs
        // along at rounding distance is then not crossed and re-entered at every vertex
        // whose foot wobbles across it (row PF3663, the stadium's spindle wall along a
        // cylinder's rim). The answer owes `Owed::TraceMargin`; the certified rule reads
        // only an inside foot as inside.
        let found = match &inv {
            Inversion::Inside(_) => true,
            Inversion::Outside(f) => {
                let taken = self.rule.samples()
                    && !matches!(self.fs, Surface::Nurbs(_))
                    && trace_margin(f.at, self.fe) >= -1e-12;
                if taken {
                    self.margined.get_or_init(|| ());
                }
                taken
            }
        } && !past_apex(self.fs, p, self.bar);
        let foot = inv.into_foot();
        let q = self.fe.clamp_point(foot.at);
        let node = self
            .nodes
            .iter()
            .any(|(f, out)| f.uv == uv && (self.fs.point(q) - p).length() <= *out);
        let past = if node {
            0
        } else if found {
            past_end(self.feet, p, foot.at, foot.point)
        } else {
            rim_sides(q, self.fe)
        };
        Ok(Placed {
            uv,
            p,
            q,
            inside: node || (found && past == 0),
            past,
            err,
            residual: if self.cut > 0.0 {
                up(foot.distance + self.cut)
            } else {
                foot.distance
            },
            apart,
        })
    }

    /// The side of the field side's extent, as a [`rim_sides`] bit, that every point of the
    /// net side over `uv` lies past as [`Out::place`] finds it: every evaluated point lies
    /// within its rounding of the net side's certified box there ([`Surface::box_over`]),
    /// and the feet's parameter of every point that near the box ([`Surface::foot_over`]) is
    /// beyond that side, so each point's foot inverts outside the extent and is clamped onto
    /// that side. A NURBS net side over a plane or a cylinder field side (PF2311), and any
    /// net side over a sector under half a turn of a cylinder, cone or torus ([`past_side`],
    /// PF5059: the foot of a point outside the sector is at its own angle, so outside it too);
    /// `None` elsewhere, and where no side is proved.
    ///
    /// The rounding is the pin's `evaluation_rounding` ([`point_rounding`]) at the box's
    /// largest coordinate, the pin's size for it: a point is a curve of the `v` degree
    /// evaluated over points each a curve of the `u` degree, so at degree `p_u + p_v + 2`,
    /// whose `gamma(16 (p_u + p_v + 4))` holds the two curves' factors `(1 + gamma(16 (p_u +
    /// 2))) (1 + gamma(16 (p_v + 2)))`.
    fn apart_over(&self, uv: Extent2d) -> Option<u8> {
        past_side(
            self.ns,
            self.fs,
            self.fe,
            self.sector,
            &self.ns.box_over(uv)?,
            0.0,
        )
    }

    /// Whether `v`, its foot no farther from a side of a NURBS field side than `v` is from
    /// the foot, is proved farther from that field side than the vertex's own bound
    /// ([`Placed::apart`]: a foot the search left poor proves nothing). The form's zero set holds the patch, and
    /// a point of it lies within that bound of `v`: farther from the patch than that, it is a
    /// point where the form has run on past the side, whatever way the offset from the foot
    /// leans ([`past_end`] reads that, and at a corner may find it a rounding off both sides,
    /// row PF7015). `v`'s bound is to hold for `v` itself, a chord's sag in it.
    fn beside(&self, v: &Placed) -> bool {
        matches!(self.fs, Surface::Nurbs(_))
            && v.apart > up(v.err + gamma(16) * v.p.max_dimension())
            && {
                let (e, q, foot) = (self.fe, v.q, self.fs.point(v.q));
                [
                    Point2::new(e.x_min(), q.y),
                    Point2::new(e.x_max(), q.y),
                    Point2::new(q.x, e.y_min()),
                    Point2::new(q.x, e.y_max()),
                ]
                .iter()
                .any(|s| (self.fs.point(*s) - foot).length() <= v.residual)
            }
    }

    /// The last inside point on the chord from `a` (inside) to `b` (outside), by
    /// bisection; its field uv clamped to the extent.
    ///
    /// The point keeps the chord's ends' bound plus its own distance from the chord (`QK3c`):
    /// the span from `a` to it lies within that distance of a part of the chord, which is
    /// within the ends' bound plus the sag, as the chord was. Its bound as the ends' plus the
    /// sag counted the sag twice once its span added the sag again (as the seam cut's did),
    /// which passed the bar by a rounding once the arcs were spaced to it (`QK3a`).
    ///
    /// It is then moved onto the intersection where Newton settles within the sag of the
    /// chord (`PF770`). Left on the chord it is off the curve by up to the sag, and where the
    /// cut falls just past a vertex that error over the short span turns the curve's slope
    /// there: a blend along the edge read the bent span as a fold.
    fn clip(
        &self,
        a: &Placed,
        b: &Placed,
        sag: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, SsiError> {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        let at = |x: f64| a.uv + (b.uv - a.uv) * x;
        let err = up(a.err.max(b.err) + sag);
        let mut best = *a;
        for _ in 0..CLIP_STEPS {
            let mid = 0.5 * (lo + hi);
            // perf: the foot is searched from the last inside point's, carried on along the
            // chord. On a thin skewed patch the search's own start stalled 2e-7 from the rim
            // and one foot took 1.3 million pieces (row PF7015).
            let ahead = if lo > 0.0 { mid / lo } else { 1.0 };
            let near = a.q + (best.q - a.q) * ahead;
            let p = self.place_near(at(mid), Some(near), err, budget, stop)?;
            if p.inside && !self.beside(&p) {
                lo = mid;
                best = p;
            } else {
                hi = mid;
            }
        }
        let off = |p: Point3| scx_num::line::distance_to_segment(p, a.p, b.p);
        if let Some(on) = self.on_rim(&best)
            && off(on.p) <= sag
        {
            best = on;
        }
        let reach = a.p.max_dimension().max(b.p.max_dimension());
        best.err = up(a.err.max(b.err) + up(off(best.p) + gamma(16) * reach)).min(err);
        Ok(best)
    }

    /// The point of the intersection by `from`, a point of the net side, on the side of the
    /// field side's extent that its foot is nearest: Newton on `S_net(uv) = S_field(q)`, that
    /// side's coordinate of `q` kept. `None` where Newton does not settle to rounding inside
    /// both extents.
    ///
    /// The side is read from `from`'s own foot: an outside point's foot on a closed surface
    /// may be clamped to the far side of the extent.
    fn on_rim(&self, from: &Placed) -> Option<Placed> {
        let e = self.fe;
        let (fixed, at) = [
            (0, e.x_min(), from.q.x),
            (0, e.x_max(), from.q.x),
            (1, e.y_min(), from.q.y),
            (1, e.y_max(), from.q.y),
        ]
        .into_iter()
        .min_by(|l, r| (l.1 - l.2).abs().total_cmp(&(r.1 - r.2).abs()))
        .map(|(fixed, at, _)| (fixed, at))?;
        let mut uv = from.uv;
        let mut q = from.q;
        if fixed == 0 {
            q.x = at;
        } else {
            q.y = at;
        }
        for _ in 0..RIM_STEPS {
            let (n, f) = (
                self.ns.jet::<1>(uv, [Approach::Above; 2]),
                self.fs.jet::<1>(q, [Approach::Above; 2]),
            );
            let (p, r) = (self.ns.point(uv), self.fs.point(q));
            let gap = r - p;
            if gap.length() <= SLIVER * f64::EPSILON * p.max_dimension().max(1.0) {
                return (self.ne.contains_point(uv, 0.0) && e.contains_point(q, 0.0)).then_some(
                    Placed {
                        uv,
                        p,
                        q,
                        residual: gap.length(),
                        apart: 0.0,
                        ..*from
                    },
                );
            }
            let (su, sv) = (n.get(1, 0)?, n.get(0, 1)?);
            let w = if fixed == 0 {
                f.get(0, 1)?
            } else {
                f.get(1, 0)?
            };
            // su du + sv dv - w dq = gap, by Cramer's rule.
            let det = su.dot(sv.cross(-w));
            let du = gap.dot(sv.cross(-w)) / det;
            let dv = su.dot(gap.cross(-w)) / det;
            let dq = su.dot(sv.cross(gap)) / det;
            if !(du.is_finite() && dv.is_finite() && dq.is_finite()) {
                return None;
            }
            uv = Point2::new(uv.x + du, uv.y + dv);
            if fixed == 0 {
                q.y += dq;
            } else {
                q.x += dq;
            }
        }
        None
    }
}

/// The side of `fe`, as a [`rim_sides`] bit, that the foot on `fs` of every point of the
/// net side `ns` in its certified box `b` ([`Surface::box_over`]) lies past by more than
/// `margin` ([`Out::apart_over`] at `margin` 0). Every evaluated point lies within its
/// rounding of `b`. For a NURBS net side that is the pin's `evaluation_rounding`
/// ([`point_rounding`]) at the box's largest coordinate, the pin's size for it: a point is a
/// curve of the `v` degree evaluated over points each a curve of the `u` degree, so at degree
/// `p_u + p_v + 2`, whose `gamma(16 (p_u + p_v + 4))` holds the two curves' factors `(1 +
/// gamma(16 (p_u + 2))) (1 + gamma(16 (p_v + 2)))`. For an analytic one (PF5059) it is
/// `gamma(16)` of that size, as [`past_end`] reads it. Over a plane's `u` and `v` and a
/// cylinder's height ([`Surface::foot_over`]) for a NURBS net side, and for any net side over
/// the angle about the axis of a cylinder, a cone or a torus whose face sweeps less than half
/// a turn ([`Surface::past_sector`]); `None` elsewhere, and where no side is proved.
///
/// Those foot parameters are a point's offset along a unit vector of the frame, so no point
/// of `fs` over `fe` is nearer a point than its foot parameter's distance past the side
/// (PF2419): past by more than the tolerance, every point of `b` is farther than the
/// tolerance from the face. The angle is not such an offset, but a sector under half a turn
/// lies on one side of the plane through the axis at each end of it, and a point at angle
/// `d` outside the sector and `rho` from the axis is `rho sin d` from that plane, so as far
/// from the face at least (PF5059). The pin has no such search (its validator runs no
/// face-face crossing check), so this is scx design on an scx-only path.
///
/// `sector` is `fs`'s over `fe` ([`Surface::sector`]), read once per trace: the face's own
/// box and its ends' angles do not change from box to box (row PF6106).
fn past_side(
    ns: &Surface,
    fs: &Surface,
    fe: &Extent2d,
    sector: Option<&Sector>,
    b: &Extent3d,
    margin: f64,
) -> Option<u8> {
    let size = largest(&[b.min(), b.max()]);
    let Surface::Nurbs(n) = ns else {
        // An analytic kind's point: a few products and sums of the frame and its cosine and
        // sine, well within `gamma(16)` of the size ([`past_end`] reads it so). Its squares
        // are read past the sector's angle only (PF5059): read past a plane's or a cylinder's
        // affine foot parameters too, the trace of a round on a kinked wall
        // (`kinked_wall_past_arc`) ends short and its edge kinks.
        return match ns {
            Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_) => sector.and_then(|s| s.past(b, gamma(16) * size, margin)),
            _ => None,
        };
    };
    let widen = point_rounding(n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 2, size);
    past_extent(fs, fe, sector, b, widen, margin)
}

/// The side of `fe`, as [`past_side`] gives it, that the foot on `fs` of every point within `widen`
/// of the box `b` on each coordinate lies past by more than `margin`, whatever surface the points are
/// on: read over a plane's `u` and `v`, a cylinder's height ([`Surface::foot_over`]) and a `sector`'s
/// angle; `None` elsewhere, and where no side is proved.
fn past_extent(
    fs: &Surface,
    fe: &Extent2d,
    sector: Option<&Sector>,
    b: &Extent3d,
    widen: f64,
    margin: f64,
) -> Option<u8> {
    let [u, v] = fs.foot_over(b, widen);
    let beyond = |f: Option<Ivl>, lo: f64, hi: f64, bits: [u8; 2]| match f {
        Some(f) if (Ivl::from(lo) - Ivl::from(f.hi)).lo > margin => Some(bits[0]),
        Some(f) if (Ivl::from(f.lo) - Ivl::from(hi)).lo > margin => Some(bits[1]),
        _ => None,
    };
    beyond(u, fe.x_min(), fe.x_max(), [1, 2])
        .or_else(|| beyond(v, fe.y_min(), fe.y_max(), [4, 8]))
        // An angle about the axis is no affine foot parameter: the side's half-plane bounds
        // it (PF5059, [`Surface::past_sector`]).
        .or_else(|| sector.and_then(|s| s.past(b, widen, margin)))
}

/// How many sides of the field side `fs`'s extent `fe` some point of the box `b` of the net
/// side `ns` may lie past by more than `margin`, as [`past_side`] reads the sides (its foot
/// parameters' four and its sector's two half-planes, each with the same widening): the box
/// reaches past those sides, so its parts may be dropped where the whole is not (row
/// PF5311). A choice of where to split, never a proof; 0 where [`past_side`] reads no side.
/// `sector` is `fs`'s over `fe`, as [`past_side`] takes it.
fn sides_reached(
    ns: &Surface,
    fs: &Surface,
    fe: &Extent2d,
    sector: Option<&Sector>,
    b: &Extent3d,
    margin: f64,
) -> u32 {
    let size = largest(&[b.min(), b.max()]);
    let Surface::Nurbs(n) = ns else {
        return match ns {
            Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_) => sector
                .map_or(0, |s| s.reaches(b, gamma(16) * size, margin))
                .count_ones(),
            _ => 0,
        };
    };
    let widen = point_rounding(n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 2, size);
    let [u, v] = fs.foot_over(b, widen);
    let reaches = |f: Option<Ivl>, lo: f64, hi: f64| {
        f.map_or(0, |f| {
            u32::from((Ivl::from(lo) - Ivl::from(f.lo)).hi > margin)
                + u32::from((Ivl::from(f.hi) - Ivl::from(hi)).hi > margin)
        })
    };
    reaches(u, fe.x_min(), fe.x_max())
        + reaches(v, fe.y_min(), fe.y_max())
        + sector
            .map_or(0, |s| s.reaches(b, widen, margin))
            .count_ones()
}

/// Whether `p` lies past the apex of the cone `fs`, on its other nappe's side, by more than
/// `bar`. Never for another surface. A cone reversed along its frame runs against the
/// frame's z, and one of negative slope down from its apex.
fn past_apex(fs: &Surface, p: Point3, bar: f64) -> bool {
    let Surface::Cone(c) = fs else {
        return false;
    };
    let h = (p - c.pole().point).dot(c.frame().z().as_vec()) * c.sense().sign();
    h * c.slope().signum() < -bar
}

/// The sides of the NURBS surface `fs`'s domain, as [`rim_sides`]' bits, that `p` lies past,
/// its foot on `fs` being `foot` at `q`: those `q` is on along whose outward tangent, or
/// square to which in the tangent plane, `p`'s offset from the foot is above its rounding, as
/// an analytic kind's foot, its closed form past any extent, reads as outside there by its
/// parameter alone. A point on a side, its foot there too (a crossing that runs along the
/// face's rim), is past only the sides it leaves. None for another kind.
///
/// The tangent alone misses a point beside a skewed patch (row PF7015): the nearest point's
/// offset is square to the side, so along the side's outward partial it is only the sine of
/// the partials' angle of itself, 0 to rounding where the two are nearly one direction. Square
/// to the side it is the offset's whole part in the tangent plane. At a corner of angle `a`
/// the offset lies between the two sides' outward squares, and the two partials between
/// those: one of the four is within 45 degrees of it.
fn past_end(fs: &Surface, p: Point3, q: Point2, foot: Point3) -> u8 {
    let Surface::Nurbs(n) = fs else {
        return 0;
    };
    let d = n.domain();
    let off = p - foot;
    let rounding = gamma(16) * p.max_dimension().max(foot.max_dimension());
    let sides = [
        (q.x <= d.x_min(), 0, -1.0),
        (q.x >= d.x_max(), 0, 1.0),
        (q.y <= d.y_min(), 1, -1.0),
        (q.y >= d.y_max(), 1, 1.0),
    ];
    let mut past = 0;
    for (bit, (on, axis, out)) in sides.into_iter().enumerate() {
        // A closed net runs on over its cut.
        let around = if axis == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        if !on || n.period(around).is_some() {
            continue;
        }
        // The one-sided partial from inside the domain.
        let toward = if out > 0.0 {
            Approach::Below
        } else {
            Approach::Above
        };
        let j = fs.jet::<1>(q, [toward; 2]);
        let (t, w) = if axis == 0 {
            (j.get(1, 0), j.get(0, 1))
        } else {
            (j.get(0, 1), j.get(1, 0))
        };
        let leaves = |t: Vec3| {
            t.normalized()
                .is_some_and(|t| off.dot(Vec3::from(t)) * out > rounding)
        };
        // The outward partial less its part along the side; none where rounding is all that
        // is left of it.
        let square = |t: Vec3| {
            let w = Vec3::from(w?.normalized()?);
            let c = t - w * t.dot(w);
            (c.length() > gamma(64) * t.length()).then_some(c)
        };
        if t.is_some_and(|t| leaves(t) || square(t).is_some_and(leaves)) {
            past |= 1 << bit;
        }
    }
    past
}

/// The sides of `fe` that `q` lies on, as bits: `u` low, `u` high, `v` low, `v` high.
fn rim_sides(q: Point2, fe: &Extent2d) -> u8 {
    u8::from(q.x <= fe.x_min())
        | (u8::from(q.x >= fe.x_max()) << 1)
        | (u8::from(q.y <= fe.y_min()) << 2)
        | (u8::from(q.y >= fe.y_max()) << 3)
}

/// How many points of a span through the extent of a field side that is no plane and no net are
/// tried for one inside it.
const CROSS_TRIES: usize = 63;

/// `placed` with an inside vertex added on each span that crosses the field side's extent
/// between two outside vertices (`QK3c`). Each span was read as changing sides at most
/// once, so a span whose ends both lie outside was dropped whole, though it may pass
/// through the extent: on difftest `sweeps/4683-cut-mirrored-loft-with-tilted-last-section#6`
/// a straight branch of two vertices, far past a plane face on both sides, lost the cut
/// across it. A span crosses where its ends lie past sides of the extent with none in common
/// ([`Placed::past`]): the clamped feet's segment then runs through the extent. A NURBS
/// field side's ends past its domain's ends, along the side between them, have that side's
/// feet but lie past only the ends (PF1818: a crossing along the face's rim). An end whose foot
/// is a corner of a net may lie past both sides there and the span cross the corner all the same:
/// it is searched too (row PF7608).
/// Over a plane or a net a point inside is searched by distance ([`nearest_cross`]). Over any
/// other kind its points are tried at dyadic places, coarsest first, until one is inside, and a
/// stretch between two of those places is missed (row PF7664).
/// The vertex found lies on the chord, so it keeps the chord's ends' bound plus the sag, as [`Out::clip`]'s
/// bisection points do, and the runs then clip either side of it as usual. A span with no
/// inside point found stays dropped, as before. Added work: none on a span with an end
/// inside or with its ends' feet on one side.
fn crossed(
    out: &Out<'_>,
    placed: Vec<Placed>,
    (sag, d2): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, SsiError> {
    let by_distance = matches!(out.fs, Surface::Plane(_) | Surface::Nurbs(_));
    let mut result: Vec<Placed> = Vec::with_capacity(placed.len());
    for v in placed {
        if let Some(a) = result.last().copied()
            && !a.inside
            && !v.inside
        {
            let (sa, sv) = (a.past, v.past);
            let apart = sa & sv == 0;
            let corner = by_distance && sa != sv && (sa | sv).count_ones() == 2;
            if sa != 0 && sv != 0 && (apart || corner) {
                let err = up(a.err.max(v.err) + sag);
                if let Some(p) = slab_cross(out, a, v, err, budget, stop)? {
                    result.push(p);
                    result.push(v);
                    continue;
                }
                if by_distance {
                    result.extend(nearest_cross(out, [a, v], err, d2, budget, stop)?);
                    result.push(v);
                    continue;
                }
                for k in 1..=CROSS_TRIES {
                    // 1/2, 1/4, 3/4, 1/8, ...: the k-th dyadic place, coarsest first.
                    let level = k.bit_width();
                    let den = 1_usize << level;
                    let num = 2 * (k - (den >> 1)) + 1;
                    #[expect(clippy::cast_precision_loss, reason = "small dyadic places")]
                    let t = num as f64 / den as f64;
                    let p =
                        out.place_from(a.uv + (v.uv - a.uv) * t, Some(&a), err, budget, stop)?;
                    if p.inside {
                        result.push(p);
                        break;
                    }
                }
            }
        }
        result.push(v);
    }
    Ok(result)
}

/// How far about the net side's point `p` lies from the exact one at its parameters, by the size
/// of `p`: what ends a search of a span, and proves nothing. A point near the origin summed from
/// terms far from it is off by their rounding, not its own ([`stray`] is a bound).
fn point_slack(ns: &Surface, p: Point3) -> f64 {
    let size = p.max_dimension();
    match ns {
        Surface::Nurbs(n) => {
            point_rounding(n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 2, size)
        }
        _ => gamma(64) * (1.0 + size),
    }
}

/// How far `s`'s point `p`, evaluated at `uv`, may lie from the exact one, proved: the box that
/// holds the exact one, from the stored control points or the kind's own numbers
/// ([`Surface::box_over`]). Infinite where there is none.
fn stray(s: &Surface, uv: Point2, p: Point3) -> f64 {
    let held = Extent2d::from_point(uv).and_then(|e| s.box_over(e));
    held.map_or(f64::INFINITY, |b| {
        let far = |lo: f64, hi: f64, x: f64| up((hi - x).abs().max((x - lo).abs()));
        let [x, y, z] = [
            far(b.x_min(), b.x_max(), p.x),
            far(b.y_min(), b.y_max(), p.y),
            far(b.z_min(), b.z_max(), p.z),
        ];
        up(up(x + y) + z)
    })
}

/// A point of the net side with how far it may lie from its exact place ([`stray`]).
type Strayed = (Placed, f64);

/// A vertex inside the face on the span between `ends`, both outside, over a plane or a net: the
/// stretch that may come nearest the face is halved until a point is inside or every stretch is
/// proved to miss it (row PF7608: a wall over the sharp corner of a net for 9e-6 mm of its 10).
///
/// A stretch from `x` to `y` is proved to miss the face in one of two ways. The net side strays
/// from the chord by [`chord_net`] at most, and each end from its exact place by [`stray`],
/// which both allow for. Where that is not bounded, no stretch from there is proved to miss.
///
/// - By distance: `x` and `y` are farther from the face, together, than the chord is long
///   ([`face_gap`], a proved lower bound).
/// - By a plane ([`clear_by`]): the plane through the foot of one of them, square to the way
///   there, has the whole face on one side and the stretch on the other. A line that runs along
///   a side of the face a little way off is far longer than it is distant, and is settled so at
///   once.
///
/// A stretch no longer than rounding (16 [`point_slack`]s) is not halved. Where its end is that
/// near the face it is a touch there, at its corner, and that end is the vertex (its run is one
/// point), but only where it is proved within that length, or the resolution, of both surfaces:
/// its error is no less than what is proved. The touch settles a stretch only where all of it, its straying and its way to the face
/// counted, is proved within the resolution of the vertex, one physical place; the vertex's error
/// is then no less than that. Whatever else is left open leaves the span
/// unsettled, with a touch found or without: a stretch not proved to miss after
/// [`Rule::corner_tries`] halvings, one whose parameters halve no further before it is that short,
/// one place not shown to be on the face, a second touch elsewhere. That part is taken to miss
/// the face, as before, and the answer owes [`Owed::CornerPass`], under either rule.
/// perf: a foot a halving, and two planes against the face's control points for a stretch that
/// distance leaves open.
///
/// # Errors
///
/// What [`Out::place`] gives.
fn nearest_cross(
    out: &Out<'_>,
    ends: [Placed; 2],
    err: f64,
    d2: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, SsiError> {
    let hull = face_hull(out.fs, out.fe);
    let hull = hull.as_deref();
    // Each point with how far it may lie from its exact place.
    let bounded = |v: Placed| (v, stray(out.ns, v.uv, v.p));
    let slack = |x: &Placed, y: &Placed| point_slack(out.ns, x.p).max(point_slack(out.ns, y.p));
    // The most a stretch may be long, its ends each `off` from their exact places at the most,
    // and with its straying.
    let long = |x: &Placed, y: &Placed, off: f64| {
        let way = (y.p - x.p).length();
        up(way * (1.0 + gamma(16)) + 2.0 * (chord_net(x.uv, y.uv, d2) + off))
    };
    // About how far a stretch reaches past the face: the farthest is halved first. `None` where it
    // is proved to hold no point of the face.
    let reach = |(x, rx): &Strayed, (y, ry): &Strayed| {
        let gaps = below(face_gap(out, hull, x) + face_gap(out, hull, y));
        let past = |off: f64| up(long(x, y, off) + 2.0 * off - gaps);
        let off = rx.max(*ry);
        let strays = up(chord_net(x.uv, y.uv, d2) + off);
        let missed = past(off) < 0.0
            || hull.is_some_and(|h| {
                [x, y]
                    .iter()
                    .any(|v| clear_by(h, out.fs.point(v.q), v.p, &[x.p, y.p]) > strays)
            });
        (!missed).then(|| past(slack(x, y)))
    };
    let mut touch: Option<Placed> = None;
    let mut unsettled = false;
    let mut open: Vec<(f64, [Strayed; 2])> = Vec::new();
    let ends = ends.map(bounded);
    open.extend(reach(&ends[0], &ends[1]).map(|r| (r, ends)));
    let mut tries = out.rule.corner_tries();
    while let Some(k) = (0..open.len()).max_by(|&i, &j| {
        let at = |k: usize| open.get(k).map_or(f64::NEG_INFINITY, |s| s.0);
        at(i).total_cmp(&at(j))
    }) {
        let (_, [bx, by]) = open.swap_remove(k);
        let ((x, rx), (y, ry)) = (bx, by);
        let near = 16.0 * slack(&x, &y);
        if long(&x, &y, slack(&x, &y)) <= near {
            let off = |v: &Placed| up((v.p - out.fs.point(v.q)).length());
            let (v, rv) = if off(&y) < off(&x) { by } else { bx };
            // How far at most the point lies from the face, and from both surfaces.
            let on = up(off(&v) + stray(out.fs, v.q, out.fs.point(v.q)));
            let own = up(rv + on);
            // A point not proved that near both is no vertex: its error would be untrue.
            if off(&v) > near || (touch.is_none() && own > near.max(out.floor)) {
                unsettled = true;
                continue;
            }
            let held = up(err + near.max(own));
            let t = touch.get_or_insert(Placed {
                inside: true,
                past: 0,
                err: held,
                ..v
            });
            // From the touch to the far end of the stretch, and from there to the face.
            let beside = up((v.p - t.p).length() * (1.0 + gamma(16)));
            let whole = up(up(beside + long(&x, &y, rx.max(ry))) + on);
            if whole <= out.floor {
                t.err = t.err.max(up(err + whole));
            } else {
                unsettled = true;
            }
            continue;
        }
        let m = x.uv + (y.uv - x.uv) * 0.5;
        if m == x.uv || m == y.uv {
            unsettled = true;
            continue;
        }
        if tries == 0 {
            unsettled = true;
            break;
        }
        tries -= 1;
        let p = out.place(m, err, budget, stop)?;
        if p.inside {
            return Ok(Some(p));
        }
        let p = bounded(p);
        open.extend(
            [[bx, p], [p, by]]
                .into_iter()
                .filter_map(|s| reach(&s[0], &s[1]).map(|r| (r, s))),
        );
    }
    if unsettled {
        out.unsettled.get_or_init(|| ());
    }
    Ok(touch)
}

/// A proved lower bound on the distance from the point `v.p` to the face, a plane's extent or a
/// net: a plane's, how far the plane through the foot parts them ([`clear_by`]: the foot is
/// evaluated, and only names the plane); a net's, [`Placed::apart`].
fn face_gap(out: &Out<'_>, hull: Option<&[[Ivl; 3]]>, v: &Placed) -> f64 {
    match (out.fs, hull) {
        (Surface::Plane(_), Some(h)) => clear_by(h, out.fs.point(v.q), v.p, &[v.p]),
        (Surface::Plane(_), None) => 0.0,
        _ => v.apart,
    }
}

/// Points, each held in a box, whose convex hull holds the face `fs` over `fe`: a net's control
/// points there, cut from its own at `fe`'s own ends with their errors ([`patches_within`]; past
/// the domain, on another copy of a closed net, those of the whole net), a plane's four corners
/// ([`Surface::box_over`]). `None` for any other kind and where they are not proved.
fn face_hull(fs: &Surface, fe: &Extent2d) -> Option<Vec<[Ivl; 3]>> {
    match fs {
        Surface::Plane(_) => {
            let (lo, hi) = (fe.min(), fe.max());
            [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
                .into_iter()
                .map(|q| {
                    let b = fs.box_over(Extent2d::from_point(q)?)?;
                    Some([
                        Ivl::new(b.x_min(), b.x_max()),
                        Ivl::new(b.y_min(), b.y_max()),
                        Ivl::new(b.z_min(), b.z_max()),
                    ])
                })
                .collect()
        }
        Surface::Nurbs(n) => {
            let points = |h: &Hull| h.points().to_vec();
            let Some(own) = patches_within(n, fe) else {
                let all = n.hulls()?;
                return Some((0..).map_while(|k| all.get(k)).flat_map(points).collect());
            };
            let mut held = Vec::new();
            for p in &own {
                held.extend(points(&Hull::of(p, 0.0)?));
            }
            Some(held)
        }
        _ => None,
    }
}

/// How far at least every one of `ends` lies past every point of `hull` ([`face_hull`]) along
/// the way from `foot` to `p`, 0 where they are not proved to: so far apart are the hull and the
/// chord of `ends`. The way is any direction, and proves what it proves; the rest is enclosed.
fn clear_by(hull: &[[Ivl; 3]], foot: Point3, p: Point3, ends: &[Point3]) -> f64 {
    let way = p - foot;
    let d = [way.x, way.y, way.z].map(Ivl::from);
    let o = [foot.x, foot.y, foot.z].map(Ivl::from);
    let dot = |q: [Ivl; 3]| d[0] * (q[0] - o[0]) + d[1] * (q[1] - o[1]) + d[2] * (q[2] - o[2]);
    let len = (d[0].square() + d[1].square() + d[2].square()).sqrt();
    let face = hull
        .iter()
        .map(|q| dot(*q).hi)
        .fold(f64::NEG_INFINITY, f64::max);
    let near = ends
        .iter()
        .map(|q| dot([q.x, q.y, q.z].map(Ivl::from)).lo)
        .fold(f64::INFINITY, f64::min);
    let by = Ivl::from(near) - Ivl::from(face);
    if len.lo > 0.0 && face.is_finite() && by.lo > 0.0 {
        below((by / len).lo)
    } else {
        0.0
    }
}

/// How many halvings [`slab_cross`] takes at most: past them the span's parameter is
/// below the rounding of its ends.
const SLAB_HALVINGS: usize = 64;

/// A vertex inside the field side's extent on the span from `a` to `b`, both outside, found
/// by bisection across a pair of the extent's opposite sides that the ends lie past, one
/// each (PF2112): the foot's coordinate across them runs from past one side to past the
/// other, so the span passes between them. Each point tried that lies past one of the two
/// sides replaces the end past that side; the first inside is the vertex. `None` where the
/// ends lie past no such pair, or a point tried is between the two sides but outside the
/// extent along the other axis, or past neither: the dyadic tries go on from there.
fn slab_cross(
    out: &Out<'_>,
    a: Placed,
    b: Placed,
    err: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, SsiError> {
    let opposite = |lo: u8, hi: u8| {
        (a.past & lo != 0 && b.past & hi != 0) || (a.past & hi != 0 && b.past & lo != 0)
    };
    let Some((lo, hi)) = [(1_u8, 2_u8), (4, 8)]
        .into_iter()
        .find(|&(lo, hi)| opposite(lo, hi))
    else {
        return Ok(None);
    };
    // `x` lies past `lo`'s side, `y` past `hi`'s.
    let (mut x, mut y) = if a.past & lo != 0 {
        (a.uv, b.uv)
    } else {
        (b.uv, a.uv)
    };
    for _ in 0..SLAB_HALVINGS {
        let m = x + (y - x) * 0.5;
        if m == x || m == y {
            return Ok(None);
        }
        let p = out.place_from(m, Some(&a), err, budget, stop)?;
        if p.inside {
            return Ok(Some(p));
        }
        if p.past & lo != 0 {
            x = m;
        } else if p.past & hi != 0 {
            y = m;
        } else {
            return Ok(None);
        }
    }
    Ok(None)
}

/// A run of placed vertices, how it starts and ends, and whether it closes on itself.
type Run = (Vec<Placed>, [Cut; 2], bool);

/// How many vertices [`placed_skipping`]'s first try spans. A span proved apart doubles the
/// next try; one not proved halves it, down to [`SKIP_LEAST`]. Work only, as [`SKIP_LEAST`]:
/// neither decides an answer, only how many vertices are placed (PF2311).
const SKIP_FIRST: usize = 64;

/// The fewest vertices a try spans: one box of a NURBS net piece costs about as much as
/// placing a dozen vertices (PF2311, measured on 443), so a shorter span saves nothing.
/// Below it the tries pause for as many outside vertices as the last pause, doubled, so a
/// chain that keeps near the extent pays a few boxes, not one per span.
const SKIP_LEAST: usize = 16;

/// Each vertex of `chain` placed ([`Out::place`]), except the inner vertices of stretches
/// whose net side lies past a side of the field side's extent ([`Out::apart_over`], PF2311).
///
/// Every point of such a stretch places outside, past that side: its vertices and every
/// point [`crossed`] or [`Out::clip`] would place between two of them, all on the net side
/// over the stretch's uv hull. So the inner vertices take no part in any run, and their
/// spans, each with both ends past that side, give [`crossed`] nothing to try. The
/// stretch's two end vertices are placed as before: a run that leaves or enters the extent
/// next to it is clipped against the same vertex, and the span between the two ends, both
/// past that side, gives [`crossed`] nothing to try either. The runs are those of placing
/// every vertex, bit for bit; what is skipped is the net point and the foot of each inner
/// vertex. A try starts at an outside vertex past a side; it costs one box, charged as one
/// unit, and decides only the work, never the answer.
fn placed_skipping(
    out: &Out<'_>,
    chain: &Chain,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, SsiError> {
    let verts = &chain.verts;
    let mut placed = Vec::with_capacity(verts.len());
    let (mut span, mut pause, mut wait) = (SKIP_FIRST, SKIP_LEAST, 0_usize);
    let mut k = 0;
    while let Some(&(uv, err)) = verts.get(k) {
        budget.charge(1)?;
        stop.check()?;
        let v = out.place_from(uv, placed.last(), err, budget, stop)?;
        placed.push(v);
        let first = k;
        k += 1;
        if v.inside || v.past == 0 {
            continue;
        }
        if wait > 0 {
            wait -= 1;
            continue;
        }
        let last = (first + span).min(verts.len().saturating_sub(1));
        if last < first + 2 {
            continue;
        }
        let Some(stretch) = verts.get(first..=last) else {
            continue;
        };
        budget.charge(1)?;
        let side =
            Extent2d::hull(stretch.iter().map(|&(uv, _)| uv)).and_then(|b| out.apart_over(b));
        if side.is_some_and(|s| v.past & s != 0) {
            // The inner vertices are left out; `last` is placed next.
            k = last;
            span = span.saturating_mul(2);
            pause = SKIP_LEAST;
        } else if span > SKIP_LEAST {
            span /= 2;
        } else {
            wait = pause;
            pause = pause.saturating_mul(2);
        }
    }
    Ok(placed)
}

/// The pieces of a chain inside the field side's extent, cut at its seams: each a run of
/// placed vertices and how it starts and ends.
fn runs(
    out: &Out<'_>,
    chain: &Chain,
    knot: Option<usize>,
    nodes: &mut Vec<Node>,
    crossings: &mut BTreeMap<usize, usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, SsiError> {
    let placed = placed_skipping(out, chain, budget, stop)?;
    runs_from(out, chain, knot, placed, nodes, crossings, budget, stop)
}

/// [`runs`] of `chain`'s vertices as placed: every vertex, or every one but the inner
/// vertices of stretches proved past a side ([`placed_skipping`]), which give the same runs.
#[allow(clippy::too_many_arguments)]
fn runs_from(
    out: &Out<'_>,
    chain: &Chain,
    knot: Option<usize>,
    placed: Vec<Placed>,
    nodes: &mut Vec<Node>,
    crossings: &mut BTreeMap<usize, usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, SsiError> {
    let mut placed = crossed(out, placed, (chain.sag, chain.d2), budget, stop)?;
    let closed = chain.ends.is_none();
    // A loop with a vertex outside is read from that vertex, as an open chain.
    if closed && let Some(k) = placed.iter().position(|v| !v.inside) {
        placed.rotate_left(k);
        if let Some(&first) = placed.first() {
            placed.push(first);
        }
    }
    reach_poles(out.fs, out.fe, out.bar.min(out.tol), &mut placed);
    if !closed {
        ends_at_poles(out.fs, out.fe, out.bar, &mut placed);
    }
    let all_inside = placed.iter().all(|v| v.inside);
    let ends = chain.ends.unwrap_or([Open::Loose; 2]);
    // The crossing node an end is at, numbered on first sight. Every end at it lies within the
    // coincidence of its point: a caller joins the ends there by place, and one further off
    // ends on nothing (row PF4788, module docs, "Ends at a node"), so it is refused.
    let mut node_at = |end: Option<&Open>, v: &Placed| -> Result<Option<Cut>, SsiError> {
        let Some(&Open::Node(r)) = end else {
            return Ok(None);
        };
        let n = *crossings.entry(r).or_insert_with(|| {
            nodes.push(Node {
                point: v.p,
                uv: if out.nside == 0 {
                    [v.uv, v.q]
                } else {
                    [v.q, v.uv]
                },
                kind: NodeKind::Crossing,
                owed: None,
            });
            nodes.len() - 1
        });
        let off = nodes.get(n).map_or(0.0, |x| x.point.distance(v.p));
        if off > out.tol {
            return Err(unresolved_at(v.p, off));
        }
        Ok(Some(Cut::Node(n)))
    };
    // Runs of inside vertices, clipped at each transition.
    let mut pieces: Vec<(Vec<Placed>, [Cut; 2])> = Vec::new();
    if closed && all_inside {
        pieces.push((placed.clone(), [Cut::RimField; 2]));
    } else {
        let mut cur: Vec<Placed> = Vec::new();
        let mut start = Cut::RimField;
        for (k, v) in placed.iter().enumerate() {
            if v.inside {
                if cur.is_empty() {
                    if k == 0 {
                        if ends.first() == Some(&Open::Loose) && !closed {
                            return Err(unresolved_at(v.p, 0.0));
                        }
                        start = node_at(ends.first(), v)?.unwrap_or(Cut::RimNet);
                    } else if let Some(prev) = placed.get(k - 1) {
                        cur.push(out.clip(v, prev, chain.sag, budget, stop)?);
                        start = Cut::RimField;
                    }
                }
                cur.push(*v);
            } else if !cur.is_empty() {
                if let Some(last) = cur.last().copied() {
                    cur.push(out.clip(&last, v, chain.sag, budget, stop)?);
                }
                pieces.push((std::mem::take(&mut cur), [start, Cut::RimField]));
            }
        }
        if !cur.is_empty() {
            if ends.last() == Some(&Open::Loose) && !closed {
                let at = cur.last().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p);
                return Err(unresolved_at(at, 0.0));
            }
            let end = match cur.last() {
                Some(v) => node_at(ends.last(), v)?,
                None => None,
            }
            .unwrap_or(Cut::RimNet);
            pieces.push((cur, [start, end]));
        }
    }
    // Seams.
    let periods = periods(out.fs, out.fe, out.bar);
    let mut result = Vec::new();
    for (vs, ends) in pieces {
        // Inside a node ([`node_arms`]) a run is no branch, and which side of a seam its vertices are
        // on tells nothing.
        let within = |(f, r): &(Fold, f64)| vs.iter().all(|v| (v.p - f.p).length() <= *r);
        if out.nodes.iter().any(within) {
            continue;
        }
        let mut vs = past_poles(out, vs, periods, chain.sag, budget, stop)?;
        // The chains at a knot line's fork (row PF2444), and those at a node of a difference form:
        // a seam through the node leaves its foot on either side, and the arm is on one (PF7135).
        if chain.ends.is_some_and(|e| {
            knot.is_some_and(|k| e.contains(&Open::Node(k)))
                || !out.nodes.is_empty() && e.iter().any(|x| matches!(x, Open::Node(_)))
        }) {
            on_seam_sides(out, &mut vs, periods);
        }
        let mut jumps = seam_jumps(out, &vs, periods, chain.sag);
        // A loop's closing pair (its last vertex to its first) is one of its chords too: a
        // loop the trace started just past a seam crosses it there alone (PF2135: a bore's
        // rim started 1.9e-4 past the bore's seam, uncut, so the proof's thirds across that
        // chord were guessed a whole period apart, and the run went to the dense fallback,
        // which missed the bar).
        if closed
            && all_inside
            && let (Some(&l), Some(&f)) = (vs.last(), vs.first())
            && !seam_jumps(out, &[l, f], periods, chain.sag).is_empty()
        {
            jumps.push(vs.len() - 1);
        }
        if jumps.is_empty() {
            result.push((vs, ends, closed && all_inside));
            continue;
        }
        if closed && all_inside {
            // Read the loop from its first seam: drop the repeated end.
            let first = jumps.first().copied().unwrap_or(0);
            vs.rotate_left(first + 1);
            if let Some(&f) = vs.first() {
                vs.push(f);
            }
        }
        let jumps = seam_jumps(out, &vs, periods, chain.sag);
        let mut cur: Vec<Placed> = Vec::new();
        let mut start = ends.first().copied().unwrap_or(Cut::RimField);
        let mut first_seam = None;
        for (k, v) in vs.iter().enumerate() {
            cur.push(*v);
            if jumps.contains(&k)
                && let Some(next) = vs.get(k + 1)
            {
                let (end_v, start_v, kind, turn) = seam_cut(out, v, next, periods, chain.sag)?;
                let node = nodes.len();
                let uvs = if out.nside == 0 {
                    [end_v.uv, end_v.q]
                } else {
                    [end_v.q, end_v.uv]
                };
                nodes.push(Node {
                    point: end_v.p,
                    uv: uvs,
                    kind,
                    owed: None,
                });
                let seam = Cut::Seam(node, turn);
                first_seam.get_or_insert(seam);
                cur.push(end_v);
                result.push((std::mem::take(&mut cur), [start, seam], false));
                cur.push(start_v);
                start = seam;
            }
        }
        if !cur.is_empty() {
            let end = if closed && all_inside {
                first_seam.unwrap_or(Cut::RimField)
            } else {
                ends.last().copied().unwrap_or(Cut::RimField)
            };
            if closed
                && all_inside
                && let Some(f) = result.first_mut()
                && f.1.first().is_some_and(|c| matches!(c, Cut::RimField))
            {
                // The loop's first piece starts where the last ends: join them.
                let mut joined = std::mem::take(&mut cur);
                joined.extend(f.0.iter().skip(1).copied());
                f.0 = joined;
                f.1 = [start, f.1.last().copied().unwrap_or(end)];
            } else {
                result.push((cur, [start, end], false));
            }
        }
    }
    Ok(result)
}

/// A crossing run cut off by the field side's extent that grazes one of its sides and lies
/// within the coincidence `tol` of one point, as a touch there (row PF2111, the depth rule:
/// 04 R73 Q3, a contact within the coincidence is a touch). Where a curve runs tangent to the
/// extent's side and meets it at one point, the run inside is where its feet round to inside,
/// `sqrt(eps)` of the curve's radius long either way, not a curve. Every vertex lies within
/// its bound of the intersection and every chord within the sag, so every point of the true
/// piece lies within the vertices' box's diagonal, the largest bound and the sag of the middle
/// vertex; when that sum is within `tol`, the piece is within the coincidence of that vertex.
///
/// A graze is told from a short real crossing by the side function, not by the run's length
/// (PF2280): the run must end on the field side's rim on one side only ([`rim_side`]), and no
/// vertex of it may lie inside that side by more than its own bound ([`off_side`]). A run cut
/// at two sides clips the extent's corner; a run with a vertex provably inside crosses the
/// side (the side function is zero at the cut and changes sign across it); either is a curve
/// the neighbours' pieces end on, kept as a crossing however short: a branch, or where it lies
/// within the resolution and the coincidence of one point, that point, where the neighbours'
/// pieces meet: a touch there ([`at_corner`], PF2324, PF2114 Q1), never a branch.
///
/// `None` for a closed run, a run ending at a node or a seam, a run with no end on the field
/// side's rim, a crossing, or a longer one.
fn rim_touch(
    out: &Out<'_>,
    run: &[Placed],
    cuts: [Cut; 2],
    closed: bool,
    sag: f64,
    tol: f64,
) -> Option<Touch> {
    if closed
        || !cuts
            .iter()
            .all(|c| matches!(c, Cut::RimNet | Cut::RimField))
        || !cuts.iter().any(|c| matches!(c, Cut::RimField))
    {
        return None;
    }
    if !at_one_point(run, sag, tol) {
        return None;
    }
    let mut sides = cuts
        .iter()
        .zip([run.first()?, run.last()?])
        .filter(|(c, _)| matches!(c, Cut::RimField))
        .map(|(_, v)| rim_side(v.q, out.fe));
    let side = sides.next()?;
    if sides.any(|s| s != side) || run.iter().any(|v| off_side(out, v, side)) {
        return None;
    }
    middle(out, run, tol)
}

/// The run's middle vertex as a point of the answer ([`rim_touch`], [`at_corner`]); none where
/// its foot on the field side is past the coincidence `tol`, as for any touch (PF7015).
fn middle(out: &Out<'_>, run: &[Placed], tol: f64) -> Option<Touch> {
    let mid = run.get(run.len() / 2).filter(|v| v.residual <= tol)?;
    Some(Touch {
        point: mid.p,
        uv: if out.nside == 0 {
            [mid.uv, mid.q]
        } else {
            [mid.q, mid.uv]
        },
    })
}

/// What stands for a crossing run `run` that [`prepared`] leaves no length, where it is open and cut
/// by the extents' rims alone (row PF8496): it is no curve, but the surfaces meet there. A touch, by
/// the readings a run is asked first ([`rim_touch`], [`at_corner`]) with their own limits, but with
/// the sag of the run's own steps under the second partial `d2`: its chain's is a whole chord's.
/// That it has no length says only that its vertices lie within rounding of one another at the size
/// of their coordinates, which may be past the coincidence `tol` (t2 1278M). `None` for any other
/// run, and for one with no vertex within `tol` of the field side, as for any touch.
///
/// # Errors
///
/// [`SsiError::Unresolved`] where the vertices' spread, their bounds and the sag together are more
/// than one point stands for.
fn no_length(
    out: &Out<'_>,
    run: &[Placed],
    cuts: [Cut; 2],
    closed: bool,
    d2: f64,
    tol: f64,
) -> Result<Option<Touch>, SsiError> {
    let rims = cuts
        .iter()
        .all(|c| matches!(c, Cut::RimNet | Cut::RimField));
    let Some(near) = run.iter().find(|v| v.residual <= tol) else {
        return Ok(None);
    };
    if closed || !rims {
        return Ok(None);
    }
    let step = run.windows(2).fold(0.0_f64, |m, w| match w {
        [p, q] => m.max(up((q.uv.x - p.uv.x).abs() + (q.uv.y - p.uv.y).abs())),
        _ => m,
    });
    let sag = up(up(0.125 * step * step) * d2);
    rim_touch(out, run, cuts, closed, sag, tol)
        .or_else(|| {
            at_corner(run, cuts, closed, sag, out.floor, tol)
                .then(|| middle(out, run, tol))
                .flatten()
        })
        .map(Some)
        .ok_or_else(|| {
            let spread = Extent3d::hull(run.iter().map(|v| v.p)).map_or(0.0, |h| diagonal(&h));
            unresolved_at(near.p, up(spread + sag))
        })
}

/// Whether every point of the true piece a run `run` (vertices, chords within `sag`) stands
/// for lies within the coincidence `tol` of one point: every vertex lies within its bound of
/// the intersection and every chord within the sag, so the piece lies within the vertices'
/// box's diagonal, the largest bound and the sag of any of its vertices ([`rim_touch`],
/// [`at_corner`]).
fn at_one_point(run: &[Placed], sag: f64, tol: f64) -> bool {
    let reach = run.iter().map(|v| v.err).fold(0.0_f64, f64::max);
    let Some(hull) = Extent3d::hull(run.iter().map(|v| v.p)) else {
        return false;
    };
    let span = up(up(diagonal(&hull) + reach) + sag);
    span <= tol
}

/// Whether the crossing run `run`, open and cut at its ends by the extents' rims or a seam
/// (never at a crossing node), is one point (row PF2324): its true piece lies within both the
/// resolution `res` and the coincidence `tol` of one point ([`at_one_point`]). Within the
/// resolution the march gives it no length (its `branch`: points within the resolution are
/// one point), so it cannot be written as the march writes a branch; within the coincidence
/// the pieces of the face pairs beside it, which end at its two ends, end at one point, and
/// the Boolean makes them one vertex, as the pin makes one proto vertex of two points within
/// the larger of their tolerances (`find_proto_vertex_within`, docs/booleans.md "One point or
/// two") and so no edge of the piece between them. The depth rule (04 R73 Q3): topology is
/// claimed up to the coincidence. On the crease trim's 18823 cases a W loft's corner line passes
/// 5.6e-9 from where the curve leaves B's face, at a resolution of 1e-5: before, the dense
/// cubic wrote that run after the march's refusal (PF1216). The run is written as a touch at
/// its middle vertex (PF2114 Q1, ruled 12-09): an empty answer there would claim the surfaces
/// do not meet near the corner, a false proof (PF1073).
///
/// A crossing past the resolution, however short against the coincidence, stays a branch
/// the march proves (PF2280, PF2290: a corner clip 2.8e-7 long at a resolution of 1e-9). A
/// grazing run within the coincidence is [`rim_touch`]'s, asked first: a touch there.
fn at_corner(run: &[Placed], cuts: [Cut; 2], closed: bool, sag: f64, res: f64, tol: f64) -> bool {
    !closed
        && !cuts.iter().any(|c| matches!(c, Cut::Node(_)))
        && at_one_point(run, sag, res.min(tol))
}

/// The side of the field side's extent `fe` that `q` is nearest in its parameter: 0 and 1
/// its `u` sides (least, greatest), 2 and 3 its `v` sides, as [`Out::on_rim`] reads it.
fn rim_side(q: Point2, fe: &Extent2d) -> usize {
    [
        (q.x - fe.x_min()).abs(),
        (fe.x_max() - q.x).abs(),
        (q.y - fe.y_min()).abs(),
        (fe.y_max() - q.y).abs(),
    ]
    .into_iter()
    .enumerate()
    .min_by(|a, b| a.1.total_cmp(&b.1))
    .map_or(0, |(k, _)| k)
}

/// Whether the vertex `v` lies inside the field side's extent, away from its side `side`
/// ([`rim_side`]'s numbering), by more than its bound: the side function there is positive,
/// beyond doubt. The distance is the foot's parameter gap to the side times the part of the
/// across partial normal to the side's (the distance to the side's tangent line, to first
/// order in that gap, which on a run within the coincidence is below the rounding of the
/// bound it is compared with); the bound is the vertex's own (its distance to the
/// intersection, its foot's residual) plus the rounding of its coordinates.
fn off_side(out: &Out<'_>, v: &Placed, side: usize) -> bool {
    let e = out.fe;
    let (u_side, at, toward) = match side {
        0 => (true, e.x_min(), Approach::Above),
        1 => (true, e.x_max(), Approach::Below),
        2 => (false, e.y_min(), Approach::Above),
        _ => (false, e.y_max(), Approach::Below),
    };
    let j = out.fs.jet::<1>(v.q, [toward; 2]);
    let (du, dv) = (j.get(1, 0), j.get(0, 1));
    let (Some(across), Some(along)) = (if u_side { (du, dv) } else { (dv, du) }) else {
        return false;
    };
    let aa = along.dot(along);
    let normal = if aa > 0.0 {
        across - along * (across.dot(along) / aa)
    } else {
        across
    };
    let gap = (if u_side { v.q.x } else { v.q.y } - at).abs() * normal.length();
    let rounding = gamma(16) * v.p.max_dimension().max(1.0);
    gap > up(up(v.err + v.residual) + rounding)
}

/// The field side's periods: its domain's, or, for a NURBS side (a fitted form's) whose
/// extent closes on itself across a parameter (its two sides there meet within `tol` at 7
/// points, as a NURBS image of a whole cylinder's), that extent's width. The seam cuts then
/// fall on the extent's sides, as they do on an analytic side's domain.
pub(super) fn periods(fs: &Surface, fe: &Extent2d, tol: f64) -> [Option<f64>; 2] {
    let d = fs.domain();
    let nurbs = matches!(fs, Surface::Nurbs(_));
    let (u0, u1, v0, v1) = (fe.x_min(), fe.x_max(), fe.y_min(), fe.y_max());
    let meets = |a: &dyn Fn(f64) -> Point2, b: &dyn Fn(f64) -> Point2| {
        (0..=6).all(|i| {
            let t = f64::from(i) / 6.0;
            fs.point(a(t)).distance(fs.point(b(t))) <= tol
        })
    };
    let across_u = || {
        meets(&|t| Point2::new(u0, lerp(v0, v1, t)), &|t| {
            Point2::new(u1, lerp(v0, v1, t))
        })
    };
    let across_v = || {
        meets(&|t| Point2::new(lerp(u0, u1, t), v0), &|t| {
            Point2::new(lerp(u0, u1, t), v1)
        })
    };
    [
        d.u.period()
            .or_else(|| (nurbs && across_u()).then_some(u1 - u0)),
        d.v.period()
            .or_else(|| (nurbs && across_v()).then_some(v1 - v0)),
    ]
}

/// Puts each run of vertices that lie on a seam of the field side within their bounds (not
/// [`off_side`] of the extent's side there, the extent one period wide) on the side of the
/// seam their nearest vertex off it takes, the one before them first, a period away where
/// the foot was found on the other (row PF2444: the tangent of `offset_tube_flare` lies along
/// the cylinder's seam, and its feet fell on either side of it by their rounding, so every
/// other chord was cut there as a seam crossing, 533 branches for the pin's one). Asked for
/// the chains of a knot line's fork ([`knot_fork`]) and those that end at a node of a difference
/// form ([`node_arms`]) only; other chains along a seam keep their cuts there, as before. A run all on the seam keeps its first
/// vertex's side. A crossing of the seam keeps its jump: its vertices either side of the seam
/// lie off it.
fn on_seam_sides(out: &Out<'_>, vs: &mut [Placed], periods: [Option<f64>; 2]) {
    let e = out.fe;
    for (k, p) in periods.into_iter().enumerate() {
        let Some(p) = p else { continue };
        let (lo, hi) = if k == 0 {
            (e.x_min(), e.x_max())
        } else {
            (e.y_min(), e.y_max())
        };
        if (hi - lo - p).abs() > gamma(4) * p.max(hi.abs()) {
            continue;
        }
        let x = |v: &Placed| if k == 0 { v.q.x } else { v.q.y };
        // The seam side a vertex lies on within its bound: 0 low, 1 high.
        let on = |v: &Placed| -> Option<usize> {
            let side = usize::from((x(v) - lo).abs() > (hi - x(v)).abs());
            (!off_side(out, v, 2 * k + side)).then_some(side)
        };
        let seam: Vec<Option<usize>> = vs.iter().map(on).collect();
        // The side each vertex off the seam sets: the low half of the extent or the high.
        let half = |v: &Placed| usize::from(x(v) > 0.5 * (lo + hi));
        let n = vs.len();
        let mut i = 0;
        while i < n {
            if seam.get(i).copied().flatten().is_none() {
                i += 1;
                continue;
            }
            let mut j = i;
            while j < n && seam.get(j).copied().flatten().is_some() {
                j += 1;
            }
            let want = i
                .checked_sub(1)
                .and_then(|b| vs.get(b))
                .or_else(|| vs.get(j))
                .map(half)
                .or_else(|| seam.get(i).copied().flatten());
            if let Some(want) = want {
                for v in vs.get_mut(i..j).into_iter().flatten() {
                    let (Some(side), c) = (on(v), if k == 0 { &mut v.q.x } else { &mut v.q.y })
                    else {
                        continue;
                    };
                    // A period away, kept in the extent: a foot a rounding inside the far
                    // side lands a rounding past this one, which is the seam itself.
                    if side != want {
                        *c = (*c + if want == 1 { p } else { -p }).clamp(lo, hi);
                    }
                }
            }
            i = j;
        }
    }
}

/// The indices `k` where the field uv jumps by more than half a period from vertex `k` to
/// `k + 1`.
fn seam_jumps(out: &Out<'_>, vs: &[Placed], periods: [Option<f64>; 2], sag: f64) -> Vec<usize> {
    let [pu, pv] = periods;
    vs.windows(2)
        .enumerate()
        .filter(|(_, w)| {
            matches!(w, [a, b] if pu.is_some_and(|p| (b.q.x - a.q.x).abs() > 0.5 * p)
                || pv.is_some_and(|p| (b.q.y - a.q.y).abs() > 0.5 * p)
                || pole_on(out, a, b, periods, sag).is_some())
        })
        .map(|(k, _)| k)
        .collect()
}

/// Whether the net side's `side` of its extent `ne` is one of its kind's pole lines (a
/// cone's apex, a sphere's pole: [`Surface::pole_lines`]), so that its net's row there is
/// one point in space, as a NURBS net's collapsed side is ([`Surface::collapsed_side`]).
/// Only the extent's `v` bounds can be: the pole lines are iso lines of `v`. The bound is
/// the pole's own `v`, bit for bit: an extent of a face that runs to its apex is cut back
/// to it ([`scx_surface::one_period`]).
fn pole_side(ns: &Surface, ne: &Extent2d, side: Boundary) -> bool {
    let bound = match side {
        Boundary::VMin => ne.y_min(),
        Boundary::VMax => ne.y_max(),
        Boundary::UMin | Boundary::UMax => return false,
    };
    ns.pole_lines().into_iter().flatten().any(|p| p.v == bound)
}

/// The field side's poles and apexes: where an iso line of `u` collapses to one point.
fn field_poles(fs: &Surface) -> Vec<Pole> {
    match fs {
        Surface::Sphere(s) => s.poles().to_vec(),
        Surface::Cone(c) => vec![c.pole()],
        Surface::Torus(t) => t.pole().into_iter().collect(),
        _ => Vec::new(),
    }
}

/// The copy of a pole's `v` in the extent `fe` nearest `near`: on a side periodic in `v` (a
/// horn torus) the extent may hold the pole a whole period from [`Pole::v`], or at both its
/// ends. `None` where it holds none.
fn pole_v(pole: &Pole, near: f64, period: Option<f64>, fe: &Extent2d) -> Option<f64> {
    let copies = match period {
        Some(p) => {
            let k = ((near - pole.v) / p).round();
            [k - 1.0, k, k + 1.0].map(|k| pole.v + k * p)
        }
        None => [pole.v; 3],
    };
    copies
        .into_iter()
        .filter(|v| (fe.y_min()..=fe.y_max()).contains(v))
        .min_by(|a, b| (a - near).abs().total_cmp(&(b - near).abs()))
}

/// Widens the bound of each vertex whose foot is a pole of the field side to the foot's distance.
/// There every `u` names one point, so the foot's `u` is only what the search fell on, and whether
/// the chord is cut at the pole is read off the bound ([`ends_at_poles`], [`pole_on`]). A run along
/// a net's side is bounded across that side alone, by nothing where the side is a ruling, though
/// it ends `4e-13` past the apex: it kept a `u` a quarter turn off, and its image was then as far
/// off as the ruling is long (row PF9329).
///
/// A foot is the pole where its `v` is, within the rounding of `v` itself: that has no part of
/// where the surface stands in the world. A foot told from the pole, however near, keeps its bound
/// and its own `u`, for a wider one would cut its ruling where it does not end. So does one whose
/// distance, its rounding included, is past `tol`: `2^34` away the rounding of a place alone is
/// `3e-5`, and no such place is shown to be at the pole.
fn reach_poles(fs: &Surface, fe: &Extent2d, tol: f64, vs: &mut [Placed]) {
    let poles = field_poles(fs);
    if poles.is_empty() {
        return;
    }
    let [_, pv] = periods(fs, fe, tol);
    for v in vs {
        let at_pole = |pole: &Pole| {
            let off = v.q.y - pole.v;
            let off = pv.map_or(off, |p| off - p * (off / p).round());
            off.abs() <= up(gamma(16) * v.q.y.abs().max(pole.v.abs()).max(1.0))
        };
        if poles.iter().any(at_pole) {
            let off = foot_off(fs, v.q, v.p);
            if off <= tol {
                v.err = v.err.max(off);
            }
        }
    }
}

/// Gives the end vertices of an open chain that lie on a pole of the field side within their
/// bounds the `u` of the nearest vertex off it, at the pole's `v` ([`pole_v`]; row PF8326). Every
/// `u` is the pole's, and the foot search returns the one its rounding falls on: a section that
/// ended on a ball's pole there turned `0.015` of a period over its last chord, `3e-5` off the
/// ball. The residual covers the foot so given. An end is left as it is where the extent holds no
/// copy of the pole, where the pole is past its bound and only the rounding of its place, more than
/// `bar` with its distance, would reach it (row PF9329), and where its foot is more than an eighth
/// of a period off: that is [`seam_cut`]'s, which cuts the branch at the pole and names the node the
/// proof reads. A vertex where the chain runs on through a pole keeps its foot's `u`: the branch is
/// cut there, each side with its own.
fn ends_at_poles(fs: &Surface, fe: &Extent2d, bar: f64, vs: &mut [Placed]) {
    let poles = field_poles(fs);
    if poles.is_empty() {
        return;
    }
    let on = |v: &Placed| {
        let rounding = gamma(16) * v.p.max_dimension().max(1.0);
        poles.iter().find(|pole| {
            let off = up((v.p - pole.point).length());
            off <= v.err || off <= up(v.err + rounding) && up(off + rounding) <= bar
        })
    };
    let [pu, pv] = periods(fs, fe, bar);
    let settle = |v: &mut Placed, u: f64| {
        // Past an eighth of a period the end is a pole's cut ([`pole_on`]).
        let turn = pu.map_or(v.q.x - u, |p| v.q.x - u - p * ((v.q.x - u) / p).round());
        if pu.is_some_and(|p| turn.abs() > 0.125 * p) {
            return;
        }
        if let Some(at) = on(v).and_then(|pole| pole_v(pole, v.q.y, pv, fe)) {
            v.q = Point2::new(u, at);
            v.residual = v.residual.max(foot_off(fs, v.q, v.p));
            v.apart = 0.0;
        }
    };
    let first = vs.iter().position(|v| on(v).is_none());
    let last = vs.iter().rposition(|v| on(v).is_none());
    let (Some(first), Some(last)) = (first, last) else {
        return;
    };
    let u_of = |k: usize| vs.get(k).map(|v| v.q.x);
    let (Some(head), Some(tail)) = (u_of(first), u_of(last)) else {
        return;
    };
    for v in vs.iter_mut().take(first) {
        settle(v, head);
    }
    for v in vs.iter_mut().skip(last + 1) {
        settle(v, tail);
    }
}

/// How far `p` is from the field side's point at `q`, the point's rounding included.
fn foot_off(fs: &Surface, q: Point2, p: Point3) -> f64 {
    up((fs.point(q) - p).length() + gamma(16) * p.max_dimension().max(1.0))
}

/// The pole the chord from `a` to `b` passes through, when the field uv's step over it is
/// too large for its chord (more than an eighth of a period): the pole, the chord parameter
/// nearest it, and its distance from the chord. A pole is taken when that distance is
/// within the chord's own bound to the intersection.
fn pole_on(
    out: &Out<'_>,
    a: &Placed,
    b: &Placed,
    periods: [Option<f64>; 2],
    sag: f64,
) -> Option<(Pole, f64, f64)> {
    let [pu, pv] = periods;
    let unwrap =
        |x: f64, near: f64, p: Option<f64>| p.map_or(x, |p| x - p * ((x - near) / p).round());
    let bq = Point2::new(unwrap(b.q.x, a.q.x, pu), unwrap(b.q.y, a.q.y, pv));
    let step = (bq - a.q).length();
    if !(pu.is_some_and(|p| step > 0.125 * p) || pv.is_some_and(|p| step > 0.125 * p)) {
        return None;
    }
    let reach = up(a.err.max(b.err) + sag);
    field_poles(out.fs).into_iter().find_map(|pole| {
        let (near, t) = scx_num::line::nearest_on_segment(pole.point, a.p, b.p);
        let dist = near.distance(pole.point);
        (dist <= reach).then_some((pole, t, dist))
    })
}

/// The halvings [`past_poles`] takes of one chord at most: past them the chord is below a
/// micron in a metre's run, which no pole passage outlasts.
const PAST_POLE_HALVINGS: usize = 30;

/// `vs` with points added on the chords that cross a seam beside a pole (PF2235): a branch
/// that passes a sphere's pole 1e-4 off it sweeps the field uv's `u` through half a period in
/// a few chords, so one of them crosses the seam meridian with a step in uv larger than
/// [`seam_cut`] takes for a seam (an eighth of a period), yet the pole is farther from it
/// than its bound, so it is no pole cut either. Such a chord is halved in the net uv, the
/// half that crosses the seam kept, until that half's step is a seam's or the pole lies
/// within its bound; each point added lies on the chord, so it keeps the chord's ends'
/// bound plus the sag, as [`crossed`]'s points do. Added work: none on a chord [`seam_cut`]
/// would have cut; it refused every chord this splits. A point found outside the extent
/// stops the halving, and the chord keeps its refusal.
fn past_poles(
    out: &Out<'_>,
    vs: Vec<Placed>,
    periods: [Option<f64>; 2],
    sag: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, SsiError> {
    let [pu, pv] = periods;
    let unwrap =
        |x: f64, near: f64, p: Option<f64>| p.map_or(x, |p| x - p * ((x - near) / p).round());
    let jumps = |a: &Placed, b: &Placed| {
        pu.is_some_and(|p| (b.q.x - a.q.x).abs() > 0.5 * p)
            || pv.is_some_and(|p| (b.q.y - a.q.y).abs() > 0.5 * p)
    };
    let too_long = |a: &Placed, b: &Placed| {
        let bq = Point2::new(unwrap(b.q.x, a.q.x, pu), unwrap(b.q.y, a.q.y, pv));
        let step = (bq - a.q).length();
        pu.is_some_and(|p| step > 0.125 * p) || pv.is_some_and(|p| step > 0.125 * p)
    };
    let refused = |a: &Placed, b: &Placed| {
        jumps(a, b) && too_long(a, b) && pole_on(out, a, b, periods, sag).is_none()
    };
    if !vs.windows(2).any(|w| matches!(w, [a, b] if refused(a, b))) {
        return Ok(vs);
    }
    let mut result: Vec<Placed> = Vec::with_capacity(vs.len() + PAST_POLE_HALVINGS);
    for v in vs {
        if let Some(a) = result.last().copied()
            && refused(&a, &v)
        {
            let err = up(a.err.max(v.err) + sag);
            let mut added: Vec<(f64, Placed)> = Vec::new();
            let (mut lo, mut hi) = ((0.0, a), (1.0, v));
            for _ in 0..PAST_POLE_HALVINGS {
                budget.charge(1)?;
                stop.check()?;
                let t = 0.5 * (lo.0 + hi.0);
                let m = out.place_from(a.uv + (v.uv - a.uv) * t, Some(&a), err, budget, stop)?;
                if !m.inside {
                    break;
                }
                added.push((t, m));
                if jumps(&lo.1, &m) {
                    hi = (t, m);
                } else if jumps(&m, &hi.1) {
                    lo = (t, m);
                } else {
                    break;
                }
                if !refused(&lo.1, &hi.1) {
                    break;
                }
            }
            added.sort_by(|x, y| x.0.total_cmp(&y.0));
            result.extend(added.into_iter().map(|(_, m)| m));
        }
        result.push(v);
    }
    Ok(result)
}

/// The width of `[lo, hi]` less `period`, the rounding of its subtractions kept: 0 only where the two
/// are one period apart exactly, and of the right sign. Far out the stored numbers are coarse, so a
/// width a few steps over a turn is a real one, not its rounding: at `2^34` turns one step is
/// `3.8e-6` of a turn.
fn over_a_turn(lo: f64, hi: f64, period: f64) -> f64 {
    let (width, rest) = two_sum(hi, -lo);
    (width - period) + rest
}

/// Whether the extent `[lo, hi]` holds more than one `period`, a grown face's, which then has the
/// places of one period's end twice. One end stored as the other a period on is one turn, its
/// rounding aside, which [`seam_cut`] counts.
fn past_a_turn(lo: f64, hi: f64, period: f64) -> bool {
    over_a_turn(lo, hi, period) > 0.0 && lo + period != hi && hi - period != lo
}

/// How far apart the field side's points at `q`, the two places of a seam cut, may be, where they
/// are not whole periods apart but `by` more along `u` and `v`: the way over both, at no more than
/// the surface's speed about the places, and no less than between the points as evaluated. Those
/// alone do not tell: far out the evaluation rounds two places to one angle (at `2^34` turns of a
/// cylinder of radius 3, 7.6e-6 mm apart, to the bit). Infinite where the speed has no bound.
/// perf: two nets over a part of the period, only for places not a period apart to the last bit.
fn images_apart(out: &Out<'_>, q: [Point2; 2], by: [f64; 2], periods: [Option<f64>; 2]) -> f64 {
    let (domain, fe) = (out.fs.domain(), out.fe);
    // Along a parameter that goes round, about the place and wider than the way and its rounding
    // (the whole extent may be over a turn, which has no net); in the surface's own period, where
    // it has one. Along another, the extent.
    let part = |at: f64, by: f64, period: Option<f64>, own: ParamDomain, whole: [f64; 2]| {
        let Some(p) = period else { return whole };
        let at = match own {
            ParamDomain::Periodic { base, .. } => at - p * ((at - base) / p).floor(),
            _ => at,
        };
        let wide = (p / 64.0).max(2.0 * by.abs());
        [at - wide, at + wide]
    };
    let ([by_u, by_v], [pu, pv]) = (by, periods);
    let speed = q.iter().fold(0.0_f64, |m, q| {
        let u = part(q.x, by_u, pu, domain.u, [fe.x_min(), fe.x_max()]);
        let v = part(q.y, by_v, pv, domain.v, [fe.y_min(), fe.y_max()]);
        m.max(image_speed(out.fs, [u, v]).unwrap_or(f64::INFINITY))
    });
    let [a, b] = q;
    let way = up(up(up(by_u.abs()) + up(by_v.abs())) * speed);
    way.max(foot_off(out.fs, b, out.fs.point(a)))
}

/// The turn between the two places a seam cut of the chord `x0` to `x1` names, on an extent
/// `[lo, hi]` wider than `period` ([`past_a_turn`]): the next piece's feet are `turns` periods on
/// from the chord's. Both places lie in the extent, and the one at the chord's side on the chord.
/// The surface's own seam (`base` and its copies) first, then the turn from the extent's low edge
/// and the one up to its high edge. `None` where none of them is crossed that way: feet that
/// change their copy of one place inside the extent.
fn turn_cut(
    [lo, hi]: [f64; 2],
    [base, period]: [f64; 2],
    [x0, x1]: [f64; 2],
    turns: f64,
) -> Option<[f64; 2]> {
    // Upwards the piece leaves the turn at its high end and the next starts at its low one.
    let up = x1 > x0;
    if turns != if up { -1.0 } else { 1.0 } {
        return None;
    }
    let first = base + period * ((lo - base) / period).ceil();
    [
        [first, first + period],
        [lo, lo + period],
        [hi - period, hi],
    ]
    .into_iter()
    .find(|&[a, b]| {
        let at = if up { b } else { a };
        lo <= a && b <= hi && x0.min(x1) <= at && at <= x0.max(x1)
    })
}

/// The extent a run's nets are read over: the field side's, and along a parameter whose seam cut
/// the run on an extent wider than a turn, the turn it was cut over (row PF9743): no net goes
/// round more than once. An end at any other node, or at the extent's own limit, is no cut and
/// narrows nothing: a net of a run no seam cuts is refused there, and a caller with a march of its
/// own for it takes that.
///
/// # Errors
///
/// [`SsiError::Unresolved`] where the run does not fit the turn, or its two ends name two of them.
fn run_extent(fe: &Extent2d, run: &[Placed], cuts: [Cut; 2]) -> Result<Extent2d, SsiError> {
    let turns = cuts.map(|c| match c {
        Cut::Seam(_, turn) => turn,
        Cut::RimNet | Cut::RimField | Cut::Node(_) => None,
    });
    let mut u = [fe.x_min(), fe.x_max()];
    let mut v = [fe.y_min(), fe.y_max()];
    for t in turns.into_iter().flatten() {
        let one = |o: &Turn| o.along_u != t.along_u || *o == t;
        let off = run.iter().find(|x| {
            let x = if t.along_u { x.q.x } else { x.q.y };
            x < t.lo || t.hi < x
        });
        let two = || run.first().filter(|_| !turns.iter().flatten().all(one));
        if let Some(x) = off.or_else(two) {
            return Err(unresolved_at(x.p, 0.0));
        }
        *(if t.along_u { &mut u } else { &mut v }) = [t.lo, t.hi];
    }
    Ok(Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap_or(*fe))
}

/// The two sides of the seam crossing between `a` and `b`: the end of the piece before (on
/// `a`'s side of the seam) and the start of the piece after, at one point.
fn seam_cut(
    out: &Out<'_>,
    a: &Placed,
    b: &Placed,
    periods: [Option<f64>; 2],
    sag: f64,
) -> Result<(Placed, Placed, NodeKind, Option<Turn>), SsiError> {
    if let Some((pole, t, dist)) = pole_on(out, a, b, periods, sag) {
        // Through a pole: the branch is cut there, each side keeping its own `u` (the
        // pole's is any), at the pole's `v`: the copy nearest its own foot ([`pole_v`]). Where
        // the extent holds none, the side's foot is the extent's nearest point to one, and
        // the residual says how far off that is.
        let uv = a.uv + (b.uv - a.uv) * t;
        let p = out.ns.point(uv);
        let foot = |q: Point2| {
            let [_, pv] = periods;
            let v = pole_v(&pole, q.y, pv, out.fe).unwrap_or_else(|| {
                pv.map_or(pole.v, |p| pole.v + p * ((q.y - pole.v) / p).round())
            });
            out.fe.clamp_point(Point2::new(q.x, v))
        };
        let (qa, qb) = (foot(a.q), foot(b.q));
        let off = foot_off(out.fs, qa, p).max(foot_off(out.fs, qb, p));
        let end = Placed {
            uv,
            p,
            q: qa,
            inside: true,
            past: 0,
            err: up(a.err.max(b.err) + sag),
            residual: up((p - pole.point).length().max(dist)).max(off),
            apart: a.apart_at(p).max(b.apart_at(p)),
        };
        let start = Placed { q: qb, ..end };
        return Ok((end, start, NodeKind::Pole, None));
    }
    let [pu, pv] = periods;
    let unwrap =
        |x: f64, near: f64, p: Option<f64>| p.map_or(x, |p| x - p * ((x - near) / p).round());
    let bq = Point2::new(unwrap(b.q.x, a.q.x, pu), unwrap(b.q.y, a.q.y, pv));
    let shift = b.q - bq;
    // The seam line crossed, in a's frame: the extent's boundary nearest the jump.
    let fe = out.fe;
    let along_u = pu.is_some() && shift.x != 0.0;
    let (x0, x1, lo, hi) = if along_u {
        (a.q.x, bq.x, fe.x_min(), fe.x_max())
    } else {
        (a.q.y, bq.y, fe.y_min(), fe.y_max())
    };
    // An extent wider than the period, a grown face's, holds the seam inside or a place twice: its
    // two edges are then not one place, and the cut is over a turn (row PF9743). There the feet must
    // name one seam alone. On one turn a jump along `u` is cut there, and where the feet jump along
    // `v` too, the two places as stored say below whether that is one point.
    let domain = out.fs.domain();
    let (own, by, across) = if along_u {
        (domain.u, shift.x, shift.y)
    } else {
        (domain.v, shift.y, shift.x)
    };
    let mut turn = None;
    if let ParamDomain::Periodic { period, base, .. } = own
        && past_a_turn(lo, hi, period)
    {
        let [lo, hi] = turn_cut([lo, hi], [base, period], [x0, x1], (by / period).round())
            .filter(|_| across == 0.0)
            .ok_or_else(|| unresolved_at(a.p, 0.0))?;
        turn = Some(Turn { along_u, lo, hi });
    }
    let (lo, hi) = turn.map_or((lo, hi), |t| (t.lo, t.hi));
    // The edge crossed, and the one the next piece starts from.
    let (bound, other) = if x1 > x0 { (hi, lo) } else { (lo, hi) };
    let d = x1 - x0;
    let t = (d != 0.0)
        .then(|| ((bound - x0) / d).clamp(0.0, 1.0))
        .ok_or_else(|| unresolved_at(a.p, 0.0))?;
    let uv = a.uv + (b.uv - a.uv) * t;
    // The cut lies on the seam line: its seam coordinate is the extent's edge on each side,
    // exactly. Interpolated, it fell a rounding off the line (8.7e-19 against 0), and the
    // proof then kept the run's end as the chord point, off both surfaces by the sag, and
    // refused it (PF1528, ladder 06-threads/001).
    let mut q = a.q + (bq - a.q) * t;
    let mut q_after = q + shift;
    if along_u {
        (q.x, q_after.x) = (bound, other);
    } else {
        (q.y, q_after.y) = (bound, other);
    }
    // Too large a step in the field's uv for its chord: a pole, not a seam.
    let step = (bq - a.q).length();
    if pu.is_some_and(|p| step > 0.125 * p) || pv.is_some_and(|p| step > 0.125 * p) {
        return Err(unresolved_at(a.p, (b.p - a.p).length()));
    }
    // The cut is the point of the chord in space at the seam's parameter, and keeps the
    // chord's ends' bound: the spans either side of it lie on the chord, so they are
    // within that bound plus the sag, as the chord was. Placed on the surface instead, it
    // would be within the sag of the chord, and its spans would count the sag twice.
    let p = a.p + (b.p - a.p) * t;
    let (q, q_after) = (fe.clamp_point(q), fe.clamp_point(q_after));
    // Two places not a period apart to the last bit are two points: how far apart is the cut's own,
    // in its bound and its feet's distance, and past the bar they are no one cut. Both parameters
    // count, as stored: an end rounded, an extent short of a turn, or a second seam crossed at
    // another place of the chord, whose foot the extent's edge then holds back.
    let [[lo, hi], [other_a, other_b]] = if along_u {
        [[bound, other], [q.y, q_after.y]]
    } else {
        [[bound, other], [q.x, q_after.x]]
    }
    .map(|[a, b]| [a.min(b), a.max(b)]);
    let by = match own {
        ParamDomain::Periodic { period, .. } => over_a_turn(lo, hi, period),
        // A net's own extent, closed on itself: its width is the period.
        _ => 0.0,
    };
    let aside = if across == 0.0 {
        0.0
    } else {
        let other_period = if along_u { pv } else { pu };
        let once = other_period.filter(|p| (across / p).round().abs() == 1.0);
        once.map_or(f64::INFINITY, |p| over_a_turn(other_a, other_b, p))
    };
    let ways = if along_u { [by, aside] } else { [aside, by] };
    let apart = (ways != [0.0; 2]).then(|| images_apart(out, [q, q_after], ways, periods));
    if let Some(d) = apart.filter(|d| d.is_nan() || *d > out.bar) {
        return Err(unresolved_at(a.p, d));
    }
    let widened = |x: f64| apart.map_or(x, |d| up(x + d));
    let err = widened(a.err.max(b.err));
    let residual = widened(a.residual.max(b.residual));
    let end = Placed {
        uv,
        p,
        q,
        inside: true,
        past: 0,
        err,
        residual,
        apart: a.apart_at(p).max(b.apart_at(p)),
    };
    let start = Placed { q: q_after, ..end };
    Ok((end, start, NodeKind::Seam, turn))
}

/// The first- and second-partial bounds of `n` over the uv box `b`: the lengths of `S_u` and
/// `S_v` each, and of `S_uu`, `S_uv` and `S_vv` each.
pub(super) fn jet_bounds(n: &NurbsSurface<3>, b: Option<Extent2d>) -> Option<([f64; 2], [f64; 3])> {
    let b = b?;
    let jet = n
        .partials_over::<2>(
            [
                Ivl::new(b.x_min(), b.x_max()),
                Ivl::new(b.y_min(), b.y_max()),
            ],
            0,
            About::Middle,
        )
        .ok()?;
    let norm = |v: Option<[Ivl; 3]>| v.map(|[x, y, z]| Vec3::new(x, y, z).norm().hi);
    let d1 = [norm(jet.get(1, 0))?, norm(jet.get(0, 1))?];
    let d2 = [
        norm(jet.get(2, 0))?,
        norm(jet.get(1, 1))?,
        norm(jet.get(0, 2))?,
    ];
    let finite = d1.iter().chain(&d2).all(|x| x.is_finite());
    finite.then_some((d1.map(up), d2.map(up)))
}

/// A bound of the second derivative of a surface along the uv step `d`, with `k` the bounds
/// of its second partials `|S_uu|, |S_uv|, |S_vv|` ([`jet_bounds`]): `S_dd = S_uu du^2 +
/// 2 S_uv du dv + S_vv dv^2`, term by term. Each partial is weighed by its own step, so a
/// surface curved hard along `u` (a cone's `u` is in turns) does not charge that curvature
/// to the step along its straight `v` (research 75, BO29).
pub(super) fn along(d: Vec2, k: [f64; 3]) -> f64 {
    let (u, v) = (d.x.abs(), d.y.abs());
    let [uu, uv, vv] = k;
    up(uu * u * u + 2.0 * uv * u * v + vv * v * v)
}

/// How far a span of a branch, as its stored controls write it, swerves from the exact chord
/// between its two vertices ([`swerve_of`]): of a chord the rounding of its controls, which is that
/// of their coordinates, not of the chord's length (a net's `u` at `2^39` steps by `1.2e-4`).
#[derive(Clone, Copy, Debug)]
struct Swerve {
    /// Whether the span is a cubic, not a chord.
    cubic: bool,
    /// In space.
    p: f64,
    /// Along each of the net side's axes, in its uv.
    uv: [f64; 2],
    /// The same on the field side.
    q: [f64; 2],
}

/// A bound along each axis of how far the written span with inner controls `c` swerves from the
/// exact chord from `a` to `b`, at the same share of each. `[p, h]` for an end whose vertex is not
/// written (a double knot): the inner control beyond it and the neighbour span's length as the
/// knots hold it; `h` this span's own.
///
/// A span's Bezier controls are its two inner ones, stored as they are, and its ends: the vertex
/// where that is written, else the point the double knot implies, the mean of the inner
/// controls either side weighed by the spans' lengths. With `e0..e3` their ways from the
/// chord's own at `0, 1/3, 2/3, 1`, the span is `sum B_i e_i` off it: at most
/// `max(|e0|, |e3|) + 3/4 max(|e1|, |e2|)`, so no control is farther off than `4/3` of the
/// bound. Each way is enclosed from differences of stored numbers, so its width is a rounding
/// of the way, not of the coordinates.
fn swerve_of<const N: usize>(
    [a, b]: [[f64; N]; 2],
    c: [[f64; N]; 2],
    h: Ivl,
    beyond: [Option<([f64; N], Ivl)>; 2],
) -> [f64; N] {
    let [c0, c1] = c;
    let [before, after] = beyond;
    let axis = |i: usize| -> Option<f64> {
        let (a, b) = (*a.get(i)?, *b.get(i)?);
        let third = Ivl::difference(b, a) / Ivl::from(3.0);
        let from_a = Ivl::difference(*c0.get(i)?, a);
        let from_b = Ivl::difference(*c1.get(i)?, b);
        let inner = (from_a - third).mag().max((from_b + third).mag());
        // the implied vertex's way from the vertex `at`, `own` this span's inner control's
        let end = |beyond: Option<([f64; N], Ivl)>, own: Ivl, at: f64| match beyond {
            Some((p, by)) => {
                let other = Ivl::difference(*p.get(i)?, at);
                Some(((by * own + h * other) / (h + by)).mag())
            }
            None => Some(0.0),
        };
        let ends = end(before, from_a, a)?.max(end(after, from_b, b)?);
        Some(up(ends + up(0.75 * inner))).filter(|x| !x.is_nan())
    };
    core::array::from_fn(|i| axis(i).unwrap_or(f64::INFINITY))
}

/// The way on a surface across a uv step of at most `d` along each axis, with `j` the bounds
/// of its first partials `|S_u|, |S_v|` ([`jet_bounds`]). Each axis is weighed by its own
/// partial, as [`along`]'s steps are: a thin round's `u` runs a hundred times as fast in
/// space as its `v`, across which its curves turn (row PF4051).
fn across(d: [f64; 2], j: [f64; 2]) -> f64 {
    let ([u, v], [su, sv]) = (d, j);
    up(su * u + sv * v)
}

/// One side of a branch's spans, for [`spans_off`].
#[derive(Clone, Copy)]
struct Side<'a> {
    /// The surface's NURBS form.
    n: &'a NurbsSurface<3>,
    /// A vertex's uv on it.
    at: fn(&Placed) -> Point2,
    /// A span's swerve on it.
    swerve: fn(&Swerve) -> [f64; 2],
    /// The box of the whole pcurve's control points on it.
    whole: Option<Extent2d>,
    /// Bounds of the chords' own distances from it known beforehand, one a span; empty where
    /// none is.
    known: &'a [f64],
}

/// The farthest a span of `vs` stands from the surface of `side`, but for its vertices' own
/// distance: its chord's (an eighth of [`along`]) and its swerve's from the chord, `spans`
/// one for each, in space and on the surface ([`across`]), each span's own two added. `d1`
/// and `d2` are the partials' bounds over a box holding the spans' pcurves. Where that passes
/// `need`, the run is halved at its middle vertex and each half is bounded over its own box,
/// `depth` times at most: its vertices' box (a chord lies in the box of its ends) grown by
/// the farthest a stored control stands from its chord, `4/3` of the swerve ([`swerve_of`]).
/// One box over a long branch (a helix about a cylinder's whole period) bounds a rational
/// form's second partials loosely; a short box bounds them nearly exactly (`BO32b`). Each
/// half's bound holds over its spans, so the larger of the two bounds the whole run, and
/// the smaller of that and the run's own bound is kept.
fn spans_off(
    side: &Side<'_>,
    vs: &[Placed],
    spans: &[Swerve],
    (d1, d2): ([f64; 2], [f64; 3]),
    need: f64,
    depth: u32,
) -> f64 {
    let at = side.at;
    let known = side
        .known
        .iter()
        .copied()
        .chain(iter::repeat(f64::INFINITY));
    let spanned = vs.windows(2).zip(spans).zip(known);
    let run = spanned.fold(0.0_f64, |m, ((w, s), known)| match w {
        [a, b] => {
            let chord = (0.125 * along(at(b) - at(a), d2)).min(known);
            m.max(up(chord + up(s.p + across((side.swerve)(s), d1))))
        }
        _ => m,
    });
    if run <= need || depth == 0 || vs.len() < 3 {
        return run;
    }
    let m = vs.len() / 2;
    let half = |part: Option<&[Placed]>, spans: Option<&[Swerve]>, known| -> Option<f64> {
        let (part, spans) = (part?, spans?);
        let mut c = Corners::default();
        for v in part {
            c.add(at(v));
        }
        let grow = spans.iter().fold([0.0_f64; 2], |g, s| {
            let ([gu, gv], [u, v]) = (g, (side.swerve)(s));
            [gu.max(u), gv.max(v)]
        });
        let own = jet_bounds(
            side.n,
            c.grown(grow.map(|g| up(g * (4.0 / 3.0))), side.whole),
        )?;
        let known: Option<&[f64]> = known;
        let side = Side {
            known: known.unwrap_or_default(),
            ..*side
        };
        Some(spans_off(&side, part, spans, own, need, depth - 1))
    };
    match (
        half(vs.get(..=m), spans.get(..m), side.known.get(..m)),
        half(vs.get(m..), spans.get(m..), side.known.get(m..)),
    ) {
        (Some(a), Some(b)) => run.min(a.max(b)),
        _ => run,
    }
}

/// How many times [`spans_off`] halves a run at most.
const BEND_DEPTH: u32 = 10;

/// A running box of uv points.
#[derive(Clone, Copy, Debug, Default)]
struct Corners(Option<(Point2, Point2)>);

impl Corners {
    fn add(&mut self, q: Point2) {
        self.0 = Some(match self.0 {
            None => (q, q),
            Some((lo, hi)) => (
                Point2::new(lo.x.min(q.x), lo.y.min(q.y)),
                Point2::new(hi.x.max(q.x), hi.y.max(q.y)),
            ),
        });
    }

    fn extent(self) -> Option<Extent2d> {
        self.0.and_then(|(lo, hi)| Extent2d::hull([lo, hi]))
    }

    /// The box grown by `by` along each axis, inside `within`, which holds the box.
    fn grown(self, by: [f64; 2], within: Option<Extent2d>) -> Option<Extent2d> {
        let ((lo, hi), [u, v], w) = (self.0?, by, within?);
        Extent2d::from_bounds(
            (lo.x - u).next_down().max(w.x_min()),
            (lo.y - v).next_down().max(w.y_min()),
            (hi.x + u).next_up().min(w.x_max()),
            (hi.y + v).next_up().min(w.y_max()),
        )
    }
}

/// A chord within this many ulps of its ends' size is a sliver, not a span ([`branch`]).
const SLIVER: f64 = 64.0;

/// A vertex's unit tangent in space and its velocities in the two sides' uv.
#[derive(Clone, Copy, Debug)]
struct Tangent {
    t: Vec3,
    vn: Option<Vec2>,
    vf: Option<Vec2>,
}

/// The unit tangent of the intersection at a branch's free end `v`, and its velocities in
/// the two sides' uv: the cross product of the sides' normals there, turned along `along`
/// (the Bessel slope's direction). `None` where a jet fails, the normals are within
/// [`END_TURN`] of parallel or the direction stands that far from `along`.
///
/// A free end is where a branch meets a side's rim, and there a neighbouring face's branch
/// meets it too. The Bessel slope there is the one-sided parabola's, `O(h^2)` from the
/// curve's: two branches traced on either side of a smooth seam met in directions as far
/// apart as their spans are long (`3.8e-9` on an ellipse's quarters at `QK3a`'s spacing),
/// past the rounding the blend's chain test allows, though the intersection runs on
/// smoothly. The normals' cross is the intersection's direction to the end's own distance
/// from it, read from the surfaces alone, so both branches read the same direction where
/// the sides continue each other (`QK3c`). The certificate holds for any slopes (module
/// docs, "Cubic branches"), so it is unchanged.
fn end_tangent(out: &Out<'_>, v: &Placed, along: Vec3) -> Option<Tangent> {
    let jet = |s: &Surface, e: &Extent2d, uv: Point2| -> Option<(Vec3, Vec3)> {
        let side = [
            if uv.x >= e.x_max() {
                Approach::Below
            } else {
                Approach::Above
            },
            if uv.y >= e.y_max() {
                Approach::Below
            } else {
                Approach::Above
            },
        ];
        let j = s.jet::<1>(uv, side);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        (su.is_finite() && sv.is_finite()).then_some((su, sv))
    };
    let (nu, nv) = jet(out.ns, out.ne, v.uv)?;
    let (fu, fv) = jet(out.fs, out.fe, v.q)?;
    let (nn, nf) = (nu.cross(nv), fu.cross(fv));
    let (an, af) = (nn.length(), nf.length());
    let c = nn.cross(nf);
    let len = c.length();
    if !(len > END_TURN * an * af && len.is_finite()) {
        return None;
    }
    let t = c * (1.0 / len);
    let t = if t.dot(along) < 0.0 { -t } else { t };
    if t.cross(along).length() > END_TURN {
        return None;
    }
    let velocity = |su: Vec3, sv: Vec3| -> Option<Vec2> {
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (r, s) = (su.dot(t), sv.dot(t));
        let det = a * c - b * b;
        (det > 0.0 && det.is_finite())
            .then(|| Vec2::new((c * r - b * s) / det, (a * s - b * r) / det))
    };
    Some(Tangent {
        t,
        vn: Some(velocity(nu, nv)?),
        vf: Some(velocity(fu, fv)?),
    })
}

/// The sine past which an end's normals are too near parallel to give its direction, or
/// the direction they give too far from the Bessel slope's to be the same branch's
/// ([`end_tangent`]).
const END_TURN: f64 = 1e-3;

/// The Bessel slope at vertex `i` of a polyline whose `k`-th span is `d(k)` (its end less its
/// start) on parameter step `h[k]`: the derivative of the parabola through the vertex and its
/// neighbours; at an open end that of the parabola through it and the next two, twice the
/// first span's slope less the next vertex's; across the join where `wrap` (the first and
/// last vertices one). `None` where a step is not positive.
fn parabola_slope<V>(d: &dyn Fn(usize) -> Option<V>, h: &[f64], i: usize, wrap: bool) -> Option<V>
where
    V: Copy
        + core::ops::Add<Output = V>
        + core::ops::Sub<Output = V>
        + core::ops::Mul<f64, Output = V>,
{
    let m = h.len();
    let slope = |k: usize| -> Option<(V, f64)> {
        let hk = *h.get(k)?;
        if hk > 0.0 {
            Some((d(k)? * (1.0 / hk), hk))
        } else {
            None
        }
    };
    let (prev, next) = if wrap && (i == 0 || i == m) {
        (m.checked_sub(1), (m > 0).then_some(0))
    } else {
        (i.checked_sub(1), (i < m).then_some(i))
    };
    match (prev, next) {
        (Some(a), Some(b)) => {
            let ((s0, h0), (s1, h1)) = (slope(a)?, slope(b)?);
            Some((s0 * h1 + s1 * h0) * (1.0 / (h0 + h1)))
        }
        (None, Some(b)) => {
            let (s1, _) = slope(b)?;
            if m >= 2 {
                Some(s1 * 2.0 - parabola_slope(d, h, i + 1, false)?)
            } else {
                Some(s1)
            }
        }
        (Some(a), None) => {
            let (s0, _) = slope(a)?;
            if m >= 2 {
                Some(s0 * 2.0 - parabola_slope(d, h, i - 1, false)?)
            } else {
                Some(s0)
            }
        }
        (None, None) => None,
    }
}

/// The slope `v` of a run's pcurve at `at`, a vertex between `near` (the vertices before and
/// after it, each with its chord's length), held so that no control point beside `at` passes a
/// side of the extent `e` that the run turns back from there (row PF10356).
///
/// The run turns back from a side at a vertex that is nearer it than both its neighbours. The
/// curve stays within `e` on both sides of such a vertex, so its slope across the side vanishes
/// as the vertex reaches it. The parabola's is then only rounding and the curve's third
/// derivative, and as often as not points out of `e`: a round's cut that touched the wall's end
/// had its next control `2.4e-12` past it and its span written as a chord, in a bend of radius
/// `1.5e-4`, which the check read as half of that. The slope is cut to what keeps a control point
/// a third of a span out within the side, for a span up to twice its chord. A run that passes on
/// through the vertex, however near the side, keeps the parabola's: nothing here is read from the
/// size of the coordinates.
fn along_side(e: &Extent2d, at: Point2, near: [(Point2, f64); 2], v: Vec2) -> Vec2 {
    let [(a, ha), (b, hb)] = near;
    // the most a slope may be on spans of twice the chord, a third of the span to the control
    let most = |room: f64, h: f64| 1.5 * room.max(0.0) / h;
    let across = |x: f64, a: f64, b: f64, lo: f64, hi: f64, slope: f64| {
        let room = if a > x && b > x {
            x - lo
        } else if a < x && b < x {
            hi - x
        } else {
            return slope;
        };
        // up the parameter the control after `at` moves with the slope, the one before against it
        let toward_after = (slope < 0.0) == (a > x);
        let most = most(room, if toward_after { hb } else { ha });
        slope.clamp(-most, most)
    };
    Vec2::new(
        across(at.x, a.x, b.x, e.x_min(), e.x_max(), v.x),
        across(at.y, a.y, b.y, e.y_min(), e.y_max(), v.y),
    )
}

/// A branch's cubic Hermite spans (module docs, "Cubic branches"): the knots and the control
/// points of the curve in space and of its two pcurves, each span's distance from its chord,
/// and the boxes of the pcurves' control points.
struct Cubic {
    knots: Vec<f64>,
    p3: Vec<[f64; 3]>,
    pn: Vec<[f64; 2]>,
    pf: Vec<[f64; 2]>,
    /// Each span's distance from its chord as its stored controls write it, on every side.
    spans: Vec<Swerve>,
    /// The largest of them in space.
    dev3: f64,
    /// The largest of each span's ends' distance bound plus its distance from its chord.
    reach_err: f64,
    /// The box of the near side's pcurve's control points and the run's vertices on it.
    box_n: Corners,
    /// The same on the field side.
    box_f: Corners,
}

impl Cubic {
    /// Through the vertices `vs`, each span a cubic Hermite (the march path's
    /// [`super::march`] shape) or, where the tangents are missing, the controls would leave
    /// a side's extent or the cubic strays from its chord more than `limit` of the span's
    /// ends' distance bound, the chord.
    fn new(out: &Out<'_>, vs: &[Placed], closed: bool, limit: &dyn Fn(f64) -> f64) -> Self {
        let n = vs.len();
        let wrap = closed && n > 3 && vs.first().map(|v| v.p) == vs.last().map(|v| v.p);
        // Each vertex's slopes on the chord-length parameter, from the parabola through it
        // and its neighbours (module docs): in space, the unit tangent; in uv, the same
        // parameter's velocities. No surface is evaluated.
        let h: Vec<f64> = vs
            .windows(2)
            .map(|w| match w {
                [a, b] => (b.p - a.p).length(),
                _ => 0.0,
            })
            .collect();
        let step = |k: usize| -> Option<(&Placed, &Placed)> { Some((vs.get(k)?, vs.get(k + 1)?)) };
        let cubic_ok = limit(0.0) >= 0.0;
        let tangent = |i: usize| -> Option<Tangent> {
            if !cubic_ok {
                return None;
            }
            let m = parabola_slope(&|k| step(k).map(|(a, b)| b.p - a.p), &h, i, wrap)?;
            let len = m.length();
            if !(len > 0.0 && len.is_finite()) {
                return None;
            }
            // a free end takes the intersection's own direction there (`QK3c`)
            if !wrap
                && (i == 0 || i + 1 == n)
                && let Some(t) = vs.get(i).and_then(|v| end_tangent(out, v, m * (1.0 / len)))
            {
                return Some(t);
            }
            let r = 1.0 / len;
            let inner = wrap || (i > 0 && i + 1 < n);
            // the vertices beside it, across the join of a closed run
            let count = h.len().max(1);
            let before = if i > 0 {
                Some(i - 1)
            } else {
                count.checked_sub(1)
            };
            let after = i % count + 1;
            let on = |side: &Extent2d, at: fn(&Placed) -> Point2| {
                let v = parabola_slope(&|k| step(k).map(|(a, b)| at(b) - at(a)), &h, i, wrap)?;
                let v = v * r;
                let near = |j: usize, k: usize| Some((at(vs.get(j)?), *h.get(k)?));
                Some(
                    match (
                        vs.get(i),
                        before.and_then(|j| near(j, j)),
                        near(after, i % count),
                    ) {
                        (Some(p), Some(a), Some(b)) if inner => along_side(side, at(p), [a, b], v),
                        _ => v,
                    },
                )
            };
            Some(Tangent {
                t: m * r,
                vn: on(out.ne, |v| v.uv),
                vf: on(out.fe, |v| v.q),
            })
        };
        let mut c = Self {
            knots: Vec::with_capacity(3 * n + 8),
            p3: Vec::with_capacity(3 * n + 1),
            pn: Vec::with_capacity(3 * n + 1),
            pf: Vec::with_capacity(3 * n + 1),
            spans: Vec::with_capacity(n),
            dev3: 0.0,
            reach_err: 0.0,
            box_n: Corners::default(),
            box_f: Corners::default(),
        };
        // Each span's first inner control, whether it is cubic, and the vertices' knots.
        let mut first: Vec<(usize, bool)> = Vec::with_capacity(n);
        let mut ts = Vec::with_capacity(n);
        ts.push(0.0_f64);
        if let Some(f) = vs.first() {
            c.p3.push(f.p.to_array());
            c.pn.push(f.uv.to_array());
            c.pf.push(f.q.to_array());
            c.box_n.add(f.uv);
            c.box_f.add(f.q);
        }
        // Whether each span is cubic, then the knots and controls; a vertex between two
        // cubic spans is implied by its neighbours (C1, a double knot) and dropped.
        c.knots.extend([0.0; 4]);
        let mut t = 0.0_f64;
        let mut last_cubic = false;
        let mut next = tangent(0);
        for (k, w) in vs.windows(2).enumerate() {
            let (ta, tb) = (next, tangent(k + 1));
            next = tb;
            let [a, b] = w else { continue };
            let chord = b.p - a.p;
            let hermite = match (ta, tb) {
                (Some(ta), Some(tb)) => match (ta.vn, ta.vf, tb.vn, tb.vf) {
                    (Some(vna), Some(vfa), Some(vnb), Some(vfb)) => {
                        let d = super::march::span_length(a.p, ta.t, b.p, tb.t);
                        let h = d / 3.0;
                        let s3 = [a.p + ta.t * h, b.p - tb.t * h];
                        let sn = [a.uv + vna * h, b.uv - vnb * h];
                        let sf = [a.q + vfa * h, b.q - vfb * h];
                        let dev3 = 0.75
                            * (s3[0] - (a.p + chord * (1.0 / 3.0)))
                                .length()
                                .max((s3[1] - (a.p + chord * (2.0 / 3.0))).length());
                        let inside = sn.iter().all(|&p| out.ne.contains_point(p, 0.0))
                            && sf.iter().all(|&p| out.fe.contains_point(p, 0.0));
                        (inside && dev3 <= limit(a.err.max(b.err)) && d.is_finite())
                            .then_some((d, s3, sn, sf))
                    }
                    _ => None,
                },
                _ => None,
            };
            let (d, s3, sn, sf) = hermite.unwrap_or_else(|| {
                let third = |p0: Point2, p1: Point2| {
                    let d = p1 - p0;
                    [p0 + d * (1.0 / 3.0), p0 + d * (2.0 / 3.0)]
                };
                let s3 = [a.p + chord * (1.0 / 3.0), a.p + chord * (2.0 / 3.0)];
                (chord.length(), s3, third(a.uv, b.uv), third(a.q, b.q))
            });
            let cubic = hermite.is_some();
            if k > 0 {
                // The vertex `a`: kept (a triple knot) unless both its spans are cubic.
                if last_cubic && cubic {
                    c.knots.extend([t, t]);
                    c.p3.pop();
                    c.pn.pop();
                    c.pf.pop();
                } else {
                    c.knots.extend([t, t, t]);
                }
            }
            last_cubic = cubic;
            t += d;
            ts.push(t);
            first.push((c.p3.len(), cubic));
            c.p3.extend([s3[0].to_array(), s3[1].to_array(), b.p.to_array()]);
            c.pn.extend([sn[0].to_array(), sn[1].to_array(), b.uv.to_array()]);
            c.pf.extend([sf[0].to_array(), sf[1].to_array(), b.q.to_array()]);
            for (q, r) in [(sn[0], sf[0]), (sn[1], sf[1]), (b.uv, b.q)] {
                c.box_n.add(q);
                c.box_f.add(r);
            }
        }
        c.knots.extend([t; 4]);
        c.measure(vs, &first, &ts);
        c
    }

    /// Measures each span of `vs` from its chord as written: its first inner control and whether
    /// it is cubic in `first`, the vertices' knots `ts`.
    fn measure(&mut self, vs: &[Placed], first: &[(usize, bool)], ts: &[f64]) {
        fn axes<const N: usize>(
            p: &[[f64; N]],
            ends: [[f64; N]; 2],
            i: usize,
            h: Ivl,
            beyond: [Option<(usize, Ivl)>; 2],
        ) -> [f64; N] {
            let (Some(&c0), Some(&c1)) = (p.get(i), p.get(i + 1)) else {
                return [f64::INFINITY; N];
            };
            let beyond = beyond.map(|x| x.and_then(|(k, h)| Some((*p.get(k)?, h))));
            swerve_of(ends, [c0, c1], h, beyond)
        }
        let len = |k: usize| match (ts.get(k), ts.get(k + 1)) {
            (Some(&a), Some(&b)) => Ivl::difference(b, a),
            _ => Ivl::whole(),
        };
        for (k, (w, &(i, cubic))) in vs.windows(2).zip(first).enumerate() {
            let [a, b] = w else { continue };
            // the vertex between two spans is written where three controls part their inner ones
            let before = (k.checked_sub(1))
                .and_then(|j| Some((first.get(j)?.0, j)))
                .filter(|(f, _)| f + 2 == i)
                .map(|(f, j)| (f + 1, len(j)));
            let after = (first.get(k + 1))
                .filter(|(f, _)| i + 2 == *f)
                .map(|(f, _)| (*f, len(k + 1)));
            let (h, beyond) = (len(k), [before, after]);
            let p = axes(&self.p3, [a.p.to_array(), b.p.to_array()], i, h, beyond);
            let s = Swerve {
                cubic,
                p: scx_num::interval::norm3_upper(p),
                uv: axes(&self.pn, [a.uv.to_array(), b.uv.to_array()], i, h, beyond),
                q: axes(&self.pf, [a.q.to_array(), b.q.to_array()], i, h, beyond),
            };
            self.dev3 = self.dev3.max(s.p);
            self.reach_err = self.reach_err.max(up(a.err.max(b.err) + s.p));
            self.spans.push(s);
        }
    }
}

/// How far a cubic may stand from its chord on a branch of `chain`'s, as a function of the
/// larger distance bound of its ends: no more than the chord may from the intersection, and
/// within what the bar leaves (module docs, "Cubic branches"); `round` the run's rounding.
fn swerve_limit<'a>(out: &'a Out<'_>, chain: &'a Chain, round: f64) -> impl Fn(f64) -> f64 + 'a {
    move |e| (2.0 * (chain.sag + e)).min(out.bar - (e + chain.sag + 4.0 * round))
}

/// The rounding of a point of a run `vs`: [`gamma`] over its farthest coordinate.
fn run_rounding(vs: &[Placed]) -> f64 {
    let reach = (vs.iter()).fold(0.0_f64, |r, v| r.max(v.p.max_dimension()));
    up(gamma(64) * reach)
}

/// The cosine of the turn from the chord `a` to `m` to the chord `m` to `b`.
fn chords_cosine(a: Point3, m: Point3, b: Point3) -> f64 {
    let (x, y) = (m - a, b - m);
    x.dot(y) / (x.length() * y.length())
}

/// A crossing run's vertices with points of the curve added where [`branch`] would turn it at
/// a knot by more than the curve check allows (its test 8, one degree: [`COSINE_TOL`]): at a
/// vertex beside a span left a chord, its cubic farther from it than [`swerve_limit`] lets it
/// be, as where the curve turns by a radius of a few chords (row PF4051: a round run on past
/// a wall kinked by `1e-4` turns by `5e-6`, a vertex to each half radian). Both spans at such a
/// vertex are halved at the point the corrector solves on both surfaces
/// ([`super::march::middle_point`]), and the run is read again; a halved chord's cubic stands a
/// quarter as far off it, so a smooth bend's spans come within the limit.
///
/// So is each span over [`TIGHT_SPAN`] at a vertex that turns that far between cubics with a radius
/// under [`TIGHT_BEND`] times the least the curve check allows the run (row PF11281). The
/// parabola's slopes leave the cubic's curvature out by as much as the bend's changes over a span,
/// so at 8 degrees a vertex a bend of least radius `1.03e-4` was written with `9.86e-5`, under the
/// check's `1e-4`.
///
/// Where no work is spent; none of it says whether the curve is smooth there. A vertex whose turn
/// does not fall by a quarter when its spans are halved is left, as halving does not help it (a
/// surface's own crease is one such, but this proves none). So is a span whose halves would be one
/// place to the check ([`INNER_POLE_ZONE`]). So is a vertex beside a chord no longer than the
/// larger of its ends' distance bounds (a node a run ends at, known to `8e-6`, `3e-6` past the
/// last vertex before it): a point added there would only carry the wider bound to the whole
/// curve. A longer chord's direction is not thereby known: its ends' errors can add up.
///
/// The point added lies `d` from the middle of the chord it halves. A place of either half
/// lies within `d` of that chord, as [`prepared`]'s dropped vertex, so the point takes the
/// larger of the chord's ends' bounds plus `d`, and the chain's sag is added to it as to any.
///
/// Beside the vertices, whether each span is such a half, for [`branch`]; empty where none is.
///
/// Work: nothing but a pass over the run where no two chords turn so far. Otherwise a
/// unit of the budget a point solved (and a net's copies where its extent is off its own knots,
/// [`super::march::middle_point`]), two at most a vertex so turned in each round, and
/// [`BEND_ROUNDS`] rounds at most; and in a round with such a cubic to split, a unit for each
/// [`RUN_BLOCK`] vertices of the run ([`least_radius`]).
fn bent_through(
    out: &Out<'_>,
    mut vs: Vec<Placed>,
    closed: bool,
    chain: &Chain,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Placed>, Vec<bool>), SsiError> {
    let (surfaces, extents) = if out.nside == 0 {
        ([out.ns, out.fs], [out.ne, out.fe])
    } else {
        ([out.fs, out.ns], [out.fe, out.ne])
    };
    let placed = |a: &Placed, b: &Placed| (b.p - a.p).length() > a.err.max(b.err);
    let turned = |vs: &[Placed]| -> Vec<usize> {
        (vs.windows(3).enumerate())
            .filter(|(_, w)| {
                matches!(w, [a, m, b] if chords_cosine(a.p, m.p, b.p) < scx_curve::COSINE_TOL
                    && placed(a, m) && placed(m, b))
            })
            .map(|(i, _)| i + 1)
            .collect()
    };
    // The point halving the chord from `a` to `b`, with its bound (above).
    let halved = |a: &Placed,
                  b: &Placed,
                  least: f64,
                  budget: &mut Budget|
     -> Result<Option<Placed>, SsiError> {
        if (b.p - a.p).length() <= least {
            return Ok(None);
        }
        let end = |v: &Placed| {
            let uv = if out.nside == 0 {
                [v.uv, v.q]
            } else {
                [v.q, v.uv]
            };
            (uv, v.p)
        };
        let tol = out.bar / PROVED_SHARE;
        let ends = [end(a), end(b)];
        let got =
            super::march::middle_point(surfaces, extents, ends, tol, out.floor, budget, stop)?;
        Ok(got.map(|[x, y]| {
            let (uv, q) = if out.nside == 0 { (x, y) } else { (y, x) };
            let p = out.ns.point(uv);
            let d = up((p - (a.p + (b.p - a.p) * 0.5)).length());
            Placed {
                uv,
                p,
                q,
                err: up(a.err.max(b.err) + d),
                residual: (out.fs.point(q) - p).length(),
                apart: 0.0,
                ..*a
            }
        }))
    };
    let mut halves: Vec<bool> = Vec::new();
    // The vertices halving did not help, by their places.
    let mut kept_turns: BTreeSet<[u64; 3]> = BTreeSet::new();
    let place = |v: &Placed| v.p.to_array().map(f64::to_bits);
    for _ in 0..BEND_ROUNDS {
        let mut at = turned(&vs);
        at.retain(|&i| vs.get(i).is_some_and(|v| !kept_turns.contains(&place(v))));
        if at.is_empty() {
            break;
        }
        let limit = swerve_limit(out, chain, run_rounding(&vs));
        let spans = Cubic::new(out, &vs, closed, &limit).spans;
        let chord = |k: usize| spans.get(k).is_some_and(|s| !s.cubic);
        // By the span it halves.
        let mut add: BTreeMap<usize, Placed> = BTreeMap::new();
        // A tight bend's cubics are split only past `TIGHT_SPAN`; the run is measured only where
        // some vertex has such a span to split.
        let cubic = |i: usize| {
            let long = |w: &[Placed]| matches!(w, [a, b] if (b.p - a.p).length() > TIGHT_SPAN);
            !chord(i - 1)
                && !chord(i)
                && (vs.get(i - 1..=i + 1)).is_some_and(|w| w.windows(2).any(long))
        };
        let tight = if at.iter().any(|&i| cubic(i)) {
            TIGHT_BEND * least_radius(&vs, budget, stop)?
        } else {
            0.0
        };
        let bends = |i: usize| {
            cubic(i)
                && (vs.get(i - 1..=i + 1)).is_some_and(
                    |w| matches!(w, [a, m, b] if through_radius(a.p, m.p, b.p) < tight),
                )
        };
        for i in (at.into_iter()).filter(|&i| chord(i - 1) || chord(i) || bends(i)) {
            let (Some(a), Some(m), Some(b)) = (vs.get(i - 1), vs.get(i), vs.get(i + 1)) else {
                continue;
            };
            let least = if chord(i - 1) || chord(i) {
                2.0 * INNER_POLE_ZONE
            } else {
                TIGHT_SPAN
            };
            let mut near = [a.p, b.p];
            let mut new = [None, None];
            for (k, (x, y)) in [(a, m), (m, b)].into_iter().enumerate() {
                let span = i - 1 + k;
                let got = match add.get(&span) {
                    Some(v) => Some(*v),
                    None => halved(x, y, least, budget)?,
                };
                if let (Some(v), Some(p), Some(slot)) = (got, near.get_mut(k), new.get_mut(k)) {
                    (*p, *slot) = (v.p, Some((span, v)));
                }
            }
            let angle =
                |[a, b]: [Point3; 2]| fmath::acos(chords_cosine(a, m.p, b).clamp(-1.0, 1.0));
            if angle(near) <= 0.75 * angle([a.p, b.p]) {
                add.extend(new.into_iter().flatten());
            } else {
                kept_turns.insert(place(m));
            }
        }
        if add.is_empty() {
            break;
        }
        halves.resize(vs.len().saturating_sub(1), false);
        let mut next = Vec::with_capacity(vs.len() + add.len());
        let mut marks = Vec::with_capacity(vs.len() + add.len());
        let mut was = halves.into_iter();
        for (k, v) in vs.into_iter().enumerate() {
            next.push(v);
            let half = was.next();
            if let Some(v) = add.remove(&k) {
                next.push(v);
                marks.extend([true, true]);
            } else {
                marks.extend(half);
            }
        }
        (vs, halves) = (next, marks);
    }
    Ok((vs, halves))
}

/// The vertices [`least_radius`] measures for one unit of work.
const RUN_BLOCK: usize = 1024;

/// The least radius the curve check allows the run through `vs`, as near as its vertices tell: its
/// box over its length. A unit of work, and the stop polled, for each [`RUN_BLOCK`] of them begun.
fn least_radius(vs: &[Placed], budget: &mut Budget, stop: &Stop) -> Result<f64, SsiError> {
    let mut hull = Hull3d::EMPTY;
    let mut len = 0.0;
    let mut last: Option<Point3> = None;
    for block in vs.chunks(RUN_BLOCK) {
        budget.charge(1)?;
        stop.check()?;
        for v in block {
            len += last.map_or(0.0, |p| (v.p - p).length());
            last = Some(v.p);
            hull.add(v.p);
        }
    }
    let size = (hull.finish()).map_or(f64::INFINITY, |b| b.size().length());
    Ok(scx_curve::bounded_radius_tol(size, len))
}

/// The radius of the circle through three points; infinite or NaN where they are in line.
fn through_radius(a: Point3, m: Point3, b: Point3) -> f64 {
    let (x, y, z) = (m - a, b - m, b - a);
    x.length() * y.length() * z.length() / (2.0 * x.cross(y).length())
}

/// How many times the curve check's least radius a bend may be for [`bent_through`] to halve its
/// spans whether they are chords or not: well past the few percent a cubic on spans of eight
/// degrees is out by.
const TIGHT_BEND: f64 = 2.0;

/// The chord above which [`bent_through`] tries to split a cubic's span in such a bend once more,
/// mm: its halves are four of the check's inner pole zones and up. Not a bound on the spans left:
/// one whose split cannot be solved or does not help the turn, or that the last round leaves, is
/// longer. A bend cut off as an edge of its own ([`scx_curve::bend_pieces`]) is cut
/// inside a span, and with spans of `1.2e-6` there no cut left both its parts out of that zone.
const TIGHT_SPAN: f64 = 8.0 * INNER_POLE_ZONE;

/// The rounds [`bent_through`] halves spans in at most: from the field's own step to the
/// check's place in halvings, `log2(1e-2 / 1e-6)`.
const BEND_ROUNDS: usize = 14;

/// What [`proved`] made of a crossing run.
enum Proof {
    /// The march's branch, proved within the bar.
    Proved(Box<Branch>),
    /// Not for the march (an end at a crossing node or a pole): the dense cubic's, chosen up
    /// front.
    Cubic,
    /// The march could not solve or prove it, or its bounds passed the bar.
    Refused,
}

/// A seam node's point solved on the seam line ([`super::march::seam_point`]): its uv on the
/// net side, on the field side, its point and the surfaces' gap there.
#[derive(Clone, Copy, Debug)]
struct SeamPoint {
    uv: Point2,
    q: Point2,
    p: Point3,
    gap: f64,
}

/// `vs`, a run the dense cubic writes, with each end at a seam node (of `nodes`) moved to the
/// node's point solved on the seam line as the march solves a proved arc's end there
/// ([`super::march::seam_point`], PF1528), once per node (`solved`), so the arcs on the node's
/// two sides meet on the net side (row PF970: a proved arc's end was solved there and the
/// dense cubic's next to it was not, 7e-8 apart in the net's uv, so the Boolean could not join
/// their pcurves and fitted the screw face's own over 7.7 turns).
/// The end keeps its field coordinate across the seam exactly, the edge of the extent it
/// lies on; its distance bound grows by how far it moved. An end that will not solve there,
/// or would move further than the march lets a traced point (a curve near tangent to the
/// seam line), stays.
fn on_seams(
    (out, over): (&Out<'_>, &Extent2d),
    mut vs: Vec<Placed>,
    ends: [End; 2],
    nodes: &[Node],
    solved: &mut BTreeMap<usize, Option<SeamPoint>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, SsiError> {
    let (surfaces, extents) = if out.nside == 0 {
        ([out.ns, out.fs], [out.ne, over])
    } else {
        ([out.fs, out.ns], [over, out.ne])
    };
    let last = vs.len().saturating_sub(1);
    for (end, i) in ends.into_iter().zip([0, last]) {
        let End::Node(n) = end else { continue };
        if nodes.get(n).is_none_or(|x| x.kind != NodeKind::Seam) {
            continue;
        }
        let Some(v) = vs.get(i).copied() else {
            continue;
        };
        let at = if let Some(at) = solved.get(&n) {
            *at
        } else {
            let uv = if out.nside == 0 {
                [v.uv, v.q]
            } else {
                [v.q, v.uv]
            };
            let tol = out.bar / PROVED_SHARE;
            let got =
                super::march::seam_point(surfaces, extents, uv, v.p, tol, out.floor, budget, stop)?
                    .map(|(uv, p, gap)| {
                        let [a, b] = uv;
                        let (uv, q) = if out.nside == 0 { (a, b) } else { (b, a) };
                        SeamPoint { uv, q, p, gap }
                    });
            solved.insert(n, got);
            got
        };
        let Some(at) = at else { continue };
        // The field coordinate across the seam stays this end's own extent edge (the other
        // side's end is a period away, past half the extent).
        let keep = |own: f64, solved: f64, lo: f64, hi: f64| {
            if (own - solved).abs() > 0.5 * (hi - lo) {
                own
            } else {
                solved
            }
        };
        let q = Point2::new(
            keep(v.q.x, at.q.x, over.x_min(), over.x_max()),
            keep(v.q.y, at.q.y, over.y_min(), over.y_max()),
        );
        if let Some(slot) = vs.get_mut(i) {
            *slot = Placed {
                uv: at.uv,
                p: at.p,
                q,
                inside: v.inside,
                past: v.past,
                err: up(v.err + (at.p - v.p).length()),
                residual: v.residual.max(at.gap),
                apart: 0.0,
            };
        }
    }
    Ok(vs)
}

/// The branch through a crossing run's vertices `vs` (oriented, with `ends`: [`prepared`]) as
/// the march writes its own (module docs, "Proved branches"): the vertices thinned to the
/// march's step and proved span by span by its certificate at an eighth of the bar
/// ([`super::march::through`]). [`Proof::Cubic`] where a run ends at a crossing node or a
/// pole (of `nodes`): that route is chosen up front, and [`branch`] writes it.
/// [`Proof::Refused`] where the march cannot solve or prove it, where its residuals pass the
/// bar, or where its distance to the intersection passes the larger of the bar and the run's
/// rounding floor: [`branch`] writes it then too, scx's own fallback (PF1216,
/// [`Owed::ScxRetry`]).
///
/// The floor (row PF5303, ruled 12-17 (a), [`super::march::rounding_floor`]) is read from the
/// traced points alone: the least distance the march's Krawczyk test can prove at each, the
/// surfaces' enclosures' rounding at the point's size over the angle they cross at, and its
/// greatest over the run. Where the surfaces cross at a small angle no split of a span gets
/// under it, so a proof within it is kept with its bound, which the caller judges as any
/// loose one (the viviani sphere/cylinder pair at R 1e4 grazing 2e-5 apart, crossing at
/// 6.3e-5 rad: the march's 4.3e-6 against the cubic's 6.7e-5, at 22328 knots against
/// 163630). Where they cross steeply the floor is far under the bar and the bar decides
/// alone (a saddle's gap of 3e-7 read as its hyperbola: there the cubic stays the closer).
fn proved(
    (out, over): (&Out<'_>, &Extent2d),
    vs: &[Placed],
    ends: [End; 2],
    closed: bool,
    nodes: &[Node],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof, SsiError> {
    // An end at a seam node is a point of the curve on the seam line, solved there as on
    // the rim; at a crossing or a pole the run stays the cubic's.
    let seam = |e: &End| match e {
        End::Node(n) => nodes.get(*n).is_some_and(|x| x.kind == NodeKind::Seam),
        End::Rim(_) => true,
    };
    if !ends.iter().all(seam) {
        return Ok(Proof::Cubic);
    }
    let (surfaces, extents) = if out.nside == 0 {
        ([out.ns, out.fs], [out.ne, over])
    } else {
        ([out.fs, out.ns], [over, out.ne])
    };
    let pts: Vec<([Point2; 2], Point3)> = vs
        .iter()
        .map(|v| {
            let uv = if out.nside == 0 {
                [v.uv, v.q]
            } else {
                [v.q, v.uv]
            };
            (uv, v.p)
        })
        .collect();
    let tol = out.bar / PROVED_SHARE;
    // A run that returns to its start is a loop only where both its ends are on the rim
    // (`Ends::Closed`); at a seam node it is an arc from the node back to it.
    let looped = closed && matches!(ends, [End::Rim(_), End::Rim(_)]);
    let Some(mut b) = super::march::through(
        surfaces, extents, &pts, looped, tol, out.floor, out.rule, budget, stop,
    )?
    else {
        return Ok(Proof::Refused);
    };
    let within = |o: &OnSurface| matches!(o, OnSurface::Within(l) if l.mm() <= out.bar);
    let CurveBound::ToIntersection(d) = b.certificate.curve else {
        return Ok(Proof::Refused);
    };
    if !b.certificate.on_surface.iter().all(within) {
        return Ok(Proof::Refused);
    }
    // The distance's bar is the larger of the tolerance's and the run's rounding floor
    // (row PF5303), a function of the traced points alone.
    // perf: the floor is read only for a proof past the tolerance's bar, whose answer it
    // decides; a run within that bar is kept whatever the floor.
    if d.mm() > out.bar {
        let floor = super::march::rounding_floor(surfaces, extents, &pts, budget, stop)?;
        if d.mm() > floor {
            return Ok(Proof::Refused);
        }
    }
    b.ends = match ends {
        [a, e] if closed && matches!((a, e), (End::Rim(_), End::Rim(_))) => Ends::Closed,
        [start, end] => Ends::Open { start, end },
    };
    Ok(Proof::Proved(Box::new(b)))
}

/// A run's vertices as a branch reads them (module docs), oriented along `n_a x n_b`, and its
/// ends; `None` when it has no length.
/// An open thin lens at a crossing node (row PF1093 rule 2): the node `n`, the two branches
/// that end at it (its only ends, each running on to a rim), and the one branch that runs
/// rim to rim across the same two rims; `None` when the traced curves hold no such shape.
/// The two branches at the node and the third bound a sliver between the rims.
fn lens_node(traced: &Traced) -> Option<(usize, [usize; 3])> {
    let rim_of = |e: End| match e {
        End::Rim(r) => Some(r),
        End::Node(_) => None,
    };
    for (n, node) in traced.nodes.iter().enumerate() {
        if node.kind != NodeKind::Crossing {
            continue;
        }
        // The branches with an end at `n`, and each one's other end's rim.
        let mut at = Vec::new();
        for (k, b) in traced.branches.iter().enumerate() {
            if let Ends::Open { start, end } = b.ends {
                for (here, other) in [(start, end), (end, start)] {
                    if here == End::Node(n) {
                        at.push((k, rim_of(other)));
                    }
                }
            }
        }
        let [(x, Some(rx)), (y, Some(ry))] = at[..] else {
            continue;
        };
        if x == y {
            continue;
        }
        let across: Vec<usize> = (0..traced.branches.len())
            .filter(|&k| {
                k != x
                    && k != y
                    && traced.branches.get(k).is_some_and(|b| match b.ends {
                        Ends::Open {
                            start: End::Rim(a),
                            end: End::Rim(c),
                        } => (a, c) == (rx, ry) || (a, c) == (ry, rx),
                        _ => false,
                    })
            })
            .collect();
        if let [l] = across[..] {
            return Some((n, [x, y, l]));
        }
    }
    None
}

/// Answers the open lens `found` ([`lens_node`]) by its rim-to-rim branch alone when the
/// region its three branches span, with a margin, is proved within the coincidence on the
/// side between them and meets no other branch or touch ([`open_lens`]): the sliver between
/// the curves then lies on both surfaces within the coincidence, the thin-lens claim of a
/// closed loop (SS4) made for one the rims cut open. The two branches at the node and the
/// node go; the kept branch's ends are rim ends, as the topology takes them. Returns whether
/// it was answered; a lens not proved keeps every curve.
fn merge_lens(
    traced: &mut Traced,
    hulls: &mut Vec<Option<Extent2d>>,
    (n, own): (usize, [usize; 3]),
    around: &Around<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let Some(b) = own
        .iter()
        .map(|&k| hulls.get(k).copied().flatten())
        .try_fold(None::<Extent2d>, |acc, h| {
            let h = h?;
            Some(Some(acc.map_or(h, |a| a.union(h))))
        })
        .flatten()
    else {
        return Ok(false);
    };
    if !open_lens(&own, b, hulls, around, budget, stop)? {
        return Ok(false);
    }
    let [x, y, _] = own;
    let mut k = 0;
    traced.branches.retain(|_| {
        k += 1;
        k - 1 != x && k - 1 != y
    });
    let mut k = 0;
    hulls.retain(|_| {
        k += 1;
        k - 1 != x && k - 1 != y
    });
    traced.nodes.remove(n);
    let renumber = |e: &mut End| {
        if let End::Node(m) = e
            && *m > n
        {
            *m -= 1;
        }
    };
    for b in &mut traced.branches {
        if let Ends::Open { start, end } = &mut b.ends {
            renumber(start);
            renumber(end);
        }
    }
    Ok(true)
}

fn prepared(
    out: &Out<'_>,
    run: Vec<Placed>,
    cuts: [Cut; 2],
    closed: bool,
) -> Option<(Vec<Placed>, [End; 2])> {
    // A vertex is kept only where it moves the arc length, so the knots below increase:
    // a chord shorter than the running length's rounding adds no knot (and no vertex).
    // Nor does a chord within its ends' own rounding: a span of a few ulps has a tangent
    // and a derivative of rounding over its length, noise a cubic (or an integrand along
    // it) cannot use. The run's last vertex (a cut) stays, in place of the one before.
    let mut vs: Vec<Placed> = Vec::with_capacity(run.len());
    let mut len = 0.0_f64;
    let count = run.len();
    for (i, v) in run.into_iter().enumerate() {
        match vs.last() {
            None => vs.push(v),
            Some(l) => {
                let gap = (v.p - l.p).length();
                let size = l.p.to_array().iter().fold(1.0_f64, |m, x| m.max(x.abs()));
                let next = len + gap;
                if gap <= SLIVER * f64::EPSILON * size {
                    if i + 1 == count
                        && vs.len() > 1
                        && let Some(slot) = vs.last_mut()
                    {
                        *slot = v;
                    }
                } else if next > len {
                    len = next;
                    vs.push(v);
                }
            }
        }
    }
    // A cut (a rim, a seam, a node) falls wherever the chain crosses it between two
    // vertices; one within test 15's zone of the next vertex would write a span the body
    // check reads as an inner pole ([`INNER_POLE_ZONE`], PF2247: a sphere's seam cut 2.4e-7
    // short of the vertex after it, beside the pole). That vertex is dropped and the cut
    // stays. The chord from the cut to the vertex after lies, at each parameter, within the
    // dropped gap of the chord from the dropped vertex to the same one (the two differ by
    // `(1 - s) (cut - dropped)`), so the cut's bound takes the larger of the two ends' bounds
    // plus the gap.
    if !closed {
        for at_start in [true, false] {
            let n = vs.len();
            if n < 3 {
                break;
            }
            let (end, next) = if at_start { (0, 1) } else { (n - 1, n - 2) };
            let (Some(e), Some(d)) = (vs.get(end).copied(), vs.get(next).copied()) else {
                break;
            };
            let gap = (d.p - e.p).length();
            if gap <= INNER_POLE_ZONE {
                vs.remove(next);
                let end = if at_start { 0 } else { n - 2 };
                if let Some(slot) = vs.get_mut(end) {
                    slot.err = up(e.err.max(d.err) + up(gap));
                }
            }
        }
    }
    // A closed run whose last vertex is already its first (BO23) is not closed again: a
    // second copy is a span of no length, which no knot vector takes.
    if closed
        && vs.len() > 2
        && let (Some(&f), Some(l)) = (vs.first(), vs.last())
        && len + (l.p - f.p).length() > len
    {
        vs.push(f);
    }
    if vs.len() < 2 {
        return None;
    }
    let field_rim = if out.nside == 0 { Rim::B } else { Rim::A };
    let net_rim = if out.nside == 0 { Rim::A } else { Rim::B };
    let to_end = |c: Cut| match c {
        Cut::RimNet => End::Rim(net_rim),
        Cut::RimField => End::Rim(field_rim),
        Cut::Seam(n, _) | Cut::Node(n) => End::Node(n),
    };
    let mut ends = cuts.map(to_end);
    // The orientation, at the middle chord.
    let m = (vs.len() - 1) / 2;
    if let (Some(a), Some(b)) = (vs.get(m), vs.get(m + 1)) {
        let nn = out.ns.normal(a.uv, [Approach::Above; 2]);
        let nf = out.fs.normal(a.q, [Approach::Above; 2]);
        if let (Some(nn), Some(nf)) = (nn, nf) {
            let (na, nb) = if out.nside == 0 {
                (nn.as_vec(), nf.as_vec())
            } else {
                (nf.as_vec(), nn.as_vec())
            };
            if (b.p - a.p).dot(na.cross(nb)) < 0.0 {
                vs.reverse();
                ends.reverse();
            }
        }
    }
    Some((vs, ends))
}

/// The pin's `collapse_pole_spans` (`intersect/surface_intersector/p2.rs`, #30534), on a
/// run's vertices bound for [`branch`] (the dense cubic): a chord no longer than test 15's
/// zone ([`INNER_POLE_ZONE`]) is a span the body check reads as an inner pole, so one of its
/// ends is dropped and the chord merges into its neighbour, in the pin's order
/// ([`scx_curve::collapse_pole_spans`], the one rule a crease meet's stations keep too). A
/// run with no short chord is returned unchanged, after one pass.
///
/// The pin asks whether the merged span keeps the trace's accuracy by sampling it against
/// both surfaces (`run_span_keeps_accuracy`). Here it is proved, as [`prepared`]'s end
/// drop proves its own: with `m` dropped and `k` the short chord's other end, the merged
/// chord lies at each parameter within `|m - k|` of the chord it replaces (the two differ
/// by `s (k - m)`), so `k`'s bound takes the larger of the two ends' bounds plus that gap.
/// A merge is taken only where `k`'s new bound stays within the bar. The branch's
/// certificate ([`branch`]) adds the chain's `sag` to the vertices' bounds, so a merged run
/// may pass the bar by it; the caller then refits the branch as any loose one, from the
/// surfaces (a plane 1e-9 off a dome's seam plane: clean, where merging only within the bar
/// less the sag left short chords the check refused). A run one of whose bounds passes the
/// bar less the sag before any merge is loose already and is left as it is: merges there left
/// a branch the refit could not write (refused `Uncertified`, a plane 1e-9 off the seam plane
/// of a dome tilted the other way).
///
/// A run the march proves ([`proved`]) is left as it is: its vertices on the nets' knot
/// lines bound its spans.
///
/// Work: one pass over the run where no chord is short (every run the check passed before).
/// Otherwise one pass for the largest bound, the helper's scan, and one pass to keep the
/// vertices left: `O(n)` per merge (the kept indices' tail moves down).
fn collapse_pole_spans(vs: &mut Vec<Placed>, bar: f64, sag: f64) {
    let short = |a: &Placed, b: &Placed| (b.p - a.p).length() <= INNER_POLE_ZONE;
    if !vs.windows(2).any(|w| matches!(w, [a, b] if short(a, b))) {
        return;
    }
    let worst = vs.iter().map(|v| v.err).fold(0.0_f64, f64::max);
    if worst.is_nan() || worst > bar - sag {
        return;
    }
    let mut bounds: Vec<(f64, f64)> = vs.iter().map(|v| (v.err, v.residual)).collect();
    let mut kept: Vec<usize> = (0..vs.len()).collect();
    let at = |i: usize| vs.get(i).map(|v| v.p);
    scx_curve::collapse_pole_spans(
        &mut kept,
        |a, b| matches!((vs.get(a), vs.get(b)), (Some(a), Some(b)) if short(a, b)),
        // The bound of `k` once `m` beside it is dropped, where it stays within the bar.
        |m, k| {
            let (Some(p), Some(q), Some(&(em, rm)), Some(&(ek, rk))) =
                (at(m), at(k), bounds.get(m), bounds.get(k))
            else {
                return false;
            };
            let err = up(ek.max(em) + up((q - p).length()));
            if err > bar {
                return false;
            }
            if let Some(slot) = bounds.get_mut(k) {
                *slot = (err, rk.max(rm));
            }
            true
        },
    );
    let mut next = kept.iter().peekable();
    let mut i = 0;
    vs.retain_mut(|v| {
        let keep = next.next_if_eq(&&i).is_some();
        if let Some(&(err, residual)) = bounds.get(i).filter(|_| keep) {
            v.err = err;
            v.residual = residual;
        }
        i += 1;
        keep
    });
}

/// The march's certificate proves a run's spans within the bar over this (an eighth): its
/// step's room (`FIT`) is then that of the trace, so its spans come out about as close as
/// the chords' were.
const PROVED_SHARE: f64 = 8.0;

/// Whether a crossing run lies off a NURBS field side the whole way, so that no point of the
/// two surfaces' intersection is on it (row PF7015): a form that holds the patch may have
/// another sheet, which the net side crosses too, with every foot inside the patch and none
/// near (two blends' patches, 1.3 mm off). A point of the form's zero set the run stands for
/// is within the ends' bound plus the sag of its chord; the distance to the patch changes by
/// no more than the way gone, so along a chord it is at least half of what the two ends'
/// distances have over the chord's length. Those are the ends' proved lower bounds
/// ([`Placed::apart`]), never their feet's distances, which are upper ones. Where that is more
/// than the bound on every chord, none of those points is on the patch. A run part of which
/// may be on it is kept.
fn off_the_field(out: &Out<'_>, vs: &[Placed], sag: f64) -> bool {
    matches!(out.fs, Surface::Nurbs(_))
        && vs.len() > 1
        && vs.windows(2).all(|w| match w {
            [a, b] => {
                let ends = below(a.apart + b.apart);
                let near = 0.5 * below(ends - up((b.p - a.p).length()));
                let size = a.p.max_dimension().max(b.p.max_dimension());
                near > up(up(a.err.max(b.err) + sag) + gamma(64) * size)
            }
            _ => false,
        })
}

/// A bound of how far the chords of `vs` stand from the net side `ns` where they cross a knot line
/// of it between two vertices, 0 with none. A second partial bounds a
/// chord's sag only between knot lines, as the surface may turn at one; the traces keep a vertex
/// there, but one beside another may have been dropped since ([`prepared`],
/// [`collapse_pole_spans`]). Between two such places the surface along the chord is within its
/// sag of the chord of the two, which is no farther from the whole chord than they are.
///
/// The crossing's own coordinate is the knot, never a place worked out along the chord, which may
/// round to the chord's end; the other one, the surface there and the chord's point are enclosed.
/// `None` where the knot lines cannot be told ([`NurbsSurface::knot_lines`]) or the surface there
/// has no box: nothing is proved of the chords then (t2 1275K).
fn knots_missed(ns: &Surface, vs: &[Placed]) -> Option<f64> {
    let (Surface::Nurbs(n), Some(e)) = (ns, Extent2d::hull(vs.iter().map(|v| v.uv))) else {
        return Some(0.0);
    };
    let lines = |axis: ParamAxis, lo: f64, hi: f64| -> Option<Vec<f64>> {
        Some(n.knot_lines(axis, lo, hi)?.map(|k| k.at).collect())
    };
    let us = lines(ParamAxis::U, e.x_min(), e.x_max())?;
    let ws = lines(ParamAxis::V, e.y_min(), e.y_max())?;
    let mut most = 0.0_f64;
    if us.is_empty() && ws.is_empty() {
        return Some(most);
    }
    for w in vs.windows(2) {
        let [a, b] = w else { continue };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (ks, p, q, r, s) = match axis {
                ParamAxis::U => (&us, a.uv.x, b.uv.x, a.uv.y, b.uv.y),
                ParamAxis::V => (&ws, a.uv.y, b.uv.y, a.uv.x, b.uv.x),
            };
            let (lo, hi) = (p.min(q), p.max(q));
            let from = ks.partition_point(|&k| k <= lo);
            for &k in ks.iter().skip(from).take_while(|&&k| k < hi) {
                let t = (Ivl::from(k) - Ivl::from(p)) / (Ivl::from(q) - Ivl::from(p));
                let along = |x: f64, y: f64| Ivl::from(x) + (Ivl::from(y) - Ivl::from(x)) * t;
                let other = along(r, s);
                let (from, to) = (other.lo.max(r.min(s)), other.hi.min(r.max(s)));
                let at = match axis {
                    ParamAxis::U => Extent2d::from_bounds(k, from, k, to),
                    ParamAxis::V => Extent2d::from_bounds(from, k, to, k),
                }?;
                let on = ns.box_over(at)?;
                let (least, greatest) = (on.min(), on.max());
                let off = Vec3::new(
                    Ivl::new(least.x, greatest.x) - along(a.p.x, b.p.x),
                    Ivl::new(least.y, greatest.y) - along(a.p.y, b.p.y),
                    Ivl::new(least.z, greatest.z) - along(a.p.z, b.p.z),
                );
                let off = off.norm().hi;
                if !off.is_finite() {
                    return None;
                }
                most = most.max(off);
            }
        }
    }
    Some(most)
}

/// One output branch from a run's vertices `vs` and `ends` ([`prepared`]), on a chord-length
/// parameter, with its certificate: `claim` of the bound its vertices' errors and the chords'
/// sag give (a contact chain's vertices are within the coincidence of the field side). `over`: the
/// field side's extent as the run is read over ([`run_extent`]).
///
/// # Errors
///
/// [`SsiError::Refuted`] at the vertex farthest from the field side, where a crossing's
/// vertex is farther from it than the bound: a crossing, not placed, is no contact.
#[allow(clippy::needless_pass_by_value)] // Built for its own run, as `prepared` hands it on.
fn branch(
    (out, over): (&Out<'_>, &Extent2d),
    (vs, halves): (Vec<Placed>, Vec<bool>),
    ends: [End; 2],
    closed: bool,
    chain: &Chain,
    claim: fn(Length) -> CurveBound,
    nodes: &[Option<TouchEnd>; 2],
) -> Result<Option<Branch>, SsiError> {
    let at = vs.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p);
    let bad = |_| unresolved_at(at, 0.0);
    let round = run_rounding(&vs);
    let step = |f: &dyn Fn(&Placed) -> Point2| {
        vs.windows(2).fold(0.0_f64, |m, w| match w {
            [a, b] => {
                let d = f(b) - f(a);
                m.max(d.x.abs() + d.y.abs())
            }
            _ => m,
        })
    };
    let hn = step(&|v| v.uv);
    // The net side's rounding, and what its chords miss at a knot line between two vertices.
    let missed = up(round + knots_missed(out.ns, &vs).ok_or_else(|| unresolved_at(at, 0.0))?);
    // The field side's chords' second derivative, each span by its own uv step ([`along`]).
    let bend_f = |k: [f64; 3]| {
        vs.windows(2).fold(0.0_f64, |m, w| match w {
            [a, b] => m.max(along(b.q - a.q, k)),
            _ => m,
        })
    };
    let residual = vs.iter().fold(0.0_f64, |e, v| e.max(v.residual));
    // Each curve is its chord's bound plus its distance from the chord (module docs,
    // "Cubic branches"); a pcurve's distance maps to space by the side's first partials
    // over the box of its control points. A span is cubic only where its certificate still
    // meets the bar and the cubic strays from its chord no more than the chord may from the
    // intersection; a branch whose pcurves' bounds would then pass the bar is all chords.
    let cubic_limit = swerve_limit(out, chain, round);
    let chords = |_: f64| -1.0;
    // The sides' NURBS forms over their extents, which the bounds below enclose over boxes.
    // The net side's only where a bound below needs it.
    let nn = OnceCell::new();
    let nn = || nn.get_or_init(|| out.ns.to_nurbs(out.ne).ok()).as_ref();
    let nf = out.fs.to_nurbs(over).map_err(|_| unresolved_at(at, 0.0))?;
    // The net side's chords' distances the arcs bound, span by span: along the chords they were
    // traced by, so not along the halves [`bent_through`] made.
    let mut known = Vec::new();
    if halves.contains(&true) {
        known.extend(vs.windows(2).zip(&halves).map(|(w, half)| match w {
            [a, b] if !half => up(0.125 * along(b.uv - a.uv, [chain.d2; 3])).min(chain.net),
            _ => f64::INFINITY,
        }));
    }
    let mut built = None;
    for limit in [&cubic_limit as &dyn Fn(f64) -> f64, &chords] {
        let cubic = Cubic::new(out, &vs, closed, limit);
        // The net side's chords: the arcs' spacing bounds their bend too (the chain's `net`).
        let mut on_n = up(up(0.125 * hn * hn * chain.d2).min(chain.net) + missed);
        let (box_n, box_f) = (cubic.box_n.extent(), cubic.box_f.extent());
        if !known.is_empty() {
            // The halves over the run's box, the others as known.
            let (_, d2) = nn()
                .and_then(|n| jet_bounds(n, box_n))
                .ok_or_else(|| unresolved_at(at, 0.0))?;
            let far = (vs.windows(2).zip(&known)).fold(0.0_f64, |m, (w, known)| match w {
                [a, b] => m.max(up(0.125 * along(b.uv - a.uv, d2)).min(*known)),
                _ => m,
            });
            on_n = up(far + missed);
        }
        let jet_f = jet_bounds(&nf, box_f).ok_or_else(|| unresolved_at(at, 0.0))?;
        let curved = cubic.spans.iter().any(|s| s.cubic);
        // What the spans' swerves add to a chord's bound, the largest of each apart: a chord's
        // too, its controls rounded where they lie on the chart.
        let swerve = |j: [f64; 2], on: fn(&Swerve) -> [f64; 2]| {
            let most = (cubic.spans.iter()).fold(0.0_f64, |m, s| m.max(across(on(s), j)));
            up(up(cubic.dev3 + most) + if curved { round } else { 0.0 })
        };
        let mut on_f = up(residual + 0.125 * bend_f(jet_f.1) + round);
        let (j1n, _) = nn()
            .and_then(|n| jet_bounds(n, box_n))
            .ok_or_else(|| unresolved_at(at, 0.0))?;
        on_n = up(on_n + swerve(j1n, |s| s.uv));
        on_f = up(on_f + swerve(jet_f.0, |s| s.q));
        // A side over the bar: each span's chord and swerve bounded together, over the box of
        // the run's uv, then over halves of the run, each over its own box ([`spans_off`]). The
        // net side's chords, as the arcs' spacing bounded them square by square (research 87
        // "QK3a as built"): the cell's bound and the run box's both hold for every partial
        // there, so the smaller of each starts the halving. Where the vertices' own part
        // leaves nothing of the bar, no span can meet it.
        // perf: up to `2^BEND_DEPTH` boxes a side, only for a run over the bar.
        let own = up(missed + if curved { round } else { 0.0 });
        let need = out.bar - own;
        if on_n > out.bar && need > 0.0 {
            if known.is_empty() {
                known = vec![chain.net; vs.len().saturating_sub(1)];
            }
            // No arc's cell need hold a half.
            let cell = if halves.contains(&true) {
                f64::INFINITY
            } else {
                chain.d2
            };
            let far = nn().map_or(f64::INFINITY, |n| {
                let side = Side {
                    n,
                    at: |v| v.uv,
                    swerve: |s| s.uv,
                    whole: box_n,
                    known: &known,
                };
                jet_bounds(n, box_n).map_or(f64::INFINITY, |(d1, d2)| {
                    let d2 = d2.map(|x| x.min(cell));
                    spans_off(&side, &vs, &cubic.spans, (d1, d2), need, BEND_DEPTH)
                })
            });
            on_n = on_n.min(up(far + own));
        }
        let own = up(residual + if curved { 2.0 * round } else { round });
        let need = out.bar - own;
        if on_f > out.bar && need > 0.0 {
            let side = Side {
                n: &nf,
                at: |v| v.q,
                swerve: |s| s.q,
                whole: box_f,
                known: &[],
            };
            let far = spans_off(&side, &vs, &cubic.spans, jet_f, need, BEND_DEPTH);
            on_f = on_f.min(up(far + own));
        }
        let dist = up(cubic.reach_err + chain.sag + 2.0 * round);
        let over = on_n.max(on_f) > out.bar;
        built = Some((cubic, dist, on_n, on_f));
        if !(curved && over) {
            break;
        }
    }
    let Some((cubic, dist, on_n, on_f)) = built else {
        return Ok(None);
    };
    // Beside a proved crossing node, the spans the node bounds more tightly than their
    // vertices do (row PF2498, [`away_from_nodes`]).
    let (dist, away) = match away_from_nodes(&vs, nodes, cubic.dev3, chain.sag, round, out.bar) {
        Some((away, whole)) if whole < dist => (whole, Some(away)),
        _ => (dist, None),
    };
    // A point of the curve within its bound of the intersection is that near the field side,
    // so a vertex whose foot there is farther refutes the bound (row PF7015: the form's zero
    // set runs on past a patch's rim). A crossing so refuted is refused there: its curve is
    // not placed, and its distance to the surfaces alone would read as a contact's. A
    // contact's claim is that distance, and is widened to it. The converse is no proof: a
    // near foot says nothing of the intersection.
    let bound = |v: &Placed| match &away {
        Some(a)
            if !a
                .balls
                .iter()
                .flatten()
                .any(|(c, r)| (v.p - *c).length() <= r.mm()) =>
        {
            a.within.mm()
        }
        _ => dist,
    };
    let refuted = vs
        .iter()
        .filter(|v| v.residual > bound(v))
        .max_by(|a, b| a.residual.total_cmp(&b.residual));
    let (curve_bound, away) = match (refuted, claim(Length::from_mm(dist))) {
        (None, claimed) => (claimed, away),
        (Some(v), CurveBound::ToIntersection(_)) => {
            return Err(SsiError::Refuted {
                at: v.p,
                gap: Length::from_mm(v.residual),
            });
        }
        (Some(_), CurveBound::ToSurfaces(_)) => {
            let far = dist.max(on_n).max(on_f);
            (CurveBound::ToSurfaces(Length::from_mm(far)), None)
        }
    };
    let kv = KnotVector::new(3, cubic.knots).map_err(bad)?;
    let curve = NurbsCurve::new(kv.clone(), cubic.p3, None).map_err(bad)?;
    let cn = NurbsCurve::new(kv.clone(), cubic.pn, None).map_err(bad)?;
    let cf = NurbsCurve::new(kv, cubic.pf, None).map_err(bad)?;
    let (pa, pb, oa, ob) = if out.nside == 0 {
        (cn, cf, on_n, on_f)
    } else {
        (cf, cn, on_f, on_n)
    };
    let ends = match ends {
        [a, b] if closed && matches!((a, b), (End::Rim(_), End::Rim(_))) => Ends::Closed,
        [start, end] => Ends::Open { start, end },
    };
    Ok(Some(Branch {
        curve: Arc::new(curve),
        pcurves: [Curve2::Nurbs(Arc::new(pa)), Curve2::Nurbs(Arc::new(pb))],
        ends,
        certificate: Certificate {
            curve: curve_bound,
            on_surface: [
                OnSurface::Within(Length::from_mm(oa)),
                OnSurface::Within(Length::from_mm(ob)),
            ],
            away,
            definitions: None,
            walls: None,
            read: None,
            displaced: false,
            at_cut: false,
            stretch: None,
        },
    }))
}

/// Leaves a crossing branch's certificate `c` the claim that the curve lies near both surfaces
/// alone: within the largest of its bounds. It stays a crossing to its reader
/// ([`Branch::contact`]), its distance from one withheld ([`Branch::withheld`]).
fn near_surfaces(c: &mut Certificate) {
    let far = c
        .on_surface
        .iter()
        .fold(c.curve.to_surfaces(), |far, on| match on {
            OnSurface::Within(d) if d.mm() > far.mm() => *d,
            _ => far,
        });
    c.curve = CurveBound::ToSurfaces(far);
    c.away = None;
    c.definitions = None;
    c.walls = Some(Vec::new().into());
}

/// A crossing branch's bound away from the crossing nodes it ends at (row PF2498, as the
/// march's `certify` gives its own: [`Away`]). The trace's vertices beside a node where the
/// two surfaces are tangent carry wide distance bounds (the field's gradient vanishes at
/// the node, so a column root's bound grows as the node nears: on 26766's offset wall,
/// `2.5e-4` within `1e-6` of it, `1e-9` at `0.1`). Where the node `t` is proved a common
/// tangency of crossing kind ([`touch_end`], reach `t.err` to the intersection), every
/// point of a span within `far` of `t.point` lies within `t.err + far` of the intersection,
/// the node itself (the march's bound by a node). From each node end, the spans whose own
/// bound (their vertices' bounds, the cubic's distance from its chord `dev`, the chain's
/// sag `sag` and the rounding `round`, as [`branch`] bounds every span) passes the caller's
/// aim `aim` are the node's run, the span at the node always among them: a ball about the
/// node holds them (radius their farthest vertex from it plus `dev`, rounded up), and they
/// are bounded by the node. The rest keep their own bound, [`Away::within`]. The branch's
/// whole bound is then the larger of that and the node's bound over the ball. `None` where
/// no end is at a proved node, or the node runs leave no span between them.
///
/// The vertices are the trace's own: none is added, so this costs a pass over the run per
/// node end.
fn away_from_nodes(
    vs: &[Placed],
    nodes: &[Option<TouchEnd>; 2],
    dev: f64,
    sag: f64,
    round: f64,
    aim: f64,
) -> Option<(Away, f64)> {
    let spans = vs.len().checked_sub(1).filter(|&s| s > 0)?;
    let own = |i: usize| -> Option<f64> {
        let (a, b) = (vs.get(i)?, vs.get(i + 1)?);
        Some(up(up(a.err.max(b.err) + dev) + sag + 2.0 * round))
    };
    let mut balls = [None, None];
    let mut whole = 0.0_f64;
    let mut taken = [0_usize; 2];
    for (side, node) in nodes.iter().enumerate() {
        let Some(t) = node else { continue };
        let mut far = 0.0_f64;
        let mut k = 0;
        while k < spans {
            let i = if side == 0 { k } else { spans - 1 - k };
            if k > 0 && own(i)? <= aim {
                break;
            }
            let (a, b) = (vs.get(i)?, vs.get(i + 1)?);
            far = far
                .max((a.p - t.point).length())
                .max((b.p - t.point).length());
            k += 1;
        }
        let r = up(up(far + dev) + round);
        whole = whole.max(up(t.err + r));
        if let Some(slot) = balls.get_mut(side) {
            *slot = Some((t.point, Length::from_mm(r)));
        }
        if let Some(slot) = taken.get_mut(side) {
            *slot = k;
        }
    }
    let [first, last] = taken;
    if balls.iter().all(Option::is_none) || first + last >= spans {
        return None;
    }
    let mut within = 0.0_f64;
    for i in first..spans - last {
        within = within.max(own(i)?);
    }
    let balls = match balls {
        [None, b] => [b, None],
        b => b,
    };
    Some((
        Away {
            within: Length::from_mm(within),
            balls,
        },
        whole.max(within),
    ))
}

/// The touches of the critical cells (module docs, "Critical cells"): the cells whose boxes
/// lie within the coincidence of each other are one contact, answered at its deepest point;
/// one whose zeros span more than the coincidence, that a traced arc enters, or whose point
/// lies outside the field side's extent is refused where it lies.
///
/// The exception is a contact whose every square has its least point on the rim of the net side
/// ([`Near::rim`], row PF2112), with the deepest point's foot past the field side's extent
/// ([`rim_contact`]). A foot on the face but farther than the tolerance is refused, rim or not.
fn touches(
    out: &Out<'_>,
    near: &[Near],
    arcs: &[ArcOut],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Touch>, SsiError> {
    // An arc in a critical cell: the cell claimed every zero there, so the two disagree.
    for n in near {
        let slack = n.rect.max_dimension() * ROUNDING;
        if arcs.iter().any(|a| {
            a.verts
                .iter()
                .any(|(uv, _)| n.rect.contains_point(*uv, slack))
        }) {
            return Err(unresolved(&n.bbox));
        }
    }
    let boxes: Vec<Extent3d> = near.iter().map(|n| n.bbox).collect();
    let mut out_touches = Vec::new();
    for group in box_groups(&boxes, tol) {
        // The slopes of a contact join the group of the squares round it, and are
        // no touch themselves: a group of slopes alone is the side of a contact answered
        // elsewhere (a shallow loop's lens, row PF2874).
        let members: Vec<&Near> = group
            .iter()
            .filter_map(|&k| near.get(k))
            .filter(|n| n.claim == Claim::Contact)
            .collect();
        if members.is_empty() {
            continue;
        }
        let zeros = members
            .iter()
            .filter_map(|n| n.zeros)
            .reduce(Extent3d::union);
        if let Some(z) = zeros
            && diagonal(&z) > tol
            && !members.iter().any(|n| n.wide)
        {
            return Err(unresolved(&z));
        }
        let proved = members
            .iter()
            .copied()
            .filter(|n| n.proved)
            .reduce(|a, b| if b.depth < a.depth { b } else { a });
        let chosen = match proved {
            Some(n) => Some(n),
            None => unproved_member(out, &members, tol, budget, stop)?,
        };
        let Some(deepest) = chosen else {
            let all = members.iter().map(|n| n.bbox).reduce(Extent3d::union);
            return Err(all.map_or_else(|| unresolved_at(Point3::ORIGIN, tol), |b| unresolved(&b)));
        };
        // The point is on the net side; its foot on the field side must be within the
        // tolerance too. The field proves the touch against the form's zero set, which for a
        // fitted form runs on past the patch (the curves' gap of "ssi port slice 16 as
        // built"), so the foot's distance is checked here, as a seam loop's touch is.
        let p = out.place(deepest.uv, 0.0, budget, stop)?;
        let p = if p.inside && p.residual <= tol {
            p
        } else {
            // On the face but too far from it, the field and the surfaces disagree; off the rim,
            // a neighbour may hold the contact's other half. Neither says that the faces miss.
            if p.inside || !members.iter().all(|n| n.rim) {
                return Err(unresolved_at(p.p, tol));
            }
            match rim_contact(out, near, &group, tol, budget, stop)? {
                Some(p) => p,
                None => continue,
            }
        };
        out_touches.push(Touch {
            point: p.p,
            uv: if out.nside == 0 {
                [p.uv, p.q]
            } else {
                [p.q, p.uv]
            },
        });
    }
    Ok(out_touches)
}

/// The point of a contact on the net side's rim (`group` of `near`) whose deepest point misses the
/// field side's face; `None` where the contact is proved to be none of the faces. The rim bounds the
/// net side alone: the least point has no neighbour there, but the zeros beside it, or another
/// square of the group, may still be on the face (row PF7317). In turn:
/// - the deepest square whose proved point is on the face;
/// - no contact, where the zeros of every square of the group, its slopes' too, are proved off the
///   face ([`zeros_miss`]; a square with none has nothing to lose);
/// - the square whose proved point is nearest the face's edge, within the tolerance of it: the
///   zeros may reach the face there, and the point is as near both faces as any touch answered.
///
/// # Errors
///
/// [`SsiError::Unresolved`] where none of these holds, the budget's exhaustion and the stop's.
fn rim_contact(
    out: &Out<'_>,
    near: &[Near],
    group: &[usize],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, SsiError> {
    let squares = || group.iter().filter_map(|&k| near.get(k));
    let mut on: Option<(f64, Placed)> = None;
    let mut by: Option<(f64, Placed)> = None;
    for n in squares().filter(|n| n.proved && n.claim == Claim::Contact) {
        let p = out.place(n.uv, 0.0, budget, stop)?;
        if p.inside && p.residual <= tol {
            if on.as_ref().is_none_or(|(d, _)| n.depth < *d) {
                on = Some((n.depth, p));
            }
        } else {
            // `q` is the foot taken back to the face's edge.
            let off = (out.fs.point(p.q) - p.p).length();
            if off <= tol && by.as_ref().is_none_or(|(d, _)| off < *d) {
                by = Some((off, p));
            }
        }
    }
    if let Some((_, p)) = on {
        return Ok(Some(p));
    }
    for n in squares() {
        if let Some(z) = &n.zeros
            && !zeros_miss(out, n, z, budget, stop)?
        {
            return by.map_or_else(|| Err(unresolved(z)), |(_, p)| Ok(Some(p)));
        }
    }
    Ok(None)
}

/// Whether no zero of the square `n`, all of them in the box `z`, is on the field side's face: every
/// point of the square in `z` is off the face, its foot past a side of the extent ([`past_extent`])
/// or its box clear of the face ([`face_clear`]). Read part by part, the square cut in quarters up
/// to [`FLOOR_CUT_DEPTH`] times: the square's own box may reach the face where its points do not.
/// `false` where that is not proved within [`MISS_PARTS`]. The distance to the foot of the square's
/// point ([`Out::place`]) is no proof: a NURBS search's foot is the nearest only to a gap that grows
/// with the whole net, its part past the face included.
fn zeros_miss(
    out: &Out<'_>,
    n: &Near,
    z: &Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let widen = gamma(16) * largest(&[z.min(), z.max()]);
    let mut left = MISS_PARTS;
    let mut parts = vec![(n.rect, 0)];
    while let Some((q, depth)) = parts.pop() {
        budget.charge(1)?;
        stop.check()?;
        // The part's points in `z`, all that may be zeros.
        let at = match out.ns.box_over(q) {
            Some(b) => match b.intersect(*z) {
                Some(b) => b,
                None => continue,
            },
            None => *z,
        };
        if past_extent(out.fs, out.fe, out.sector, &at, widen, 0.0).is_some()
            || face_clear(out.fs, out.fe, &at, &mut left, budget, stop)?
        {
            continue;
        }
        if depth == FLOOR_CUT_DEPTH || left == 0 {
            return Ok(false);
        }
        let Some(cut) = quarters(&q) else {
            return Ok(false);
        };
        parts.extend(cut.map(|e| (e, depth + 1)));
    }
    Ok(true)
}

/// Whether no point of `s` over `e` is in the box `b`: `e` cut in quarters until every part's
/// certified box ([`Surface::box_over`]) misses `b`. `false` where a point of the surface found is
/// in `b`, or `left` parts (taken from it, each charged) do not prove it.
fn face_clear(
    s: &Surface,
    e: &Extent2d,
    b: &Extent3d,
    left: &mut u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let mut parts = vec![*e];
    while let Some(q) = parts.pop() {
        if *left == 0 {
            return Ok(false);
        }
        *left -= 1;
        budget.charge(1)?;
        stop.check()?;
        if s.box_over(q).is_some_and(|x| x.intersect(*b).is_none()) {
            continue;
        }
        if b.contains_point(s.point(q.mid()), 0.0) {
            return Ok(false);
        }
        let Some(cut) = quarters(&q) else {
            return Ok(false);
        };
        parts.extend(cut);
    }
    Ok(true)
}

/// `q` cut in quarters at its middle; `None` where a side is too short to halve.
pub(super) fn quarters(q: &Extent2d) -> Option<[Extent2d; 4]> {
    let m = q.mid();
    let halves = |lo: f64, m: f64, hi: f64| lo < m && m < hi;
    if !(halves(q.x_min(), m.x, q.x_max()) && halves(q.y_min(), m.y, q.y_max())) {
        return None;
    }
    let part = Extent2d::from_bounds;
    Some([
        part(q.x_min(), q.y_min(), m.x, m.y)?,
        part(q.x_min(), m.y, m.x, q.y_max())?,
        part(m.x, q.y_min(), q.x_max(), m.y)?,
        part(m.x, m.y, q.x_max(), q.y_max())?,
    ])
}

/// Which of `near` stand, by their places in it: all but the contacts at a net pole that a
/// traced arc, one of the vertex lists `arcs`, runs to (module docs, "Net pole"; row PF4788):
/// the pole is then a point of that arc's branch, and the squares beside it need not report it,
/// as they do not where their quotient off the pole has no zero. A square past the curve's
/// direction there still has one where that direction is its own side (a ball's seam meridian
/// tangent to the wall it is centred on: the curve leaves each pole along the seam), and its
/// two poles' contacts, in squares that share a side, were read as one contact a diameter wide
/// and refused. Dropped only where proved: every zero of the square lies within `tol` of the
/// pole's point, on whose side the square is, and an arc ends within `tol` of that point on the
/// same side and leaves it.
///
/// perf: one scan of the arcs per critical square on a pole side.
fn off_traced_poles(
    ns: &Surface,
    ns_box: &Extent2d,
    poles: [bool; 4],
    near: &[Near],
    arcs: &[&[(Point2, f64)]],
    tol: f64,
) -> Vec<bool> {
    let on_side = |p: Point2| {
        [
            p.x == ns_box.x_min(),
            p.x == ns_box.x_max(),
            p.y == ns_box.y_min(),
            p.y == ns_box.y_max(),
        ]
    };
    let runs_to = |k: usize, pole: Point3| {
        let ends_there = |uv: Point2| {
            // The arc's end is a root on the square's edge, which stands off the pole's side by
            // the root's own error: it is told by its place in space, on the pole's half.
            let near_side = match k {
                0 => uv.x < ns_box.mid().x,
                1 => uv.x > ns_box.mid().x,
                2 => uv.y < ns_box.mid().y,
                _ => uv.y > ns_box.mid().y,
            };
            near_side && ns.point(uv).distance(pole) <= tol
        };
        arcs.iter().any(|a| {
            let ends = [a.first(), a.last()];
            ends.into_iter().flatten().any(|v| ends_there(v.0))
                && a.iter().any(|v| ns.point(v.0).distance(pole) > tol)
        })
    };
    near.iter()
        .map(|n| {
            let Some(z) = n.zeros else { return true };
            let corners = [n.rect.min(), n.rect.max()].map(on_side);
            !(0..4).any(|k| {
                let side = corners.iter().any(|c| c.get(k) == Some(&true));
                if !side || poles.get(k) != Some(&true) {
                    return false;
                }
                let mid = n.rect.mid();
                let pole = ns.point(match k {
                    0 => Point2::new(ns_box.x_min(), mid.y),
                    1 => Point2::new(ns_box.x_max(), mid.y),
                    2 => Point2::new(mid.x, ns_box.y_min()),
                    _ => Point2::new(mid.x, ns_box.y_max()),
                });
                let far = Extent3d::hull([z.min(), z.max(), pole])
                    .map_or(f64::INFINITY, |h| diagonal(&h));
                far <= tol && runs_to(k, pole)
            })
        })
        .collect()
}

/// The contacts of `near` that `live` marks.
fn standing(near: &[Near], live: &[bool]) -> Vec<Near> {
    near.iter()
        .zip(live)
        .filter(|(_, live)| **live)
        .map(|(n, _)| n.clone())
        .collect()
}

/// The pieces read as valleys once the contacts that `live` marks are no isolated ones: for each
/// of `pieces`, a piece's own contacts by their places, whether it is asked, and the marks of the
/// contacts left when all asked are answered. A piece with no contact left is not asked: each it
/// gave is an arc's end ([`off_traced_poles`]) or a rim run's ([`touch_of_run`]), and it holds
/// no zero outside them.
fn left_by_valleys<'r>(
    live: &[bool],
    pieces: impl Iterator<Item = &'r Range<usize>>,
) -> (Vec<bool>, Vec<bool>) {
    let mut left = live.to_vec();
    let asked = pieces
        .map(|members| {
            let mut any = false;
            for x in left.get_mut(members.clone()).into_iter().flatten() {
                any |= core::mem::replace(x, false);
            }
            any
        })
        .collect();
    (asked, left)
}

/// A touch group's member to answer when none has its coincidence proved by the field:
/// where `W^k` vanishes at the deepest point (a collapsed corner of the net) the field
/// cannot decide it, so the point's foot on the field side does, within half the
/// coincidence. The one with the least residual, if any.
fn unproved_member<'n>(
    out: &Out<'_>,
    members: &[&'n Near],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<&'n Near>, SsiError> {
    let mut best: Option<(f64, &Near)> = None;
    for &n in members {
        let p = out.place(n.uv, 0.0, budget, stop)?;
        if p.residual <= 0.5 * tol && best.is_none_or(|(r, _)| p.residual < r) {
            best = Some((p.residual, n));
        }
    }
    Ok(best.map(|(_, n)| n))
}

/// The two ends of a square's edge `k` (a cell's: `u` low, `u` high, `v` low, `v` high), from its
/// start.
fn side_ends(uv: &Extent2d, k: usize) -> [Point2; 2] {
    let (lo, hi) = (uv.min(), uv.max());
    match k {
        0 => [lo, Point2::new(lo.x, hi.y)],
        1 => [Point2::new(hi.x, lo.y), hi],
        2 => [lo, Point2::new(hi.x, lo.y)],
        _ => [Point2::new(lo.x, hi.y), hi],
    }
}

/// Whether every other square of `uvs` with its edge `k` on the same side of the net side's extent
/// `ne` and an end of it at `p` reads the corner there as zero (`read`, of a square, the edge and
/// whether the corner is its last): `p` is the end `e` of the edge `k` of square `id`, whose own
/// quotient is zero there to its rounding ([`off_rim`]). The net's seam brings the two ends of that
/// side to one point: the square past it is asked too. Where one signs the value the corner's place
/// is not known, and the rim is not divided out.
fn corner_agreed(
    ns: &Surface,
    ne: &Extent2d,
    uvs: &[Extent2d],
    (id, k, e, p): (usize, usize, usize, Point2),
    tol: f64,
    read: &mut dyn FnMut(usize, usize, bool) -> bool,
) -> bool {
    let whole = side_ends(ne, k);
    let across = (whole.get(e) == Some(&p))
        .then(|| whole.get(1 - e).copied())
        .flatten()
        .filter(|q| (ns.point(*q) - ns.point(p)).length() <= tol);
    uvs.iter()
        .enumerate()
        .filter(|&(j, uv)| j != id && rim(uv, ne).get(k) == Some(&true))
        .all(|(j, uv)| {
            side_ends(uv, k)
                .into_iter()
                .zip([false, true])
                .filter(|&(q, _)| q == p || Some(q) == across)
                .all(|(_, last)| read(j, k, last))
        })
}

/// Whether a chord of `run` comes into one of `pieces`, boxes of the net side's uv, to the rounding
/// two runs are joined with ([`join_rim_runs`]). Every arc and rim span of a piece lies in its box,
/// and a clip or a seam's cut puts its vertex on a chord, so no part of one that a piece gave is
/// missed, whatever was cut off it. A chord beside a box may be taken as in it.
fn comes_into(run: &[Placed], pieces: &[Extent2d]) -> bool {
    pieces.iter().any(|x| {
        let near = 1e-12 * (1.0 + x.max_dimension() + x.mid().x.abs() + x.mid().y.abs());
        run.windows(2)
            .filter_map(|w| Extent2d::hull(w.iter().map(|v| v.uv)))
            .any(|chord| !chord.are_disjoint(x, near))
    })
}

/// One side of the net side's extent: `0` to `3` for `u` low, `u` high, `v` low, `v` high
/// (a cell's edge `k` on the rim lies on side `k`).
fn side_point(side: usize, fixed: f64, along: f64) -> Point2 {
    if side < 2 {
        Point2::new(fixed, along)
    } else {
        Point2::new(along, fixed)
    }
}

/// Whether two rim runs, over the spans `of` (each `[start, end, bend]`, `bend` its edge's second
/// partial's bound; the second run's interval within the first's), are proved within `near` of each
/// other at the same place all along the second: `at` gives both points at a place. The way from
/// one to the other is a curve that bends by no more than their two bounds together, so over a step
/// between two places it is no longer than the longer of its two ends and the step's sag, the step
/// being the one between the parameters read. From joint to joint of either, a step that does not
/// show it is halved. `false`, both runs kept, where a place is farther off than `near`, where
/// a step has no parameter inside it, and past as many places as a run's own vertices may be.
/// (One run's own vertices do not tell: a straight rim's are its two ends, which a bowed one may
/// share. Row PF8496, t2 1273F and 1275K.)
fn one_curve(at: &dyn Fn(f64) -> [Point3; 2], of: [&[[f64; 3]]; 2], near: f64) -> bool {
    let (Some(first), Some(last)) = (of[1].first(), of[1].last()) else {
        return false;
    };
    let (a, b) = (first[0], last[1]);
    let mut joints: Vec<f64> = (of.iter().flat_map(|o| o.iter()))
        .flat_map(|s| [s[0], s[1]])
        .filter(|x| (a..=b).contains(x))
        .collect();
    joints.sort_by(f64::total_cmp);
    joints.dedup();
    // Both points' rounding is in it.
    let apart = |x: f64| {
        let [p, q] = at(x);
        let size = p.max_dimension().max(q.max_dimension());
        up((p - q).length() + gamma(64) * size)
    };
    let mut steps: Vec<[(f64, f64); 2]> = (joints.windows(2))
        .filter_map(|w| match w {
            &[lo, hi] => Some([lo, hi].map(|x| (x, apart(x)))),
            _ => None,
        })
        .collect();
    if steps.is_empty() {
        return false;
    }
    let mut left = 1_u32 << 16;
    while let Some([(lo, from), (hi, to)]) = steps.pop() {
        let most = from.max(to);
        if from.is_nan() || to.is_nan() || most > near {
            return false;
        }
        // The largest bend of each run's spans over the step: one span of each, as the joints of
        // both are among the first steps' ends.
        let bend = of.iter().fold(0.0_f64, |sum, o| {
            let most =
                (o.iter().filter(|s| s[0] < hi && s[1] > lo)).fold(0.0_f64, |m, s| m.max(s[2]));
            up(sum + most)
        });
        let h = up(hi - lo);
        if up(most + up(up(0.125 * h * h) * bend)) <= near {
            continue;
        }
        let mid = lo + (hi - lo) * 0.5;
        if left == 0 || mid <= lo || mid >= hi {
            return false;
        }
        left -= 1;
        let mid = (mid, apart(mid));
        steps.extend([[(lo, from), mid], [mid, (hi, to)]]);
    }
    true
}

/// A bound of the second partial of the net side's form `n` along the edge `k` of its cell
/// `uv` ([`path_bend`] on that iso line): all that bends a chord of the edge. The cell's
/// largest second partial counts the ones across the edge too, and on a cell a few roundings
/// wide (a net cut just past a knot line) those are rounding over the width squared: a sag read
/// from them passed the tolerance at 65536 vertices (row PF8496).
fn edge_bend(n: &NurbsSurface<3>, uv: &Extent2d, k: usize) -> Option<f64> {
    let (u, v) = (
        Ivl::new(uv.x_min(), uv.x_max()),
        Ivl::new(uv.y_min(), uv.y_max()),
    );
    let (zero, one) = (Ivl::from(0.0), Ivl::from(1.0));
    let (at, d) = match k {
        0 => ([Ivl::from(uv.x_min()), v], [zero, one]),
        1 => ([Ivl::from(uv.x_max()), v], [zero, one]),
        2 => ([u, Ivl::from(uv.y_min())], [one, zero]),
        _ => ([u, Ivl::from(uv.y_max())], [one, zero]),
    };
    path_bend(n, at, d, [zero; 2])
}

/// One span of a rim in the net uv: (side, fixed parameter, start, end, strip, `[d2, bend]`).
type RimPart = (usize, f64, f64, f64, f64, [f64; 2]);

/// The longest step between two neighbours of `at`, in increasing order.
fn longest_step(at: &[f64]) -> f64 {
    at.windows(2).fold(0.0_f64, |m, w| match w {
        [p, q] => m.max(up(q - p)),
        _ => m,
    })
}

/// The rim spans of every cell (research 73 §34, each with its cell's largest second partial and
/// its edge's own, [`edge_bend`]), as chains along the extent's sides: the
/// spans of one side that abut (bit for bit, as the cells' edges do) are one run, its
/// vertices on the rim isocurve. Each span is spaced by its own edge's bend, with as many
/// vertices as keep each chord's sag within half of `bar`, and has its own strip as their
/// distance bound; the joint of two spans is a vertex, as the rim may turn there (a knot line
/// of full multiplicity: no second partial bounds a chord across it). The run's sag is the
/// largest of its spans'. A run on the high side of a parameter whose
/// every vertex lies within an eighth of the tolerance of the low side's point at the same
/// place ([`one_curve`]), where the low side has a run over it, is the other copy of one seam curve (the
/// net side is closed there): it is dropped, as is a run whose points all lie within a
/// quarter of the tolerance of its first (a degenerate edge). A run's end on another side of the extent is
/// on the rim ([`Open::Rim`]); any other end is [`Open::Loose`] until a traced chain
/// continues it ([`join_rim_runs`]).
fn rim_runs(
    ns: &Surface,
    ne: &Extent2d,
    spans: &[(Extent2d, RimSpan, [f64; 2])],
    tol: f64,
    bar: f64,
) -> Vec<Chain> {
    let mut parts: Vec<RimPart> = spans
        .iter()
        .map(|(uv, r, d2)| {
            let (fixed, lo, hi) = match r.edge {
                0 => (uv.x_min(), uv.y_min(), uv.y_max()),
                1 => (uv.x_max(), uv.y_min(), uv.y_max()),
                2 => (uv.y_min(), uv.x_min(), uv.x_max()),
                _ => (uv.y_max(), uv.x_min(), uv.x_max()),
            };
            let [a, b] = r.along;
            (
                r.edge,
                fixed,
                lerp(lo, hi, a),
                lerp(lo, hi, b),
                r.strip,
                *d2,
            )
        })
        .collect();
    parts.sort_by(|x, y| {
        x.0.cmp(&y.0)
            .then(x.1.total_cmp(&y.1))
            .then(x.2.total_cmp(&y.2))
    });
    // The runs, each its spans in order.
    let mut merged: Vec<Vec<RimPart>> = Vec::new();
    for p in parts {
        match merged.last_mut() {
            Some(m)
                if m.last().is_some_and(|l| {
                    l.0 == p.0 && l.1.to_bits() == p.1.to_bits() && l.3 == p.2
                }) =>
            {
                m.push(p);
            }
            _ => merged.push(vec![p]),
        }
    }
    let ends_on_rim = |side: usize, x: f64| {
        if side < 2 {
            x <= ne.y_min() || x >= ne.y_max()
        } else {
            x <= ne.x_min() || x >= ne.x_max()
        }
    };
    let verts_of = |m: &RimPart| -> (Vec<(Point2, f64)>, f64) {
        let &(side, fixed, a, b, strip, [_, bend]) = m;
        let len = b - a;
        // Chord sag `h^2 bend / 8` within half of `bar`.
        let step = if bend > 0.0 {
            (4.0 * bar / bend).sqrt()
        } else {
            len
        };
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss
        )]
        let n = if step > 0.0 {
            ((len / step).ceil() as usize).clamp(1, 1 << 16)
        } else {
            1
        };
        #[allow(clippy::cast_precision_loss)]
        let mut at: Vec<f64> = (0..=n)
            .map(|i| {
                if i == n {
                    b
                } else {
                    lerp(a, b, i as f64 / n as f64)
                }
            })
            .collect();
        at.dedup();
        // The steps as they came out, not as asked for: a span a few parameters long has no
        // room for more vertices, and its sag is then as large as its bend makes it (t2 1275K).
        let h = longest_step(&at);
        let verts = (at.into_iter())
            .map(|x| (side_point(side, fixed, x), strip))
            .collect();
        (verts, up(up(up(0.125 * h * h) * bend) + strip))
    };
    let mut out = Vec::new();
    for m in &merged {
        let (Some(&(side, _, a, ..)), Some(&(_, _, _, b, ..))) = (m.first(), m.last()) else {
            continue;
        };
        let d2 = m.iter().fold(0.0_f64, |x, s| x.max(s.5[0]));
        let mut verts: Vec<(Point2, f64)> = Vec::new();
        let mut sag = 0.0_f64;
        for s in m {
            let (vs, own) = verts_of(s);
            // The joint is one vertex, within the wider strip of the two spans.
            if let (Some(l), Some(f)) = (verts.last_mut(), vs.first()) {
                l.1 = l.1.max(f.1);
            }
            let from = usize::from(!verts.is_empty());
            verts.extend(vs.into_iter().skip(from));
            sag = sag.max(own);
        }
        // A degenerate edge (a pole): the run is one point in space, which is no curve; its
        // squares' zeros all lie within the strip of that point. Between two vertices the run
        // strays by its sag, so a run whose steps have no room for its bend is kept, however near
        // each other its vertices are (t2 1276S).
        let first = verts.first().map(|v| ns.point(v.0));
        if first.is_some_and(|f| {
            verts
                .iter()
                .all(|v| up((ns.point(v.0) - f).length() + sag) <= 0.25 * tol)
        }) {
            continue;
        }
        if side == 1 || side == 3 {
            let low = if side == 1 { ne.x_min() } else { ne.y_min() };
            // Each run's spans as `[start, end, bend]`.
            let bends =
                |o: &[RimPart]| -> Vec<[f64; 3]> { o.iter().map(|s| [s.2, s.3, s.5[1]]).collect() };
            let same = merged.iter().any(|o| {
                matches!((o.first(), o.last()), (Some(f), Some(l))
                    if f.0 == side - 1 && f.1 == low && f.2 <= a && l.3 >= b)
                    && {
                        let at = |along: f64| {
                            let fixed = verts
                                .first()
                                .map_or(low, |v| if side == 1 { v.0.x } else { v.0.y });
                            [low, fixed].map(|f| ns.point(side_point(side, f, along)))
                        };
                        one_curve(&at, [&bends(o), &bends(m)], 0.125 * tol)
                    }
            });
            if same {
                continue;
            }
        }
        let open = |x: f64| {
            if ends_on_rim(side, x) {
                Open::Rim
            } else {
                Open::Loose
            }
        };
        out.push(Chain {
            verts,
            ends: Some([open(a), open(b)]),
            sag,
            net: sag,
            d2,
        });
    }
    out
}

/// Adds to `spans` the stretch of a side between a rim run's end and the next traced arc's
/// end on that side, where the stretch is proved a span of its own (row PF7189): the arc is
/// then the run's continuation ([`join_rim_runs`]), not a second curve beside it.
///
/// A square whose rim edge the field crosses strictly monotone is no span, the zero set
/// crossing the edge at one point there; where the run before it ends a hair short of that
/// point the two ends lie apart on the side. (A bevel's rail on a torus: the run ends at the
/// rail's knot, within 1.7e-9 of the torus, and the crossing leaves the rail 5.5e-6 further
/// on.) The proof is [`Cell::rim_span`]'s with its bar, on the field over the stretch and the
/// coincidence across it: every zero that near the stretch lies within an eighth of the
/// coincidence of it. A stretch where it does not hold, one over a knot line among them, is
/// left open.
fn close_rim_gaps(
    ns: &Surface,
    form: &Implicit,
    ne: &Extent2d,
    chains: &[Chain],
    spans: &mut Vec<(Extent2d, RimSpan, [f64; 2])>,
    tol: f64,
) {
    // A span as its side, the side's fixed parameter and its ends along the side.
    let on_side = |uv: &Extent2d, r: &RimSpan| {
        let (fixed, lo, hi) = match r.edge {
            0 => (uv.x_min(), uv.y_min(), uv.y_max()),
            1 => (uv.x_max(), uv.y_min(), uv.y_max()),
            2 => (uv.y_min(), uv.x_min(), uv.x_max()),
            _ => (uv.y_max(), uv.x_min(), uv.x_max()),
        };
        (r.edge, fixed, r.along.map(|x| lerp(lo, hi, x)))
    };
    let sides: Vec<(usize, f64, [f64; 2])> =
        spans.iter().map(|(uv, r, _)| on_side(uv, r)).collect();
    // The arcs' ends on the rim, by the side each may lie on, and whether the arc is a point.
    let ends: Vec<(Point2, bool)> = chains
        .iter()
        .filter_map(|c| Some((c, c.ends?)))
        .flat_map(|(c, e)| {
            let point = is_point(c, tol);
            [(e[0], c.verts.first()), (e[1], c.verts.last())]
                .into_iter()
                .filter(|(o, _)| *o == Open::Rim)
                .filter_map(move |(_, v)| v.map(|v| (v.0, point)))
        })
        .collect();
    let mut added = Vec::new();
    for &(edge, fixed, along) in &sides {
        for (from, up_the_side) in [(along[0], false), (along[1], true)] {
            let past = |x: f64| if up_the_side { x > from } else { x < from };
            // The side goes on as a span from here.
            let abuts = sides.iter().any(|&(e, f, [a, b])| {
                e == edge
                    && f.to_bits() == fixed.to_bits()
                    && if up_the_side { a == from } else { b == from }
            });
            // Or as an arc that starts here: the run is that arc's, whatever ends further on,
            // and a span over the arc would leave it as a second curve on the run, or, where
            // it is shorter than the resolution, as a touch in the middle of it. A crossing
            // taken at this place alone goes nowhere: the run goes on past it, or not, as it
            // does where no arc is ([`point_of_run`] takes it into the run).
            let here = side_point(edge, fixed, from);
            if abuts || ends.iter().any(|&(p, point)| !point && same_place(p, here)) {
                continue;
            }
            let next = ends
                .iter()
                .filter(|(p, _)| !same_place(*p, here))
                .filter_map(|(p, _)| {
                    let (at, x) = if edge < 2 { (p.x, p.y) } else { (p.y, p.x) };
                    (at.to_bits() == fixed.to_bits() && past(x)).then_some(x)
                })
                .min_by(|a, b| (a - from).abs().total_cmp(&(b - from).abs()));
            let Some(to) = next else { continue };
            // Another span starts before that end: the end is not this run's.
            let between = sides.iter().any(|&(e, f, [a, b])| {
                e == edge
                    && f.to_bits() == fixed.to_bits()
                    && [a, b]
                        .iter()
                        .any(|&x| past(x) && (x - from).abs() < (to - from).abs())
            });
            if between {
                continue;
            }
            if let Some((uv, strip, sign, bends)) = stretch_strip(
                ns,
                form,
                ne,
                (edge, fixed),
                [from.min(to), from.max(to)],
                tol,
            ) {
                let span = RimSpan {
                    edge,
                    along: [0.0, 1.0],
                    strip,
                    sign,
                };
                added.push((uv, span, bends));
            }
        }
    }
    spans.extend(added);
}

/// The strip of the rim stretch `along` of the side `edge` (at `fixed`), with its sign and
/// the net side's box it was proved over, where it is within [`Cell::rim_span`]'s bar
/// ([`close_rim_gaps`]).
fn stretch_strip(
    ns: &Surface,
    form: &Implicit,
    ne: &Extent2d,
    (edge, fixed): (usize, f64),
    [a, b]: [f64; 2],
    tol: f64,
) -> Option<(Extent2d, f64, i8, [f64; 2])> {
    let over = |depth: f64| match edge {
        0 => Extent2d::from_bounds(fixed, a, (fixed + depth).min(ne.x_max()), b),
        1 => Extent2d::from_bounds((fixed - depth).max(ne.x_min()), a, fixed, b),
        2 => Extent2d::from_bounds(a, fixed, b, (fixed + depth).min(ne.y_max())),
        _ => Extent2d::from_bounds(a, (fixed - depth).max(ne.y_min()), b, fixed),
    };
    // The coincidence across the side, by the net side's partial at the stretch's middle.
    let mid = side_point(edge, fixed, 0.5 * (a + b));
    let jet = ns.jet::<1>(mid, [Approach::Above; 2]);
    let across = if edge < 2 {
        jet.get(1, 0)?
    } else {
        jet.get(0, 1)?
    }
    .length();
    let uv = over(tol / across)?;
    let g = form.field(&Net::of(ns, &uv)?)?;
    let (cell, j, d2) = cell_bounds(ns, &uv)?;
    let (len, jac) = if edge < 2 {
        (uv.x_length(), *j.first()?)
    } else {
        (uv.y_length(), *j.get(1)?)
    };
    let (strip, sign) = strip_off(&g, edge, Ivl::from(len) * Ivl::from(jac))?;
    let bend = edge_bend(&cell, &uv, edge).unwrap_or(d2).min(d2);
    (strip <= 0.125 * tol).then_some((uv, strip, sign, [d2, bend]))
}

/// The loose ends of `chains`, in the net side's uv.
fn loose_ends(chains: &[Chain]) -> Vec<Point2> {
    let mut out = Vec::new();
    for c in chains {
        let Some([a, b]) = c.ends else { continue };
        if a == Open::Loose
            && let Some(v) = c.verts.first()
        {
            out.push(v.0);
        }
        if b == Open::Loose
            && let Some(v) = c.verts.last()
        {
            out.push(v.0);
        }
    }
    out
}

/// Row PF2765: a rim run's end that no traced chain continues ([`join_rim_runs`]) is where
/// the crossing leaves the traced extent across the side the run lies on: it is on the rim
/// ([`Open::Rim`]), not loose, when no other chain's end, no touch and no floor lies within
/// the tolerance of it (the caller passes no floors and no overlaps).
///
/// The proof. The run lies on a side of the extent, every vertex of it within the
/// coincidence of both surfaces ([`Rules::rim_within`]), and each
/// square it comes from holds its exact zeros within the span's strip of that side
/// ([`RimSpan`]). The trace is complete over its pieces: every exact zero of the field in
/// a piece lies on a traced arc, in a rim span's strip, at a touch or in a floor, and the
/// net side's boxes no piece covers are apart from the field side's (no crossing there). A
/// curve that left the side into the extent at the run's end would be an arc from the
/// squares beside it, ending on the rim there: a chain end within the tolerance, which
/// the run would join or this test would see. With none, every zero near the end lies
/// within the strip of the side, on the run's squares' side of the end; the squares past
/// it hold none. The crossing therefore meets the extent's side there and leaves it, as a
/// run's end on another side of the extent does: the end is on the rim, and the clip treats
/// it as the net side's rim (`Cut::RimNet`).
///
/// A thickened cylinder sheet's rounded rim, its ruled wall at 0.03 (tests `rim_leave`): the
/// wall's rim lies on the cylinder within `1.2e-8`, so the field along the box's side, `1e-7`
/// inside the wall's rim, changes sign with that drift. Over the rim's last knot span before
/// the vertex the wall is proved inside the cylinder at the side: no zero, no span, and the
/// run from the span before ended loose inside the cylinder's box (refused `Unresolved`,
/// size 0, the march refusing too).
fn leave_rim(ns: &Surface, chains: &mut [Chain], run_ends: &[Point2], near: &[Near], tol: f64) {
    if run_ends.is_empty() {
        return;
    }
    let same =
        |a: Point2, b: Point2| a.x.to_bits() == b.x.to_bits() && a.y.to_bits() == b.y.to_bits();
    // Every chain end, with its chain and side, in space.
    let ends: Vec<(usize, usize, Point3)> = chains
        .iter()
        .enumerate()
        .filter(|(_, c)| c.ends.is_some())
        .flat_map(|(k, c)| {
            [c.verts.first(), c.verts.last()]
                .into_iter()
                .enumerate()
                .filter_map(move |(e, v)| v.map(|v| (k, e, ns.point(v.0))))
        })
        .collect();
    let mut set = Vec::new();
    for (k, c) in chains.iter().enumerate() {
        let Some(open) = c.ends else { continue };
        for (e, v) in [c.verts.first(), c.verts.last()].into_iter().enumerate() {
            let Some(&(p, _)) = v else { continue };
            if open.get(e) != Some(&Open::Loose) || !run_ends.iter().any(|&r| same(r, p)) {
                continue;
            }
            let at = ns.point(p);
            let crowded = ends
                .iter()
                .any(|&(j, f, q)| (j, f) != (k, e) && (q - at).length() <= tol)
                || near.iter().any(|n| (ns.point(n.uv) - at).length() <= tol);
            if !crowded {
                set.push((k, e));
            }
        }
    }
    for (k, e) in set {
        if let Some(c) = chains.get_mut(k)
            && let Some(open) = c.ends.as_mut()
            && let Some(x) = open.get_mut(e)
        {
            *x = Open::Rim;
        }
    }
}

/// Whether two ends on the rim, in the net side's uv, are one place: equal to a few ulps.
fn same_place(a: Point2, b: Point2) -> bool {
    (a.x - b.x).abs() + (a.y - b.y).abs() <= 1e-12 * (1.0 + a.x.abs() + a.y.abs())
}

/// Whether the traced chain `c` is one place: its vertices are the same bits, and all of the
/// section it stands for is within an eighth of the tolerance of them in space, a rim span's bar
/// ([`point_spread`]). Vertices a few ulps apart are a chain with length: it is clipped to the
/// field side's extent as any other is, which one place standing for all of it cannot be.
pub(super) fn is_point(c: &Chain, tol: f64) -> bool {
    let Some(&(first, _)) = c.verts.first() else {
        return false;
    };
    c.verts.iter().all(|v| same_bits(v.0, first)) && point_spread(c) <= 0.125 * tol
}

/// How far in space the section a chain of one place ([`is_point`]) stands for lies from that
/// place at most: its vertices' errors and its sag.
fn point_spread(c: &Chain) -> f64 {
    let err = c.verts.iter().fold(0.0_f64, |e, v| e.max(v.1));
    up(up(2.0 * err) + c.sag)
}

/// Whether the traced chain `c` has no length and lies on the rim run `run`, off its ends: a
/// crossing of the rim taken at the corner of two squares (a rail on the other surface at a
/// knot, row PF7189). Over a run the field leaves the rim at a signed rate, so its zeros by
/// the rim are one graph over it, the curve the run stands for: the chain is a point of that
/// curve, and written beside it would be a touch where there is none.
fn point_of_run(c: &Chain, run: &Chain, tol: f64) -> bool {
    let (Some(&(p, _)), Some(&(a, _)), Some(&(b, _))) =
        (c.verts.first(), run.verts.first(), run.verts.last())
    else {
        return false;
    };
    let on = |x: f64, a: f64, b: f64| a.min(b) <= x && x <= a.max(b);
    c.ends.is_some()
        && is_point(c, tol)
        && !same_place(p, a)
        && !same_place(p, b)
        && on(p.x, a.x, b.x)
        && on(p.y, a.y, b.y)
}

/// Whether the contact `n` is a point of the rim run `run`: its deepest point is within the
/// tolerance of the run, which is straight in the net side's uv along one side of the rim. A
/// contact answers its square's zeros as that one point, any loop there no deeper than the
/// field's rounding ([`Near::wide`]); where the point is on the run, the run answers them. A
/// second answer at one place, it had the run's end beside it refused, or stood as a touch on
/// the curve (row PF7189: a rail over the other surface up to a knot, on it at the knot, within
/// a span's bar of it after). The run is the net side's whole rim there: the field side's
/// extent may clip that part of it away, and then the contact stands ([`held_by`]).
fn touch_of_run(ns: &Surface, n: &Near, run: &Chain, tol: f64) -> bool {
    let (Some(&(a, _)), Some(&(b, _))) = (run.verts.first(), run.verts.last()) else {
        return false;
    };
    let onto = |x: f64, a: f64, b: f64| x.clamp(a.min(b), a.max(b));
    let foot = Point2::new(onto(n.uv.x, a.x, b.x), onto(n.uv.y, a.y, b.y));
    (a.x.to_bits() == b.x.to_bits() || a.y.to_bits() == b.y.to_bits())
        && (ns.point(n.uv) - ns.point(foot)).length() <= tol
}

/// Whether one of `branches`, as built and clipped to both extents, passes within the
/// tolerance of `p`. A contact or a point chain left out as a rim run's ([`touch_of_run`],
/// [`point_of_run`]) is answered by the run only where this holds: the field side's extent may
/// have clipped the run away there. A branch whose nearest point is not found answers nothing.
fn held_by(
    branches: &[Branch],
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    for b in branches {
        let c = Curve::Nurbs(b.curve.clone());
        match c.invert_within(p, None, budget, stop) {
            Ok(Inversion::Inside(f)) if f.distance <= tol => return Ok(true),
            Err(CurveError::Exhausted(e)) => return Err(SsiError::Budget(e)),
            Err(CurveError::Stopped) => return Err(SsiError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}

/// Adds the touches of the contacts `near` and the point chains `points` (each its place and
/// how far from it the chain may reach) that were left out as a rim run's ([`touch_of_run`],
/// [`point_of_run`]), where no branch holds them in the end ([`held_by`]): the field side's
/// extent clipped the run away there (row PF7189).
///
/// A contact is answered as any other ([`touches`]), a point by the rule of [`rim_contact`]: a
/// touch where its place is on the face, or within the tolerance of its edge and the chain not
/// proved to miss the face; nothing where it is proved to.
///
/// # Errors
///
/// [`SsiError::Unresolved`] where neither is shown, the budget's exhaustion and the stop's.
fn stand_again(
    out: &Out<'_>,
    traced: &mut Traced,
    near: &[Near],
    points: &[(Point2, f64)],
    arcs: &[ArcOut],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SsiError> {
    let tol = out.tol;
    let mut lost = Vec::new();
    for n in near {
        if !held_by(&traced.branches, out.ns.point(n.uv), tol, budget, stop)? {
            lost.push(n.clone());
        }
    }
    let mut stands = if lost.is_empty() {
        Vec::new()
    } else {
        touches(out, &lost, arcs, tol, budget, stop)?
    };
    for &(uv, reach) in points {
        if held_by(&traced.branches, out.ns.point(uv), tol, budget, stop)? {
            continue;
        }
        let at = out.place(uv, 0.0, budget, stop)?;
        if !at.inside {
            let widen = up(reach + gamma(16) * largest(&[at.p]));
            let whole = Extent3d::from_point(at.p)
                .and_then(|b| b.expanded(widen))
                .ok_or_else(|| unresolved_at(at.p, tol))?;
            let mut left = MISS_PARTS;
            if past_extent(out.fs, out.fe, out.sector, &whole, 0.0, 0.0).is_some()
                || face_clear(out.fs, out.fe, &whole, &mut left, budget, stop)?
            {
                continue;
            }
        }
        // Outside, `q` is the foot taken back to the face's edge.
        let off = if at.inside {
            at.residual
        } else {
            (out.fs.point(at.q) - at.p).length()
        };
        if off > tol {
            return Err(unresolved_at(at.p, tol));
        }
        stands.push(Touch {
            point: at.p,
            uv: if out.nside == 0 {
                [at.uv, at.q]
            } else {
                [at.q, at.uv]
            },
        });
    }
    for t in stands {
        let known = |x: &Touch| (x.point - t.point).length() <= tol;
        if !traced.touches.iter().any(known) {
            traced.touches.push(t);
        }
    }
    Ok(())
}

/// Joins each rim run's loose end to the traced chain whose end on the rim lies at the
/// same place (the curve leaves the rim into the extent there), then adds the runs to
/// `chains`. An end no chain continues stays [`Open::Loose`], refused by [`runs`] unless
/// it lies outside the field side's extent or [`leave_rim`] proves it on the rim.
fn join_rim_runs(chains: &mut Vec<Chain>, runs: Vec<Chain>) {
    for mut run in runs {
        for end in 0..2 {
            let Some(ends) = run.ends else { break };
            if ends.get(end) != Some(&Open::Loose) {
                continue;
            }
            let at = if end == 0 {
                run.verts.first()
            } else {
                run.verts.last()
            };
            let Some(&(p, _)) = at else { continue };
            let found = chains.iter().position(|c| {
                c.ends.is_some_and(|e| {
                    (e[0] == Open::Rim && c.verts.first().is_some_and(|v| same_place(v.0, p)))
                        || (e[1] == Open::Rim && c.verts.last().is_some_and(|v| same_place(v.0, p)))
                })
            });
            let Some(k) = found else { continue };
            let mut c = chains.remove(k);
            let Some(ce) = c.ends else { continue };
            // Orient the traced chain to end at `p`.
            if !c.verts.last().is_some_and(|v| same_place(v.0, p)) {
                c.verts.reverse();
                c.ends = Some([ce[1], ce[0]]);
            }
            let Some(ce) = c.ends else { continue };
            let mut rv = std::mem::take(&mut run.verts);
            if end == 1 {
                rv.reverse();
            }
            let other = if end == 0 { ends[1] } else { ends[0] };
            let d2 = c.d2.max(run.d2);
            // The chord from the chain's last vertex to the run's second, the run's first
            // (at the same place) skipped.
            let join = match (c.verts.last(), rv.get(1)) {
                (Some(l), Some(r)) => chord_net(l.0, r.0, d2),
                _ => 0.0,
            };
            c.verts.extend(rv.into_iter().skip(1));
            run = Chain {
                verts: c.verts,
                ends: Some([ce[0], other]),
                sag: c.sag.max(run.sag),
                net: c.net.max(run.net).max(join),
                d2,
            };
        }
        chains.push(run);
    }
}

/// Where the surfaces meet, by the field path (module docs), when a side has an implicit
/// form; `Ok(None)` when neither has one. The chords' sag is kept within half of `bar`
/// (taken at most the coincidence).
///
/// A net side whose control hull lies within the coincidence of the field side's form, and
/// whose uv the field side's is not affine in, is decided up front ([`coincide::routed`]):
/// where it is proved to lie on the field side's surface over its whole extent and shares a
/// region with width, that region ([`coincide::region`], row PF686); else the trace.
#[cfg(test)]
pub(crate) fn trace(
    found: &Candidates<'_>,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    floor: f64,
    bar: f64,
    crossings: &[super::RimCrossing],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    trace_by(
        found,
        surfaces,
        extents,
        field_side(surfaces, extents, found.tolerance()),
        (floor, bar),
        crossings,
        Rule::CERTIFIED,
        None,
        budget,
        stop,
    )
}

/// [`trace`] over the field side and form `side` ([`field_side`]) with the march's `rule` for the branches it proves through a run's vertices
/// ([`proved`]; the decision site `DecisionSite::MarchCert`, row PF3302).
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_by(
    found: &Candidates<'_>,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    side: Option<(usize, Implicit)>,
    (floor, bar): (f64, f64),
    crossings: &[super::RimCrossing],
    rule: Rule,
    keep: Keep<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let tol = found.tolerance();
    let Some((f, form)) = side else {
        return Ok(None);
    };
    let nside = 1 - f;
    let ([sa, sb], [ea, eb]) = (surfaces, extents);
    let (ns, fs, ne, fe) = if nside == 0 {
        (sa, sb, ea, eb)
    } else {
        (sb, sa, eb, ea)
    };
    let keep = if nside == 0 {
        keep
    } else {
        super::pieces::turned(keep)
    };
    if coincide::routed([ns, fs], ne, &form, tol, keep, budget, stop)?
        && let Some(at) = coincide::region([ns, fs], [ne, fe], &form, tol, budget, stop)?
    {
        let region = SharedRegion::InBothFaces(at);
        return Ok(Some(Traced {
            coincident: vec![if nside == 0 { region } else { region.turned() }],
            ..Traced::default()
        }));
    }
    traced(
        found,
        surfaces,
        extents,
        floor,
        bar,
        (f, form),
        crossings,
        rule,
        None,
        budget,
        stop,
    )
    .map(Some)
}

/// The crossing of two spindle parts by the difference of their forms, traced over the first
/// (rows PF7135, PF7136): `pair` is in the order of `surfaces`. One field for the whole family,
/// whatever the two axes' angle and the differences of radii and centres; there is no second
/// method behind it. `None` where the pair is one torus twice.
///
/// # Errors
///
/// [`trace_by`]'s.
#[allow(clippy::too_many_arguments)]
pub(super) fn trace_spindles(
    found: &Candidates<'_>,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    pair: &SpindlePair,
    (floor, bar): (f64, f64),
    crossings: &[super::RimCrossing],
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let Some(form) = Implicit::difference(pair) else {
        return Ok(None);
    };
    traced(
        found,
        surfaces,
        extents,
        floor,
        bar,
        (1, form),
        crossings,
        rule,
        None,
        budget,
        stop,
    )
    .map(Some)
}

/// Leaves out each of `chains` that is proved to run on the field side's other part the whole way
/// ([`super::difference::Difference::runs_on_other_part`]): the form vanishes on both parts of a
/// spindle torus, and the face is on one. The screen drops such a curve square by square
/// ([`FieldRules::drops`]) only where a square is small beside the parts' distance, so what the
/// larger squares read of it was left as a piece with an open end, and the pair refused there.
/// A chain not proved so stays as it is.
// perf: each chain of two spindles' crossing pays to find the vertex it is known best at, a unit for
// 64 of them; one that place tells to be on the other part pays for its chords.
fn off_other_part(
    chains: &mut Vec<Chain>,
    d: &super::difference::Difference,
    [ox, oy, oz]: [f64; 3],
    ns: &Surface,
    tol: f64,
    work: &mut Meter<'_>,
) -> Result<(), SsiError> {
    // The points are evaluated, and moved to the form's origin, to the rounding of their size.
    let round = |pts: &[Point3]| gamma(64) * largest(pts).max(ox.abs()).max(oy.abs()).max(oz.abs());
    let place = |p: &Point3| [p.x - ox, p.y - oy, p.z - oz];
    let mut kept = Vec::with_capacity(chains.len());
    for c in chains.drain(..) {
        work.pay(1 + c.verts.len() / 64)?;
        // The curve passes within each vertex's own bound of it, so the best known one tells its part.
        let Some(&(uv, by)) = c.verts.iter().min_by(|a, b| a.1.total_cmp(&b.1)) else {
            kept.push(c);
            continue;
        };
        let p = ns.point(uv);
        let r = round(&[p]);
        let known = (place(&p), up(by + r));
        if !d.passes_other_part(known, tol, r) {
            kept.push(c);
            continue;
        }
        work.pay(c.verts.len())?;
        let at: Vec<Point3> = c.verts.iter().map(|v| ns.point(v.0)).collect();
        let r = round(&at);
        let err = c.verts.iter().fold(0.0_f64, |m, v| m.max(v.1));
        // The curve is within the sag and the vertices' own bounds of the chords.
        let reach = up(c.sag + up(err + r));
        let y: Vec<[f64; 3]> = at.iter().map(place).collect();
        // Pieces are linked by place, so two of the two parts could be in one chain: it stays.
        let own = y.iter().zip(&c.verts).any(|(y, v)| {
            let e = up(v.1 + r);
            d.on_field_part(y.map(|x| Ivl::from(x) + Ivl::new(-e, e)))
        });
        let closing = c.ends.is_none().then(|| y.last().zip(y.first())).flatten();
        let line: Vec<[[f64; 3]; 2]> = (y.iter().zip(y.iter().skip(1)))
            .chain(closing)
            .map(|(p, q)| [*p, *q])
            .collect();
        if own || !d.runs_on_other_part(known, &line, reach, tol, r) {
            kept.push(c);
        }
    }
    *chains = kept;
    Ok(())
}

/// The nodes read on a difference form, each at its saddle with the radius of its ball ([`ball`]),
/// where every one has just the arms its saddle gives it: of the four ways its two branches leave
/// it, one chain that ends at the node along each that stays in the net side's extent, and none
/// besides. A chain that leaves by the extent's rim inside the ball ends at the node, which is on
/// that rim. A node with another count has lost a branch that passes beside its squares, or has read
/// one twice, and the answer's topology with it. The saddles are found by Newton, so the count is
/// evaluated, not proved ([`Owed::BandNode`]).
///
/// `blind` are the groups of node squares that met no branch, by a node ([`CellOut::joins`]).
///
/// # Errors
///
/// [`SsiError::Unresolved`] at such a node, at one no saddle stands by, and at one with a way that
/// runs so close along the extent's rim that it is not told which side it is on.
fn node_arms(
    d: &super::difference::Difference,
    origin: [f64; 3],
    (ns, ne): (&Surface, &Extent2d),
    ports: &BTreeMap<PortKey, Port>,
    blind: &[Join],
    chains: &mut [Chain],
    tol: f64,
) -> Result<Vec<(Fold, f64)>, SsiError> {
    let read = ports
        .iter()
        .filter(|(key, _)| key.is_node())
        .map(|(_, port)| port.0);
    let mut nodes: Vec<(Fold, f64)> = Vec::new();
    for at in read.chain(blind.iter().map(|j| j.uv.mid())) {
        let lost = || unresolved_at(ns.point(at), 0.0);
        let f = Fold::by(d, origin, ArcSide { s: ns, e: ne }, at).ok_or_else(lost)?;
        // A group that met no branch was found to be by its node ([`Rules::node_beside`]).
        if f.neck > NECK * tol {
            return Err(lost());
        }
        if nodes.iter().any(|(n, _)| n.off(ns, f.uv) <= tol) {
            continue;
        }
        let out = ball(f.neck, tol);
        let ways = f.leaving(ns, ne, out).ok_or_else(lost)?;
        let mut met = vec![0_usize; ways.len()];
        // The chains' ends that are at this node.
        let mut here: Vec<(usize, usize)> = Vec::new();
        for (k, c) in chains.iter().enumerate() {
            let Some([a, b]) = c.ends else { continue };
            let far = |(uv, _): &&(Point2, f64)| f.off(ns, *uv) > out;
            for (side, end, first, away) in [
                (0, a, c.verts.first(), c.verts.iter().find(far)),
                (1, b, c.verts.last(), c.verts.iter().rev().find(far)),
            ] {
                let (Some(first), Some(away)) = (first, away) else {
                    continue;
                };
                let within = match end {
                    Open::Node(_) => tol,
                    // The node is on this rim, and the branch was read to leave by it beside the
                    // squares: in the ball, the two are one place.
                    Open::Rim => out,
                    Open::Loose => continue,
                };
                // In uv: a node on a seam is one on either side of it.
                if f.off(ns, first.0) > within {
                    continue;
                }
                here.push((k, side));
                let to = ns.point(away.0) - f.p;
                let along = |w: &(Vec3, bool)| w.0.dot(to);
                let by = (0..ways.len()).max_by(|&i, &j| {
                    let at = |k: usize| ways.get(k).map_or(f64::NEG_INFINITY, along);
                    at(i).total_cmp(&at(j))
                });
                if let Some(n) = by.and_then(|k| met.get_mut(k)) {
                    *n += 1;
                }
            }
        }
        if !ways.iter().zip(&met).all(|(w, n)| *n == usize::from(w.1)) {
            return Err(unresolved_at(f.p, 0.0));
        }
        // One node, named once.
        let end = |&(k, side): &(usize, usize)| chains.get(k)?.ends?.get(side).copied();
        let name = here
            .iter()
            .filter_map(end)
            .find(|e| matches!(e, Open::Node(_)))
            .unwrap_or(Open::Node(usize::MAX - nodes.len()));
        for (k, side) in here {
            let slot = chains.get_mut(k).and_then(|c| c.ends.as_mut());
            if let Some(slot) = slot.and_then(|e| e.get_mut(side)) {
                *slot = name;
            }
        }
        nodes.push((f, out));
    }
    Ok(nodes)
}

/// Each chain that ends at one of `nodes` ([`node_arms`]) ended on its saddle, with none of the
/// vertices in its ball between: those stand off the branch by the node squares' size, which a
/// rim of the field side through the node would cut them by.
fn onto_nodes(chains: &mut [Chain], nodes: &[(Fold, f64)], ns: &Surface, tol: f64) {
    for c in chains {
        let Some(ends) = c.ends else { continue };
        for (k, end) in ends.into_iter().enumerate() {
            let at = if k == 0 {
                c.verts.first()
            } else {
                c.verts.last()
            };
            let (Open::Node(_), Some(&(uv, err))) = (end, at) else {
                continue;
            };
            let Some((f, out)) = nodes.iter().find(|(f, _)| f.off(ns, uv) <= tol) else {
                continue;
            };
            let far = |(uv, _): &(Point2, f64)| f.off(ns, *uv) > *out;
            let node = (f.uv, err);
            if k == 0 {
                if let Some(i) = c.verts.iter().position(far) {
                    c.verts.splice(..i, [node]);
                }
            } else if let Some(i) = c.verts.iter().rposition(far) {
                c.verts.truncate(i + 1);
                c.verts.push(node);
            }
        }
    }
}

/// The radius of a node's ball on a difference form, `neck` its neck: a node square's size.
fn ball(neck: f64, tol: f64) -> f64 {
    (NODE * tol).max(NECKS * neck)
}

/// The branch of one run of a spindle pair's crossing ([`Writer::branch`]): its ends at a node
/// put on the node's own point, solved once for the runs that meet there (`tips`), and the
/// node moved with them.
///
/// # Errors
///
/// [`SsiError::Unresolved`] where the run will not be written within the bar, or ends at a
/// crossing node and the answer must be proved.
#[expect(clippy::too_many_arguments, reason = "one run and what the runs share")]
fn spindle_branch(
    w: &Writer<'_>,
    vs: &[Placed],
    ends: [End; 2],
    closed: bool,
    chain: &Chain,
    traced: &mut Traced,
    tips: &mut BTreeMap<usize, Tip>,
    ask: &mut Ask<'_>,
) -> Result<Branch, SsiError> {
    let seat = |v: &Placed| Seat {
        uv: v.uv,
        q: v.q,
        p: v.p,
    };
    let pts: Vec<Seat> = vs.iter().map(seat).collect();
    let mut at = [Tip::Free; 2];
    let mut owed = None;
    for ((slot, end), v) in at.iter_mut().zip(ends).zip([vs.first(), vs.last()]) {
        let (End::Node(n), Some(v)) = (end, v) else {
            continue;
        };
        let Some(node) = traced.nodes.get_mut(n) else {
            continue;
        };
        let lost = || unresolved_at(v.p, 0.0);
        *slot = match (tips.get(&n), node.kind) {
            (Some(Tip::Seam(k)), _) => Tip::Seam(w.seam(&seat(v), Some(*k)).ok_or_else(lost)?),
            (Some(t), _) => *t,
            (None, NodeKind::Crossing) => {
                // That the two branches stand no wider apart here than one node's place
                // ([`NECK`]) is read from `D` at its saddle, not enclosed: `Owed::BandNode`,
                // and refused where the answer must be proved.
                if !w.sampled {
                    return Err(lost());
                }
                owed = Some(Owed::BandNode);
                Tip::Saddle(w.saddle(&seat(v), 4.0 * w.tol).ok_or_else(lost)?)
            }
            (None, NodeKind::Seam) => Tip::Seam(w.seam(&seat(v), None).ok_or_else(lost)?),
            (None, _) => Tip::Free,
        };
        if tips.contains_key(&n) {
            continue;
        }
        if let Tip::Seam(s) | Tip::Saddle(Saddle { at: s, .. }) = *slot {
            node.point = s.p;
            node.uv = if w.second { [s.q, s.uv] } else { [s.uv, s.q] };
            tips.insert(n, *slot);
        }
    }
    if let Some(owed) = owed {
        traced.owe(owed);
    }
    let near = vs.iter().fold(0.0_f64, |m, v| m.max(v.err)).min(w.tol) + chain.sag;
    let ends = match ends {
        [a, b] if closed && matches!((a, b), (End::Rim(_), End::Rim(_))) => Ends::Closed,
        [start, end] => Ends::Open { start, end },
    };
    let closed = matches!(ends, Ends::Closed);
    w.branch(&pts, near, at, ends, closed, ask)
        .map_err(|e| match e {
            Lost::At(p) => unresolved_at(p, 0.0),
            Lost::Limit(e) => e,
        })
}

/// Whether `v` lies strictly inside `q`.
fn strictly_inside(q: &Extent2d, v: Point2) -> bool {
    v.x > q.x_min() && v.x < q.x_max() && v.y > q.y_min() && v.y < q.y_max()
}

/// The node a valley floor's end with no partner is joined to the crossing chains at (row
/// PF2415, ruled 12-09): only where the certified enclosure `e` of the floor's end and an
/// open crossing chain's vertex both lie in one square the trace proved a saddle about it
/// (`abouts`, [`Cell::about`]: one node at most there). The vertex lies strictly inside the
/// square, so the square it was traced in lies inside it too. The node is named `base` plus
/// the square's index; `None` (the floors are refused) otherwise. A join within the floor's
/// slack alone is not taken.
fn node_join(e: &Extent2d, abouts: &[Extent2d], chains: &[Chain], base: usize) -> Option<usize> {
    abouts.iter().enumerate().find_map(|(k, q)| {
        let holds = e.is_contained_by(q, 0.0)
            && chains
                .iter()
                .any(|c| c.ends.is_some() && c.verts.iter().any(|v| strictly_inside(q, v.0)));
        holds.then_some(base + k)
    })
}

/// The fork floor's vertices moved, each along its line across the floor, to the zero of the
/// field on the side of the crossing whose loose end is `end` (row PF2444): across the floor's
/// square the field is strictly convex ([`knot_fork`]), so on each such line it has one zero
/// either side of its least value, which the floor's vertex is beside, and the two signs are
/// certified at the ends of the stretch it is bisected over. A vertex where they are not (by
/// the node, where the field is within its rounding of zero along the whole line) stays the
/// floor's own, within the coincidence, as does the first, the node. The crossing so follows the exact crossing, not the
/// tangency, from the far line to the node: the floor lies up to the coincidence off the
/// surfaces (5.4e-6 in the 2 thick case against the replacement's 5e-6), the zeros by their
/// rounding.
fn crossing_roots(
    ns: &Surface,
    form: &Implicit,
    f: &valley::Fork,
    end: Point2,
) -> Vec<(Point2, f64)> {
    let across = |p: Point2| if f.axis == 0 { p.y } else { p.x };
    let at = |p: Point2, a: f64| {
        if f.axis == 0 {
            Point2::new(p.x, a)
        } else {
            Point2::new(a, p.y)
        }
    };
    // The field's sign at `p`, where certified.
    let sign = |p: Point2| -> Option<bool> {
        let q = ns.point(p);
        let g = form.local_value(form.local_point([q.x, q.y, q.z]));
        if g.lo > 0.0 {
            Some(true)
        } else if g.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    let Some(&(far, _)) = f.verts.last() else {
        return f.verts.clone();
    };
    // Past the crossing's end by as much again: the zeros draw nearer the floor towards
    // the node.
    let reach = 2.0 * (across(end) - across(far));
    // The first, on the knot line, is the node's, where the zeros meet.
    f.verts
        .iter()
        .enumerate()
        .map(|(k, &(p, e))| {
            if k == 0 {
                return (p, e);
            }
            let a0 = across(p);
            let (Some(s0), Some(s1)) = (sign(p), sign(at(p, a0 + reach))) else {
                return (p, e);
            };
            if s0 == s1 {
                return (p, e);
            }
            let (mut lo, mut hi) = (a0, a0 + reach);
            // Halved until the two ends are adjacent floats or the sign is not certified.
            for _ in 0..1100 {
                let mid = 0.5 * (lo + hi);
                if mid == lo || mid == hi {
                    break;
                }
                match sign(at(p, mid)) {
                    Some(s) if s == s0 => lo = mid,
                    Some(_) => hi = mid,
                    None => {
                        lo = mid;
                        hi = mid;
                    }
                }
            }
            (at(p, 0.5 * (lo + hi)), e)
        })
        .collect()
}

/// The node a [`valley::Fork`] proves on its knot line, named `id`.
struct KnotNode {
    id: usize,
    axis: usize,
    fixed: f64,
    span: [f64; 2],
}

impl KnotNode {
    /// The node, where the floor end's enclosure `e` lies on its stretch of the knot line.
    fn at(&self, e: &Extent2d) -> Option<usize> {
        let (fixed, lo, hi) = if self.axis == 0 {
            (e.x_min(), e.y_min(), e.y_max())
        } else {
            (e.y_min(), e.x_min(), e.x_max())
        };
        (fixed.to_bits() == self.fixed.to_bits() && lo >= self.span[0] && hi <= self.span[1])
            .then_some(self.id)
    }
}

/// The node on a knot line two traced crossings fork from beside a tangency (row PF2444,
/// ruled 12-09, `offset_tube_flare`: a ruled extension runs tangent to a cylinder up to the
/// knot line it shares with its face, and two crossings leave the tangency's end on the face's
/// side so nearly side by side that the trace, whose field is within the exact bound between
/// them, cannot follow them to it). Where the floors leave a [`valley::Fork`]:
///
/// - The field over the fork floor's piece, between the knot line and its far line, is
///   strictly convex across the knot line over the stretch both floors' squares share there
///   (its second partial strictly signed, past its rounding): along the knot line it has one
///   critical point there, the exact floors' common end, and both floors' certified
///   enclosures of where they meet the knot line lie in that stretch. That point is the node.
/// - Each crossing's loose end is joined to the fork floor's far end, on the same line and
///   the same square's edge ([`valley::fork`]: the field is within the coincidence between
///   them), and runs along the floor to the node; the floor is no tangency of its own.
///
/// The crossings and the tangency all end at the node, the pin's Crossing, Crossing,
/// Tangent. `None`, with nothing changed, otherwise: the floors are then refused as before.
fn knot_fork(
    ns: &Surface,
    form: &Implicit,
    ne: &Extent2d,
    floors: &mut Vec<valley::Floor>,
    chains: &mut [Chain],
    id: usize,
) -> Option<KnotNode> {
    // The crossings' loose ends: (chain, at its first vertex, point).
    let loose: Vec<(usize, bool, Point2)> = chains
        .iter()
        .enumerate()
        .filter_map(|(k, c)| {
            let [a, b] = c.ends?;
            let mut out = Vec::new();
            if a == Open::Loose {
                out.push((k, true, c.verts.first()?.0));
            }
            if b == Open::Loose {
                out.push((k, false, c.verts.last()?.0));
            }
            Some(out)
        })
        .flatten()
        .collect();
    let points: Vec<Point2> = loose.iter().map(|l| l.2).collect();
    let f = valley::fork(ne, floors, &points)?;
    let (lo, hi) = (f.fixed.min(f.far), f.fixed.max(f.far));
    let [s0, s1] = f.span;
    let (uv, across) = if f.axis == 0 {
        (Extent2d::from_bounds(lo, s0, hi, s1)?, true)
    } else {
        (Extent2d::from_bounds(s0, lo, s1, hi)?, false)
    };
    let g = form.field(&Net::of(ns, &uv)?)?;
    let second = if across {
        g.deriv_v().deriv_v()
    } else {
        g.deriv_u().deriv_u()
    };
    strict_sign(&second)?;
    let node = KnotNode {
        id,
        axis: f.axis,
        fixed: f.fixed,
        span: f.span,
    };
    if !f.meets.iter().all(|e| node.at(e).is_some()) {
        return None;
    }
    for &i in &f.loose {
        let &(k, first, _) = loose.get(i)?;
        let c = chains.get_mut(k)?;
        let [a, b] = c.ends?;
        let other = if first { b } else { a };
        let mut rest = std::mem::take(&mut c.verts);
        if !first {
            rest.reverse();
        }
        // The join on the far line: its chord's sag from the net surface besides the
        // floor's own and the crossing's.
        let d2 = c.d2.max(f.d2);
        // The chords over the floor's lines and the join cut as finely as the crossing's own
        // chords where it ended (the trace's spacing there): a floor's chords are spaced for
        // the net side's bend alone. Both certify within the bar; the cut is the cheaper
        // (row PF2444, measured: 15.9G instructions against 18.3G uncut on the 6 thick
        // pair, 4.4G against 6.7G on the 2 thick). Each added vertex is placed, and its
        // residual read, as every vertex's is.
        let step = match (rest.first(), rest.get(1)) {
            (Some(a), Some(b)) => (b.0 - a.0).length(),
            _ => 0.0,
        };
        let mut verts = crossing_roots(ns, form, &f, rest.first()?.0);
        verts.extend(rest.first().copied());
        let mut out: Vec<(Point2, f64)> = Vec::new();
        for w in verts.windows(2) {
            let [(a, ea), (b, eb)] = w else { continue };
            #[allow(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                clippy::cast_precision_loss
            )]
            let n = if step > 0.0 {
                ((*b - *a).length() / step).ceil().clamp(1.0, 65536.0) as usize
            } else {
                1
            };
            for i in 0..n {
                #[allow(clippy::cast_precision_loss)]
                let t = i as f64 / n as f64;
                out.push((
                    Point2::new(lerp(a.x, b.x, t), lerp(a.y, b.y, t)),
                    ea.max(*eb),
                ));
            }
        }
        let net = out
            .windows(2)
            .chain(iter::once(&[*out.last()?, *rest.first()?][..]))
            .filter_map(|w| match w {
                [a, b] => Some(chord_net(a.0, b.0, d2)),
                _ => None,
            })
            .fold(0.0_f64, f64::max);
        out.extend(rest);
        c.verts = out;
        c.ends = Some([Open::Node(id), other]);
        c.sag = c.sag.max(f.sag);
        c.net = c.net.max(net);
        c.d2 = d2;
    }
    floors.remove(f.floor);
    Some(node)
}

/// Splits the crossing chains at the nodes the tangent chains' ends were joined at
/// ([`node_join`]): at the vertex inside the node's square nearest the floor's end, both
/// halves ending at the node, which the tangent chain shares (the pin's Crossing,
/// Crossing, Tangent, row PF2415). The first half keeps the chain's place; the second is
/// added after the others.
fn split_at_joins(chains: &mut Vec<Chain>, tangent: &[Chain], abouts: &[Extent2d], base: usize) {
    for t in tangent {
        let Some(ends) = t.ends else { continue };
        let tips = [t.verts.first(), t.verts.last()];
        for (end, tip) in ends.iter().zip(tips) {
            let (&Open::Node(r), Some(tip)) = (end, tip) else {
                continue;
            };
            let Some(q) = r.checked_sub(base).and_then(|k| abouts.get(k)) else {
                continue;
            };
            // Already split there by another floor's end.
            if chains
                .iter()
                .any(|c| c.ends.is_some_and(|e| e.contains(&Open::Node(r))))
            {
                continue;
            }
            let near = |p: Point2| fmath::hypot(p.x - tip.0.x, p.y - tip.0.y);
            let at = chains
                .iter()
                .enumerate()
                .filter(|(_, c)| c.ends.is_some())
                .flat_map(|(k, c)| {
                    c.verts
                        .iter()
                        .enumerate()
                        .filter(|(_, v)| strictly_inside(q, v.0))
                        .map(move |(i, v)| (k, i, near(v.0)))
                })
                .min_by(|a, b| a.2.total_cmp(&b.2));
            let Some((k, i, _)) = at else { continue };
            let Some(c) = chains.get_mut(k) else { continue };
            let Some([a, b]) = c.ends else { continue };
            let tail = Chain {
                verts: c.verts.get(i..).map_or_else(Vec::new, <[_]>::to_vec),
                ends: Some([Open::Node(r), b]),
                sag: c.sag,
                net: c.net,
                d2: c.d2,
            };
            c.verts.truncate(i + 1);
            c.ends = Some([a, Open::Node(r)]);
            chains.push(tail);
        }
    }
}

/// Where a crossing run leaves a node that ends a touch line of a long floor
/// ([`valley::Floor::long`]): `None` where none does.
///
/// Two crossings that leave a touch line so slowly keep the surfaces within the coincidence of
/// each other well past the point they part at, and the node is where the field first passes it:
/// `0.0175` from both crossings where they part by 1 in 200. No distance of such a run from the
/// crossing is known, and a caller that brings it nearer the surfaces solves for the crossing, which
/// does not reach the node. So the pair is refused here, before a run is built, and left to
/// the march, as it was when a floor was proved in a small square only.
///
/// Kept narrow: it says nothing of a short floor, nor of one a [`knot_fork`] took. `nodes` come from the
/// floors as they were joined ([`valley::Joined::long_nodes`]), so the chains' ends alone are read,
/// each chain's paid for as it is come to.
pub(super) fn long_node(
    chains: &[Chain],
    nodes: &BTreeSet<usize>,
    work: &mut Meter<'_>,
) -> Result<Option<Point2>, SsiError> {
    if nodes.is_empty() {
        return Ok(None);
    }
    for c in chains {
        work.pay(1)?;
        let hit = node_ends(c).find_map(|(n, at)| at.filter(|_| nodes.contains(&n)));
        if hit.is_some() {
            return Ok(hit);
        }
    }
    Ok(None)
}

/// The nodes a chain ends at, each with the chain's vertex there.
fn node_ends(c: &Chain) -> impl Iterator<Item = (usize, Option<Point2>)> {
    let tips = [c.verts.first(), c.verts.last()].map(|v| v.map(|v| v.0));
    (c.ends.into_iter().flatten().zip(tips)).filter_map(|(e, at)| match e {
        Open::Node(n) => Some((n, at)),
        _ => None,
    })
}

/// The crossing chains a valley floor may answer (row PF5311, ruled 12-17; narrowed by
/// PF5444 and PF5471, 12-18): each a candidate only, decided by [`floor_kept`] once the
/// floor's own branch is built. Rig 1207's corner fill: its floor runs along edge 21 into
/// its net's pole, where the pole row's squares hold the floor's last 2.4e-4 again as a
/// crossing, 6.2e-6 from the floor's last chord, starting at the floor's zone's side. Kept,
/// it was refused for its open end; split off the floor at a node it would be a second edge
/// along the first, nearer than the resolution `floor`.
///
/// A chain is a candidate only when all of this holds ([`floor_candidate`]):
/// - one end is open (`Open::Loose`, a square dropped by its box) at a vertex inside a
///   floor's zone ([`valley::Floor::zone`]) and the other is on the rim (`Open::Rim`): no
///   node end, no second open end whose continuation is unknown;
/// - the answering tangent chain is that floor's own chain (it holds every vertex of the
///   floor named by `zones`), not any floor's;
/// - the single final chord case (PF5471): the whole chain runs along the tangent chain's
///   chord to a rim end of it, in order ([`along_chord`]), the rim ends within the reach of
///   each other. A crossing along more of the floor than its last chord is not answered:
///   matching a polyline continuously and in order is not proved here (the reviewer's
///   reversing floor, `review_floor_reverses`).
///
/// The reach is the resolution less both chains' sags, the crossing's largest vertex
/// distance bound and the rounding of the evaluated points and distances. Index `k` holds
/// the index of the answering tangent chain. Anything else is not answered and its open end
/// is refused by [`runs`] (a typed unresolved result); the caller also leaves to [`runs`] a
/// chain whose open end lies outside the field side's extent, where [`runs`] clips it.
/// Space distances read both surfaces at once (a zero lies on both), so the net side's
/// pole, where uv far apart is one place, needs no uv test.
fn floor_candidates(
    ns: &Surface,
    chains: &[Chain],
    tangent: &[Chain],
    zones: &[(Extent2d, Vec<Point2>)],
    floor: f64,
) -> Vec<Option<usize>> {
    let lines: Vec<Vec<Point3>> = tangent.iter().map(|t| chain_points(ns, t)).collect();
    // The chain holds every vertex of the floor whose zone it is.
    let holds = |t: &Chain, fv: &[Point2]| {
        !fv.is_empty()
            && fv
                .iter()
                .all(|p| t.verts.iter().any(|v| v.0.x == p.x && v.0.y == p.y))
    };
    chains
        .iter()
        .map(|c| {
            let (cp, tip) = crossing_points(ns, c)?;
            zones
                .iter()
                .filter(|(z, _)| z.contains_point(tip, 0.0))
                .find_map(|(_, fv)| {
                    tangent.iter().zip(&lines).position(|(t, line)| {
                        holds(t, fv) && on_last_chord(ns, &cp, c, line, t, floor)
                    })
                })
        })
        .collect()
}

/// [`floor_candidates`] as answered or not, for the tests.
#[cfg(test)]
fn floor_answered(
    ns: &Surface,
    chains: &[Chain],
    tangent: &[Chain],
    zones: &[(Extent2d, Vec<Point2>)],
    floor: f64,
) -> Vec<bool> {
    floor_candidates(ns, chains, tangent, zones, floor)
        .iter()
        .map(Option::is_some)
        .collect()
}

/// A chain's vertices in space on the net side `ns`.
fn chain_points(ns: &Surface, c: &Chain) -> Vec<Point3> {
    c.verts.iter().map(|v| ns.point(v.0)).collect()
}

/// A crossing chain open at one end and on the rim at the other: its points in space from
/// the open end to the rim end, and its open end's uv.
fn crossing_points(ns: &Surface, c: &Chain) -> Option<(Vec<Point3>, Point2)> {
    let (tip, flip) = match c.ends {
        Some([Open::Loose, Open::Rim]) => (c.verts.first()?, false),
        Some([Open::Rim, Open::Loose]) => (c.verts.last()?, true),
        _ => return None,
    };
    let mut cp = chain_points(ns, c);
    if flip {
        cp.reverse();
    }
    Some((cp, tip.0))
}

/// The distance a crossing `c` (points `cp`, `size` their largest coordinate) may lie from
/// the floor kept in its place: the resolution `floor` less both chains' sags (`t_sag` the
/// floor's), the crossing's largest vertex distance bound (its exact zeros are what is
/// dropped) and the rounding of its evaluated points (as `past_side` reads it) and of a few
/// operations on coordinates of that size. Not positive: nothing is answered.
fn crossing_reach(ns: &Surface, c: &Chain, t_sag: f64, size: f64, floor: f64) -> f64 {
    let err = c.verts.iter().map(|v| v.1).fold(0.0_f64, f64::max);
    let eval = match ns {
        Surface::Nurbs(n) => {
            point_rounding(n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 2, size)
        }
        _ => gamma(16) * size,
    };
    let rounding = 2.0 * eval + gamma(16) * size;
    floor - t_sag - c.sag - err - rounding
}

/// The largest coordinate of any of `pts`.
fn largest(pts: &[Point3]) -> f64 {
    pts.iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0_f64, f64::max)
}

/// Whether `cp`, the points of crossing chain `c` from its open end to its rim end, runs
/// along the last chord of the tangent chain `t` (points `line`) to a rim end of `t`
/// ([`floor_candidates`]' conditions after the zone's), its points measured against the
/// chain's vertices. The floor's own vertex bounds are not charged: the floor stays and is
/// emitted through those vertices ([`floor_kept`] measures the crossing again against what
/// is emitted).
fn on_last_chord(
    ns: &Surface,
    cp: &[Point3],
    c: &Chain,
    line: &[Point3],
    t: &Chain,
    floor: f64,
) -> bool {
    let Some(t_ends) = t.ends else { return false };
    let reach = crossing_reach(ns, c, t.sag, largest(cp).max(largest(line)), floor);
    if reach.is_nan() || reach <= 0.0 {
        return false;
    }
    let last = |a: Option<&Point3>, b: Option<&Point3>| match (a, b) {
        (Some(a), Some(b)) => along_chord(cp, *a, *b, reach),
        _ => false,
    };
    let n = line.len();
    (t_ends[1] == Open::Rim && n >= 2 && last(line.get(n - 2), line.get(n - 1)))
        || (t_ends[0] == Open::Rim && n >= 2 && last(line.get(1), line.first()))
}

/// Whether `cp` runs along the segment from `a` to `b` in order, ending at `b`, within `r`:
/// each point within `r` of the segment, its place along the segment never falling back,
/// and the last point within `r` of `b`. A segment's capsule is convex, so every chord
/// between two of the points lies in it too, and the matching is monotone and continuous:
/// projection onto the segment (the single final chord case, PF5471).
fn along_chord(cp: &[Point3], a: Point3, b: Point3, r: f64) -> bool {
    if cp.len() < 2 || !cp.last().is_some_and(|e| (*e - b).length() <= r) {
        return false;
    }
    let mut most = f64::NEG_INFINITY;
    cp.iter().all(|p| {
        let (d, s) = to_segment(*p, a, b);
        let ok = d <= r && s >= most;
        most = s;
        ok
    })
}

/// Whether the floor kept answers crossing `c` (PF5471): `curve` one branch built from the
/// floor's own tangent chain (sag `t_sag`), as emitted. The branch's span at the end the
/// crossing's rim end matches is a cubic Bezier `P0..P3` (its knots of multiplicity three,
/// [`Cubic`]), within `dev = max(|P1 - (2 P0 + P3) / 3|, |P2 - (P0 + 2 P3) / 3|)` of its chord
/// `P0 P3` both ways (the difference of the span and the chord's own linear parameter is a
/// Bezier of those control differences, the rest zero). So the crossing lying along that
/// chord to `P3` in order within the crossing's reach less `dev` ([`along_chord`]) lies
/// within the resolution of the floor as emitted: the floor's surviving span, after its
/// clipping, its knots at poles merged ([`collapse_pole_spans`]) and its cubic fitted. A
/// rational or otherwise shaped curve answers nothing.
fn floor_kept(ns: &Surface, c: &Chain, curve: &NurbsCurve<3>, t_sag: f64, floor: f64) -> bool {
    let Some((cp, _)) = crossing_points(ns, c) else {
        return false;
    };
    if curve.weights().is_some() || curve.degree() != 3 {
        return false;
    }
    let pts: Vec<Point3> = curve
        .points()
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect();
    let knots = curve.knots();
    let n = pts.len();
    // The span at each end is one Bezier: its inner knot of multiplicity three, or one span.
    let bezier =
        |i: usize| n == 4 || matches!(knots.get(i..i + 3), Some([x, y, z]) if x == y && y == z);
    let span = |p: [Option<&Point3>; 4]| match p {
        [Some(p0), Some(p1), Some(p2), Some(p3)] => Some((*p0, *p1, *p2, *p3)),
        _ => None,
    };
    let ends = [
        (n >= 4 && bezier(n.saturating_sub(3)))
            .then(|| {
                span([
                    pts.get(n - 4),
                    pts.get(n - 3),
                    pts.get(n - 2),
                    pts.get(n - 1),
                ])
            })
            .flatten(),
        (n >= 4 && bezier(4))
            .then(|| span([pts.get(3), pts.get(2), pts.get(1), pts.first()]))
            .flatten(),
    ];
    let size = largest(&cp).max(largest(&pts));
    let reach = crossing_reach(ns, c, t_sag, size, floor);
    ends.into_iter().flatten().any(|(p0, p1, p2, p3)| {
        let third = |a: Point3, b: Point3| a + (b - a) * (1.0 / 3.0);
        let dev = (p1 - third(p0, p3))
            .length()
            .max((p2 - third(p3, p0)).length());
        let r = reach - up(dev + gamma(16) * size);
        r > 0.0 && along_chord(&cp, p0, p3, r)
    })
}

/// The distance from `p` to the segment from `a` to `b`, and the place along it (0 at `a`,
/// 1 at `b`) of the nearest point.
fn to_segment(p: Point3, a: Point3, b: Point3) -> (f64, f64) {
    let (foot, s) = scx_num::line::nearest_on_segment(p, a, b);
    (p.distance(foot), s)
}

#[cfg(test)]
/// The distance from `p` to the polyline through `line`'s points; infinite for none.
fn to_polyline(p: Point3, line: &[Point3]) -> f64 {
    match line {
        [only] => (p - *only).length(),
        _ => line
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(to_segment(p, *a, *b).0),
                _ => None,
            })
            .fold(f64::INFINITY, f64::min),
    }
}

/// Whether a node group's box `e` lies in a square of `abouts` at whose node some chain ends
/// ([`split_at_joins`], row PF2528), and all the zero set may have lost at the group lies within
/// `tol` of that chain's end vertex, `point` its place in space (row PF7363: the square may be
/// far wider than the tolerance, and holds one node at most, not one near the vertex).
pub(super) fn joined_at(
    e: &Join,
    chains: &[Chain],
    (abouts, base): (&[Extent2d], usize),
    tol: f64,
    point: impl Fn(Point2) -> Point3,
) -> bool {
    chains.iter().any(|c| {
        let ends = c.ends.iter().flatten();
        ends.zip([c.verts.first(), c.verts.last()])
            .any(|(end, tip)| {
                let (&Open::Node(r), Some(tip)) = (end, tip) else {
                    return false;
                };
                r.checked_sub(base)
                    .and_then(|k| abouts.get(k))
                    .is_some_and(|q| e.uv.is_contained_by(q, 0.0))
                    && e.reach(point(tip.0)) <= tol
            })
    })
}

/// A run [`traced`] gave no curve for: where the field side refutes it farthest off and by how
/// much, or none where its chain was not cut.
pub(super) type Unplaced = (Option<(Point3, Length)>, FormRun);

/// The vertices `vs` as a [`FormRun`], the first surface's uv first.
fn form_run(vs: &[Placed], nside: usize, closed: bool, cut: bool) -> FormRun {
    FormRun {
        points: vs
            .iter()
            .map(|v| (if nside == 0 { [v.uv, v.q] } else { [v.q, v.uv] }, v.p))
            .collect(),
        closed,
        cut,
    }
}

/// [`trace`] by the field path, `side` the field side and its form. A crossing its field side
/// refutes ([`branch`]) ends the trace, or, with a list of them asked for (a fitted form's,
/// row PF7015), is put on it, and the trace goes on for the others.
#[allow(clippy::too_many_arguments)]
pub(super) fn traced(
    found: &Candidates<'_>,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    floor: f64,
    bar: f64,
    (f, form): (usize, Implicit),
    crossings: &[super::RimCrossing],
    rule: Rule,
    mut refuted: Option<&mut Vec<Unplaced>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let nside = 1 - f;
    // The caller's proved rim crossings on the net side (row PF3434): a loop holding one is
    // no shallow lens's touch (`lens`).
    let rim_crossings: Vec<Point2> = crossings
        .iter()
        .filter_map(|c| match *c {
            super::RimCrossing::Through { side, uv, .. } if side == nside => Some(uv),
            _ => None,
        })
        .collect();
    let ([sa, sb], [ea, eb]) = (surfaces, extents);
    let (ns, fs, ne, fe) = if nside == 0 {
        (sa, sb, ea, eb)
    } else {
        (sb, sa, eb, ea)
    };
    let fe = &one_turn(fs, fe);
    let tol = found.tolerance();
    let bar = bar.min(tol);
    // On a difference form the arcs say which seams, rims and nodes a branch runs between, and
    // where to start Newton for its vertices, which are solved on the form ([`Writer`]): their
    // chords need not meet the bar.
    let spacing = if form.divided().is_some() {
        SPACING * tol
    } else {
        bar
    };
    // The pieces of the net side the pairs name, in order of first appearance, each with
    // its partners' boxes.
    // The field side's uv over them, one box.
    let mut order: Vec<(Extent2d, Extent3d, Vec<Extent3d>, Extent2d)> = Vec::new();
    let mut at: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    for pair in found.pairs() {
        let (np, fp) = if nside == 0 {
            (pair.a, pair.b)
        } else {
            (pair.b, pair.a)
        };
        let key = [
            np.uv.x_min().to_bits(),
            np.uv.y_min().to_bits(),
            np.uv.x_max().to_bits(),
            np.uv.y_max().to_bits(),
        ];
        let k = *at.entry(key).or_insert_with(|| {
            order.push((np.uv, np.bbox, Vec::new(), fp.uv));
            order.len() - 1
        });
        if let Some(c) = order.get_mut(k) {
            c.2.push(fp.bbox);
            c.3 = c.3.union(fp.uv);
        }
    }
    let field_slack = slack(fs, fe, tol);
    // perf: the field side's sector, read once for every square's screen (row PF6106)
    let sector = fs.sector(fe);
    // The pin's resolution, of the pair's size (the diagonal of both faces' boxes): the band
    // of a valley piece's contact curves of higher order.
    // Read by a valley piece alone, and then once.
    let contact_kept = OnceCell::new();
    let contact_res = || {
        *contact_kept.get_or_init(|| match (ns.box_over(*ne), fs.box_over(*fe)) {
            (Some(a), Some(b)) => valley::CONTACT_RES * diagonal(&a.union(b)),
            _ => 0.0,
        })
    };
    let pieces: Vec<(Extent2d, Extent3d)> = order.iter().map(|(uv, b, ..)| (*uv, *b)).collect();
    let mut arcs = Vec::new();
    let mut ports = BTreeMap::new();
    let mut overlaps = Vec::new();
    let mut near = Vec::new();
    let mut spans = Vec::new();
    let mut floors = Vec::new();
    // Whether every floor is proved off the field side's face (PF2850): they are then
    // dropped together. One kept beside one dropped would leave its end on their common edge
    // unjoined.
    let mut off_face = true;
    // The shoulders the floors answer (row PF2606: a sliver touch holds those meeting it).
    let mut shoulders: Vec<Extent2d> = Vec::new();
    // The squares the cells' traces proved a saddle about them (row PF2415).
    let mut abouts: Vec<Extent2d> = Vec::new();
    // The node groups on the cells' inner edges left to the floor join (row PF2528).
    let mut joins: Vec<Join> = Vec::new();
    // The most a square read on a remade field said of the exact surfaces (PF2450).
    let mut banded = Band::Clear;
    // The pieces whose only answer is touches: a run of them along a curve may be a
    // tangency (research 73 §38).
    let mut touched = Vec::new();
    // The net's sides that are one point, in the order of a cell's edges (module docs,
    // "Net pole").
    let poles = [
        Boundary::UMin,
        Boundary::UMax,
        Boundary::VMin,
        Boundary::VMax,
    ]
    .map(|side| ns.collapsed_side(side) || pole_side(ns, ne, side));
    let ns_box = match ns {
        Surface::Nurbs(n) => n.domain(),
        _ => *ne,
    };
    let uvs: Vec<Extent2d> = pieces.iter().map(|(uv, _)| *uv).collect();
    let at_poles = |uv: &Extent2d| {
        let on = rim(uv, &ns_box);
        (0..4).filter(move |&k| poles.get(k) == Some(&true) && on.get(k) == Some(&true))
    };
    // Whether a curve runs to the pole at side `k` over some piece: the pole is then on a
    // traced curve, and the pieces beside that curve need not report it.
    let mut met = [None; 4];
    let mut run_to = |k: usize| {
        let find = || {
            uvs.iter()
                .filter(|uv| at_poles(uv).any(|on| on == k))
                .filter_map(|uv| off_pole(&form.field(&Net::of(ns, uv)?)?, k))
                .any(|(_, runs)| runs)
        };
        met.get_mut(k).is_some_and(|m| *m.get_or_insert_with(find))
    };
    // The squares of valley pieces proved to hold a crossing, with their pieces' partners:
    // traced after the pieces, each as a piece of its own.
    let mut crossing_squares: Vec<(Extent2d, Vec<Extent3d>)> = Vec::new();
    // The pieces read on the quotient off a rim that a curve leaves at a corner (row PF8326): the
    // surfaces touch there, and the row divided out is not in the quotient's bound ([`off_rim`]),
    // so no run through such a piece says of itself that they cross, wherever in it the run is.
    let mut grazed: Vec<Extent2d> = Vec::new();
    let mut flat = FlatEdges::new(&uvs, |k| form.field(&Net::of(ns, uvs.get(k)?)?));
    // The field side as its NURBS form, in its own uv, for the valleys' chords ([`Feet`]).
    let feet_net = OnceCell::new();
    for (id, (uv, bbox, partners, feet_uv)) in order.into_iter().enumerate() {
        let refuse = || unresolved(&bbox);
        let net = Net::of(ns, &uv).ok_or_else(refuse)?;
        let g = match flat.asked(id) {
            Some(g) => g,
            None => form.field(&net).ok_or_else(refuse)?,
        };
        let err = g.err;
        let g = flat.settle(id, g);
        // Settling a flat edge raises the bound by what it moved (`flat.rs`).
        let settled = g.err.to_bits() != err.to_bits();
        // PF5474: a square on a net pole whose pole lies on the field side is classified on
        // the undivided field first (module docs, "Net pole"), where the pole is the only
        // edge of the square zero to g's error. `zero_edge` is a conservative eligibility
        // check, not a proof of coincidence: a square with another such edge (one that may
        // carry a curve of both surfaces with length) keeps the ordinary route, as before.
        let undivided = (form.divided().is_none()
            && at_poles(&uv).any(|k| zero_edge(&g, k))
            && (0..4).all(|k| at_poles(&uv).any(|p| p == k) || !zero_edge(&g, k)))
        .then(|| g.clone());
        let pole_h = at_poles(&uv).find_map(|k| {
            let (h, runs) = off_pole(&g, k)?;
            (runs || run_to(k)).then_some(h)
        });
        // A side of the piece on the rim that lies on both surfaces, with one curve leaving
        // it (row PF1859), or one beside it that no curve joins to it (row PF7411): the
        // quotient off it is traced, and the side is a rim run.
        let on_rim = rim(&uv, ne);
        let mut rim_h = || {
            let mut read = |j: usize, k: usize, last: bool| {
                let g = flat.asked(j).or_else(|| {
                    let net = Net::of(ns, uvs.get(j)?)?;
                    form.field(&net)
                });
                g.is_some_and(|g| zero_off_rim(&flat.settle(j, g), k, last))
            };
            (0..4)
                .filter(|&k| on_rim.get(k) == Some(&true) && poles.get(k) != Some(&true))
                .find_map(|k| {
                    if let Some((h, at_end)) = off_rim(&g, k) {
                        let zero: Vec<(usize, Point2)> = (0..2)
                            .zip(side_ends(&uv, k))
                            .zip(at_end)
                            .filter_map(|(at, zero)| zero.then_some(at))
                            .collect();
                        if zero.iter().all(|&(e, p)| {
                            corner_agreed(ns, ne, &uvs, (id, k, e, p), tol, &mut read)
                        }) {
                            if !zero.is_empty() {
                                grazed.push(uv);
                            }
                            return Some((k, h));
                        }
                    }
                    Some((k, beside_rim(&g, k)?))
                })
        };
        let off_pole = pole_h.is_some();
        let (g, whole_rim) = match pole_h {
            Some(h) => (h, None),
            None => match rim_h() {
                Some((k, h)) => (h, Some(k)),
                None => (g, None),
            },
        };
        let wk = net.weight_power(form.degree()).ok_or_else(refuse)?;
        let b = bounds(&form, &bbox, &net, tol).ok_or_else(refuse)?;
        let piece = FieldRules {
            ns,
            fs,
            ne,
            fe,
            sector: sector.as_ref(),
            partners,
            tol,
            floor,
            b,
            field_slack,
            form: &form,
            net: &net,
            plain: !settled && !off_pole && whole_rim.is_none(),
        };
        // A piece the screen drops whole has its first square dropped unseen by anything
        // else: charge that square and skip the partials' bounds and the cell, as the
        // traced zero sets do (research 73 §26b). The box is the first square's own: its
        // extent at level 0 is `uv`, bit for bit.
        if let Some(first) = ns.box_over(uv)
            && piece.drops(&first, &g, &wk)
        {
            budget.charge(1)?;
            stop.check()?;
            continue;
        }
        let (cell_net, j, d2) = cell_bounds(ns, &uv).ok_or_else(refuse)?;
        // The side is on both surfaces to the field's rounding, as the quotient's zeros are
        // the curve beside a pole ([`off_pole`]): its run has no strip.
        if let Some(edge) = whole_rim {
            spans.push((
                uv,
                RimSpan {
                    edge,
                    along: [0.0, 1.0],
                    strip: 0.0,
                    sign: 0,
                },
                [d2, edge_bend(&cell_net, &uv, edge).unwrap_or(d2).min(d2)],
            ));
        }
        let cell = Cell {
            id,
            uv,
            tol,
            bar: spacing,
            g,
            j,
            d2,
            net: cell_net,
            rim: rim(&uv, ne),
            rules: &piece,
        };
        // The net side's second partial along `u` alone and along `v` alone.
        let over = [
            Ivl::new(uv.x_min(), uv.x_max()),
            Ivl::new(uv.y_min(), uv.y_max()),
        ];
        let bend = |d: [f64; 2]| {
            path_bend(&cell.net, over, d.map(Ivl::from), [Ivl::from(0.0); 2])
                .map_or(d2, |k| k.min(d2))
        };
        let margins = || Margins {
            form: &form,
            ns,
            coincident: piece.b.coincident,
            exact: piece.b.exact,
            tol,
            bar,
            d2,
            bends: [bend([1.0, 0.0]), d2, bend([0.0, 1.0])],
            feet: Feet::new(
                (ns, uv),
                feet_net.get_or_init(|| as_net(fs, fe)).as_ref(),
                feet_uv,
                tol,
            ),
            net: OnceCell::new(),
            rim: *ne,
            j,
            partners: piece.partners.clone(),
            res: &contact_res,
        };
        let first = match &undivided {
            Some(g) => valley::piece(&uv, g, &wk, &margins(), None, budget, stop)
                .map_err(|e| piece_error(Halt::Rule(e), ns, &uv))?
                // A square the proofs find a crossing in (a floor vertex past the
                // coincidence) is a proved crossing: the quotient off the pole traces it.
                .filter(|f| f.crossings.is_empty())
                .map(PieceOut::Floors),
            None => None,
        };
        let out = match first {
            Some(f) => Ok(f),
            None => trace_or_floors(&cell, &wk, margins, budget, stop),
        };
        let o = match out {
            Ok(PieceOut::Cell(o)) => o,
            Ok(PieceOut::Floors(f)) => {
                // perf: PF2850 (SD351), a pair whose floors are proved off the face is now
                // decided where it was refused at its first such floor, so the whole pair is
                // searched: the tight corner's shell inward 177.8G -> 378.0G op (pin 46.4G),
                // the pocket's outward 89.2G -> 160.5G (pin 17.8G), most of it the pair's other
                // strips.
                for x in f.floors {
                    off_face = off_face && piece.floor_apart(&x, budget, stop)?;
                    floors.push(x);
                }
                // The floors answer the shoulders' zeros (review F1): a shoulder not proved
                // off keeps them, even in a piece with no floor of its own.
                for z in f.shoulders {
                    off_face = off_face && piece.shoulder_apart(&z, budget, stop)?;
                    shoulders.push(z);
                }
                crossing_squares
                    .extend(f.crossings.into_iter().map(|r| (r, piece.partners.clone())));
                continue;
            }
            Err(h) => return Err(piece_error(h, ns, &uv)),
        };
        if o.arcs.is_empty() && !o.touches.is_empty() {
            touched.push((uv, margins(), near.len()..near.len() + o.touches.len()));
        }
        arcs.extend(o.arcs);
        ports.extend(o.ports);
        overlaps.extend(o.overlaps);
        near.extend(o.touches);
        spans.extend(o.rims.into_iter().map(|r| {
            let bend = edge_bend(&cell.net, &uv, r.edge).unwrap_or(d2).min(d2);
            (uv, r, [d2, bend])
        }));
        abouts.extend(o.abouts);
        joins.extend(o.joins);
        banded = banded.max(o.banded);
    }
    if off_face {
        floors.clear();
    }
    // Each crossing square of a valley piece is traced alone (row PF1829): the trace, not the
    // floors, follows a crossing. Its arcs link with the others' by place.
    for (k, (uv, partners)) in crossing_squares.into_iter().enumerate() {
        let id = pieces.len() + k;
        let bbox = ns
            .box_over(uv)
            .ok_or_else(|| unresolved_at(ns.point(uv.mid()), tol))?;
        let refuse = || unresolved(&bbox);
        let net = Net::of(ns, &uv).ok_or_else(refuse)?;
        let g = form.field(&net).ok_or_else(refuse)?;
        let wk = net.weight_power(form.degree()).ok_or_else(refuse)?;
        let b = bounds(&form, &bbox, &net, tol).ok_or_else(refuse)?;
        let piece = FieldRules {
            ns,
            fs,
            ne,
            fe,
            sector: sector.as_ref(),
            partners,
            tol,
            floor,
            b,
            field_slack,
            form: &form,
            net: &net,
            plain: true,
        };
        let (cell_net, j, d2) = cell_bounds(ns, &uv).ok_or_else(refuse)?;
        let cell = Cell {
            id,
            uv,
            tol,
            bar: spacing,
            g,
            j,
            d2,
            net: cell_net,
            rim: rim(&uv, ne),
            rules: &piece,
        };
        let o = Trace::new(&cell, Some(wk))
            .finish(&cell, budget, stop)
            .map_err(|h| piece_error(h, ns, &uv))?;
        arcs.extend(o.arcs);
        ports.extend(o.ports);
        overlaps.extend(o.overlaps);
        near.extend(o.touches);
        spans.extend(o.rims.into_iter().map(|r| {
            let bend = edge_bend(&cell.net, &uv, r.edge).unwrap_or(d2).min(d2);
            (uv, r, [d2, bend])
        }));
        abouts.extend(o.abouts);
        joins.extend(o.joins);
        banded = banded.max(o.banded);
    }
    // Row PF2606: a sliver floor whose zeros are proved within the tolerance of its point is
    // a touch there ([`sliver_box`]); a chain ends at a port in its box, and is answered by
    // the touch when it lies whole in the box, else refused (below).
    let mut slivers = Vec::new();
    floors.retain(|f| {
        let Some(b) = f.sliver_at().and_then(|(zone, p)| {
            // The shoulders meeting the zone, within a few ulps of their common line.
            let near = 64.0
                * f64::EPSILON
                * [zone.x_min(), zone.x_max(), zone.y_min(), zone.y_max()]
                    .iter()
                    .fold(1.0_f64, |a, x| a.max(x.abs()));
            let met: Vec<Extent2d> = shoulders
                .iter()
                .filter(|x| !x.are_disjoint(&zone, near))
                .copied()
                .collect();
            Some((p, sliver_box(ns, ne, &zone, &met, p, tol)?))
        }) else {
            return true;
        };
        slivers.push(b);
        false
    });
    let boxes: Vec<Extent2d> = slivers.iter().map(|s| s.1).collect();
    // The nodes of a difference form, with their balls.
    let mut balls: Vec<(Fold, f64)> = Vec::new();
    let mut chains = if let Some(d) = form.divided() {
        let mut chains = link(ne, &arcs, &ports, &boxes, true)
            .map_err(|s| unresolved_at(ns.point(s.uv), s.size))?;
        off_other_part(
            &mut chains,
            d,
            form.origin(),
            ns,
            tol,
            &mut Meter { budget, stop },
        )?;
        balls = node_arms(d, form.origin(), (ns, ne), &ports, &joins, &mut chains, tol)?;
        // A chain that stays in one node's ball lies inside that node: it is no branch.
        chains.retain(|c| {
            !balls
                .iter()
                .any(|(f, r)| c.verts.iter().all(|v| f.off(ns, v.0) <= *r))
        });
        onto_nodes(&mut chains, &balls, ns, tol);
        joins.clear();
        chains
    } else {
        let mut crowds = CrowdNodes {
            s: [ns, fs],
            e: [ne, fe],
            floor,
            ends: Vec::new(),
            budget: &mut *budget,
            stop,
        };
        link_at_nodes(ne, &mut arcs, &mut ports, &boxes, &mut crowds).map_err(|h| match h {
            LinkHalt::Stall(s) => unresolved_at(ns.point(s.uv), s.size),
            LinkHalt::Rule(e) => e,
        })?
    };
    // The rim runs' loose ends, before any traced chain continues them (row PF2765).
    let mut run_ends: Vec<Point2> = Vec::new();
    // The contacts that are no point of a rim run ([`touch_of_run`]).
    let mut alone = vec![true; near.len()];
    // The places of the chains that are a point of one ([`point_of_run`]), and how far from
    // its place each may reach.
    let mut run_points: Vec<(Point2, f64)> = Vec::new();
    if !spans.is_empty() {
        close_rim_gaps(ns, &form, ne, &chains, &mut spans, tol);
        let runs = rim_runs(ns, ne, &spans, tol, bar);
        run_ends = loose_ends(&runs);
        for (k, n) in alone.iter_mut().zip(&near) {
            *k = !runs.iter().any(|r| touch_of_run(ns, n, r, tol));
        }
        chains.retain(|c| {
            let own = !runs.iter().any(|r| point_of_run(c, r, tol));
            if !own {
                run_points.extend(c.verts.first().map(|v| (v.0, point_spread(c))));
            }
            own
        });
        join_rim_runs(&mut chains, runs);
    }
    // A closed loop no deeper than the coincidence is a touch (04 11-30, SS4 thin lens),
    // and so is one the net side's periodic seams cut into chains (MR1p), or the seam of a
    // NURBS net whose end rows close within the coincidence (PF3943, [`seams`]).
    let seams = seams(ns, ne, tol);
    let slack = || ports.values().map(|(p, s, _)| (*p, *s));
    let meter = &mut Meter { budget, stop };
    let mut loops = seam_loops(&chains, ne, seams, slack(), meter)?;
    // And so is one a rim of the net side's extent cuts, where the caller's operation leaves it out
    // (PF11532). perf: the proof of the closed loops, for each chain with both ends on one rim; a
    // deep one is settled by its first point.
    if crossings.contains(&super::RimCrossing::Gone) {
        let cut = rim_loops(&chains, &loops, ne, seams, slack(), meter)?;
        loops.extend(cut);
    }
    let lenses = if chains.iter().any(|c| c.ends.is_none()) || !loops.is_empty() {
        let around = Around {
            ns,
            ne,
            form: &form,
            pieces: &pieces,
            near: &near,
            overlaps: !overlaps.is_empty(),
            tol,
            seams,
            crossings: &rim_crossings,
        };
        shallow(&chains, &loops, &around, budget, stop)?
    } else {
        Lenses {
            closed: Vec::new(),
            joined: Vec::new(),
        }
    };
    let part = feet_on(fs, fe);
    let out = Out {
        ns,
        fs,
        feet: part.as_ref().map_or(fs, |(s, _)| s),
        cut: part.as_ref().map_or(0.0, |(_, off)| *off),
        ne,
        fe,
        sector: sector.as_ref(),
        nside,
        bar,
        floor,
        tol,
        rule,
        margined: std::sync::OnceLock::new(),
        unsettled: std::sync::OnceLock::new(),
        nodes: &balls,
        beside: form.divided().is_some(),
    };
    // A contact at a net pole a traced arc runs to is that arc's end (row PF4788).
    // Kept as marks: `touched` holds places in `near`.
    let arc_verts: Vec<&[(Point2, f64)]> = arcs.iter().map(|a| a.verts.as_slice()).collect();
    let mut live = off_traced_poles(ns, &ns_box, poles, &near, &arc_verts, tol);
    // So is one on a rim run the run's (row PF7189), where a branch holds it in the end
    // ([`held_by`]).
    let mut of_runs = Vec::new();
    for ((live, alone), n) in live.iter_mut().zip(&alone).zip(&near) {
        if *live && !alone {
            of_runs.push(n.clone());
        }
        *live &= alone;
    }
    let stood = standing(&near, &live);
    let found = match touches(&out, &stood, &arcs, tol, budget, stop) {
        Ok(t) => t,
        // The caller's budget and stop are no word on the touches.
        Err(e @ (SsiError::Budget(_) | SsiError::Stopped)) => return Err(e),
        Err(e) => {
            // Touches that do not make isolated contacts: the pieces that gave only
            // touches, as valleys, else the refusal stands.
            let (asked, left) = left_by_valleys(&live, touched.iter().map(|t| &t.2));
            if !asked.contains(&true) || form.divided().is_some() {
                return Err(e);
            }
            for ((uv, margins, _), _) in touched.iter().zip(&asked).filter(|(_, a)| **a) {
                let Some(net) = Net::of(ns, uv) else {
                    return Err(e);
                };
                let (Some(g), Some(wk)) = (form.field(&net), net.weight_power(form.degree()))
                else {
                    return Err(e);
                };
                let Some(f) = valley::piece(uv, &g, &wk, margins, None, budget, stop)? else {
                    return Err(e);
                };
                // A piece of touches only has no crossing to leave to the trace.
                if !f.crossings.is_empty() {
                    return Err(e);
                }
                floors.extend(f.floors);
            }
            touches(&out, &standing(&near, &left), &arcs, tol, budget, stop)?
        }
    };
    let near = stood;
    // A floor's node joins are numbered past every port, whose roots name the crossing nodes.
    let base = ports.len();
    let mut tangent = if floors.is_empty() {
        Some(valley::Joined::default())
    } else {
        valley::chains(
            ne,
            &floors,
            |e| node_join(e, &abouts, &chains, base),
            |e| out.apart_over(*e).is_some(),
            |q, work| valley::beside_rim(ns, ne, q, tol, work),
            &mut Meter { budget, stop },
        )?
    };
    // Floors refused: a fork on a knot line (row PF2444) is tried on them, else the refusal
    // stands.
    let mut knot_id = None;
    if tangent.is_none()
        && let Some(knot) = knot_fork(ns, &form, ne, &mut floors, &mut chains, base + abouts.len())
    {
        knot_id = Some(knot.id);
        tangent = valley::chains(
            ne,
            &floors,
            |e| node_join(e, &abouts, &chains, base).or_else(|| knot.at(e)),
            |e| out.apart_over(*e).is_some(),
            |q, work| valley::beside_rim(ns, ne, q, tol, work),
            &mut Meter { budget, stop },
        )?;
    }
    let valley::Joined {
        chains: tangent,
        long_nodes,
    } = tangent.ok_or_else(|| {
        let at = floors
            .first()
            .and_then(valley::Floor::first)
            .unwrap_or_else(|| ne.mid());
        unresolved_at(ns.point(at), tol)
    })?;
    split_at_joins(&mut chains, &tangent, &abouts, base);
    if let Some(at) = long_node(&chains, &long_nodes, &mut Meter { budget, stop })? {
        return Err(unresolved_at(ns.point(at), tol));
    }
    // Row PF2528: a node group on a cell's inner edge whose edges read no crossing has its
    // node where a floor's end was joined, inside a square proved a saddle about it (one
    // node at most there), and the crossing chain is split there, at a vertex within the
    // tolerance of all the group may hide; any other is refused.
    if let Some(e) = joins
        .iter()
        .find(|e| !joined_at(e, &chains, (&abouts, base), tol, |uv| ns.point(uv)))
    {
        return Err(unresolved_at(ns.point(e.uv.mid()), tol));
    }
    if floors.is_empty() && overlaps.is_empty() {
        leave_rim(ns, &mut chains, &run_ends, &near, tol);
    }
    // Owed::BandNode (row PF2450): a square read on a remade field inside its exact band
    // makes the answer Sampled (the exact surfaces' branch count at the node is owed), unless
    // a proved crossing tangency covers it and no tangent floor joins the answer: the
    // tangency's two transversal branches are then the answer's there. A tangent floor
    // ending at the node reads its arms otherwise than the two crossing branches. A later
    // `Owed::ScxRetry` takes the one slot: the retry is declared over the sampling.
    let owes_node = match banded {
        Band::Clear => false,
        Band::Node => !floors.is_empty(),
        Band::Open => true,
    };
    let mut traced = Traced {
        touches: found,
        owed: owes_node.then_some(Owed::BandNode),
        ..Traced::default()
    };
    let mut crossings = BTreeMap::new();
    // Each branch's vertex box in the net side's uv, for the open lens below.
    let mut hulls: Vec<Option<Extent2d>> = Vec::new();
    // The chains of a seam loop proved a touch are answered by that touch.
    let zones: Vec<(Extent2d, Vec<Point2>)> = floors
        .iter()
        .filter_map(|f| f.zone().map(|z| (z, f.vertices().collect())))
        .collect();
    // The crossings a floor may answer, each with its tangent chain: provisional until that
    // floor's branch is built (PF5471, [`floor_kept`] below).
    let mut by_floor = floor_candidates(ns, &chains, &tangent, &zones, out.floor);
    let mut joined = vec![false; chains.len()];
    // A chain whose open end lies outside the field side's extent is clipped there by
    // `runs`, which resolves that end; only one `runs` would refuse is answered by its floor
    // (PF5444).
    for (k, c) in chains.iter().enumerate() {
        if by_floor.get(k).copied().flatten().is_none() {
            continue;
        }
        let tip = match c.ends {
            Some([Open::Loose, _]) => c.verts.first(),
            _ => c.verts.last(),
        };
        let Some(&(uv, err)) = tip else { continue };
        if !out.place(uv, err, budget, stop)?.inside
            && let Some(j) = by_floor.get_mut(k)
        {
            *j = None;
        }
    }
    // Each sliver touch (row PF2606), at its point solved on both sides; a chain in its box is
    // that touch's zero set, and one that leaves the box is refused.
    for (p, bx) in &slivers {
        let at = out.place(*p, 0.0, budget, stop)?;
        if !(at.inside && at.residual <= tol) {
            return Err(unresolved_at(ns.point(*p), tol));
        }
        for (k, c) in chains.iter().enumerate() {
            let inside = c
                .verts
                .iter()
                .filter(|v| bx.contains_point(v.0, 0.0))
                .count();
            if inside == c.verts.len() {
                if let Some(j) = joined.get_mut(k) {
                    *j = true;
                }
            } else if inside > 0 {
                return Err(unresolved_at(ns.point(*p), tol));
            }
        }
        if !traced
            .touches
            .iter()
            .any(|x| (x.point - at.p).length() <= tol)
        {
            traced.touches.push(Touch {
                point: at.p,
                uv: if nside == 0 {
                    [at.uv, at.q]
                } else {
                    [at.q, at.uv]
                },
            });
        }
    }
    for (l, uv) in loops.iter().zip(&lenses.joined) {
        let Some(uv) = *uv else { continue };
        let p = out.place(uv, 0.0, budget, stop)?;
        if p.inside && p.residual <= tol {
            traced.touches.push(Touch {
                point: p.p,
                uv: if nside == 0 { [p.uv, p.q] } else { [p.q, p.uv] },
            });
            for &k in l.members() {
                if let Some(j) = joined.get_mut(k) {
                    *j = true;
                }
            }
        }
    }
    // Each crossing node proved a common tangency, once for the branches it ends (PF2498).
    let mut proved_nodes: BTreeMap<usize, Option<TouchEnd>> = BTreeMap::new();
    // Each seam node's point, solved once for the arcs on both its sides.
    let mut seam_at: BTreeMap<usize, Option<SeamPoint>> = BTreeMap::new();
    let mut tips: BTreeMap<usize, Tip> = BTreeMap::new();
    for (k, chain) in chains.iter().enumerate() {
        if chain.verts.len() < 2
            || joined.get(k) == Some(&true)
            || by_floor.get(k).copied().flatten().is_some()
        {
            continue;
        }
        if let Some(uv) = lenses.closed.get(k).copied().flatten() {
            let p = out.place(uv, 0.0, budget, stop)?;
            if p.inside && p.residual <= tol {
                traced.touches.push(Touch {
                    point: p.p,
                    uv: if nside == 0 { [p.uv, p.q] } else { [p.q, p.uv] },
                });
                continue;
            }
        }
        let cut = runs(
            &out,
            chain,
            knot_id,
            &mut traced.nodes,
            &mut crossings,
            budget,
            stop,
        );
        let cut = match (cut, refuted.as_deref_mut()) {
            // Past a refuted run the trace answers nothing: a chain that is not cut is held to
            // by what is known of it, its vertices inside.
            (Err(e), Some(list))
                if !list.is_empty() && !matches!(e, SsiError::Budget(_) | SsiError::Stopped) =>
            {
                let placed = placed_skipping(&out, chain, budget, stop)?;
                list.extend(
                    placed
                        .split(|v| !v.inside)
                        .filter(|vs| !vs.is_empty())
                        .map(|vs| (None, form_run(vs, nside, false, false))),
                );
                continue;
            }
            (cut, _) => cut?,
        };
        for (run, cuts, closed) in cut {
            let point = rim_touch(&out, &run, cuts, closed, chain.sag, tol).or_else(|| {
                at_corner(&run, cuts, closed, chain.sag, out.floor, tol)
                    .then(|| middle(&out, &run, tol))
                    .flatten()
            });
            if let Some(t) = point {
                if !traced
                    .touches
                    .iter()
                    .any(|x| (x.point - t.point).length() <= tol)
                {
                    traced.touches.push(t);
                }
                continue;
            }
            // Read before the run's ends are moved.
            let grazes = comes_into(&run, &grazed);
            // Read before the run is thinned, which may take all its length from it.
            let spot = no_length(&out, &run, cuts, closed, chain.d2, tol);
            let over = run_extent(fe, &run, cuts);
            let Some((vs, ends)) = prepared(&out, run, cuts, closed) else {
                if let Some(t) = spot?
                    && !traced
                        .touches
                        .iter()
                        .any(|x| (x.point - t.point).length() <= tol)
                {
                    traced.touches.push(t);
                }
                continue;
            };
            if off_the_field(&out, &vs, chain.sag) {
                continue;
            }
            let hull = Extent2d::hull(vs.iter().map(|v| v.uv));
            // Over the difference of two spindles' forms every arc is written on that field
            // ([`super::spindle_arc`]): the march's proof solves on both surfaces at once, which
            // a crossing this shallow leaves undecided.
            if let Some(d) = form.divided() {
                // A run cut by a rim that stays in the ball of a node lies inside that node,
                // which is then on that rim: it is no branch. Its other end is the node, or the
                // rim again where the traced arc misses the node by its own error.
                let inside = |(f, r): &(Fold, f64)| vs.iter().all(|v| (v.p - f.p).length() <= *r);
                if ends.iter().any(|e| matches!(e, End::Rim(_))) && balls.iter().any(inside) {
                    continue;
                }
                let w = Writer {
                    d,
                    origin: form.origin(),
                    net: ArcSide { s: ns, e: ne },
                    field: ArcSide { s: fs, e: fe },
                    bar,
                    tol,
                    second: nside == 1,
                    slack: form.slack(),
                    sampled: rule.samples(),
                };
                let ask = &mut (&mut *budget, stop);
                let b = spindle_branch(&w, &vs, ends, closed, chain, &mut traced, &mut tips, ask)?;
                traced.branches.push(b);
                hulls.push(hull);
                continue;
            }
            let over = over?;
            let refused = match proved(
                (&out, &over),
                &vs,
                ends,
                closed,
                &traced.nodes,
                budget,
                stop,
            )? {
                Proof::Proved(mut b) => {
                    // A branch with a span the march's sampled arm took is no proof of its own:
                    // the samples hold it near both surfaces, as the cubic's bounds do below.
                    if grazes && b.certificate.read.is_some() {
                        traced.owe(Owed::RimCornerLeave);
                        near_surfaces(&mut b.certificate);
                    }
                    traced.branches.push(*b);
                    hulls.push(hull);
                    continue;
                }
                Proof::Cubic => false,
                Proof::Refused => true,
            };
            // The march solved its ends on the seam itself (PF1528); the cubic's are moved
            // there the same way, so the arcs either side of a seam node meet.
            let mut vs = on_seams(
                (&out, &over),
                vs,
                ends,
                &traced.nodes,
                &mut seam_at,
                budget,
                stop,
            )?;
            collapse_pole_spans(&mut vs, out.bar, chain.sag);
            let (vs, halves) = bent_through(&out, vs, closed, chain, budget, stop)?;
            let hull = Extent2d::hull(vs.iter().map(|v| v.uv));
            // The crossing nodes the run ends at, proved once each (row PF2498).
            let mut nodes = [None, None];
            if !refused {
                for (slot, end) in nodes.iter_mut().zip(ends) {
                    let End::Node(n) = end else { continue };
                    let Some(node) = traced.nodes.get(n).filter(|x| x.kind == NodeKind::Crossing)
                    else {
                        continue;
                    };
                    let point = node.point;
                    *slot = if let Some(t) = proved_nodes.get(&n) {
                        *t
                    } else {
                        let t = touch_end([sa, sb], [ea, eb], point, 0.0, out.floor, budget, stop)?
                            .and_then(|(t, c)| (c == NodeContact::Crossing).then_some(t));
                        proved_nodes.insert(n, t);
                        t
                    };
                }
            }
            // A run that ends on the rim at a vertex its bound misses the bar by (row PF2606:
            // dprism's cylinder and corner patch, tangent along their shared edge, whose run
            // leaves the vertex the edge ends at with a bound of 1.7e-4) is bounded there as at a
            // node: where a common tangency of crossing kind is proved at that vertex, the
            // spans beside it are held in a ball about it ([`away_from_nodes`]). The proof is
            // the node's own (`touch_end`), asked only for an end past the bar.
            for (k, (slot, end)) in nodes.iter_mut().zip(ends).enumerate() {
                if slot.is_some() || !matches!(end, End::Rim(_)) {
                    continue;
                }
                let v = if k == 0 { vs.first() } else { vs.last() };
                let Some(v) = v.filter(|v| v.err > out.bar) else {
                    continue;
                };
                *slot = touch_end([sa, sb], [ea, eb], v.p, 0.0, out.floor, budget, stop)?
                    .and_then(|(t, c)| (c == NodeContact::Crossing).then_some(t));
            }
            let kept = refuted.as_ref().map(|_| form_run(&vs, nside, closed, true));
            let written = branch(
                (&out, &over),
                (vs, halves),
                ends,
                closed,
                chain,
                CurveBound::ToIntersection,
                &nodes,
            );
            let written = match (written, refuted.as_deref_mut(), kept) {
                (Err(SsiError::Refuted { at, gap }), Some(list), Some(run)) => {
                    list.push((Some((at, gap)), run));
                    continue;
                }
                (written, ..) => written?,
            };
            if let Some(mut b) = written {
                if grazes {
                    // Owed::RimCornerLeave (row PF8326, the proof row PF8507): the run comes
                    // from a piece where a curve leaves a rim of both surfaces at a corner, and
                    // the march proved no crossing along it. Its bounds on both surfaces stand;
                    // that they cross within any distance of it does not, as a gap of the
                    // field's rounding can part them there, or all along the piece.
                    traced.owe(Owed::RimCornerLeave);
                    near_surfaces(&mut b.certificate);
                }
                // A run cut over a turn owes it at a crossing or a pole too ([`Proof::Cubic`]), where
                // the march is not asked: over the whole extent it is refused.
                if refused || over != *fe {
                    // Owed::ScxRetry (PF1216, scx's own; the pin has no twin): the march's
                    // proof of this run refused (a vertex it could not solve, `Uncertified`)
                    // or its bounds missed the bar, and the dense cubic writes the branch
                    // instead (PF968 B). The branch stands on its own certificate; the answer
                    // owes the retry, and the caller holding `cx` notes it.
                    traced.owe(Owed::ScxRetry);
                }
                traced.branches.push(b);
                hulls.push(hull);
            }
        }
    }
    // Each branch built from a tangent chain: (the chain, the branch).
    let mut floor_built: Vec<(usize, usize)> = Vec::new();
    for (t, chain) in tangent.iter().enumerate() {
        if chain.verts.len() < 2 {
            continue;
        }
        for (run, cuts, closed) in runs(
            &out,
            chain,
            knot_id,
            &mut traced.nodes,
            &mut crossings,
            budget,
            stop,
        )? {
            let first = run.first().map(|v| (v.p, v.uv, v.q));
            let over = run_extent(fe, &run, cuts);
            let built = match prepared(&out, run, cuts, closed) {
                Some((mut vs, ends)) => {
                    collapse_pole_spans(&mut vs, out.bar, chain.sag);
                    let hull = Extent2d::hull(vs.iter().map(|v| v.uv));
                    branch(
                        (&out, &over?),
                        (vs, Vec::new()),
                        ends,
                        closed,
                        chain,
                        CurveBound::ToSurfaces,
                        &[None; 2],
                    )?
                    .map(|b| (b, hull))
                }
                None => None,
            };
            match built {
                Some((b, hull)) => {
                    floor_built.push((t, traced.branches.len()));
                    traced.branches.push(b);
                    hulls.push(hull);
                }
                // A floor of no length in space (along a pole's row) is a touch there.
                None => {
                    if let Some((p, uv, q)) = first
                        && !traced.touches.iter().any(|t| (t.point - p).length() <= tol)
                    {
                        traced.touches.push(Touch {
                            point: p,
                            uv: if nside == 0 { [uv, q] } else { [q, uv] },
                        });
                    }
                }
            }
        }
    }
    // A crossing a floor may answer is answered only by a branch of that floor as built
    // ([`floor_kept`]); any other keeps its open end, which `runs` refuses (a typed
    // unresolved result at that end, as before PF5311): a floor clipped away, a crossing
    // along more than the floor's last span, or past the reach of the span as emitted.
    for (k, c) in chains.iter().enumerate() {
        let Some(t) = by_floor.get(k).copied().flatten() else {
            continue;
        };
        if joined.get(k) == Some(&true) {
            continue;
        }
        let t_sag = tangent.get(t).map_or(f64::INFINITY, |x| x.sag);
        let kept = floor_built.iter().any(|&(u, b)| {
            u == t
                && traced
                    .branches
                    .get(b)
                    .is_some_and(|b| floor_kept(ns, c, &b.curve, t_sag, out.floor))
        });
        if !kept {
            let tip = crossing_points(ns, c).and_then(|(cp, _)| cp.first().copied());
            return Err(unresolved_at(
                tip.unwrap_or(Point3::new(0.0, 0.0, 0.0)),
                0.0,
            ));
        }
    }
    if overlaps.is_empty() {
        let around = Around {
            ns,
            ne,
            form: &form,
            pieces: &pieces,
            near: &near,
            overlaps: false,
            tol,
            seams,
            crossings: &rim_crossings,
        };
        while let Some(n) = lens_node(&traced) {
            if !merge_lens(&mut traced, &mut hulls, n, &around, budget, stop)? {
                break;
            }
        }
    }
    // Last of all, as a lens answered by one branch takes two away.
    stand_again(
        &out,
        &mut traced,
        &of_runs,
        &run_points,
        &arcs,
        budget,
        stop,
    )?;
    traced.coincident = overlaps
        .into_iter()
        .map(|o| {
            let o = SharedRegion::Polygon(o);
            if nside == 0 { o } else { o.turned() }
        })
        .collect();
    out.owe(&mut traced);
    Ok(traced)
}

#[cfg(test)]
mod tests;
