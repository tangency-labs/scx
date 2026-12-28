// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (the station
// loop of the rail loft) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: the rails' maps are the caller's ([`Guides`]), so MK10b's affine and warped
// stations plug in without this loop knowing them; a span still unproved at the wire cap
// is refused typed, as the pin's `RailPastStationCap` (PF1775; it raised the walls' accuracy
// before, research 75 §4.6, R6); the skin is re-made through every wire each round and every
// span re-certified (below). Errors are typed.

//! [`loft_guided`]: a loft held to rails (research 75 §4.1, §4.6; task MK10), by stations.
//!
//! The sections are matched and skinned as [`loft`](super::loft)'s. Each rail of the
//! [`Guides`] passes through each wire (a section, or a station added between two) at a
//! node, its parameter and the wire's `u`. On every span between neighbouring wires, CN4's
//! skin is restricted to the span and `MK10c`'s
//! [`span_bound`](scx_surface::certificate::span_bound) proves how far the rail is from it,
//! the rail and the skin moving together linearly between the nodes. Each span with a bound
//! above the tolerance, or none, gets a station at its middle parameter, made by the guides
//! from the skin's row there, and the skin is made again through every wire. This stops when
//! every span is proved within the tolerance, or at [`MAX_WIRES`] wires, where a span still
//! unproved refuses the loft, [`LoftRefusal::RailPastStationCap`] naming the bound reached
//! (the pin's; PF1775), or [`LoftError::Unbounded`] for a span with no bound at all. Nothing
//! loosens the tolerance, and no loft off its rails is returned.
//!
//! **Where a wire is on the skin (PF7529).** A loft whose rails need no station keeps the plain
//! loft's parameters. Once one does, every wire, sections and stations, is at its way along the
//! rails ([`Ways`]): the mean over the rails of the arc length from the first section to it, over
//! the whole. A station's *place* stays its share of the plain loft's step, so the parameters
//! alone move; each wire's is fixed when it is made. Kept at the plain loft's share, a station's
//! parameter follows how the plain loft runs, not the rail: a dish whose middle rises as `v^3`
//! starts at rest, so its corner edge along a straight rail did too, as `v^3`, and the body failed
//! Full. The pin spaces its wires afresh each round by chord length, which moves with every
//! station and leaves the skin farther off between the rails.
//!
//! The rails say nothing of how far apart two sections are that every one of them meets at one
//! point (no way from the one to the other along any rail). The plain loft's parameters are then
//! kept for good, stations and all, each at its share of the plain step ([`Ways::new`]'s `None`).
//! So a wall away from the rails moves, within what the loft leaves free there, at the tolerance
//! where the first station is asked for, and at no other.
//!
//! **A rail that turns a corner at a section.** So does the skin: a crease is an edge, and the walls
//! are cut into faces there ([`Loft::with_corners`]'s skin, each piece between corners on its own).
//! Smooth through it, the loft held the rail only by stations crowded beside the section, and one
//! bent face rounded the edge off by up to the tolerance (PF10626). The plain loft the stations are
//! read from turns the same corners ([`rails`](super::rails)). Asked of the sections, before any
//! skin is measured, and only of a loft with free ends that is written as several faces: an open
//! sheet, one face, runs smooth. A smooth rail drawn as a dense polyline turns at every vertex, so
//! a turn too slight for the tolerance to show is run through smooth ([`corner_at`]).
//!
//! **Beside a rail's corner elsewhere.** The skin runs smooth through a station where a rail turns
//! a corner, and bows off the rail on both sides of it by about the turn times
//! the wires' step there. A span refined on one side of such a wire is refined on the other
//! ([`beside_corners`]): refined where the bound fails alone, the dish's stations all came to one
//! side of each corner, the other left at the whole tolerance.
//!
//! **A rail along an edge.** A rail through a corner of every section runs along the edge between
//! two walls, and lies on both. The distance to the skin is then no proof: beside a flat wall that
//! reaches past the rail it is nothing, while the edge and the wall on its other side bow off (four
//! rails of two straight pieces round rectangles that widen one way gave the volume of a parabola,
//! PF10626; the pin measures each wall the rail's ends lie on, #41707). Such a span is measured
//! against the edge itself ([`line_bound`]): where two walls meet, where a wall turns a corner
//! inside, and at the side of an open sheet. Both walls run through the edge, so they are held too.
//! Which edges a rail runs along is asked once, of the two sections it runs between
//! ([`edges_along`]), and holds for every station put between them: a station the guides place with
//! the rail inside a wall does not free the edge, and a loft whose edge will not come to its rail is
//! refused by that rail. A rail that meets either section's corner farther off than the tolerance is
//! not along the edge, and is held to the walls alone.
//!
//! **Not local.** 75 §4.4 asked to re-skin only the spans a station changes "where the
//! interpolation is local". A skin of degree 2 or more interpolates globally (a banded solve
//! per control column): a station moves every span a little, and a bound proved before it
//! is not a proof after. So every span is certified again each round; the re-skin itself is
//! one banded solve per column, cheap next to the certificates. A skin of degree 1 is local,
//! but it is only a loft of two free sections without a station.

use scx_brep::Document;
use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, line_bound, span_bound};

use super::build::{Loft, LoftCertificate, LoftEnd, LoftFaces, Plan, RailHeld, RailSpan};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::grid::Flat;
use super::passes::passes;
use super::section::Section;
use crate::Made;
use crate::error::MakeError;

/// The most wires a guided loft skins, its sections included (the pin's
/// `DEFAULT_MAX_WIRES`).
pub const MAX_WIRES: usize = 257;

/// Where a rail passes through a wire.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailNode {
    /// The rail's parameter.
    pub t: f64,
    /// The wire's parameter, `u` of the skin: wall `j`'s segment of the matched sections, or its
    /// run ([`Section::with_joins`](super::Section::with_joins)), is on `[j, j + 1]`.
    pub u: f64,
}

/// Which wire.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WireAt {
    /// Section `k`.
    Section(usize),
    /// A station between sections `span` and `span + 1`, at the share `f` of the skin's
    /// parameter step between them.
    Station {
        /// The span.
        span: usize,
        /// The share, in `(0, 1)`.
        f: f64,
    },
}

/// A wire of a guided loft: a matched section or a station, as a curve on `u` in `[0, n]`.
#[derive(Debug, Clone, Copy)]
pub struct Wire<'a> {
    /// The curve.
    pub curve: &'a NurbsCurve<3>,
    /// Which wire it is.
    pub at: WireAt,
}

/// The rails of a guided loft and how its stations follow them (`MK10b`'s affine and warped
/// maps are such guides).
pub trait Guides {
    /// The rails.
    fn rails(&self) -> &[NurbsCurve<3>];

    /// Where each rail passes through `wire`, one node per rail in order.
    ///
    /// # Errors
    ///
    /// The guide's own: a rail that does not reach the wire.
    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError>;

    /// The station between sections `span` and `span + 1` at the share `f` of the step, from
    /// `skin`, the skin's row there: a curve of `skin`'s form (its degree and knots), with
    /// segment `j` on `[j, j + 1]` as every wire's.
    ///
    /// # Errors
    ///
    /// The guide's own.
    fn station(
        &self,
        span: usize,
        f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError>;

    /// The rails held through a section's point farther than the resolution from where they
    /// meet it ([`LoftCertificate::held`]); none by default.
    fn held(&self) -> Vec<RailHeld> {
        Vec::new()
    }
}

/// A wire as the loop keeps it.
struct Held {
    curve: NurbsCurve<3>,
    /// The span and share it is at, sections at their span's ends.
    place: (usize, f64),
    v: f64,
    nodes: Vec<RailNode>,
}

/// The angle (radians) a rail's tangent turns by at a corner, at least: the pin's
/// `EFF_ZERO_DEG`, `1e-4` degrees, as [`slab`](super::slab)'s planes.
const CORNER: f64 = 1e-4 * core::f64::consts::PI / 180.0;

/// Adds to `failing`, spans by their first wire, those across a wire a rail turns a corner at
/// from one of them (the [module](self), "Beside a rail's corner").
// perf: two rail points and tangents per rail and end of a failing span.
fn beside_corners(
    failing: &mut Vec<usize>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    corners: &[usize],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    // A wire the skin turns a corner at too has nothing bowing off beside it.
    let mut turns = |k: usize| match wires.get(k) {
        Some(w) if !corners.contains(&k) => turns_at(rails, w, tol, budget, stop),
        _ => Ok(false),
    };
    let mut beside = Vec::new();
    for &i in failing.iter() {
        if let Some(before) = i.checked_sub(1)
            && turns(i)?
        {
            beside.push(before);
        }
        if i + 2 < wires.len() && turns(i + 1)? {
            beside.push(i + 1);
        }
    }
    failing.extend(beside);
    failing.sort_unstable();
    failing.dedup();
    Ok(())
}

/// Whether one of `rails` turns a corner where it passes through `wire`.
fn turns_at(
    rails: &[NurbsCurve<3>],
    wire: &Held,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    for (rail, node) in rails.iter().zip(&wire.nodes) {
        if corner_at(rail, node.t, tol, false, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The inner sections, by index, that one of `rails` turns a corner at, meeting section `k` of
/// `count` at the parameter `met(rail, k)`: the skin turns one there too (the [module](self)).
pub(super) fn turned_sections(
    rails: &[NurbsCurve<3>],
    count: usize,
    met: impl Fn(usize, usize) -> Option<f64>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, LoftError> {
    let mut out = Vec::new();
    for k in 1..count.saturating_sub(1) {
        for (i, rail) in rails.iter().enumerate() {
            let t = met(i, k).ok_or(LoftError::Defect(LoftDefect::Matching))?;
            if corner_at(rail, t, tol, true, budget, stop)? {
                out.push(k);
                break;
            }
        }
    }
    Ok(out)
}

/// Whether `rail` turns a corner within `tol` of its point at `t`.
///
/// Where `drawn`, only by more than a smooth rail drawn in chords would: by an angle `a` between
/// legs of which the shorter is `l` long, `a l / 8` over `tol`. That is about how far a circle
/// through the ends of equal chords stands off them. It is a choice of what to model, not a proof
/// that the rail was, or was not, drawn from a curve: the rail is held within `tol` either way, by
/// an edge or by a wall that runs smooth. A leg runs on to where the rail next turns
/// ([`leg`]), so a point put in on a straight leg, the degree the rail is stored at and how fast it is run
/// through change nothing, as long as the stored points keep the directions it leaves its corners
/// in ([`way_out`]).
// perf: a point per breakpoint within `tol` of the rail's point, a control point either side of each full one, and
// a leg's length either side of one that turns, each charged.
fn corner_at(
    rail: &NurbsCurve<3>,
    t: f64,
    tol: f64,
    drawn: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let at = Point3::from_array(rail.point(t, Approach::Above)?);
    for up in [true, false] {
        for (k, m) in breakpoints(rail, t, up) {
            read(budget, stop)?;
            if Point3::from_array(rail.point(k, Approach::Above)?).distance(at) > tol {
                break;
            }
            let angle = turn_at(rail, k, m, budget, stop)?;
            if angle <= CORNER {
                continue;
            }
            if !drawn {
                return Ok(true);
            }
            let legs = [
                leg(rail, k, true, budget, stop)?,
                leg(rail, k, false, budget, stop)?,
            ];
            if angle * legs[0].min(legs[1]) / 8.0 > tol {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The breakpoints of `rail` from `t` on, the one at `t` first if there is one, `up` or down.
fn breakpoints(rail: &NurbsCurve<3>, t: f64, up: bool) -> impl Iterator<Item = (f64, usize)> + '_ {
    let knots = rail.knot_vector();
    let above = up.then(|| knots.breakpoints_from(t));
    let below = (!up).then(|| knots.breakpoints_down_from(t));
    above
        .into_iter()
        .flatten()
        .chain(below.into_iter().flatten())
}

/// One place looked at on a rail or a wire: a unit of `budget`, and `stop` polled.
fn read(budget: &mut Budget, stop: &Stop) -> Result<(), LoftError> {
    budget.charge(1).map_err(LoftError::Exhausted)?;
    stop.check().map_err(LoftError::Stopped)
}

/// The angle (radians) `rail` turns by at its breakpoint `k` of multiplicity `m`, 0 at its ends and
/// where the knot is not full. A full knot is where it can turn, not where it must.
fn turn_at(
    rail: &NurbsCurve<3>,
    k: f64,
    m: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, LoftError> {
    let (first, last) = rail.knot_vector().ends();
    if m < rail.degree() || k <= first || last <= k {
        return Ok(0.0);
    }
    turn_between(rail, k, k, budget, stop)
}

/// The angle (radians) between the way `curve` comes into its full knot `below` and the way it leaves
/// its full knot `above`: one knot, or the last and the first of a closed curve. 0 where it stands
/// still to an end on either side.
fn turn_between(
    curve: &NurbsCurve<3>,
    below: f64,
    above: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, LoftError> {
    let back = way_out(curve, below, false, budget, stop)?;
    let on = way_out(curve, above, true, budget, stop)?;
    Ok(match (back, on) {
        // The way in is the way back turned round.
        (Some((back, _)), Some((on, _))) => {
            let into = -back;
            fmath::atan2(into.cross(on).length(), into.dot(on))
        }
        _ => 0.0,
    })
}

/// The control point `curve` is at at its full knot `k`, seen from the span above it (`up`) or below.
fn control_at(curve: &NurbsCurve<3>, k: f64, up: bool) -> Option<usize> {
    let knots = curve.knots();
    if up {
        knots
            .partition_point(|&x| x <= k)
            .checked_sub(curve.degree() + 1)
    } else {
        knots.partition_point(|&x| x < k).checked_sub(1)
    }
}

/// The direction `curve` leaves its full knot `k` in, `up` or down, and the control point that
/// says so: the first on that side that is not the knot's own. While `n` of them are, the first `n`
/// derivatives are 0 and the next is along the way to that point, so a curve that comes to a stand at
/// `k`, or stands there over whole spans, still has its direction, which its velocity has not.
/// `None` where it stands to its end. No speed is taken for standing: a point a rounding away from the
/// knot's gives the direction it is stored in, which may be the rounding's. That can add a crease or
/// take one away, so the turn is the same only for drawings that keep the directions the line leaves
/// its corner in.
// perf: one control point at a knot the curve passes at speed; each read is charged.
fn way_out(
    curve: &NurbsCurve<3>,
    k: f64,
    up: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec3, usize)>, LoftError> {
    let bad = LoftError::Defect(LoftDefect::Matching);
    let points = curve.points();
    let own = control_at(curve, k, up).ok_or(bad)?;
    let at = Point3::from_array(*points.get(own).ok_or(bad)?);
    let mut i = own;
    loop {
        read(budget, stop)?;
        let next = if up {
            i.checked_add(1)
        } else {
            i.checked_sub(1)
        };
        let Some((n, &q)) = next.and_then(|n| Some((n, points.get(n)?))) else {
            return Ok(None);
        };
        let q = Point3::from_array(q);
        let mut to = q - at;
        if !to.is_finite() {
            // Too far apart for a double: half the way has the same direction.
            to = q.to_vec() * 0.5 - at.to_vec() * 0.5;
        }
        // Over its largest part, so that its square is neither lost nor too large; however near the
        // point is, it is another. Each part is divided: 1 over a subnormal is not finite.
        let most = to.to_array().iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        if most > 0.0 {
            let way = Vec3::from_array(to.to_array().map(|x| x / most));
            return Ok(Some((way, n)));
        }
        i = n;
    }
}

/// The length of `rail` from its full knot `k`, `up` or down, to where it next turns a corner or
/// ends: exact on straight pieces, an estimate on a curved one ([`way`]). A knot it has not yet left
/// `k` by, standing still from the one to the other, is the same corner and ends no leg.
fn leg(
    rail: &NurbsCurve<3>,
    k: f64,
    up: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, LoftError> {
    let Some((_, gone)) = way_out(rail, k, up, budget, stop)? else {
        return Ok(0.0);
    };
    let (mut long, mut from) = (0.0, k);
    for (x, m) in breakpoints(rail, k, up).skip(1) {
        read(budget, stop)?;
        long += way(rail, from, x)?;
        from = x;
        if turn_at(rail, x, m, budget, stop)? <= CORNER {
            continue;
        }
        let here = control_at(rail, x, !up);
        if here.is_some_and(|i| if up { i >= gone } else { i <= gone }) {
            break;
        }
    }
    Ok(long)
}

/// How far along the rails a wire is (the [module](self), "Where a wire is on the skin").
struct Ways(Vec<Way>);

/// One rail's part of [`Ways`].
struct Way {
    /// The rail's index.
    rail: usize,
    /// Its length from the first section to the last, over 0.
    whole: f64,
    /// At each section, the rail's parameter and its length before it.
    at: Vec<(f64, f64)>,
}

impl Ways {
    /// The ways of `rails` through the sections' `wires`; `None` where some section is no way
    /// past the one before along any rail (each meets both at one point), so the rails do not
    /// say how far apart they are and the plain loft's parameters stay.
    // perf: a length per rail and section, and one per rail and station, only for a loft that has
    // a station: 1.15 times the whole loft of 9 wires along a straight and a curved rail (42.6M ->
    // 49.1M instructions). Along polyline rails the span bound's cuts slide along the rail and ask
    // for stations no distance does: 1.6 times, 33 wires for 11, on two rails of 80 pieces (PF7735).
    fn new(rails: &[NurbsCurve<3>], wires: &[Held]) -> Result<Option<Self>, LoftError> {
        let mut out = Vec::with_capacity(rails.len());
        for (rail, r) in rails.iter().enumerate() {
            let mut at: Vec<(f64, f64)> = Vec::with_capacity(wires.len());
            for w in wires {
                let t = w
                    .nodes
                    .get(rail)
                    .ok_or(LoftError::Defect(LoftDefect::Matching))?
                    .t;
                let before = match at.last() {
                    Some(&(t0, before)) => before + way(r, t0, t)?,
                    None => 0.0,
                };
                at.push((t, before));
            }
            let whole = at.last().map_or(0.0, |&(_, l)| l);
            if whole > 0.0 {
                out.push(Way { rail, whole, at });
            }
        }
        let ways = Self(out);
        let apart = (1..wires.len()).all(|k| ways.section(k - 1) < ways.section(k));
        Ok(apart.then_some(ways))
    }

    /// Section `k`'s way, 0 at the first and 1 at the last.
    fn section(&self, k: usize) -> f64 {
        let share = |w: &Way| w.at.get(k).map_or(1.0, |&(_, before)| before / w.whole);
        self.0.iter().map(share).sum::<f64>() / self.0.len() as f64
    }

    /// The way of a station after section `span` through `nodes`.
    fn station(
        &self,
        rails: &[NurbsCurve<3>],
        span: usize,
        nodes: &[RailNode],
    ) -> Result<f64, LoftError> {
        let mut sum = 0.0;
        for w in &self.0 {
            let (Some(r), Some(node), Some(&(t0, before))) =
                (rails.get(w.rail), nodes.get(w.rail), w.at.get(span))
            else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            sum += (before + way(r, t0, node.t)?) / w.whole;
        }
        Ok(sum / self.0.len() as f64)
    }
}

/// The length of `rail` between its parameters `a` and `b`, either way round, by eight Gauss points
/// on each knot span. A wire's parameter is a choice, any increasing ones make a skin and every
/// span is bounded on the skin made, so nothing rests on how near this is to the length.
// perf: eight derivatives a knot span between the two; a certified length
// (`NurbsCurve::length_bracket`) halved a curved rail's spans thousands of times over.
fn way(rail: &NurbsCurve<3>, a: f64, b: f64) -> Result<f64, LoftError> {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    let mut sum = 0.0;
    let mut from = lo;
    let inside = rail
        .knot_vector()
        .breakpoints_from(lo)
        .map(|(k, _)| k)
        .skip_while(|&k| k <= lo)
        .take_while(|&k| k < hi);
    for to in inside.chain([hi]) {
        let (mid, half) = (0.5 * (from + to), 0.5 * (to - from));
        for &(x, w) in &GAUSS_8 {
            let [_, d] = rail.derivs::<2>(mid + half * x, Approach::Above)?;
            sum += w * half * Vec3::from_array(d).length();
        }
        from = to;
    }
    Ok(sum)
}

/// The loft through `sections`, made `how`, held to the rails of `guides` within `tolerance`
/// (the [module](self)'s loop).
///
/// The work per round is the skin through every wire and one [`span_bound`] per rail and
/// span; the rounds at most double the wires until [`MAX_WIRES`].
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: [`loft`](super::loft)'s; refused for a
/// `tolerance` below the document's resolution, a guide that gives a node per rail short or
/// outside the rail's or the skin's domain, or a station of another form than the skin's
/// rows; [`LoftError::Unbounded`] for a span with no bound at the wire cap; the guides' own.
pub fn loft_guided(
    sections: &[Section],
    how: &Loft,
    guides: &dyn Guides,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let made = loft_guided_within(sections, how, guides, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    crate::owing(made, cx, mark)
}

/// [`loft_guided`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_guided_within(
    sections: &[Section],
    how: &Loft,
    guides: &dyn Guides,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    super::leave::plain_only(how.ends)?;
    super::build::no_corners(how)?;
    check_tolerance(tolerance, *doc)?;
    let plan = Plan::new(sections, how, *doc, budget, stop)?;
    plan.owe(cx);
    guided(&plan, guides, tolerance, cx, budget)
}

/// Refuses a `tolerance` below the document's resolution.
pub(super) fn check_tolerance(tolerance: Accuracy, doc: Document) -> Result<(), LoftError> {
    let tol = tolerance.length().mm();
    if tol.is_nan() || tol < doc.resolution().zone().mm() {
        return Err(LoftError::Refused(LoftRefusal::Tolerance { value: tol }));
    }
    Ok(())
}

/// The loft of `plan` held to `guides` ([`loft_guided`] past its checks).
pub(super) fn guided(
    plan: &Plan,
    guides: &dyn Guides,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let stop = cx.stop;
    let count = plan.v.len();
    let mut start = Vec::with_capacity(count);
    for (k, &v) in plan.v.iter().enumerate() {
        let curve = plan
            .curves
            .curve(k)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let place = if k + 1 == count {
            (k.saturating_sub(1), 1.0)
        } else {
            (k, 0.0)
        };
        start.push(Start { curve, place, v });
    }
    let skin =
        |wires: &CompatibleCurves<3>, v: &[f64], corners: &[usize]| plan.skin(wires, v, corners);
    let done = rounds(
        start,
        plan.walls() as f64,
        guides,
        tolerance,
        &skin,
        Around::Closed {
            creases: plan.ends.iter().all(LoftEnd::is_free),
        },
        budget,
        stop,
    )?;
    // The skin's flat walls are their planes, as a section loft's (the pin's railed skin goes
    // through `create_skin_primitive`, which runs `flat_walls_as_planes`, WR-782): a side a
    // rail keeps in its plane ([`rails`](super::rails)) is that plane.
    let zone = cx.doc.resolution().zone().mm();
    passes(&done.skinned.surface, zone, budget, stop)?;
    let (body, faces) =
        plan.body_cut(cx, &done.skinned.surface, Flat::Solid(zone), &done.corners)?;
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            sources: faces.sources(&plan.sources),
            walls: faces.walls,
            collapsed: faces.collapsed,
            certificate: LoftCertificate {
                through: done.skinned.through,
                wires: done.wires,
                spans: done.spans,
                held: done.held,
                limited: None,
            },
            warnings: plan.warnings.clone(),
        },
    })
}

/// A first wire of the loop: wire `k` is [`WireAt::Section`]`(k)`.
pub(super) struct Start {
    pub(super) curve: NurbsCurve<3>,
    /// The span and share it is at, the last at its span's end.
    pub(super) place: (usize, f64),
    pub(super) v: f64,
}

/// What the loop ends with.
pub(super) struct Rounds {
    /// The last skin.
    pub(super) skinned: Skinned<3>,
    /// The wires it is through.
    pub(super) wires: usize,
    /// The sections' parameters on it.
    pub(super) sections: Vec<f64>,
    /// The parameters of the sections it turns a corner at (the [module](self), "A rail that turns
    /// a corner at a section").
    pub(super) corners: Vec<f64>,
    /// Every rail's bound on every span of it.
    pub(super) spans: Vec<RailSpan>,
    /// The guides' rails held through a section's point ([`Guides::held`]).
    pub(super) held: Vec<RailHeld>,
}

/// Whether a loft's sections close on themselves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Around {
    /// They do not: the skin is one sheet, with a side at each of its ends.
    Open,
    /// They do: the skin's first line along `v` is its last. Where `creases` it can turn a corner
    /// at a section.
    Closed { creases: bool },
}

/// How a round skins its wires at their parameters, with a corner at each of the wires given last.
pub(super) type SkinOf<'a> =
    dyn Fn(&CompatibleCurves<3>, &[f64], &[usize]) -> Result<Skinned<3>, LoftError> + 'a;

/// The [module](self)'s loop from the wires `start` (on `u` in `[0, n]`), each round's skin
/// made by `skin`, on sections that run `around`.
#[allow(clippy::too_many_arguments)] // the wires, what they are held to and the run's
pub(super) fn rounds(
    start: Vec<Start>,
    n: f64,
    guides: &dyn Guides,
    tolerance: Accuracy,
    skin: &SkinOf<'_>,
    around: Around,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rounds, LoftError> {
    let tol = tolerance.length().mm();
    let rails = guides.rails();
    let mut wires: Vec<Held> = Vec::with_capacity(start.len());
    for (k, s) in start.into_iter().enumerate() {
        let nodes = checked(guides, rails, &s.curve, WireAt::Section(k), k, n)?;
        wires.push(Held {
            curve: s.curve,
            place: s.place,
            v: s.v,
            nodes,
        });
    }
    let mut along = Vec::with_capacity(wires.len());
    for pair in wires.windows(2) {
        let [a, b] = pair else { continue };
        let mut each = Vec::with_capacity(rails.len());
        for (rail, (&na, &nb)) in rails.iter().zip(a.nodes.iter().zip(&b.nodes)) {
            each.push(edges_along(
                [a, b],
                rail,
                [na, nb],
                around,
                n,
                tol,
                budget,
                stop,
            )?);
        }
        along.push(each);
    }
    let turned = if around == (Around::Closed { creases: true }) {
        let met = |rail: usize, k: usize| Some(wires.get(k)?.nodes.get(rail)?.t);
        turned_sections(rails, wires.len(), met, tol, budget, stop)?
    } else {
        Vec::new()
    };
    let mut ways: Option<Ways> = None;
    loop {
        let curves: Vec<NurbsCurve<3>> = wires.iter().map(|w| w.curve.clone()).collect();
        let compatible = CompatibleCurves::from_curves(&curves)?;
        let v: Vec<f64> = wires.iter().map(|w| w.v).collect();
        let corners: Vec<usize> = (1..wires.len().saturating_sub(1))
            .filter(|&i| {
                wires
                    .get(i)
                    .is_some_and(|w| w.place.1 == 0.0 && turned.contains(&w.place.0))
            })
            .collect();
        let skinned = skin(&compatible, &v, &corners)?;
        let spans = certify(
            &skinned.surface,
            rails,
            &wires,
            &along,
            tolerance,
            budget,
            stop,
        )?;
        let mut failing: Vec<usize> = spans
            .iter()
            .filter(|s| !within(s.bound, tol))
            .map(|s| s.wires[0])
            .collect();
        failing.dedup();
        beside_corners(&mut failing, rails, &wires, &corners, tol, budget, stop)?;
        if !failing.is_empty() && wires.len() >= MAX_WIRES {
            return Err(past_cap(&spans, tol, wires.len()));
        }
        if failing.is_empty() {
            return Ok(Rounds {
                skinned,
                wires: wires.len(),
                sections: wires
                    .iter()
                    .filter(|w| w.place.1 == 0.0 || w.place.1 == 1.0)
                    .map(|w| w.v)
                    .collect(),
                corners: corners
                    .iter()
                    .filter_map(|&i| wires.get(i).map(|w| w.v))
                    .collect(),
                spans,
                held: guides.held(),
            });
        }
        failing.truncate(MAX_WIRES - wires.len());
        let first = wires.iter().all(|w| w.place.1 == 0.0 || w.place.1 == 1.0);
        if first {
            ways = Ways::new(rails, &wires)?;
        }
        let mut added = Vec::with_capacity(failing.len());
        for &i in &failing {
            let (Some(a), Some(b)) = (wires.get(i), wires.get(i + 1)) else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            let span = a.place.0;
            let f_end = if b.place.0 == span { b.place.1 } else { 1.0 };
            let f = (a.place.1 + f_end) / 2.0;
            let v = (a.v + b.v) / 2.0;
            let row = skinned.surface.iso(ParamAxis::V, v)?;
            let curve = guides.station(span, f, &row)?;
            let wire = i + 1 + added.len();
            if curve.degree() != row.degree() || curve.knots() != row.knots() {
                return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
            }
            let at = WireAt::Station { span, f };
            let nodes = checked(guides, rails, &curve, at, wire, n)?;
            // On the first round the sections still are at the plain loft's parameters, which a
            // station's row is read at; they move to the rails' below.
            let v = match &ways {
                Some(ways) => ways.station(rails, span, &nodes)?,
                None => v,
            };
            added.push(Held {
                curve,
                place: (span, f),
                v,
                nodes,
            });
        }
        if first && let Some(ways) = &ways {
            for (k, w) in wires.iter_mut().enumerate() {
                w.v = ways.section(k);
            }
        }
        wires.extend(added);
        let place = |w: &Held| w.place;
        wires.sort_by(|x, y| (place(x).0.cmp(&place(y).0)).then(place(x).1.total_cmp(&place(y).1)));
        // A station no way past the wire before it along the rails (they run back between two
        // sections, or stand still).
        if let Some(k) = wires
            .windows(2)
            .position(|w| !matches!(w, [a, b] if a.v < b.v))
        {
            return Err(LoftError::Refused(LoftRefusal::Guide { wire: k + 1 }));
        }
    }
}

/// The refusal of a loop at [`MAX_WIRES`] `wires` with a span of `spans` still not proved
/// within `tol` (the pin's `skin_and_certify`): [`LoftError::Unbounded`] for the first span
/// with no bound at all, else [`LoftRefusal::RailPastStationCap`] with the rail and the
/// largest bound the last skin proved.
fn past_cap(spans: &[RailSpan], tol: f64, wires: usize) -> LoftError {
    let (mut rail, mut reached) = (0, 0.0_f64);
    for s in spans {
        match s.bound {
            SpanBound::Bounded(x) if x.mm() > reached => (rail, reached) = (s.rail, x.mm()),
            SpanBound::Bounded(_) => {}
            SpanBound::Unbounded => {
                return LoftError::Unbounded {
                    rail: s.rail,
                    span: s.wires[0],
                };
            }
        }
    }
    LoftError::Refused(LoftRefusal::RailPastStationCap {
        rail,
        asked: tol,
        reached,
        wires,
    })
}

/// Whether `bound` is proved within `tol`.
fn within(bound: SpanBound, tol: f64) -> bool {
    matches!(bound, SpanBound::Bounded(x) if x.mm() <= tol)
}

/// The guide's nodes on a wire, one per rail, each inside its rail's domain and `u` in
/// `[0, n]`.
fn checked(
    guides: &dyn Guides,
    rails: &[NurbsCurve<3>],
    curve: &NurbsCurve<3>,
    at: WireAt,
    wire: usize,
    n: f64,
) -> Result<Vec<RailNode>, LoftError> {
    let nodes = guides.nodes(&Wire { curve, at })?;
    if nodes.len() != rails.len() {
        return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
    }
    for (rail, (node, r)) in nodes.iter().zip(rails).enumerate() {
        let d = r.domain();
        if !(d.min() <= node.t && node.t <= d.max() && 0.0 <= node.u && node.u <= n) {
            return Err(LoftError::Refused(LoftRefusal::Node { rail, wire }));
        }
    }
    Ok(nodes)
}

/// Which edges of the walls a rail runs along between two neighbouring sections, each by its `u`
/// (the [module](self), "A rail along an edge"): none for a rail held to the walls alone.
type Along = Vec<f64>;

/// The edges `rail` runs along between two neighbouring `sections`, its nodes on them `nodes`: those
/// it meets both sections at within `tol`, on wires over `[0, n]`. Where more than one is that near,
/// the one the guide has it on at either section, and all of them where that names none or two.
///
/// Inside a wall, and at the seam of a closed one, an edge is where either section turns a corner. It
/// is asked as of a rail ([`turn_between`]), so a section that stands still at its corner, or has the
/// vertex twice, has its edge there too.
// perf: once per pair of sections and rail, not per round: a point of each section per full knot,
// and the control points either side, each charged, of one that is near and no end of a wall.
#[allow(clippy::too_many_arguments)] // the sections, the rail, the skin's form and the run's
fn edges_along(
    sections: [&Held; 2],
    rail: &NurbsCurve<3>,
    nodes: [RailNode; 2],
    around: Around,
    n: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Along, LoftError> {
    let closed = matches!(around, Around::Closed { .. });
    let [first, second] = sections;
    let mut at = [Point3::ORIGIN; 2];
    for (p, node) in at.iter_mut().zip(&nodes) {
        *p = Point3::from_array(rail.point(node.t, Approach::Above)?);
    }
    let mut found: Vec<(f64, bool)> = Vec::new();
    for (u, m) in first.curve.knot_vector().breakpoints() {
        read(budget, stop)?;
        // A closed skin's first line is its last.
        if m < first.curve.degree() || (closed && u == n) {
            continue;
        }
        let mut near = true;
        for (w, p) in sections.iter().zip(&at) {
            let q = Point3::from_array(w.curve.point(u, Approach::Above)?);
            near = near && q.distance(*p) <= tol;
        }
        if !near {
            continue;
        }
        let end = u == 0.0 || u == n;
        let mut edge = (end && !closed) || (n > 1.0 && u.fract() == 0.0);
        for w in [first, second] {
            if edge {
                break;
            }
            // The sections are compatible: a full knot of one is a full knot of the other.
            let below = if end { n } else { u };
            edge = turn_between(&w.curve, below, u, budget, stop)? > CORNER;
        }
        if edge {
            let named = |x: &RailNode| x.u == u || (closed && u == 0.0 && x.u == n);
            // The seam from the side the guide has the rail on.
            let from = if closed && u == 0.0 && nodes[0].u > n / 2.0 {
                n
            } else {
                u
            };
            found.push((from, nodes.iter().any(named)));
        }
    }
    let mut named = found.iter().filter(|(_, named)| *named);
    if let (Some(&(u, _)), None) = (named.next(), named.next()) {
        return Ok(vec![u]);
    }
    Ok(found.into_iter().map(|(u, _)| u).collect())
}

/// Every rail's bound on every span between neighbouring wires of `skin`: against each of the edges
/// `along` says the rail runs along between the sections the span is between, the loosest of them,
/// or against the skin where there is none.
#[allow(clippy::too_many_arguments)] // the skin, what it is held to and the run's
fn certify(
    skin: &NurbsSurface<3>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    along: &[Vec<Along>],
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RailSpan>, LoftError> {
    let dom = skin.domain();
    let bad = LoftError::Defect(LoftDefect::Matching);
    let mut out = Vec::with_capacity(rails.len() * wires.len());
    for (i, pair) in wires.windows(2).enumerate() {
        let [a, b] = pair else { continue };
        let piece = Extent2d::from_bounds(dom.x_min(), a.v, dom.x_max(), b.v)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let span = skin.restrict(&piece)?;
        let along = along.get(a.place.0).ok_or(bad)?;
        for (rail, r) in rails.iter().enumerate() {
            let (Some(na), Some(nb), Some(edges)) =
                (a.nodes.get(rail), b.nodes.get(rail), along.get(rail))
            else {
                return Err(bad);
            };
            let nodes = |u: [f64; 2]| {
                [
                    Node {
                        t: na.t,
                        uv: Point2::new(u[0], a.v),
                    },
                    Node {
                        t: nb.t,
                        uv: Point2::new(u[1], b.v),
                    },
                ]
            };
            let mut held: Option<([Node; 2], SpanBound)> = None;
            for &u in edges {
                let on = nodes([u; 2]);
                let bound = line_bound(&span, r, on[0], on[1], tol, budget, stop)?;
                if held.is_none_or(|(_, before)| looser(bound, before)) {
                    held = Some((on, bound));
                }
            }
            let (nodes, bound) = if let Some(held) = held {
                held
            } else {
                let on = nodes([na.u, nb.u]);
                let bound = span_bound(&span, r, on[0], on[1], tol, budget, stop)?;
                (on, bound)
            };
            out.push(RailSpan {
                rail,
                wires: [i, i + 1],
                nodes,
                bound,
            });
        }
    }
    Ok(out)
}

/// Whether `a` proves less than `b`.
fn looser(a: SpanBound, b: SpanBound) -> bool {
    match (a, b) {
        (SpanBound::Unbounded, SpanBound::Bounded(_)) => true,
        (SpanBound::Bounded(a), SpanBound::Bounded(b)) => a.mm() > b.mm(),
        (_, SpanBound::Unbounded) => false,
    }
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Around, CORNER, Held, LoftError, RailNode, corner_at, edges_along, turn_at};

    /// A line in the plane `y = 0` through `points`, vertex `k` at the parameter `k`.
    fn polyline(points: &[[f64; 2]]) -> Option<NurbsCurve<3>> {
        let last = points.len().checked_sub(1)? as f64;
        let mut knots = vec![0.0];
        knots.extend((0..points.len()).map(|i| i as f64));
        knots.push(last);
        let net = points.iter().map(|&[x, z]| [x, 0.0, z]).collect();
        NurbsCurve::new(KnotVector::new(1, knots).ok()?, net, None).ok()
    }

    /// The places read on a rail are work: 1000 points on a straight leg are each charged, and a
    /// search with less budget, or stopped, says so.
    #[test]
    fn the_places_read_beside_a_rails_corner_are_charged_and_polled() {
        let mut points: Vec<[f64; 2]> = (0..=1000).map(|i| [0.0, 1e-2 * f64::from(i)]).collect();
        points.push([5.0, 15.0]);
        let rail = polyline(&points).expect("a clamped polyline");
        let ask =
            |budget: &mut Budget, stop: &Stop| corner_at(&rail, 1000.0, 1e-3, true, budget, stop);
        let mut budget = Budget::new(1 << 20);
        assert_eq!(ask(&mut budget, &Stop::new()), Ok(true));
        assert!(budget.used() >= 1000, "{}", budget.used());
        let short = ask(&mut Budget::new(budget.used() - 1), &Stop::new());
        assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = ask(&mut Budget::new(1 << 20), &stop);
        assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
    }

    /// A turn too slight for the tolerance to show over its legs is no corner to draw, but is one to
    /// refine beside.
    #[test]
    fn a_slight_turn_is_a_corner_only_as_drawn() {
        let slight = 1e-3;
        assert!(slight > CORNER);
        let rail = polyline(&[[0.0, 0.0], [0.0, 10.0], [10.0 * slight, 20.0]]).expect("a polyline");
        for (tol, drawn, want) in [(2e-3, true, false), (2e-3, false, true), (1e-3, true, true)] {
            let got = corner_at(
                &rail,
                1.0,
                tol,
                drawn,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(got, Ok(want), "{tol} {drawn}");
        }
    }

    /// A rail that comes to a stand at a knot turns there by what its line does: at speed 0 on both
    /// sides, on either alone, twice over (degree 3, its first two derivatives 0 there), or standing
    /// at a doubled vertex. A straight one that stands turns nowhere, and its leg runs on. The corner
    /// is at the origin, where a control point can be a subnormal way off: 1 over that is not finite.
    #[test]
    fn a_rail_that_stands_at_a_knot_turns_as_its_line_does() {
        let (a, b, bent, on) = ([0.0, -10.0], [0.0, 0.0], [2.0, 10.0], [0.0, 10.0]);
        let part = |p: [f64; 2], q: [f64; 2], f: f64| [0, 1].map(|i| p[i] + f * (q[i] - p[i]));
        let rail = |degree: usize, knots: Vec<f64>, points: &[[f64; 2]]| {
            let net = points.iter().map(|&[x, z]| [x, 0.0, z]).collect();
            NurbsCurve::new(KnotVector::new(degree, knots).expect("knots"), net, None)
                .expect("a clamped rail")
        };
        let two = |c, f: f64, g: f64| {
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
            rail(2, knots, &[a, part(b, a, f), b, part(b, c, g), c])
        };
        let three = |c| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
            rail(3, knots, &[a, b, b, b, b, b, c])
        };
        let doubled = |c| polyline(&[a, b, b, c]).expect("a clamped polyline");
        for (c, corner) in [(bent, true), (on, false)] {
            for (how, r) in [
                ("at speed", two(c, 0.5, 0.5)),
                ("all but standing", two(c, 1e-5, 1e-5)),
                ("a small way off", two(c, 1e-307, 1e-307)),
                ("a subnormal way off", two(c, 1e-310, 1e-310)),
                ("a subnormal way off, coming in", two(c, 1e-310, 0.5)),
                ("both", two(c, 0.0, 0.0)),
                ("coming in", two(c, 0.0, 0.5)),
                ("going out", two(c, 0.5, 0.0)),
                ("twice", three(c)),
                ("doubled", doubled(c)),
            ] {
                // drawn: the turn, 0.197, by the shorter leg, 10, over 8 is 0.247
                for (tol, drawn, want) in [
                    (0.24, true, corner),
                    (0.25, true, false),
                    (1e-3, false, corner),
                ] {
                    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                    let got = corner_at(&r, 1.0, tol, drawn, budget, stop);
                    assert_eq!(got, Ok(want), "{how}, {corner}, {tol}, {drawn}");
                }
            }
        }
    }

    /// Control points too far apart for their difference still give the turn: up 3e308 and off again
    /// at 45 degrees back.
    #[test]
    fn a_turn_between_points_too_far_apart_to_subtract_is_read() {
        let far = 1.5e308;
        let rail = polyline(&[[0.0, -far], [0.0, far], [far, 0.0]]).expect("a polyline");
        let got = turn_at(&rail, 1.0, 1, &mut Budget::unlimited(), &Stop::new());
        let want = 0.75 * core::f64::consts::PI;
        assert!(got.is_ok_and(|a| (a - want).abs() <= 1e-15), "{got:?}");
    }

    /// The edges a rail runs along up a tube, one closed curve a section, at a vertex inside the curve
    /// and at its seam: where the section turns, however it is run through there, and none where it
    /// runs straight on. Read off velocities, a section that stands still at its corner had none, and
    /// the rail was held to the walls beside the edge alone.
    #[test]
    fn a_section_that_stands_at_its_corner_has_its_edge_there() {
        // a square and the middle of its first side
        let ring = [
            [0.0, 0.0],
            [5.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ];
        let turns = [true, false, true, true, true];
        // from vertex `first`, at degree 2 with the inner control points the shares `f` and `g` of the
        // way back and on, or as a polyline with every vertex twice
        let drawn = |first: usize, how: Option<(f64, f64)>, z: f64| {
            let at = |i: usize| ring[(first + i) % 5];
            let mut net = Vec::new();
            let mut knots = vec![0.0];
            if let Some((f, g)) = how {
                let part =
                    |p: [f64; 2], q: [f64; 2], f: f64| [0, 1].map(|i| p[i] + f * (q[i] - p[i]));
                net.push(at(0));
                knots.extend([0.0; 2]);
                for i in 0..5 {
                    // one inner point a span, near its start by `g` or its end by `f`; a knot halves it
                    let (a, b) = (at(i), at(i + 1));
                    net.extend([part(a, b, g), part(a, b, 0.5), part(b, a, f), b]);
                    let u = i as f64;
                    knots.extend([u + 0.5, u + 0.5, u + 1.0, u + 1.0]);
                }
                knots.push(5.0);
            } else {
                for i in 0..=5 {
                    net.extend([at(i); 2]);
                    knots.extend([i as f64, i as f64 + 0.5]);
                }
                knots.push(5.5);
            }
            let end = knots[knots.len() - 1];
            let knots = knots.iter().map(|k| k / end).collect();
            let net = net.iter().map(|&[x, y]| [x, y, z]).collect();
            let degree = if how.is_some() { 2 } else { 1 };
            let knots = KnotVector::new(degree, knots).expect("knots");
            NurbsCurve::new(knots, net, None).expect("a clamped section")
        };
        for (how, name) in [
            (Some((0.25, 0.25)), "at speed"),
            (Some((0.0, 0.0)), "standing"),
            (Some((0.0, 0.25)), "coming in"),
            (Some((0.25, 0.0)), "going out"),
            (None, "doubled"),
        ] {
            for first in 0..5 {
                for i in 0..5 {
                    let on = (first + i) % 5;
                    let [x, y] = ring[on];
                    let u = if how.is_some() {
                        i as f64 / 5.0
                    } else {
                        i as f64 / 5.5
                    };
                    let rail = NurbsCurve::new(
                        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).expect("knots"),
                        vec![[x, y, 0.0], [x, y, 10.0]],
                        None,
                    )
                    .expect("a line");
                    let held = |z: f64, v: f64| Held {
                        curve: drawn(first, how, z),
                        place: (0, v),
                        v,
                        nodes: Vec::new(),
                    };
                    let (low, high) = (held(0.0, 0.0), held(10.0, 1.0));
                    let nodes = [0.0, 1.0].map(|t| RailNode { t, u });
                    let ask = |budget: &mut Budget| {
                        let around = Around::Closed { creases: true };
                        let (tol, stop) = (1e-3, &Stop::new());
                        edges_along([&low, &high], &rail, nodes, around, 1.0, tol, budget, stop)
                    };
                    let mut budget = Budget::new(1 << 20);
                    let got = ask(&mut budget);
                    let want = if turns[on] { vec![u] } else { Vec::new() };
                    assert_eq!(got, Ok(want), "{name}, vertex {on}, {i} from the seam");
                    // the control points read are work too
                    let short = ask(&mut Budget::new(budget.used() - 1));
                    assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
                }
            }
        }
    }
}
