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
//! read from turns there too, by the rail's share of its turn from section to section
//! ([`turned_sections`], [`rails`](super::rails)). Asked of the sections, before any
//! skin is measured, and only of a loft with free ends that is written as several faces: an open
//! sheet, one face, runs smooth. Where it goes round with its one rail its rows turn the corner all the
//! same, and stations beside it keep the face as near to it as the tolerance ([`rounds_off`]): a rail in a
//! flat sheet lies on it however far the sheet bows aside. A smooth rail drawn as a polyline turns at every vertex, so a turn
//! that the bend of the chords beside it explains, or that is too slight for the tolerance to show, is
//! run through smooth ([`drawn_corner`]). A corner cut by a step that the tolerance hides is the whole
//! corner, not one part at each joint ([`walked`]); a section on a step it shows is refused by name
//! ([`wide_step`]), as neither of the step's corners has a section across it (PF11335). Where the chords
//! may be a bend's or a corner's, the loft runs smooth and says so ([`smooth_corners`]).
//! Where the rail turns between two sections, sections are laid in first
//! ([`rail_turns`](super::rail_turns)).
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
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::skin::{Skinned, skin_turned};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, line_bound, span_bound};

use super::build::{
    Loft, LoftCertificate, LoftEnd, LoftFaces, MAX_DEGREE, Plan, RailHeld, RailSpan,
};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::grid::Flat;
use super::parted::parted;
use super::passes::passes;
use super::rail_turns::Rows;
use super::rolled::Corner;
use super::section::Section;
use super::slab::chord_lengths;
use crate::Made;
use crate::error::MakeError;

/// The most wires a guided loft skins, its sections included (the pin's
/// `DEFAULT_MAX_WIRES`).
pub const MAX_WIRES: usize = 257;

/// The most places between two sections, on average, that rails are proved between on a plain loft they
/// may lie on ([`Skins::Plain`]): no more are asked for, and the rails are taken to leave it.
const MOST_PLACES: usize = 4096;

/// What the loop's rounds make.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Skins {
    /// A skin through all its wires, at most [`MAX_WIRES`]. (The plain loft too, where the guides
    /// say it is theirs.)
    Guided,
    /// None: it is asked whether the rails lie on the plain loft. That one stays as it is however many
    /// places the rails are proved between, so there can be more of them ([`MOST_PLACES`]), and what is
    /// proved once stays so. A rail that is off it at one of them ends the question.
    Plain,
}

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

    /// [`Guides::nodes`], paid for from `budget`, `stop` polled: what the loop asks. By default they
    /// cost it nothing; a guide that looks for a rail's place on the wire charges its search.
    ///
    /// # Errors
    ///
    /// [`Guides::nodes`]'s, the budget's and the stop's.
    fn nodes_paid(
        &self,
        wire: &Wire<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<RailNode>, LoftError> {
        let _ = (budget, stop);
        self.nodes(wire)
    }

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

    /// Whether every station is the plain loft's own row. The loop then keeps the plain loft as the skin,
    /// at its own parameters: its wires are only where the rails are held to it.
    fn plainly(&self) -> bool {
        false
    }

    /// The sections the skin turns a corner at, each with how much of one it turns, where the guide has
    /// settled them; by default they are read off the rails.
    fn turned(&self) -> Option<Vec<(usize, f64)>> {
        None
    }

    /// Whether two wires `f` of the step between sections `span` and `span + 1` apart are too far
    /// apart for the skin to follow what the guide makes between them, the rails held or not; the loop
    /// then puts a station there. Never by default: a station is where a rail asks for one.
    fn wide(&self, _span: usize, _f: f64) -> bool {
        false
    }

    /// The resolution, where the stations between sections `span` and `span + 1` can come out of any
    /// width, so that the skin's corners are to be proved apart by it between the wires too
    /// (`loft::parted`); the loop puts a station where they are not. None by default.
    fn thinned(&self, _span: usize) -> Option<f64> {
        None
    }

    /// Refuses a loft that the guide does not make between the wires at `places`, in order, each the
    /// span and the share of it: asked of the last ones, whose skin every rail is held to. Never by
    /// default.
    ///
    /// # Errors
    ///
    /// The guide's own.
    fn between(
        &self,
        _places: &[(usize, f64)],
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<(), LoftError> {
        Ok(())
    }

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
pub(super) const CORNER: f64 = 1e-4 * core::f64::consts::PI / 180.0;

/// The control points of each of `curves`.
fn compatible_rows(curves: &CompatibleCurves<3>) -> Vec<&[[f64; 3]]> {
    let columns = curves.points().len() / curves.count().max(1);
    curves.points().chunks(columns.max(1)).collect()
}

/// About how far (mm) at most a smooth curve through three wires, by their control points `a`, `b` and `c`,
/// rounds a corner at the middle one off: with the tangent halfway between its two chords there, and
/// straight at the other end, it stands off the longer one by up to a quarter of that by the tangent of half
/// the turn.
fn rounds_off(a: &[[f64; 3]], b: &[[f64; 3]], c: &[[f64; 3]]) -> f64 {
    a.iter().zip(b).zip(c).fold(0.0, |most, ((a, b), c)| {
        let [a, b, c] = [a, b, c].map(|&p| Point3::from_array(p));
        let (into, on) = (b - a, c - b);
        let half = 0.5 * fmath::atan2(into.cross(on).length(), into.dot(on));
        let long = into.length().max(on.length());
        most.max(0.25 * long * fmath::tan(half.min(1.0)))
    })
}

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
        if corner_at(rail, node.t, tol, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The inner sections of `count`, by index, that one of `rails` turns a corner at, meeting section
/// `k` at the parameter `met(rail, k)` (its end where that is `None`, a loft on to a point): the skin
/// turns one there too (the [module](self)). With each, how much of a corner the plain loft turns: the
/// rail's turn at the section over its turn from the section before to the one after, chord to chord,
/// at most 1, and the largest of the rails'.
///
/// Rails that run straight from section to section have their whole turn at the sections, and the
/// plain loft runs straight between them too. A rail that bends between them as well has only a part
/// there. Straight between the sections, the plain loft's middle would then run inside the bend, and
/// one rail, which sizes each station by its distance from the middle, would make them too large: a
/// pipe round a quarter bend along one rail had a third more volume than its circle's (PF11294).
// perf: a rail point per rail and section beside a corner, and what `corner_at` reads.
pub(super) fn turned_sections(
    rails: &[NurbsCurve<3>],
    rows: Option<&Rows>,
    count: usize,
    met: impl Fn(usize, usize) -> Option<f64>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, f64)>, LoftError> {
    let mut out = Vec::new();
    for k in 1..count.saturating_sub(1) {
        let mut share: Option<f64> = None;
        for (i, rail) in rails.iter().enumerate() {
            let t = met(i, k).ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let beside = [k - 1, k + 1].map(|k| met(i, k).unwrap_or_else(|| rail.domain().max()));
            let drawn = corner_of(rail, rows, (k, t), beside, tol, budget, stop)?;
            let Some(Drawn { turn, level, .. }) = drawn else {
                continue;
            };
            if level.is_some() {
                share = Some(1.0);
                continue;
            }
            let mut at = [Point3::ORIGIN; 3];
            for (q, t) in at.iter_mut().zip([beside[0], t, beside[1]]) {
                read(budget, stop)?;
                *q = Point3::from_array(rail.point(t, Approach::Above)?);
            }
            let (into, on) = (at[1] - at[0], at[2] - at[1]);
            let whole = fmath::atan2(into.cross(on).length(), into.dot(on));
            // All of it but what counts as no turn is all of it.
            let part = if turn + CORNER >= whole {
                1.0
            } else {
                turn / whole
            };
            share = Some(share.map_or(part, |s| s.max(part)));
        }
        out.extend(share.map(|s| (k, s)));
    }
    Ok(out)
}

/// The plain loft through `sections` at `v` that turns the shares `shares` ([`turned_sections`]) of a
/// corner, as [`skin_turned`] makes it, each control row read beside a corner paid from `budget` and
/// `stop` polled there.
// perf: up to three skins, and `degree + 1` control points of two of them for each control row on
// either side of each corner.
pub(super) fn turned_skin(
    sections: &CompatibleCurves<3>,
    v: &[f64],
    shares: &[(usize, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Skinned<3>, LoftError> {
    skin_turned(sections, v, MAX_DEGREE, shares, |rows| {
        budget.charge(rows).map_err(LoftError::Exhausted)?;
        stop.check().map_err(LoftError::Stopped)
    })
}

/// The inner sections a loft along the one `rail` turns a corner at ([`turned_sections`]), what the rail
/// does there and by how much it turns, meeting section `k` at the parameter `met[k]`.
// perf: `turned_sections`', and the control points of the rail beside each corner.
pub(super) fn rail_corners(
    rail: &NurbsCurve<3>,
    rows: Option<&Rows>,
    met: &[f64],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, Corner, f64)>, LoftError> {
    let mut out = Vec::new();
    for (k, w) in met.windows(3).enumerate() {
        let &[before, t, after] = w else { continue };
        let drawn = corner_of(rail, rows, (k + 1, t), [before, after], tol, budget, stop)?;
        let Some(Drawn {
            from,
            to,
            turn,
            level,
        }) = drawn
        else {
            continue;
        };
        let (Some((back, _)), Some((on, _))) = (
            way_out(rail, from, false, budget, stop)?,
            way_out(rail, to, true, budget, stop)?,
        ) else {
            continue;
        };
        let mut straight = [false; 2];
        let [below, above] = if before <= after {
            [from, to]
        } else {
            [to, from]
        };
        for (s, (at, end)) in straight.iter_mut().zip([(below, before), (above, after)]) {
            *s = runs_straight(rail, at, end, tol, budget, stop)?;
        }
        let [into, on] = level.map_or([-back, on], |way| [way; 2]);
        let [into, on] = [into, on].map(|way| rows.map_or(way, |rows| rows.round(way)));
        out.push((k + 1, Corner { into, on, straight }, turn));
    }
    Ok(out)
}

/// Whether `rail` stays within `tol` of the line between its points at `a` and `b`, by its control
/// points.
///
/// Only the control points over that stretch are read, however long the rail is beside it: each is paid
/// for as it is taken out, and again before the cut at either end, the copy it is made on and the look
/// along the line.
pub(super) fn runs_straight(
    rail: &NurbsCurve<3>,
    a: f64,
    b: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    if a == b {
        return Ok(true);
    }
    let range = Extent1d::new(a.min(b), a.max(b)).ok_or(LoftError::Defect(LoftDefect::Matching))?;
    let part = over(rail, range, budget, stop)?;
    pay(part.points().len().saturating_mul(4), budget, stop)?;
    // (an end that is a knot of the rail's is no cut of the piece: clamped, it ends on the rail there, as
    // the whole rail cut there does)
    let part = part.trimmed(range)?.clamped()?;
    let points = part.points();
    let (Some(&p), Some(&q)) = (points.first(), points.last()) else {
        return Ok(true);
    };
    let p = Point3::from_array(p);
    let Some(way) = (Point3::from_array(q) - p).normalized() else {
        return Ok(false);
    };
    Ok(points
        .iter()
        .all(|&x| (Point3::from_array(x) - p).cross(way.as_vec()).length() <= tol))
}

/// Whether `rail` turns a corner within `tol` of its point at `t`, however slight past [`CORNER`].
// perf: a point per breakpoint within `tol` of the rail's point, a control point either side of each full one,
// each charged.
fn corner_at(
    rail: &NurbsCurve<3>,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let mut found = false;
    joints(rail, t, tol, budget, stop, |_, _, _, _| {
        found = true;
        Ok(true)
    })?;
    Ok(found)
}

/// The joint of `rail` within `tol` of its point at `t`, with all the rail turns there; `None` where there
/// is none.
// perf: what `corner_at` reads.
pub(super) fn joint_at(
    rail: &NurbsCurve<3>,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Drawn>, LoftError> {
    let mut found = None;
    joints(rail, t, tol, budget, stop, |k, turn, _, _| {
        found = Some(Drawn {
            from: k,
            to: k,
            turn,
            level: None,
        });
        Ok(true)
    })?;
    Ok(found)
}

/// The corner the one rail turns at row `k` of `rows`, those of a loft with sections laid in
/// ([`rail_turns`](super::rail_turns)), or without at a section it meets at `t`, `beside` those either side
/// ([`drawn_corner`]).
fn corner_of(
    rail: &NurbsCurve<3>,
    rows: Option<&Rows>,
    (k, t): (usize, f64),
    beside: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Drawn>, LoftError> {
    match rows {
        Some(rows) => Ok(rows.corner(k)),
        None => drawn_corner(rail, t, beside, tol, budget, stop),
    }
}

/// A corner of a rail as it is drawn.
#[derive(Clone, Copy, Debug)]
pub(super) struct Drawn {
    /// The joints it begins and ends at, up the rail: one, or those of a short step across it.
    pub(super) from: f64,
    pub(super) to: f64,
    /// How far (radians) the rail turns there, more than the bend it is drawn along does.
    turn: f64,
    /// The one way the loft comes in and leaves, where it turns no corner and only has a leg end there
    /// ([`Drawn::level`]).
    level: Option<Vec3>,
}

impl Drawn {
    /// Where a leg ends at `t` that the loft leaves as at a corner, though it goes on the same `way`: its
    /// points have not come equally far, and would not go on equally fast.
    pub(super) fn level(t: f64, way: Vec3) -> Self {
        Self {
            from: t,
            to: t,
            turn: 0.0,
            level: Some(way),
        }
    }
}

/// The corner `rail` turns at its point at `t`, a section's, within `tol` of it or in the step the
/// point is on; `None` where it turns none. `beside` are the parameters it meets the sections before
/// and after at.
///
/// - **A short step across a corner is that corner** ([`walked`]), and so is a round there as short
///   ([`rounded`]).
/// - **A corner turns more than the bend beside it.** The bend is estimated from the neighbouring turns. A
///   curve of curvature `c` drawn in short chords turns by about `c (a + b) / 2` where chords `a` and
///   `b` long meet, and one way. So the next joint on either side says how the rail bends there: the
///   way it turns, by its turn over half its two chords ([`beside_joint`]). Each side explains its own
///   chord's half, and what is left of the turn, as a vector along its axis, is the corner. A line and
///   an arc that meet at an angle keep that angle.
/// - **How far the estimate holds.** Measured on pipes round a bend: even chords 0.25 to 2 tolerances
///   off the arc, uneven ones up to 1.9, are no corners. Uneven chords far coarser than the tolerance,
///   and neighbours that differ by more than [`ALIKE`], can still be read as corners (PF11382).
/// - **One side's circle may explain the whole turn**, run on through the other chord: then there is no
///   corner. So it is at an arc's first and last joint, and beside the joint where its radius changes.
///   Short of that, a side that says nothing bends by nothing. Joints at the sections alone all
///   count: no side says anything there.
/// - **Nor is a part of a bend's chords a step across a corner**, where either side's circle over that part
///   and half the next chord explains the turn: the step hides in the tolerance, the bend does not.
/// - **And by enough to show.** That angle `a` between legs of which the shorter is `l` long has
///   `a l / 8` over `tol`: about how far a circle through the ends of equal chords stands off them.
///
/// The bend is estimated from the neighbouring turns, tried on pipes with chords up to twice the loft's
/// tolerance off the arc. Coarser and uneven chords of one circle, alike in length too, can still count
/// a corner.
///
/// It is a choice of what to model, not a proof that the rail was, or was not, drawn from a curve: a
/// few points can be on a circle and be corners too, and are read as the circle. The rail is held
/// within `tol` either way, by an edge or by a wall that runs smooth. A leg runs on until the rail has
/// turned by as much again ([`leg`]), over the joints of an arc's chords too, so a point put in on a
/// straight leg, the degree the rail is stored at and how fast it is run through change nothing, as
/// long as the stored points keep the directions it leaves its corners in ([`way_out`]).
// perf: what `corner_at` and `walked` read, and two legs and a joint either side of a joint that turns.
pub(super) fn drawn_corner(
    rail: &NurbsCurve<3>,
    t: f64,
    beside: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Drawn>, LoftError> {
    let ends = [beside[0].min(beside[1]), beside[0].max(beside[1])];
    if let Some(step) = walked(rail, t, ends, tol, budget, stop)?.corner {
        return Ok(Some(step));
    }
    let mut found = None;
    joints(rail, t, tol, budget, stop, |k, turn, budget, stop| {
        let over = past_the_bend(rail, [k, k], 0.0, turn, ends, tol, budget, stop)?;
        found = over.map(|turn| Drawn {
            from: k,
            to: k,
            turn,
            level: None,
        });
        Ok(found.is_some())
    })?;
    if found.is_none() {
        return rounded(rail, t, ends, tol, budget, stop);
    }
    Ok(found)
}

/// The corner of `rail` that a bend too tight for `tol` to show rounds, where its point at `t` is on the
/// bend; `None` where there is none. What [`walked`] is for a step of chords, by the same rule: the bend is
/// proved within `tol` of the two legs drawn on, and the rail runs on for a good while either way.
///
/// The bend is the rail between two of its full knots, on over those it passes smooth, as an arc in two
/// pieces, for as long as `tol` hides it.
// perf: for each full knot of the bend its turn and its length, and what `drawn_corner` reads for a joint.
fn rounded(
    rail: &NurbsCurve<3>,
    t: f64,
    ends: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Drawn>, LoftError> {
    let inside = |&k: &f64| ends[0] < k && k < ends[1];
    let next = |t: f64, up: bool, budget: &mut Budget| {
        let mut knots = breakpoints(rail, t, up).skip_while(|&(x, _)| x == t);
        next_full(&mut knots, rail.degree(), || read(budget, stop)).map(|k| k.filter(inside))
    };
    // (`run`, of which the part `more` was not measured yet, and the rest is `known` long)
    let hidden = |run: [f64; 2], more: [f64; 2], known: f64, budget: &mut Budget| {
        let turn = turn_between(rail, run[0], run[1], budget, stop)?;
        if turn <= CORNER || turn >= core::f64::consts::PI {
            return Ok::<_, LoftError>(None);
        }
        let long = known + way_by(rail, more[0], more[1], || pay(GAUSS_8.len(), budget, stop))?;
        if setback(long, turn) > tol {
            return Ok(None);
        }
        let step = Step::between(rail, run, long, 0.0, budget, stop)?;
        Ok(Some((step, turn)))
    };
    let below = next(t, false, budget)?;
    let above = next(t, true, budget)?;
    let tried = if rail.knot_vector().multiplicity(t) >= rail.degree() {
        [below.map(|a| [a, t]), above.map(|b| [t, b])]
    } else {
        [below.zip(above).map(|(a, b)| [a, b]), None]
    };
    let mut found = None;
    for run in tried.into_iter().flatten() {
        found = hidden(run, run, 0.0, budget)?;
        if found.is_some() {
            break;
        }
    }
    let Some(mut bend) = found else {
        return Ok(None);
    };
    loop {
        let [a, b] = bend.0.run;
        let wider = [
            next(a, false, budget)?.map(|to| ([to, b], [to, a])),
            next(b, true, budget)?.map(|to| ([a, to], [b, to])),
        ];
        let mut more = None;
        for (run, part) in wider.into_iter().flatten() {
            more =
                hidden(run, part, bend.0.long, budget)?.filter(|(_, turn)| *turn > bend.1 + CORNER);
            if more.is_some() {
                break;
            }
        }
        let Some(on) = more else { break };
        bend = on;
    }
    let (step, turn) = bend;
    let corner = step.corner(rail, turn, ends, tol, budget, stop)?;
    let off = Setback::of(rail, step.run, budget, stop)?;
    Ok(corner.filter(|_| off.is_some_and(|o| o.most <= tol)))
}

/// By how much of its `turn` between the joints `run`, `long` apart, `rail` turns more than the bends
/// either side of them explain ([`drawn_corner`]); `None` where that is nothing, or too slight for `tol`
/// to show.
#[allow(clippy::too_many_arguments)] // the run, what stands beside it and the run's
fn past_the_bend(
    rail: &NurbsCurve<3>,
    run: [f64; 2],
    long: f64,
    turn: f64,
    ends: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, LoftError> {
    let here = bend_between(rail, run[0], run[1], budget, stop)?;
    let [(a, before), (b, after)] = [
        beside_joint(rail, run[0], false, ends[0], tol, budget, stop)?,
        beside_joint(rail, run[1], true, ends[1], tol, budget, stop)?,
    ];
    let none = Vec3::new(0.0, 0.0, 0.0);
    let own =
        before.unwrap_or(none) * (0.5 * (a + long)) + after.unwrap_or(none) * (0.5 * (b + long));
    // Either side's circle through both chords.
    let one = [before, after]
        .into_iter()
        .flatten()
        .filter(|_| alike(a, b));
    let circles = one.map(|c| c * (0.5 * (a + b) + long));
    // Either side's circle over the run: chords of a bend that is not hidden whole are no corner in part.
    let whole = [(before, a), (after, b)]
        .into_iter()
        .filter_map(|(c, chord)| {
            let c = c.filter(|_| long > 0.0)?;
            Some(c * (long + 0.5 * chord))
        });
    let mut left = None;
    for bend in core::iter::once(own).chain(circles).chain(whole) {
        let over = (here - bend).length().min(turn);
        if over <= CORNER {
            return Ok(None);
        }
        let mut short = f64::INFINITY;
        for (k, up) in [(run[1], true), (run[0], false)] {
            short = short.min(leg(rail, k, up, over, budget, stop)?.0);
        }
        if over * short / 8.0 <= tol {
            return Ok(None);
        }
        left = left.or(Some(over));
    }
    Ok(left)
}

/// A step of a rail: a joint, or the chords between two.
#[derive(Clone, Copy, Debug)]
struct Step {
    /// The joints at its ends, up the rail.
    run: [f64; 2],
    /// Its length.
    long: f64,
    /// The most it turns by at one joint.
    most: f64,
    /// The next chord either way.
    legs: [Leg; 2],
}

impl Step {
    fn between(
        rail: &NurbsCurve<3>,
        run: [f64; 2],
        long: f64,
        most: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        let legs = [
            leg(rail, run[0], false, 0.0, budget, stop)?,
            leg(rail, run[1], true, 0.0, budget, stop)?,
        ];
        Ok(Self {
            run,
            long,
            most,
            legs,
        })
    }

    /// This step and the shorter chord beside it; `None` where that reaches a section beside, at `ends`.
    fn on(
        &self,
        rail: &NurbsCurve<3>,
        ends: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        let [(before, below), (after, above)] = self.legs;
        let up = after < before;
        let (chord, next) = if up { (after, above) } else { (before, below) };
        let Some((k, turn)) = next.filter(|&(k, _)| ends[0] < k && k < ends[1]) else {
            return Ok(None);
        };
        let far = leg(rail, k, up, 0.0, budget, stop)?;
        let ([a, b], [below, above]) = (self.run, self.legs);
        Ok(Some(Self {
            run: if up { [a, k] } else { [k, b] },
            long: self.long + chord,
            most: self.most.max(turn),
            legs: if up { [below, far] } else { [far, above] },
        }))
    }

    /// Whether `tol` hides a step this long that turns by `turn` if it turns one way, wherever on it it
    /// does ([`setback`]), or hides this one ([`Setback`]). The first is no proof that it hides this one.
    fn may_hide(
        &self,
        rail: &NurbsCurve<3>,
        turn: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        if turn >= core::f64::consts::PI {
            return Ok(false);
        }
        if setback(self.long, turn) <= tol {
            return Ok(true);
        }
        let off = Setback::of(rail, self.run, budget, stop)?;
        Ok(off.is_some_and(|o| o.most <= tol))
    }

    /// The ways `rail` comes into the step and leaves it, or drawn `back`wards; `None` where it stands
    /// still beside it.
    fn ways(
        &self,
        rail: &NurbsCurve<3>,
        back: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Vec3; 2]>, LoftError> {
        let below = way_out(rail, self.run[0], false, budget, stop)?;
        let above = way_out(rail, self.run[1], true, budget, stop)?;
        Ok(below.zip(above).map(|((below, _), (above, _))| {
            if back {
                [-above, below]
            } else {
                [-below, above]
            }
        }))
    }

    /// The corner the rail turns over the step, `turn` from the way in to the way out ([`walked`]),
    /// whether or not the tolerance hides the step.
    fn corner(
        &self,
        rail: &NurbsCurve<3>,
        turn: f64,
        ends: [f64; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Drawn>, LoftError> {
        if turn <= self.most + CORNER
            || !runs_on(
                rail, self.run, self.long, turn, &self.legs, ends, budget, stop,
            )?
        {
            return Ok(None);
        }
        let over = past_the_bend(rail, self.run, self.long, turn, ends, tol, budget, stop)?;
        Ok(over.map(|turn| Drawn {
            from: self.run[0],
            to: self.run[1],
            turn,
            level: None,
        }))
    }
}

/// How far a path `long` that turns one way in a plane, by `turn` in all, is at most from the corner its
/// legs drawn on meet in ([`Setback`]).
///
/// The path is in the triangle of its ends and that corner. Over the side between the ends, `long` at most,
/// the corner is highest where the other two are equal.
pub(super) fn setback(long: f64, turn: f64) -> f64 {
    0.5 * long * fmath::tan(0.5 * turn)
}

/// How far a step of a rail is from the corner its legs drawn on meet in.
///
/// The corner is that of the two lines the rail comes in and leaves by, seen along the normal of the plane
/// they turn in, and halfway between them along it. The step's ends and the corner are where they are: a
/// line moved a little can meet the other far off, by one over the sine of the turn (PF11335).
#[derive(Clone, Copy, Debug)]
struct Setback {
    /// The rail is proved within this of the two legs drawn on to the corner, each point of either going
    /// along with one of the other.
    most: f64,
    /// The corner is proved this far from every point of the rail. 0 or less says nothing.
    least: f64,
}

impl Setback {
    /// The step of `rail` between its joints `run`. `None` where the rail stands still beside it, goes
    /// straight on or turns straight back.
    ///
    /// In the plane, with `P` the corner, `A` and `B` the step's ends, `F` the point of `AB` nearest to `P`
    /// and `h` how far that is:
    ///
    /// - **The triangle.** Every point goes along `FP` to the legs `A P B`, which are `h` over `AB` at most.
    ///   So a step that goes on along `AB` all the way, below the legs and not below `AB`, is within `h`. That
    ///   holds for its control points if it does for them: each of those is convex. By how far they are
    ///   below `AB` counts on top, by how far over the legs instead, and by how far they go back along `AB`
    ///   on top of either, read from one end or the other. A step that turns one way in the plane has none
    ///   of the three. Only where neither line is met behind the step's end.
    /// - **The disk.** All of the step is as near to `P` as its farthest control point, and so are the legs
    ///   from its ends to there.
    ///
    /// The lesser holds, with the way out of the plane square to it. From below, no point of the step is
    /// nearer to `P` than `h` less how far a control point is from `F` towards `P`, and the legs go away from
    /// there. The rail drawn backwards gives the same.
    // perf: the control points of the step, twice, each charged.
    fn of(
        rail: &NurbsCurve<3>,
        run: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let (Some((back, _)), Some((on, _))) = (
            way_out(rail, run[0], false, budget, stop)?,
            way_out(rail, run[1], true, budget, stop)?,
        ) else {
            return Ok(None);
        };
        let (Some(into), Some(on)) = ((-back).normalized(), on.normalized()) else {
            return Ok(None);
        };
        // The way halfway between the two and the way across, the same for the rail drawn backwards.
        let (sum, across) = (into.as_vec() + on.as_vec(), on.as_vec() - into.as_vec());
        let (Some(mid), Some(side)) = (sum.normalized(), across.normalized()) else {
            return Ok(None);
        };
        let (mid, side) = (mid.as_vec(), side.as_vec());
        let normal = mid.cross(side);
        let first = control_at(rail, run[0], true).ok_or(bad)?;
        let last = control_at(rail, run[1], false).ok_or(bad)?;
        let point = |i: usize| {
            let p = rail.points().get(i).ok_or(bad)?;
            Ok::<_, LoftError>(Point3::from_array(*p))
        };
        read(budget, stop)?;
        let from = point(first)?;
        // A control point from the first, in the plane and out of it.
        let mut place = |i: usize| -> Result<(Vec2, f64), LoftError> {
            read(budget, stop)?;
            let p = point(i)? - from;
            Ok((Vec2::new(p.dot(mid), p.dot(side)), p.dot(normal)))
        };
        let (end, out) = place(last)?;
        // The legs from the ends to the corner: `end` is the one along the way in and the other along the way
        // out, which are at the same angle either side of `mid`.
        let (cos, sin) = (0.5 * sum.length(), 0.5 * across.length());
        let (along, aside) = (end.x / cos, end.y / sin);
        let ahead = [0.5 * (along - aside), 0.5 * (along + aside)];
        let corner = Vec2::new(ahead[0] * cos, -ahead[0] * sin);
        let long = end.length();
        // (by `long` and not by `scx_num::line`: the triangle's other parts are made of it too)
        let foot = if long > 0.0 {
            end * (corner.dot(end) / (long * long)).clamp(0.0, 1.0)
        } else {
            Vec2::new(0.0, 0.0)
        };
        let high = (corner - foot).length();
        let triangle = (high > 0.0 && ahead.iter().all(|&l| l >= 0.0)).then(|| Triangle {
            along: end * (1.0 / long),
            up: (corner - foot) * (1.0 / high),
            long,
            foot: foot.length(),
            high,
        });
        let (mut disk, mut aside, mut towards) = (0.0_f64, 0.0_f64, 0.0_f64);
        let mut up = Off::default();
        let mut reached = 0.0_f64;
        for i in first..=last {
            let (p, z) = place(i)?;
            disk = disk.max((p - corner).length());
            aside = aside.max((z - 0.5 * out).abs());
            if let Some(t) = &triangle {
                towards = towards.max((p - foot).dot(t.up));
                let [x, y] = t.place(p);
                reached = reached.max(x).min(long);
                up.add(t, [x, y], reached);
            }
        }
        let mut most = disk;
        if let Some(t) = &triangle {
            let mut down = Off::default();
            let mut reached = long;
            for i in (first..=last).rev() {
                let [x, y] = t.place(place(i)?.0);
                reached = reached.min(x).max(0.0);
                down.add(t, [x, y], reached);
            }
            most = most.min(up.most(t)).min(down.most(t));
        }
        Ok(Some(Self {
            most: Vec2::new(most, aside).length(),
            least: triangle.map_or(0.0, |t| t.high - towards),
        }))
    }
}

/// The triangle of a step's ends and its corner, over the side between the ends ([`Setback::of`]).
#[derive(Clone, Copy, Debug)]
struct Triangle {
    /// The way from the first end to the last, and that from the foot to the corner.
    along: Vec2,
    up: Vec2,
    /// The length of the side, how far along it the foot is, and how far the corner is from there.
    long: f64,
    foot: f64,
    high: f64,
}

impl Triangle {
    /// `p`, from the first end, as so far along the side and so far on towards the corner's side.
    fn place(&self, p: Vec2) -> [f64; 2] {
        let over = self.along.cross(self.up);
        [p.cross(self.up) / over, self.along.cross(p) / over]
    }

    /// How high the legs are `x` along the side.
    fn legs(&self, x: f64) -> f64 {
        let rest = self.long - self.foot;
        let mut part = 1.0_f64;
        if self.foot > 0.0 {
            part = part.min(x / self.foot);
        }
        if rest > 0.0 {
            part = part.min((self.long - x) / rest);
        }
        self.high * part
    }
}

/// How far the control points of a step leave its [`Triangle`], at most.
#[derive(Clone, Copy, Debug, Default)]
struct Off {
    /// Below the side, over the legs, and back along the side.
    below: f64,
    over: f64,
    back: f64,
}

impl Off {
    /// The control point at `[x, y]` of `t`, which counts as at `reached` along the side.
    fn add(&mut self, t: &Triangle, [x, y]: [f64; 2], reached: f64) {
        self.below = self.below.max(-y);
        self.over = self.over.max(y - t.legs(reached));
        self.back = self.back.max((x - reached).abs());
    }

    /// How far the step is from the legs at most.
    fn most(&self, t: &Triangle) -> f64 {
        (t.high + self.below).max(self.over) + self.back
    }
}

/// What [`walked`] finds at a section.
#[derive(Clone, Copy, Debug, Default)]
struct Walked {
    /// The corner drawn across a step that `tol` is proved to hide.
    corner: Option<Drawn>,
    /// A step that turns a larger corner and is short enough for `tol` to hide were it to turn one way, but
    /// is not proved to be hidden.
    doubt: Option<Step>,
}

/// The corner of `rail` that a step too short for `tol` to show is drawn across, where its point at `t`
/// is on the step or within `tol` of one of its joints; `ends` are the parameters it meets the sections
/// beside at, in order.
///
/// A corner cut by a step turns at two joints or more, a part at each, and none says that the rail comes
/// in along one leg and goes on along the other. Read joint by joint, the loft turned a part of the
/// corner or none of it, and bent the legs to make up for the rest: a bar round 60 degrees had a third
/// to twice its volume (PF11335). So the joints of the step are one corner, by the turn from the way into
/// the first to the way out of the last, where
///
/// - `tol` hides the difference: the rail is proved within it of the two legs drawn on to where they
///   meet ([`Setback`]), so no loft held to it can tell the two;
/// - it turns by more over the step than at any joint of it, so not where it only steps aside;
/// - it then runs on, either way, for [`ALIKE`] steps at least before it turns as much again, and for as
///   many times the step and its next chord if it does so before the next section. Round a bend it turns
///   as much again over about the same length, however unevenly its chords are cut.
///
/// The step is taken as long as `tol` may hide it, and the largest proved corner on the way counts. One it
/// shows, or is not proved to hide, is no corner of the section's: [`wide_step`] refuses those.
// perf: a leg either way for each joint of the step, and what `drawn_corner` reads for a joint each time
// it has doubled its joints.
fn walked(
    rail: &NurbsCurve<3>,
    t: f64,
    ends: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Walked, LoftError> {
    let mut near = None;
    joints(rail, t, tol, budget, stop, |k, turn, _, _| {
        near = Some((k, turn));
        Ok(true)
    })?;
    let start = match near.filter(|&(k, _)| ends[0] < k && k < ends[1]) {
        Some((k, turn)) => Some(Step::between(rail, [k, k], 0.0, turn, budget, stop)?),
        None => step_on(rail, t, ends, budget, stop)?,
    };
    let mut out = Walked::default();
    let Some(mut step) = start else {
        return Ok(out);
    };
    let mut doubted = 0.0;
    let mut chords = usize::from(step.run[0] < step.run[1]);
    let mut turn = turn_between(rail, step.run[0], step.run[1], budget, stop)?;
    if chords > 0 && !step.may_hide(rail, turn, tol, budget, stop)? {
        return Ok(out);
    }
    loop {
        let mut next = None;
        if let Some(on) = step.on(rail, ends, budget, stop)? {
            let turn = turn_between(rail, on.run[0], on.run[1], budget, stop)?;
            if on.may_hide(rail, turn, tol, budget, stop)? {
                next = Some((on, turn));
            }
        }
        if chords > 0
            && (next.is_none() || chords.is_power_of_two())
            && let Some(here) = step.corner(rail, turn, ends, tol, budget, stop)?
        {
            let off = Setback::of(rail, step.run, budget, stop)?;
            if off.is_some_and(|o| o.most <= tol) {
                if out.corner.is_none_or(|best| here.turn > best.turn) {
                    out.corner = Some(here);
                }
            } else if here.turn > doubted {
                (doubted, out.doubt) = (here.turn, Some(step));
            }
        }
        let Some(on) = next else {
            if out.corner.is_some_and(|best| best.turn >= doubted) {
                out.doubt = None;
            }
            return Ok(out);
        };
        (step, turn) = on;
        chords += 1;
    }
}

/// The chord of `rail` its point at `t` is on, between the joints beside it; `None` where a section
/// beside, at `ends`, comes first.
fn step_on(
    rail: &NurbsCurve<3>,
    t: f64,
    ends: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Step>, LoftError> {
    let below = next_joint(rail, t, false, ends[0], budget, stop)?;
    let above = next_joint(rail, t, true, ends[1], budget, stop)?;
    let (Some((a, before)), Some((b, after))) = (below, above) else {
        return Ok(None);
    };
    if a == b {
        return Ok(None);
    }
    let (long, _) = leg(rail, a, true, 0.0, budget, stop)?;
    Step::between(rail, [a, b], long, before.max(after), budget, stop).map(Some)
}

/// Whether the loft goes round with its rail where that turns from `into` to `on` at a section, by half of
/// it at least: `normals` and `middles` are those of the sections before, at and after it.
///
/// Both are asked, each in the plane the rail turns in alone:
///
/// - the way from middle to middle turns the way the rail does. It does not where a rail up one side turns
///   because the sections grow and shrink, however their planes stand;
/// - the planes before and after lean to each other. A plane has no direction, so a turn `a` of the loft
///   leans them by `min(a, pi - a)`, and that of the rail is what they are held against. Level sections
///   moved aside do not lean. Nor do planes that lean only across the rail's plane, as an end cut at a
///   slant does.
fn goes_round(into: Vec3, on: Vec3, normals: [Vec3; 3], middles: [Point3; 3]) -> bool {
    let turn = fmath::atan2(into.cross(on).length(), into.dot(on));
    let Some(axis) = into.cross(on).normalized() else {
        return false;
    };
    let axis = axis.as_vec();
    let about = |a: Vec3, b: Vec3| {
        let [a, b] = [a, b].map(|v| v - axis * v.dot(axis));
        fmath::atan2(a.cross(b).dot(axis), a.dot(b))
    };
    let of_planes = |a: f64| a.min(core::f64::consts::PI - a);
    let way = about(middles[1] - middles[0], middles[2] - middles[1]);
    let lean = of_planes(about(normals[0], normals[2]).abs());
    lean > CORNER && way >= 0.5 * turn && lean >= 0.5 * of_planes(turn)
}

/// Whether any section's neighbours lean to each other, by their `normals`: the least there is for a loft
/// to go round a corner by ([`goes_round`]). False for fewer than three.
pub(super) fn any_lean(normals: &[Vec3]) -> bool {
    normals.windows(3).any(|w| match w {
        &[before, _, after] => before.cross(after).length() > CORNER,
        _ => false,
    })
}

/// The refusal of a section that stands on a step across a corner of `rail`, which the sections meet at
/// `met`; `None` where there is none. `normals` and `middles` are the sections'.
///
/// Neither of the two corners at the step's ends has a section across it. The loft would run through both
/// smooth, and nothing of it said so: for a bar round 60 degrees with a step of 1 it had a third or twice
/// the volume (PF11335). Refused where the loft goes round the corner too ([`goes_round`]), for
///
/// - the chord the section is on, if `tol` is not proved to hide it. Not where the section is at one of its
///   joints and not at the other: it is across that corner;
/// - a step short enough for `tol` to hide that is not proved to be hidden, as a zigzag: which corner the
///   rail turns there is not known.
///
/// The refusal says whether the step is proved to show ([`Setback`]) or is refused on doubt.
// perf: what `drawn_corner` read for each section whose neighbours lean to each other, and the step's.
pub(super) fn wide_step(
    rail: &NurbsCurve<3>,
    met: &[f64],
    normals: &[Vec3],
    middles: &[Point3],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<LoftRefusal>, LoftError> {
    let sections = met
        .windows(3)
        .zip(normals.windows(3).zip(middles.windows(3)));
    for (k, (w, (n, m))) in sections.enumerate() {
        let (&[before, t, after], &[n0, n1, n2], &[m0, m1, m2]) = (w, n, m) else {
            continue;
        };
        if !any_lean(n) {
            continue;
        }
        let ends = [before.min(after), before.max(after)];
        let found = walked(rail, t, ends, tol, budget, stop)?;
        let known = found.corner.map_or(0.0, |c| c.turn);
        let mut on = step_on(rail, t, ends, budget, stop)?;
        if let Some(step) = on {
            let mut at = [Point3::ORIGIN; 3];
            for (q, t) in at.iter_mut().zip([step.run[0], t, step.run[1]]) {
                read(budget, stop)?;
                *q = Point3::from_array(rail.point(t, Approach::Above)?);
            }
            if (at[0].distance(at[1]) <= tol) != (at[2].distance(at[1]) <= tol) {
                on = None;
            }
        }
        for step in [on, found.doubt].into_iter().flatten() {
            // The rail's ways as the sections follow each other, which may be down it.
            let Some([into, out]) = step.ways(rail, before > after, budget, stop)? else {
                continue;
            };
            if !goes_round(into, out, [n0, n1, n2], [m0, m1, m2]) {
                continue;
            }
            let off = Setback::of(rail, step.run, budget, stop)?;
            if off.is_some_and(|o| o.most <= tol) {
                continue;
            }
            let turn = turn_between(rail, step.run[0], step.run[1], budget, stop)?;
            let corner = step.corner(rail, turn, ends, tol, budget, stop)?;
            if corner.is_some_and(|c| c.turn > known) {
                return Ok(Some(LoftRefusal::StepAtCorner {
                    section: k + 1,
                    long: step.long,
                    shown: off.is_some_and(|o| o.least > tol),
                }));
            }
        }
    }
    Ok(None)
}

/// The sections, by index, that the loft along the one `rail` runs through smooth though the rail may turn a
/// corner there: not one of `turned`, in order, which it does turn at. `rail` meets the sections at `met`;
/// `normals` and `middles` are theirs.
///
/// Chords say nothing of what they were drawn for: a leg, a step across a corner and a leg are also a bend
/// in three chords. So this refuses nothing. It says where the two would differ (PF11526):
///
/// - the rail turns on either side of the section, between the longest straight stretches there up to the
///   sections beside ([`straight_beside`]);
/// - both of those are too long for a bend: one that turns as much over its length as the rail does
///   between them would stand off a chord that long by more than `shown`, `turn / long * chord^2 / 8`. The
///   chords of a bend that `shown` hides are not. It is `tol`, or in a loft with sections laid in as much
///   as that takes for a bend's ([`COARSE`](super::rail_turns::COARSE)). This is an estimate, by the bend's
///   mean over a length found by quadrature: a bend that turns much faster in one place than another may be
///   named or missed;
/// - the loft goes round there with the rail ([`goes_round`]).
///
/// With a section at each end of the turn neither has it on both sides.
// perf: the breakpoints and the control points of the rail between the sections beside each section, twice
// at most, and eight points of it a knot span where it turns, each charged as it is come to; none where the
// sections beside are parallel.
#[allow(clippy::too_many_arguments)] // the rail, the sections and the run's
pub(super) fn smooth_corners(
    rail: &NurbsCurve<3>,
    met: &[f64],
    normals: &[Vec3],
    middles: &[Point3],
    turned: &[usize],
    tol: f64,
    shown: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, LoftError> {
    let mut out = Vec::new();
    let sections = met
        .windows(3)
        .zip(normals.windows(3).zip(middles.windows(3)));
    for (k, (w, (n, m))) in sections.enumerate() {
        let (&[before, t, after], &[n0, n1, n2], &[m0, m1, m2]) = (w, n, m) else {
            continue;
        };
        let lean = n0.cross(n2).length();
        if lean <= CORNER || turned.binary_search(&(k + 1)).is_ok() {
            continue;
        }
        let up = before <= after;
        let (Some((from, first)), Some((to, last))) = (
            straight_beside(rail, t, !up, before, tol, budget, stop)?,
            straight_beside(rail, t, up, after, tol, budget, stop)?,
        ) else {
            continue;
        };
        let (Some((back, _)), Some((on, _))) = (
            way_out(rail, from, !up, budget, stop)?,
            way_out(rail, to, up, budget, stop)?,
        ) else {
            continue;
        };
        let into = -back;
        if !goes_round(into, on, [n0, n1, n2], [m0, m1, m2]) {
            continue;
        }
        let turn = fmath::atan2(into.cross(on).length(), into.dot(on));
        let off = |chord: f64, long: f64| turn / long * chord * chord / 8.0;
        let long = way_by(rail, from, to, || pay(GAUSS_8.len(), budget, stop))?;
        if long > 0.0 && off(first, long) > shown && off(last, long) > shown {
            out.push(k + 1);
        }
    }
    Ok(out)
}

/// The longest straight stretch of `rail` from its point at `t`, `up` or down, to the one at `end`, that does
/// not begin at `t`: the full knot it begins at, seen from `t`, and its length. `None` where there is none.
///
/// Pieces between full knots that stay within `tol` of their chord and go on the same way are one stretch.
fn straight_beside(
    rail: &NurbsCurve<3>,
    t: f64,
    up: bool,
    end: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, LoftError> {
    /// A stretch: where it begins, the way it goes and how long it is.
    struct Stretch {
        from: f64,
        way: Vec3,
        long: f64,
    }
    let place = |t: f64| -> Result<Point3, LoftError> {
        Ok(Point3::from_array(rail.point(t, Approach::Above)?))
    };
    let inside = |x: f64| {
        if up {
            t < x && x < end
        } else {
            end < x && x < t
        }
    };
    let mut best: Option<(f64, f64)> = None;
    let mut here: Option<Stretch> = None;
    read(budget, stop)?;
    let (mut from, mut at) = (t, place(t)?);
    let mut knots = breakpoints(rail, t, up)
        .skip_while(|&(x, _)| x == t)
        .take_while(|&(x, _)| inside(x));
    loop {
        let next = next_full(&mut knots, rail.degree(), || read(budget, stop))?;
        let to = next.unwrap_or(end);
        read(budget, stop)?;
        let there = place(to)?;
        let chord = there - at;
        if let Some(way) = chord.normalized() {
            let way = way.as_vec();
            let straight = runs_straight(rail, from, to, tol, budget, stop)?;
            here = match here {
                Some(s)
                    if straight && s.way.cross(way).length() <= CORNER && s.way.dot(way) > 0.0 =>
                {
                    Some(Stretch {
                        long: s.long + chord.length(),
                        ..s
                    })
                }
                _ => straight.then(|| Stretch {
                    from,
                    way,
                    long: chord.length(),
                }),
            };
            if let Some(s) = &here
                && s.from != t
                && best.is_none_or(|(_, long)| s.long > long)
            {
                best = Some((s.from, s.long));
            }
        }
        if next.is_none() {
            return Ok(best);
        }
        (from, at) = (to, there);
    }
}

/// The next of `knots` that is full for `degree`; `each` comes before the look at every one, those passed
/// over too.
fn next_full(
    knots: &mut impl Iterator<Item = (f64, usize)>,
    degree: usize,
    mut each: impl FnMut() -> Result<(), LoftError>,
) -> Result<Option<f64>, LoftError> {
    for (x, m) in knots {
        each()?;
        if m >= degree {
            return Ok(Some(x));
        }
    }
    Ok(None)
}

/// Whether `rail` runs on past the step `run`, `long`, either way before it turns by `turn` again as far
/// as [`walked`] asks. `chords` are the next chord either way.
#[allow(clippy::too_many_arguments)] // the step, what stands beside it and the run's
fn runs_on(
    rail: &NurbsCurve<3>,
    run: [f64; 2],
    long: f64,
    turn: f64,
    chords: &[Leg; 2],
    ends: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LoftError> {
    let sides = [(run[0], false), (run[1], true)];
    for ((k, up), &(chord, _)) in sides.into_iter().zip(chords) {
        let (far, again) = leg(rail, k, up, turn, budget, stop)?;
        let bends = again.is_some_and(|(x, _)| ends[0] < x && x < ends[1]);
        if far < ALIKE * if bends { long + chord } else { long } {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The first joint of `rail` from `t` on, `up` or down and before `end`, that turns by more than
/// [`CORNER`], with its turn.
fn next_joint(
    rail: &NurbsCurve<3>,
    t: f64,
    up: bool,
    end: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, LoftError> {
    for (k, m) in breakpoints(rail, t, up) {
        if if up { end <= k } else { k <= end } {
            break;
        }
        read(budget, stop)?;
        let turn = turn_at(rail, k, m, budget, stop)?;
        if turn > CORNER {
            return Ok(Some((k, turn)));
        }
    }
    Ok(None)
}

/// How much longer than the other one of two chords may be for them to show one bend. The chords a
/// curve is drawn in are of about one length, but for the piece left at its end; a short piece cut
/// across a corner between long legs lies on a circle with them too, and is no bend.
const ALIKE: f64 = 4.0;

/// Whether chords `a` and `b` long are near enough in length to show one bend ([`ALIKE`]).
fn alike(a: f64, b: f64) -> bool {
    a.max(b) <= ALIKE * a.min(b)
}

/// How long the leg of `rail` from its joint `k` is, `up` or down, and how the rail bends at the leg's
/// other end: the axis it turns about, as long as the curvature of the circle through the leg and the
/// next. `None` where that joint is at or past the next section, at the parameter `end`, or a point
/// within `tol` of it, where there is no such joint, and where the two legs are not [`alike`].
fn beside_joint(
    rail: &NurbsCurve<3>,
    k: f64,
    up: bool,
    end: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Option<Vec3>), LoftError> {
    let (near, next) = leg(rail, k, up, 0.0, budget, stop)?;
    let Some((x, _)) = next.filter(|&(x, _)| if up { x < end } else { x > end }) else {
        return Ok((near, None));
    };
    let mut at = [Point3::ORIGIN; 2];
    for (q, t) in at.iter_mut().zip([x, end]) {
        read(budget, stop)?;
        *q = Point3::from_array(rail.point(t, Approach::Above)?);
    }
    if at[0].distance(at[1]) <= tol {
        return Ok((near, None));
    }
    let (far, _) = leg(rail, x, up, 0.0, budget, stop)?;
    if !alike(near, far) {
        return Ok((near, None));
    }
    let bend = bend_between(rail, x, x, budget, stop)?;
    Ok((near, Some(bend * (2.0 / (near + far)))))
}

/// Gives `each` the joints of `rail` within `tol` of its point at `t` that turn by more than
/// [`CORNER`], up from `t` and then down, with their turns, until it says that it is done.
fn joints(
    rail: &NurbsCurve<3>,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(f64, f64, &mut Budget, &Stop) -> Result<bool, LoftError>,
) -> Result<(), LoftError> {
    read(budget, stop)?;
    let at = Point3::from_array(rail.point(t, Approach::Above)?);
    for up in [true, false] {
        for (k, m) in breakpoints(rail, t, up) {
            read(budget, stop)?;
            if Point3::from_array(rail.point(k, Approach::Above)?).distance(at) > tol {
                break;
            }
            let turn = turn_at(rail, k, m, budget, stop)?;
            if turn > CORNER && each(k, turn, budget, stop)? {
                return Ok(());
            }
        }
    }
    Ok(())
}

/// The breakpoints of `rail` from `t` on, the one at `t` first if there is one, `up` or down.
pub(super) fn breakpoints(
    rail: &NurbsCurve<3>,
    t: f64,
    up: bool,
) -> impl Iterator<Item = (f64, usize)> + '_ {
    let knots = rail.knot_vector();
    let above = up.then(|| knots.breakpoints_from(t));
    let below = (!up).then(|| knots.breakpoints_down_from(t));
    above
        .into_iter()
        .flatten()
        .chain(below.into_iter().flatten())
}

/// `rail` on the knot spans that `range`, inside its domain, reaches into, as its own control points and
/// knots there: one place read for each point.
fn over(
    rail: &NurbsCurve<3>,
    range: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, LoftError> {
    let bad = LoftError::Defect(LoftDefect::Matching);
    let first = control_at(rail, range.min(), true).ok_or(bad)?;
    let last = control_at(rail, range.max(), false).ok_or(bad)?;
    let mut points = Vec::new();
    let mut weights = rail.weights().map(|_| Vec::new());
    for i in first..=last {
        read(budget, stop)?;
        points.push(*rail.points().get(i).ok_or(bad)?);
        if let (Some(to), Some(from)) = (&mut weights, rail.weights()) {
            to.push(*from.get(i).ok_or(bad)?);
        }
    }
    let p = rail.degree();
    let knots = rail.knots().get(first..=last + p + 1).ok_or(bad)?;
    let knots = KnotVector::new(p, knots.to_vec())?;
    Ok(NurbsCurve::new(knots, points, weights)?)
}

/// `count` control points gone over at once: a unit of `budget` each, and `stop` polled.
pub(super) fn pay(count: usize, budget: &mut Budget, stop: &Stop) -> Result<(), LoftError> {
    let count = u64::try_from(count).unwrap_or(u64::MAX);
    budget.charge(count).map_err(LoftError::Exhausted)?;
    stop.check().map_err(LoftError::Stopped)
}

/// What `read` makes of `count` control points, not begun before [`pay`] has taken their charge.
pub(super) fn paid<T>(
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
    read: impl FnOnce() -> T,
) -> Result<T, LoftError> {
    pay(count, budget, stop)?;
    Ok(read())
}

/// One place looked at on a rail or a wire: a unit of `budget`, and `stop` polled.
pub(super) fn read(budget: &mut Budget, stop: &Stop) -> Result<(), LoftError> {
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

/// The turn of `rail` from its full knot `below` to its full knot `above`, or at one, as a vector: along
/// the axis it turns about, as long as the angle (radians). Zero where it stands still to an end on
/// either side, or turns straight back.
fn bend_between(
    rail: &NurbsCurve<3>,
    below: f64,
    above: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, LoftError> {
    let back = way_out(rail, below, false, budget, stop)?;
    let on = way_out(rail, above, true, budget, stop)?;
    let none = Vec3::new(0.0, 0.0, 0.0);
    let (Some((back, _)), Some((on, _))) = (back, on) else {
        return Ok(none);
    };
    let into = -back;
    let axis = into.cross(on);
    let long = axis.length();
    Ok(if long > 0.0 {
        axis * (fmath::atan2(long, into.dot(on)) / long)
    } else {
        none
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
pub(super) fn way_out(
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

/// A [`leg`]: its length, and the knot it ends at with the turn there.
type Leg = (f64, Option<(f64, f64)>);

/// The length of `rail` from its full knot `k`, `up` or down, to where its turns past [`CORNER`]
/// add up to `until` (the next one, for 0) or it ends: exact on straight pieces, an estimate on a curved one ([`way`]). A knot it has not yet left
/// `k` by, standing still from the one to the other, is the same corner and ends no leg. With it the knot
/// it turns at and its turn there, `None` at its end.
fn leg(
    rail: &NurbsCurve<3>,
    k: f64,
    up: bool,
    until: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leg, LoftError> {
    let Some((_, gone)) = way_out(rail, k, up, budget, stop)? else {
        return Ok((0.0, None));
    };
    let (mut long, mut turned, mut from) = (0.0, 0.0, k);
    for (x, m) in breakpoints(rail, k, up).skip(1) {
        read(budget, stop)?;
        long += way(rail, from, x)?;
        from = x;
        let turn = turn_at(rail, x, m, budget, stop)?;
        if turn <= CORNER {
            continue;
        }
        let here = control_at(rail, x, !up);
        if here.is_some_and(|i| if up { i >= gone } else { i <= gone }) {
            turned += turn;
            if turned >= until {
                return Ok((long, Some((x, turn))));
            }
        }
    }
    Ok((long, None))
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
    way_by(rail, a, b, || Ok(()))
}

/// [`way`], with `each` before the points of every knot span.
pub(super) fn way_by(
    rail: &NurbsCurve<3>,
    a: f64,
    b: f64,
    mut each: impl FnMut() -> Result<(), LoftError>,
) -> Result<f64, LoftError> {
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
        each()?;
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
    how.rules.check()?;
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
    let skins = Skins::Guided;
    let done = proved(plan, guides, skins, tolerance, *cx.doc, budget, cx.stop)?;
    skinned(plan, done, cx, budget)
}

/// The [module](self)'s loop on `plan`: its skin once every rail is proved within `tolerance` of it, not
/// yet made a body ([`skinned`]).
pub(super) fn proved(
    plan: &Plan,
    guides: &dyn Guides,
    skins: Skins,
    tolerance: Accuracy,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rounds, LoftError> {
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
    let zone = doc.resolution().zone().mm();
    let skin = |wires: &CompatibleCurves<3>,
                v: &[f64],
                corners: &[usize],
                places: &[(usize, f64)],
                budget: &mut Budget,
                stop: &Stop| {
        if let Some(held) = &plan.held
            && let Some(skin) = held.skin(wires, v, corners, places, zone, budget, stop)?
        {
            return Ok(skin);
        }
        plan.skin(wires, v, corners)
    };
    let spacing = |wires: &CompatibleCurves<3>| chord_lengths(wires, true, plan.rules, stop);
    rounds(
        start,
        plan.walls() as f64,
        guides,
        skins,
        tolerance,
        &skin,
        Around::Closed {
            creases: plan.ends.iter().all(LoftEnd::is_free),
        },
        plan.rules.weighted_spacing.then_some(&spacing),
        budget,
        stop,
    )
}

/// The loft of `plan` with the skin `done` that its rails are proved on ([`proved`]).
pub(super) fn skinned(
    plan: &Plan,
    done: Rounds,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let stop = cx.stop;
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

/// How a round skins its wires at their parameters, with a corner at each of the wires given next; the
/// last are the wires' spans and shares of them.
pub(super) type SkinOf<'a> = dyn Fn(
        &CompatibleCurves<3>,
        &[f64],
        &[usize],
        &[(usize, f64)],
        &mut Budget,
        &Stop,
    ) -> Result<Skinned<3>, LoftError>
    + 'a;

/// The parameters of the wires given, in order; `rounds` has paid for their control points.
pub(super) type Spacing<'a> = dyn Fn(&CompatibleCurves<3>) -> Result<Vec<f64>, LoftError> + 'a;

/// The [module](self)'s loop from the wires `start` (on `u` in `[0, n]`), each round's skin
/// made by `skin`, on sections that run `around`. After the first round the wires are where they are
/// along the rails ([`Ways`]), or, with a `spacing`, where it puts all of a round's.
#[allow(clippy::too_many_arguments)] // the wires, what they are held to and the run's
pub(super) fn rounds(
    start: Vec<Start>,
    n: f64,
    guides: &dyn Guides,
    skins: Skins,
    tolerance: Accuracy,
    skin: &SkinOf<'_>,
    around: Around,
    spacing: Option<&Spacing<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rounds, LoftError> {
    let tol = tolerance.length().mm();
    let rails = guides.rails();
    let mut wires: Vec<Held> = Vec::with_capacity(start.len());
    for (k, s) in start.into_iter().enumerate() {
        let nodes = checked(
            guides,
            rails,
            &s.curve,
            WireAt::Section(k),
            k,
            n,
            budget,
            stop,
        )?;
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
        match guides.turned() {
            Some(turned) => turned,
            None => turned_sections(rails, None, wires.len(), met, tol, budget, stop)?,
        }
    } else {
        Vec::new()
    };
    // The sections a sheet's one face runs smooth through though its rows turn a corner there.
    let smoothed = guides.turned().filter(|_| turned.is_empty());
    let smoothed = smoothed.unwrap_or_default();
    let mut ways: Option<Ways> = None;
    // The plain loft, where every station is its row: made through them again it is the same but for
    // rounding, which shows as bends where wires lie close together.
    let plainly = guides.plainly();
    let mut plain = None;
    // The wires of the round to come in one form, where their spacing has needed it already.
    let mut ready = None;
    // What is proved already of each step between two wires: nothing, but on a skin that stays.
    let asks = skins == Skins::Plain;
    let mut known: Vec<Vec<RailSpan>> = vec![Vec::new(); wires.len().saturating_sub(1)];
    loop {
        let compatible = match ready.take() {
            Some(compatible) => compatible,
            None => together(&wires)?,
        };
        let v: Vec<f64> = wires.iter().map(|w| w.v).collect();
        let corners: Vec<usize> = (1..wires.len().saturating_sub(1))
            .filter(|&i| {
                wires.get(i).is_some_and(|w| {
                    w.place.1 == 0.0 && turned.iter().any(|&(k, _)| k == w.place.0)
                })
            })
            .collect();
        let places: Vec<(usize, f64)> = wires.iter().map(|w| w.place).collect();
        let skinned = match plain.take() {
            Some(plain) => plain,
            None => skin(&compatible, &v, &corners, &places, budget, stop)?,
        };
        let spans = certify(
            &skinned.surface,
            rails,
            &wires,
            &along,
            &mut known,
            tolerance,
            budget,
            stop,
        )?;
        let mut failing: Vec<usize> = spans
            .iter()
            .filter(|s| !within(s.bound, tol))
            .map(|s| s.wires[0])
            .collect();
        let mut wide = None;
        for (i, pair) in wires.windows(2).enumerate() {
            let [a, b] = pair else { continue };
            let end = if b.place.0 == a.place.0 {
                b.place.1
            } else {
                1.0
            };
            if guides.wide(a.place.0, end - a.place.1) {
                failing.push(i);
                wide = wide.or(Some(a.place.0));
            }
        }
        for (i, w) in compatible_rows(&compatible).windows(3).enumerate() {
            let (&[a, b, c], Some(at)) = (w, wires.get(i + 1)) else {
                continue;
            };
            let turns = |&(k, _): &(usize, f64)| at.place == (k, 0.0);
            if smoothed.iter().any(turns)
                && paid(a.len(), budget, stop, || rounds_off(a, b, c) > tol)?
            {
                failing.extend([i, i + 1]);
                wide = wide.or_else(|| at.place.0.checked_sub(1));
            }
        }
        failing.sort_unstable();
        failing.dedup();
        let mut lost = None;
        if failing.is_empty() {
            let corners = n as usize + usize::from(around == Around::Open);
            let asked = |span: usize| guides.thinned(span);
            let wires = (v.as_slice(), places.as_slice());
            failing = parted(&skinned.surface, corners, wires, &asked, budget, stop)?;
            lost = failing.first().and_then(|&i| Some(places.get(i)?.0));
        }
        beside_corners(&mut failing, rails, &wires, &corners, tol, budget, stop)?;
        if let Some(span) = lost
            && wires.len() >= MAX_WIRES
        {
            let wires = wires.len();
            return Err(LoftError::Refused(LoftRefusal::WidthLost { span, wires }));
        }
        let most = if asks {
            MOST_PLACES.saturating_mul(along.len()).saturating_add(1)
        } else {
            MAX_WIRES
        };
        let spent = !failing.is_empty() && wires.len() >= most;
        if spent {
            return Err(past_cap(&spans, wide, tol, wires.len()));
        }
        if failing.is_empty() {
            guides.between(&places, budget, stop)?;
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
        failing.truncate(most - wires.len());
        if asks {
            let mut halves = Vec::with_capacity(known.len() + failing.len());
            for (i, proved) in known.into_iter().enumerate() {
                if failing.binary_search(&i).is_ok() {
                    halves.extend([Vec::new(), Vec::new()]);
                } else {
                    halves.push(proved);
                }
            }
            known = halves;
        } else {
            known = vec![Vec::new(); wires.len() - 1 + failing.len()];
        }
        let first = wires.iter().all(|w| w.place.1 == 0.0 || w.place.1 == 1.0);
        if first && spacing.is_none() && !plainly {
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
            if asks {
                // (its row read three times, and gone over for the rails' points)
                pay(compatible.points().len(), budget, stop)?;
            }
            let row = skinned.surface.iso(ParamAxis::V, v)?;
            let curve = guides.station(span, f, &row)?;
            let wire = i + 1 + added.len();
            if curve.degree() != row.degree() || curve.knots() != row.knots() {
                return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
            }
            let at = WireAt::Station { span, f };
            let nodes = checked(guides, rails, &curve, at, wire, n, budget, stop)?;
            if asks {
                let edges = along.get(span).map_or(&[][..], Vec::as_slice);
                if let Some((rail, reached)) = off_at(rails, &curve, &nodes, edges, tol)? {
                    let wires = wires.len();
                    let asked = tol;
                    return Err(LoftError::Refused(LoftRefusal::RailPastStationCap {
                        rail,
                        asked,
                        reached,
                        wires,
                    }));
                }
            }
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
        if plainly {
            plain = Some(skinned);
            // (what a plain skin is measured by are the sections, which it stays through)
            ready = asks.then_some(compatible);
        } else if let Some(spacing) = spacing {
            // The stations are of the skin's form, which the sections had already.
            let columns = compatible.knot_vector().point_count();
            pay(wires.len().saturating_mul(columns), budget, stop)?;
            let next = together(&wires)?;
            for (w, v) in wires.iter_mut().zip(spacing(&next)?) {
                w.v = v;
            }
            if let Some(k) = standing(&wires) {
                return Err(stations_together(&spans, tol, places.len(), k));
            }
            ready = Some(next);
        }
        // A station no way past the wire before it along the rails (they run back between two
        // sections, or stand still).
        if let Some(wire) = standing(&wires) {
            return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
        }
    }
}

/// `wires` in one form, in order.
fn together(wires: &[Held]) -> Result<CompatibleCurves<3>, LoftError> {
    let curves: Vec<NurbsCurve<3>> = wires.iter().map(|w| w.curve.clone()).collect();
    Ok(CompatibleCurves::from_curves(&curves)?)
}

/// The first of `wires` whose parameter is no way past the one before it.
fn standing(wires: &[Held]) -> Option<usize> {
    let still = |w: &[Held]| !matches!(w, [a, b] if a.v < b.v);
    wires.windows(2).position(still).map(|k| k + 1)
}

/// [`LoftRefusal::StationsTogether`] at `wire`, after a skin through `wires` wires whose `spans` are
/// proved as they say.
fn stations_together(spans: &[RailSpan], tol: f64, wires: usize, wire: usize) -> LoftError {
    let bound = |s: &RailSpan| match s.bound {
        SpanBound::Bounded(x) => x.mm(),
        SpanBound::Unbounded => f64::INFINITY,
    };
    let (mut rail, mut reached) = (0, 0.0);
    for s in spans {
        if bound(s) > reached {
            (rail, reached) = (s.rail, bound(s));
        }
    }
    LoftError::Refused(LoftRefusal::StationsTogether {
        wire,
        wires,
        rail,
        asked: tol,
        reached: reached.is_finite().then_some(reached),
    })
}

/// The refusal of a loop at [`MAX_WIRES`] `wires` with a span of `spans` still not proved
/// within `tol` (the pin's `skin_and_certify`): [`LoftError::Unbounded`] for the first span
/// with no bound at all, else [`LoftRefusal::RailPastStationCap`] with the rail and the
/// largest bound the last skin proved. With every rail held, it is the first step between sections still
/// `wide` that is named, [`LoftRefusal::BendPastStationCap`].
fn past_cap(spans: &[RailSpan], wide: Option<usize>, tol: f64, wires: usize) -> LoftError {
    if let Some(span) = wide
        && spans.iter().all(|s| within(s.bound, tol))
    {
        return LoftError::Refused(LoftRefusal::BendPastStationCap {
            span,
            asked: tol,
            wires,
        });
    }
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
#[allow(clippy::too_many_arguments)] // the wire's, the skin's form and the run's
fn checked(
    guides: &dyn Guides,
    rails: &[NurbsCurve<3>],
    curve: &NurbsCurve<3>,
    at: WireAt,
    wire: usize,
    n: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RailNode>, LoftError> {
    let nodes = guides.nodes_paid(&Wire { curve, at }, budget, stop)?;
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

/// The first of `rails` that is farther than `tol` from the place of `row` it is to be proved at, its node
/// of `nodes`, or, where it is held to `edges`, any of them; and how far. No bound over a step that ends
/// at such a place is within `tol`.
fn off_at(
    rails: &[NurbsCurve<3>],
    row: &NurbsCurve<3>,
    nodes: &[RailNode],
    edges: &[Along],
    tol: f64,
) -> Result<Option<(usize, f64)>, LoftError> {
    for (rail, (r, node)) in rails.iter().zip(nodes).enumerate() {
        let q = Point3::from_array(r.point(node.t, Approach::Above)?);
        let held = edges.get(rail).filter(|held| !held.is_empty());
        for &u in held.map_or_else(|| core::slice::from_ref(&node.u), Vec::as_slice) {
            let off = q.distance(Point3::from_array(row.point(u, Approach::Above)?));
            if off.is_nan() || off > tol {
                return Ok(Some((rail, off)));
            }
        }
    }
    Ok(None)
}

/// Every rail's bound on every span between neighbouring wires of `skin`: against each of the edges
/// `along` says the rail runs along between the sections the span is between, the loosest of them,
/// or against the skin where there is none. A step that has bounds in `known` keeps them.
#[allow(clippy::too_many_arguments)] // the skin, what it is held to and the run's
fn certify(
    skin: &NurbsSurface<3>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    along: &[Vec<Along>],
    known: &mut [Vec<RailSpan>],
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RailSpan>, LoftError> {
    let dom = skin.domain();
    let bad = LoftError::Defect(LoftDefect::Matching);
    let mut out = Vec::with_capacity(rails.len() * wires.len());
    for ((i, pair), known) in wires.windows(2).enumerate().zip(known) {
        let [a, b] = pair else { continue };
        if !known.is_empty() {
            read(budget, stop)?;
            out.extend(known.iter().map(|&s| RailSpan {
                wires: [i, i + 1],
                ..s
            }));
            continue;
        }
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
            known.push(RailSpan {
                rail,
                wires: [i, i + 1],
                nodes,
                bound,
            });
        }
        out.extend(known.iter().copied());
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
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};

    use super::{
        Around, CORNER, Held, LoftError, LoftRefusal, RailNode, corner_at, drawn_corner,
        edges_along, goes_round, rounds_off, runs_straight, smooth_corners, turn_at, wide_step,
    };
    use scx_num::vector3d::{Point3, Vec3};

    /// A line in the plane `y = 0` through `points`, vertex `k` at the parameter `k`.
    fn polyline(points: &[[f64; 2]]) -> Option<NurbsCurve<3>> {
        let last = points.len().checked_sub(1)? as f64;
        let mut knots = vec![0.0];
        knots.extend((0..points.len()).map(|i| i as f64));
        knots.push(last);
        let net = points.iter().map(|&[x, z]| [x, 0.0, z]).collect();
        NurbsCurve::new(KnotVector::new(1, knots).ok()?, net, None).ok()
    }

    /// Whether `rail`, met by the sections either side at its ends, turns a corner at `t`: one to draw,
    /// or any.
    fn turns(
        rail: &NurbsCurve<3>,
        t: f64,
        tol: f64,
        drawn: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        if !drawn {
            return corner_at(rail, t, tol, budget, stop);
        }
        let ends = [rail.domain().min(), rail.domain().max()];
        Ok(drawn_corner(rail, t, ends, tol, budget, stop)?.is_some())
    }

    /// An arc of radius 10 in chords of 0.1 (0.0125 off it, over the tolerance) turns no corner at a
    /// joint. A line that meets its first chord at an angle turns one there, by that angle less half a
    /// joint's turn, the arc's own share. With sections at the joints either side nothing turns between
    /// them, and the whole angle counts.
    #[test]
    fn a_corner_is_what_a_rail_turns_more_than_beside_it() {
        let step = 0.1;
        let on = |i: u32| {
            let a = step * f64::from(i);
            [10.0 * scx_num::fmath::cos(a), 10.0 * scx_num::fmath::sin(a)]
        };
        let ask = |points: &[[f64; 2]], k: f64, beside: [f64; 2]| {
            let rail = polyline(points).expect("a polyline");
            let budget = &mut Budget::unlimited();
            let found = drawn_corner(&rail, k, beside, 1e-3, budget, &Stop::new());
            found.expect("read").map(|c| c.turn)
        };
        let arc: Vec<[f64; 2]> = (0..=12).map(on).collect();
        assert_eq!(ask(&arc, 6.0, [0.0, 12.0]), None);
        // the sections at every joint: each is a corner
        let all = ask(&arc, 6.0, [5.0, 7.0]).expect("a corner");
        assert!((all - step).abs() < 1e-12, "{all}");
        for lean in [0.1_f64, 0.5] {
            // up a line that meets the arc's first chord, turned half a step, at `lean`
            let way = step / 2.0 + scx_num::fmath::atan2(1.0, 0.0) - lean;
            let start = [
                10.0 - 20.0 * scx_num::fmath::cos(way),
                -20.0 * scx_num::fmath::sin(way),
            ];
            let mut points = vec![start];
            points.extend(&arc);
            let over = ask(&points, 1.0, [0.0, 13.0]).expect("a corner");
            assert!((over - (lean - step / 2.0)).abs() < 1e-12, "{lean}: {over}");
            let alone = ask(&points, 1.0, [0.0, 2.0]).expect("a corner");
            assert!((alone - lean).abs() < 1e-12, "{lean}: {alone}");
        }
    }

    /// The same rail mirrored (its `x` turned over) and run the other way: `(points, k, beside)` each.
    fn four_ways(
        points: &[[f64; 2]],
        k: usize,
        beside: [usize; 2],
    ) -> Vec<(Vec<[f64; 2]>, f64, [f64; 2])> {
        let last = points.len() - 1;
        let mut out = Vec::new();
        for side in [1.0, -1.0] {
            let on: Vec<[f64; 2]> = points.iter().map(|&[x, z]| [side * x, z]).collect();
            let back: Vec<[f64; 2]> = on.iter().rev().copied().collect();
            out.push((on, k as f64, beside.map(|b| b as f64)));
            let [a, b] = beside.map(|b| (last - b) as f64);
            out.push((back, (last - k) as f64, [b, a]));
        }
        out
    }

    /// The corner drawn at vertex `k` of a line through `points`, the same mirrored and run back.
    fn corner_each_way(points: &[[f64; 2]], k: usize, beside: [usize; 2], tol: f64) -> Option<f64> {
        let mut found: Vec<Option<f64>> = Vec::new();
        for (points, k, beside) in four_ways(points, k, beside) {
            let rail = polyline(&points).expect("a polyline");
            let budget = &mut Budget::unlimited();
            let one = drawn_corner(&rail, k, beside, tol, budget, &Stop::new()).expect("read");
            found.push(one.map(|c| c.turn));
        }
        let same = |f: &Option<f64>| match (f, found[0]) {
            (Some(a), Some(b)) => (a - b).abs() < 1e-9,
            (a, b) => a.is_none() && b.is_none(),
        };
        assert!(found.iter().all(same), "{found:?}");
        found[0]
    }

    fn on_circle(r: f64, angles: &[f64]) -> Vec<[f64; 2]> {
        let at = |&a: &f64| [r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a)];
        angles.iter().map(at).collect()
    }

    /// Straight legs `(length, heading in degrees)`, one after another.
    fn legs(legs: &[(f64, f64)]) -> Vec<[f64; 2]> {
        let mut out = vec![[0.0, 0.0]];
        for &(long, degrees) in legs {
            let [x, z] = out[out.len() - 1];
            let a = degrees.to_radians();
            out.push([
                x + long * scx_num::fmath::sin(a),
                z + long * scx_num::fmath::cos(a),
            ]);
        }
        out
    }

    /// Chords of one arc turn no corner where their lengths change, inside the arc or at its first or
    /// last joint, with the arc drawn on past the next section or not. Nor does an arc where it runs
    /// into a line or into an arc of another radius.
    #[test]
    fn uneven_chords_of_a_bend_turn_no_corner() {
        let arc = on_circle(10.0, &[0.0, 0.05, 0.15, 0.25, 0.30]);
        assert_eq!(corner_each_way(&arc, 2, [0, 4], 1e-3), None);
        let first = on_circle(46.0, &[0.0, 0.045, 0.090, 0.1063]);
        assert_eq!(corner_each_way(&first, 1, [0, 3], 6e-3), None);
        let on = on_circle(46.0, &[0.0, 0.045, 0.090, 0.1063, 0.15, 0.16]);
        assert_eq!(corner_each_way(&on, 1, [0, 3], 6e-3), None);

        // an arc of radius 10 from (10, 0), up a line into it, then on round one of radius 30
        let mut points = vec![[10.0, -20.0]];
        points.extend(on_circle(10.0, &[0.0, 0.1, 0.16, 0.26]));
        let (s, c) = (scx_num::fmath::sin(0.26), scx_num::fmath::cos(0.26));
        for a in [0.29, 0.34, 0.38] {
            let [x, z] = on_circle(30.0, &[a])[0];
            points.push([x - 20.0 * c, z - 20.0 * s]);
        }
        let last = points.len() - 1;
        for k in 1..last {
            assert_eq!(corner_each_way(&points, k, [0, last], 1e-3), None, "{k}");
        }
    }

    /// A real corner is whole beside a short leg: one that turns back again, and one that turns on. The
    /// short leg is 75 tolerances long. A corner in a bend, at a joint of uneven chords, keeps its
    /// angle; so does one at the bend's first joint.
    #[test]
    fn a_corner_beside_a_short_leg_or_in_a_bend_is_whole() {
        let ten = 10.0_f64.to_radians();
        for back in [0.0, 20.0] {
            let points = legs(&[(10.0, 0.0), (0.45, 10.0), (10.0, back)]);
            let over = corner_each_way(&points, 1, [0, 3], 6e-3).expect("a corner");
            assert!((over - ten).abs() < 1e-9, "{back}: {over}");
        }
        // Chords on a circle of radius 10, turned by 0.2 at the joint `k`.
        let angles = [0.0, 0.05, 0.15, 0.25, 0.30];
        for k in [1, 2, 3] {
            let mut points = on_circle(10.0, &angles);
            let [x, z] = points[k];
            let (s, c) = (scx_num::fmath::sin(0.2), scx_num::fmath::cos(0.2));
            for p in &mut points[k + 1..] {
                let [u, w] = [p[0] - x, p[1] - z];
                *p = [x + c * u - s * w, z + s * u + c * w];
            }
            let over = corner_each_way(&points, k, [0, 4], 1e-3).expect("a corner");
            // At an end joint the end's own chord counts as straight: half its angle more at most.
            assert!((0.2 - 1e-3..0.226).contains(&over), "{k}: {over}");
        }
    }

    /// A corner cut by a step that the tolerance hides is one corner, the whole of it: from a section at
    /// either joint of the step, inside it or a little off it, for a chord and for a round corner in chords.
    /// Two half turns beside each other said a half of it or nothing. A step aside is no corner, however
    /// short, and a step the tolerance shows is none of the section's.
    #[test]
    fn a_corner_cut_by_a_hidden_step_is_whole() {
        let ask = |points: &[[f64; 2]], t: f64, tol: f64| {
            let last = (points.len() - 1) as f64;
            let mut found = Vec::new();
            for (points, _, _) in four_ways(points, 1, [0, 2]) {
                // (every other one is run back)
                let t = if found.len() % 2 == 0 { t } else { last - t };
                let rail = polyline(&points).expect("a polyline");
                let budget = &mut Budget::unlimited();
                let one = drawn_corner(&rail, t, [0.0, last], tol, budget, &Stop::new());
                let one = one.expect("read");
                if let Some(c) = one {
                    assert!(c.from <= c.to, "{c:?}");
                }
                found.push(one.map_or(0.0, |c| c.turn));
            }
            let all = found.iter().all(|a| (a - found[0]).abs() < 1e-9);
            assert!(all, "{points:?} {t}: {found:?}");
            found[0]
        };
        for degrees in [2.0, 10.0, 60.0, 90.0] {
            let turn = f64::to_radians(degrees);
            for long in [1e-6, 1e-4, 1e-3] {
                let points = legs(&[(30.0, 0.0), (long, 0.5 * degrees), (30.0, degrees)]);
                for t in [1.0, 1.25, 1.5, 2.0, 2.0 + 1e-6] {
                    let got = ask(&points, t, 4e-3);
                    assert!((got - turn).abs() < 1e-6, "{degrees} {long} {t}: {got}");
                }
                for n in [2, 3, 4, 9] {
                    let each = degrees / f64::from(n + 1);
                    let mut way = vec![(30.0, 0.0)];
                    way.extend((1..=n).map(|i| (long / f64::from(n), each * f64::from(i))));
                    way.push((30.0, degrees));
                    let got = ask(&legs(&way), 0.5 * f64::from(n) + 1.0, 4e-3);
                    assert!((got - turn).abs() < 1e-6, "{degrees} {long} in {n}: {got}");
                }
                let aside = legs(&[(30.0, 0.0), (long, degrees), (30.0, 0.0)]);
                assert_eq!(ask(&aside, 1.5, 4e-3), 0.0, "{degrees} {long} aside");
            }
        }
        // Back by 40 degrees, on by 50 and by 50 again: the net turn, 60, is more than any of them and the
        // three are 0.013 long, 3.75e-3 off a corner if they turned one way. The section's point is 4.5e-3
        // and 5.7e-3 from the lines of the legs.
        let zigzag = legs(&[(30.0, 0.0), (0.012, -40.0), (0.001, 10.0), (30.0, 60.0)]);
        assert_eq!(ask(&zigzag, 1.0 + 7.0 / 12.0, 4e-3), 0.0);
        // Back by 30 degrees on a chord of 0.001 only: 3.13e-3, whichever way it is drawn.
        let short = legs(&[(30.0, 0.0), (9e-3, 40.0), (1e-3, 10.0), (30.0, 60.0)]);
        assert!((ask(&short, 1.5, 4e-3) - 60_f64.to_radians()).abs() < 1e-9);
        // 5.8e-3 if it turned anywhere, but it does so near its end: 0.02 sin 5 sin 55 / sin 60 = 1.65e-3
        let late = legs(&[(30.0, 0.0), (0.02, 5.0), (30.0, 60.0)]);
        assert!((ask(&late, 1.5, 4e-3) - 60_f64.to_radians()).abs() < 1e-9);
        assert_eq!(ask(&late, 1.5, 1.6e-3), 0.0);
        // half the step by the tangent of half the turn: 5.0e-3 for 60 degrees
        let points = legs(&[(30.0, 0.0), (0.0173, 30.0), (30.0, 60.0)]);
        assert!(ask(&points, 1.5, 5.1e-3) > 1.0);
        assert_eq!(ask(&points, 1.5, 4.9e-3), 0.0);
    }

    // Through (-l, 0), (0, 0) and l on again at 0.6 to that, a curve that leaves the middle halfway between the
    // two chords and the ends along them, as a parabola or a cubic does, is l tan(0.3) / 4 off a chord at
    // most. The longer chord counts, and so does the column that turns most. In line there is nothing.
    #[test]
    fn a_corner_is_rounded_off_by_the_longer_leg() {
        let on = |l: f64, a: f64| [l * scx_num::fmath::cos(a), l * scx_num::fmath::sin(a), 0.0];
        let off = |a: f64, b: f64, turn: f64| {
            let still = [[0.0; 3]; 3];
            let rows = [[-a, 0.0, 0.0], [0.0; 3], on(b, turn)];
            let [a, b, c] = [0, 1, 2].map(|i| [rows[i], still[i]]);
            rounds_off(&a, &b, &c)
        };
        let quarter = 0.25 * scx_num::fmath::tan(0.3);
        for (a, b, right) in [
            (1.0, 1.0, quarter),
            (8.0, 1.0, 8.0 * quarter),
            (1.0, 8.0, 8.0 * quarter),
        ] {
            assert!((off(a, b, 0.6) - right).abs() < 1e-12, "{a} {b}");
        }
        assert_eq!(off(3.0, 5.0, 0.0), 0.0);
        // (more than a half turn back is no less)
        assert!(off(1.0, 1.0, core::f64::consts::PI).is_finite() && off(1.0, 1.0, 3.0) > quarter);
    }

    // Two legs of 20 at 0.6 to each other, their corner rounded by an arc in one piece and in two. At 1e-3 an
    // arc of radius 0.005 is that corner, whole, seen from either end and from its middle: it stands 2.4e-4
    // off. One of radius 1, 0.05 off, is a bend. Paid for by a unit less, or stopped, it says so.
    #[test]
    fn a_corner_rounded_by_a_hidden_arc_is_whole() {
        let turn: f64 = 0.6;
        let way = |a: f64| [-scx_num::fmath::sin(a), scx_num::fmath::cos(a)];
        let rail = |r: f64, pieces: u32| {
            let part = turn / f64::from(pieces);
            let mut at = [0.0, 0.0];
            let mut points = vec![[0.0, -20.0], [0.0, -10.0], at];
            let mut weights = vec![1.0; 3];
            for i in 0..pieces {
                for (k, w) in [(0, scx_num::fmath::cos(0.5 * part)), (1, 1.0)] {
                    let u = way(part * f64::from(i + k));
                    let on = r * scx_num::fmath::tan(0.5 * part);
                    at = [at[0] + on * u[0], at[1] + on * u[1]];
                    points.push(at);
                    weights.push(w);
                }
            }
            let u = way(turn);
            points.extend([10.0, 20.0].map(|on| [at[0] + on * u[0], at[1] + on * u[1]]));
            weights.extend([1.0; 2]);
            let last = f64::from(pieces + 2);
            let mut knots = vec![0.0; 3];
            knots.extend((1..pieces + 2).flat_map(|k| [f64::from(k); 2]));
            knots.extend([last; 3]);
            let knots = KnotVector::new(2, knots).expect("knots");
            let points = points.into_iter().map(|[x, y]| [x, y, 0.0]).collect();
            (
                NurbsCurve::new(knots, points, Some(weights)).expect("rail"),
                last,
            )
        };
        for pieces in [1, 2] {
            let end = f64::from(pieces + 1);
            for (r, corner) in [(0.005, true), (1.0, false)] {
                let (rail, last) = rail(r, pieces);
                for t in [1.0, 0.5 * (1.0 + end), 1.3, end] {
                    let what = format!("{pieces} pieces of radius {r}, from {t}");
                    let read = |budget: &mut Budget, stop: &Stop| {
                        drawn_corner(&rail, t, [0.0, last], 1e-3, budget, stop)
                    };
                    let mut budget = Budget::new(1 << 20);
                    let found = read(&mut budget, &Stop::new()).expect("read");
                    assert_eq!(found.is_some(), corner, "{what}: {found:?}");
                    if let Some(found) = found {
                        assert_eq!([found.from, found.to], [1.0, end], "{what}");
                        assert!((found.turn - turn).abs() < 1e-9, "{what}: {}", found.turn);
                    }
                    let short = read(&mut Budget::new(budget.used() - 1), &Stop::new());
                    assert!(matches!(short, Err(LoftError::Exhausted(_))), "{what}");
                    let stop = Stop::new();
                    stop.set();
                    let stopped = read(&mut Budget::new(1 << 20), &stop);
                    assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{what}");
                }
            }
        }
    }

    // A joint of a circle of radius 100 in fine chords: the tolerance hides a stretch of about 1.3 of it, 126
    // chords of 0.01 or 1,260 of 0.001. With ten times the chords there is ten times the work to see that it is
    // no corner, and not a hundred times, as when each longer stretch was measured from its beginning.
    #[test]
    fn a_joint_of_a_fine_bend_costs_what_the_tolerance_hides() {
        let cost = |chord: f64| {
            let count = (3.0 / chord) as u32;
            let angles: Vec<f64> = (0..=count).map(|i| f64::from(i) * chord / 100.0).collect();
            let rail = polyline(&on_circle(100.0, &angles)).expect("a polyline");
            let budget = &mut Budget::unlimited();
            let (at, ends) = (f64::from(count / 2), [0.0, f64::from(count)]);
            let found = drawn_corner(&rail, at, ends, 4e-3, budget, &Stop::new()).expect("read");
            assert!(found.is_none(), "{chord}: {found:?}");
            budget.used()
        };
        let [coarse, fine] = [0.01, 0.001].map(cost);
        assert!(coarse > 1_000, "{coarse}");
        assert!(fine < 15 * coarse, "{coarse}, {fine}");
    }

    // A circle of radius 60 in chords of 3, one of them 0.4 long: over that and half a chord on, the circle on
    // either side turns as much as the rail does there, so it is no step across a corner, whichever of its two
    // joints is asked.
    #[test]
    fn a_short_chord_of_a_bend_is_no_step_across_a_corner() {
        let mut angles = vec![0.0];
        for k in 0..20 {
            let long = if k == 9 { 0.4 } else { 3.0 };
            angles.push(angles[angles.len() - 1] + long / 60.0);
        }
        let points = on_circle(60.0, &angles);
        for (k, beside) in [(9, [0, 20]), (10, [0, 20]), (9, [5, 14]), (10, [5, 14])] {
            for tol in [4e-3, 1e-2, 2e-2] {
                let found = corner_each_way(&points, k, beside, tol);
                assert_eq!(found, None, "{k}, {beside:?}, {tol}");
            }
        }
    }

    /// `points` in the plane `y = 0`.
    fn upright(points: &[[f64; 2]]) -> Vec<[f64; 3]> {
        points.iter().map(|&[x, z]| [x, 0.0, z]).collect()
    }

    /// The most and the least a step of the rail along `points` between its joints 1 and the last but one is
    /// from its corner, the same drawn either way.
    fn from_corner(points: &[[f64; 3]]) -> super::Setback {
        let mut points = points.to_vec();
        let mut both = Vec::new();
        for _ in 0..2 {
            let last = points.len() - 1;
            let mut knots = vec![0.0];
            knots.extend((0..=last).map(|i| i as f64));
            knots.push(last as f64);
            let knots = KnotVector::new(1, knots).expect("knots");
            let rail = NurbsCurve::new(knots, points.clone(), None).expect("a rail");
            let run = [1.0, (last - 1) as f64];
            let off = super::Setback::of(&rail, run, &mut Budget::unlimited(), &Stop::new());
            both.push(off.expect("read").expect("ways"));
            points.reverse();
        }
        let (a, b) = (both[0], both[1]);
        assert!((a.most - b.most).abs() < 1e-9 * a.most, "{a:?} {b:?}");
        assert!((a.least - b.least).abs() < 1e-9 * a.most, "{a:?} {b:?}");
        assert!(a.least <= a.most * (1.0 + 1e-12), "{a:?}");
        a
    }

    /// Legs that pass each other `long` apart, square to both, have their corner halfway: each is moved by half
    /// of that, and nothing is proved from below.
    #[test]
    fn a_step_out_of_the_legs_plane_is_half_of_it_from_the_corner() {
        for long in [1e-3, 3e-3] {
            let points = [
                [0.0, 0.0, -30.0],
                [0.0, 0.0, 0.0],
                [0.0, long, 0.0],
                [30.0, long, 0.0],
            ];
            let off = from_corner(&points);
            assert!((off.most - 0.5 * long).abs() < 1e-12, "{off:?}");
            assert!(off.least <= 0.0, "{off:?}");
        }
    }

    /// The corner's distance is the triangle's for a straight step, in one chord or more, from below too: with
    /// the foot on the step and, at an angle over a right one, past its end. Near a half turn the corner is far
    /// off, though the step is all but along the way in.
    #[test]
    fn a_straight_step_has_its_own_distance_from_the_corner() {
        let sin = |degrees: f64| scx_num::fmath::sin(degrees.to_radians());
        for (chords, turn, chord, foot) in [
            (vec![2.0], 60.0, 5.0, true),
            (vec![0.5, 1.5], 60.0, 20.0, true),
            (vec![2.0], 120.0, 10.0, false),
            (vec![2.0], 170.0, 5.0, false),
        ] {
            let to_last = 2.0 * sin(chord) / sin(turn);
            let right = if foot {
                to_last * sin(turn - chord)
            } else {
                to_last
            };
            let mut way = vec![(30.0, 0.0)];
            way.extend(chords.iter().map(|&long| (long, chord)));
            way.push((30.0, turn));
            let off = from_corner(&upright(&legs(&way)));
            assert!((off.most - right).abs() < 1e-9, "{off:?} for {right}");
            assert!((off.least - right).abs() < 1e-9, "{off:?} for {right}");
        }
    }

    /// Steps in chords, where the corner is far off for the turn: the true distances are between the bounds.
    /// `near` is the corner's from the nearest point of the step.
    #[test]
    fn a_step_in_chords_is_between_its_bounds() {
        let tan = |degrees: f64| scx_num::fmath::tan(degrees.to_radians());
        let half = 0.01 * core::f64::consts::FRAC_1_SQRT_2;
        // Two chords square to each other: their middle joint is `half` off the line between the ends, towards
        // the corner, which is `half tan(89.5)` off it.
        let square = legs(&[(30.0, 0.0), (0.01, 44.5), (0.01, 134.5), (30.0, 179.0)]);
        let off = from_corner(&upright(&square));
        assert!((off.most - half * tan(89.5)).abs() < 1e-9, "{off:?}");
        assert!(
            (off.least - half * (tan(89.5) - 1.0)).abs() < 1e-9,
            "{off:?}"
        );
        // Back by 30 degrees on the shorter chord: 0.45e-3 past the line between the ends, which is 2.68e-3
        // from the corner.
        let short = legs(&[(30.0, 0.0), (9e-3, 40.0), (1e-3, 10.0), (30.0, 60.0)]);
        let off = from_corner(&upright(&short));
        assert!((off.most - 3.133e-3).abs() < 1e-6, "{off:?}");
        assert!((off.least - 2.678e-3).abs() < 1e-6, "{off:?}");
        // The way out is met behind the step, so only the disk holds.
        let zigzag = legs(&[(30.0, 0.0), (0.012, -40.0), (0.001, 10.0), (30.0, 60.0)]);
        let off = from_corner(&upright(&zigzag));
        assert!((off.most - 1.4530e-2).abs() < 1e-6, "{off:?}");
        assert!(off.least <= 0.0, "{off:?}");
    }

    /// The middle of a loft and its planes both go round with the rail, in its plane, by half its turn at
    /// least; a turn over a right angle is held to the lean it gives planes, 60 degrees for 120.
    #[test]
    fn a_loft_goes_round_where_its_middles_and_planes_do() {
        let way = |degrees: f64| {
            let a = degrees.to_radians();
            Vec3::new(scx_num::fmath::sin(a), 0.0, scx_num::fmath::cos(a))
        };
        let path = |degrees: f64| {
            let middle = Point3::new(1.0, 2.0, 3.0);
            [
                middle - way(0.0) * 30.0,
                middle,
                middle + way(degrees) * 20.0,
            ]
        };
        let across = |degrees: f64| {
            let a = degrees.to_radians();
            Vec3::new(0.0, scx_num::fmath::sin(a), scx_num::fmath::cos(a))
        };
        for (turn, middles, last, want) in [
            (60.0, 60.0, way(60.0), true),
            (60.0, 60.0, -way(60.0), true),
            (60.0, 31.0, way(31.0), true),
            (60.0, 29.0, way(60.0), false),
            (60.0, 60.0, way(29.0), false),
            (60.0, -60.0, way(60.0), false),
            // an end cut at a slant: across the plane, and in it along a straight loft
            (12.0, 12.0, across(8.0), false),
            (12.0, 0.0, across(8.0), false),
            (12.0, 0.0, way(8.0), false),
            (
                60.0,
                60.0,
                (way(60.0) + across(20.0))
                    .normalized()
                    .expect("a way")
                    .as_vec(),
                true,
            ),
            (120.0, 120.0, way(120.0), true),
            (120.0, 120.0, way(31.0), true),
            (120.0, 120.0, way(29.0), false),
            (120.0, 59.0, way(120.0), false),
        ] {
            let normals = [way(0.0), way(0.5 * turn), last];
            let got = goes_round(way(0.0), way(turn), normals, path(middles));
            assert_eq!(got, want, "{turn} {middles} {last:?}");
        }
    }

    /// A section on a step the tolerance shows, on a loft that goes round the corner, is named with the
    /// step's length and as shown; not where a joint is at the section, round a bend of even chords, or once
    /// the tolerance hides the step. A zigzag too short to show is refused as not proved. Short of the work or
    /// stopped, it says so.
    #[test]
    fn a_section_on_a_wide_step_is_named() {
        let way = |degrees: f64| {
            let a = degrees.to_radians();
            Vec3::new(scx_num::fmath::sin(a), 0.0, scx_num::fmath::cos(a))
        };
        let step = legs(&[(30.0, 0.0), (1.0, 30.0), (30.0, 60.0)]);
        let bend = legs(&[(1.0, 0.0), (1.0, 20.0), (1.0, 40.0), (1.0, 60.0)]);
        // both joints within the tolerance of the section, where the legs meet 6.1e-3 from the step
        let sharp = legs(&[(30.0, 0.0), (7e-3, 60.0), (30.0, 120.0)]);
        // hidden: its corner is 1.65e-3 from it, near its end
        let late = legs(&[(30.0, 0.0), (0.02, 5.0), (30.0, 60.0)]);
        let zigzag = legs(&[(30.0, 0.0), (0.012, -40.0), (0.001, 10.0), (30.0, 60.0)]);
        let on_zigzag = 1.0 + 7.0 / 12.0;
        // The same 0.02 at 5 degrees where the rail all but turns back: the corner is 0.01003820 from its end.
        let sharp_late = legs(&[(30.0, 0.0), (0.02, 5.0), (30.0, 170.0)]);
        for (points, t, to, tol, want) in [
            (&step, 1.5, 60.0, 4e-3, Some((1.0, true))),
            (&step, 1.2, 60.0, 4e-3, Some((1.0, true))),
            (&step, 1.5, 0.0, 4e-3, None),
            (&step, 1.0, 60.0, 4e-3, None),
            (&step, 1.5, 60.0, 0.3, None),
            (&bend, 1.5, 60.0, 4e-3, None),
            (&sharp, 1.5, 120.0, 4e-3, Some((7e-3, true))),
            (&late, 1.5, 60.0, 4e-3, None),
            (&late, 1.5, 60.0, 1.6e-3, Some((0.02, true))),
            (&sharp_late, 1.5, 170.0, 4e-3, Some((0.02, true))),
            (&zigzag, on_zigzag, 60.0, 4e-3, Some((0.013, false))),
            (&zigzag, on_zigzag, 0.0, 4e-3, None),
        ] {
            let rail = polyline(points).expect("a polyline");
            let last = (points.len() - 1) as f64;
            let middle = Point3::new(0.0, 0.0, 30.0);
            for back in [false, true] {
                let mut met = [0.0, t, last];
                let mut normals = [way(0.0), way(0.5 * to), way(to)];
                let mut middles = [middle - way(0.0) * 30.0, middle, middle + way(to) * 30.0];
                if back {
                    met.reverse();
                    normals.reverse();
                    middles.reverse();
                }
                let ask = |budget: &mut Budget, stop: &Stop| {
                    wide_step(&rail, &met, &normals, &middles, tol, budget, stop)
                };
                let budget = &mut Budget::new(1 << 20);
                let got = ask(budget, &Stop::new()).expect("read");
                let Some((right, proved)) = want else {
                    assert_eq!(got, None, "{t} {to} {tol}");
                    continue;
                };
                let Some(LoftRefusal::StepAtCorner {
                    section,
                    long,
                    shown,
                }) = got
                else {
                    panic!("{got:?} for {t} {to} {tol}");
                };
                assert_eq!((section, shown), (1, proved), "{t} {to} {tol}");
                assert!((long - right).abs() < 1e-12, "{long}");
                let short = ask(&mut Budget::new(budget.used() - 1), &Stop::new());
                assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
                let stop = Stop::new();
                stop.set();
                let stopped = ask(&mut Budget::new(1 << 20), &stop);
                assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
            }
        }
    }

    /// What may be a corner is named: a long step on legs of three steps and a bit, a rounded corner in
    /// chords, whether a joint is at the section or not, one drawn as a curve, and a zigzag too short to
    /// show. Not a bend in chords that the tolerance hides, however uneven, nor one that runs straight into
    /// a section; not a corner the loft turns at, a straight loft, or a turn with a section at each end.
    #[test]
    fn a_section_that_may_straddle_a_corner_is_named() {
        let way = |degrees: f64| {
            let a = degrees.to_radians();
            Vec3::new(scx_num::fmath::sin(a), 0.0, scx_num::fmath::cos(a))
        };
        let round = |lead: f64, r: f64, n: u32, tail: f64| {
            let each = 60.0 / f64::from(n);
            let long = 2.0 * r * scx_num::fmath::sin(0.5 * each.to_radians());
            let mut all = vec![(lead, 0.0)];
            all.extend((0..n).map(|i| (long, each * (f64::from(i) + 0.5))));
            all.push((tail, 60.0));
            legs(&all)
        };
        let line = |p: &[[f64; 2]]| polyline(p).expect("a polyline");
        let step = legs(&[(26.0, 0.0), (8.0, 30.0), (26.0, 60.0)]);
        let zigzag = legs(&[(30.0, 0.0), (0.012, -40.0), (0.001, 10.0), (30.0, 60.0)]);
        // a line, a quarter of a circle of radius 2 as a conic, a line
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let drawn = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0])
                .expect("knots"),
            [
                [0.0, -30.0],
                [0.0, -15.0],
                [0.0, 0.0],
                [0.0, 2.0],
                [2.0, 2.0],
                [17.0, 2.0],
                [32.0, 2.0],
            ]
            .map(|[x, z]| [x, 0.0, z])
            .to_vec(),
            Some(vec![1.0, 1.0, 1.0, half, 1.0, 1.0, 1.0]),
        )
        .expect("a rail");
        // up to 2e-3 off the circle
        let uneven = on_circle(10.0, &[0.0, 0.02, 0.05, 0.06, 0.1, 0.13, 0.14, 0.18, 0.2]);
        for (what, rail, met, to, turned, want) in [
            (
                "a step",
                line(&step),
                vec![0.0, 1.5, 3.0],
                60.0,
                vec![],
                vec![1],
            ),
            (
                "a step, a level loft",
                line(&step),
                vec![0.0, 1.5, 3.0],
                0.0,
                vec![],
                vec![],
            ),
            (
                "a step turned at",
                line(&step),
                vec![0.0, 1.5, 3.0],
                60.0,
                vec![1],
                vec![],
            ),
            (
                "a section at each joint",
                line(&step),
                vec![0.0, 1.0, 2.0, 3.0],
                60.0,
                vec![],
                vec![],
            ),
            (
                "round, 3",
                line(&round(30.0, 2.0, 3, 30.0)),
                vec![0.0, 2.5, 5.0],
                60.0,
                vec![],
                vec![1],
            ),
            (
                "round, 4",
                line(&round(30.0, 2.0, 4, 30.0)),
                vec![0.0, 3.0, 6.0],
                60.0,
                vec![],
                vec![1],
            ),
            (
                "round, 10",
                line(&round(30.0, 2.0, 10, 30.0)),
                vec![0.0, 6.2, 12.0],
                60.0,
                vec![],
                vec![1],
            ),
            (
                "round, its ends",
                line(&round(30.0, 2.0, 10, 30.0)),
                vec![0.0, 1.0, 11.0, 12.0],
                60.0,
                vec![],
                vec![],
            ),
            (
                "round, a curve",
                drawn,
                vec![0.0, 1.5, 3.0],
                90.0,
                vec![],
                vec![1],
            ),
            (
                "zigzag",
                line(&zigzag),
                vec![0.0, 1.0 + 7.0 / 12.0, 4.0],
                60.0,
                vec![],
                vec![1],
            ),
            // chords of 0.7 on a radius of 40 are 1.5e-3 off it
            (
                "a bend",
                line(&round(0.7, 40.0, 60, 0.7)),
                vec![0.0, 20.0, 40.5, 62.0],
                60.0,
                vec![],
                vec![],
            ),
            (
                "a run into a bend",
                line(&round(30.0, 40.0, 60, 0.7)),
                vec![0.0, 1.0, 30.0, 62.0],
                60.0,
                vec![],
                vec![],
            ),
            (
                "an uneven bend",
                line(&uneven),
                vec![0.0, 3.5, 8.0],
                60.0,
                vec![],
                vec![],
            ),
        ] {
            let last = rail.domain().max();
            for back in [false, true] {
                let n = met.len();
                let share = |k: usize| to * k as f64 / (n - 1) as f64;
                let mut normals: Vec<Vec3> = (0..n).map(|k| way(share(k))).collect();
                let mut at = Point3::new(0.0, 0.0, 0.0);
                let mut middles = vec![at];
                for k in 1..n {
                    // each step along the way halfway between its two sections', and at the ends along theirs
                    let a = if n == 3 {
                        to * (k - 1) as f64
                    } else {
                        0.5 * (share(k - 1) + share(k))
                    };
                    at += way(a) * 10.0;
                    middles.push(at);
                }
                let mut met = met.clone();
                let mut want = want.clone();
                let mut turned = turned.clone();
                if back {
                    met.reverse();
                    normals.reverse();
                    middles.reverse();
                    for k in want.iter_mut().chain(&mut turned) {
                        *k = n - 1 - *k;
                    }
                }
                assert!(met.iter().all(|&t| t <= last), "{what}");
                let ask = |budget: &mut Budget, stop: &Stop| {
                    smooth_corners(
                        &rail, &met, &normals, &middles, &turned, 4e-3, 4e-3, budget, stop,
                    )
                };
                let budget = &mut Budget::new(1 << 20);
                assert_eq!(ask(budget, &Stop::new()), Ok(want), "{what}, back {back}");
                if budget.used() > 0 {
                    let short = ask(&mut Budget::new(budget.used() - 1), &Stop::new());
                    assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
                    let stop = Stop::new();
                    stop.set();
                    let stopped = ask(&mut Budget::new(1 << 20), &stop);
                    assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
                }
            }
        }
    }

    /// A stretch of 1000 knot spans between two full knots costs a unit a knot passed over, also where it ends
    /// at the point it begins at and nothing else of it is read, and eight a span for its length. A stop
    /// raised in either walk ends it there.
    #[test]
    fn a_dense_stretch_beside_a_section_is_charged_and_polled_as_it_is_walked() {
        const SPANS: u32 = 1000;
        let last = f64::from(SPANS) + 1.0;
        // Two straight legs of 30 and an arc of radius 5 between them, by `turn`.
        let rail = |turn: f64| {
            let mut points = vec![[0.0; 3], [0.0, 0.0, 15.0]];
            points.extend((0..=SPANS + 1).map(|i| {
                let a = turn * f64::from(i) / last;
                let (sin, cos) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
                [5.0 - 5.0 * cos, 0.0, 30.0 + 5.0 * sin]
            }));
            points.extend([[20.0, 0.0, 35.0], [35.0, 0.0, 35.0]]);
            let mut knots = vec![0.0, 0.0, 0.0, 1.0];
            knots.extend((1..=SPANS + 1).map(f64::from));
            knots.extend([last, last + 1.0, last + 1.0, last + 1.0]);
            let knots = KnotVector::new(2, knots).expect("knots");
            NurbsCurve::new(knots, points, None).expect("a rail")
        };
        let round = rail(core::f64::consts::TAU);
        let beside = |budget: &mut Budget| {
            super::straight_beside(&round, 1.0, true, last, 4e-3, budget, &Stop::new())
        };
        let mut budget = Budget::new(1 << 20);
        assert_eq!(beside(&mut budget), Ok(None));
        assert!(budget.used() >= u64::from(SPANS) - 1, "{}", budget.used());
        let short = beside(&mut Budget::new(10));
        assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");

        for which in ["knots", "length"] {
            let (stop, mut seen) = (Stop::new(), 0);
            let each = || {
                seen += 1;
                if seen == 5 {
                    stop.set();
                }
                super::read(&mut Budget::unlimited(), &stop)
            };
            let got = if which == "knots" {
                let mut knots = super::breakpoints(&round, 1.0, true).skip(1);
                super::next_full(&mut knots, 2, each).map(|_| ())
            } else {
                super::way_by(&round, 1.0, last, each).map(|_| ())
            };
            assert!(
                matches!(got, Err(LoftError::Stopped(_))),
                "{which}: {got:?}"
            );
            assert_eq!(seen, 5, "{which}");
        }

        let bend = rail(core::f64::consts::FRAC_PI_2);
        let met = [0.0, 0.5 * (last + 1.0), last + 1.0];
        let middles =
            met.map(|t| Point3::from_array(bend.point(t, Approach::Above).expect("on the rail")));
        let normals = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2,
            Vec3::new(1.0, 0.0, 0.0),
        ];
        let named = |budget: &mut Budget| {
            let stop = &Stop::new();
            smooth_corners(
                &bend,
                &met,
                &normals,
                &middles,
                &[],
                4e-3,
                4e-3,
                budget,
                stop,
            )
        };
        let mut budget = Budget::new(1 << 20);
        assert_eq!(named(&mut budget), Ok(vec![1]));
        assert!(budget.used() >= 9 * u64::from(SPANS), "{}", budget.used());
        let short = named(&mut Budget::new(budget.used() - 1));
        assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
    }

    /// The places read on a rail are work: 1000 points on a straight leg are each charged, and a
    /// search with less budget, or stopped, says so.
    #[test]
    fn the_places_read_beside_a_rails_corner_are_charged_and_polled() {
        let mut points: Vec<[f64; 2]> = (0..=1000).map(|i| [0.0, 1e-2 * f64::from(i)]).collect();
        points.push([5.0, 15.0]);
        let rail = polyline(&points).expect("a clamped polyline");
        let ask = |budget: &mut Budget, stop: &Stop| turns(&rail, 1000.0, 1e-3, true, budget, stop);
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

    /// Whether a rail runs straight beside a corner is read off the control points over that stretch:
    /// 16 of them, or a cubic's one span, cost the same with a tail of 100 behind them or of 10,000, and
    /// give what the whole rail cut there gives. Short of the work or stopped, it says so.
    #[test]
    fn a_leg_is_read_without_the_rail_s_tail() {
        let rail = |degree: usize, n: u32, bow: f64| {
            // Straight up to 40, then a zigzag; from 8 on `bow` aside.
            let points: Vec<[f64; 3]> = (0..n)
                .map(|i| match i {
                    0..8 => [f64::from(i), 0.0, 0.0],
                    8..40 => [f64::from(i), bow, 0.0],
                    _ => [f64::from(i), f64::from(i % 2), 0.0],
                })
                .collect();
            let inner = points.len() - degree;
            let mut knots = vec![0.0; degree];
            knots.extend((0..=inner).map(|i| i as f64));
            knots.extend(vec![inner as f64; degree]);
            let knots = KnotVector::new(degree, knots).expect("knots");
            NurbsCurve::new(knots, points, None).expect("a curve")
        };
        for (degree, [a, b], most) in [(1, [16.0, 0.0], 90), (3, [12.25, 12.75], 20)] {
            let mut each = Vec::new();
            for n in [140, 10_040] {
                let mut budget = Budget::new(1 << 20);
                let got =
                    runs_straight(&rail(degree, n, 0.0), a, b, 1e-3, &mut budget, &Stop::new());
                assert_eq!(got, Ok(true), "{degree} {n}");
                each.push(budget.used());
            }
            assert_eq!(each[0], each[1], "{degree}");
            assert!(each[0] <= most, "{degree}: {each:?}");
            let rail = rail(degree, 10_040, 0.0);
            let short = &mut Budget::new(each[0] - 1);
            let short = runs_straight(&rail, a, b, 1e-3, short, &Stop::new());
            assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = runs_straight(&rail, a, b, 1e-3, &mut Budget::new(1 << 20), &stop);
            assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
        }
        let bowed = rail(1, 140, 2e-3);
        for (tol, right) in [(1e-3, false), (3e-3, true)] {
            let budget = &mut Budget::unlimited();
            let got = runs_straight(&bowed, 0.0, 30.0, tol, budget, &Stop::new());
            assert_eq!(got, Ok(right), "{tol}");
        }
    }

    /// A rail smooth at the next section runs on past it with its control points: whether the leg to there
    /// is straight is the answer of the whole rail cut there. Up to the simple knot 2 the first rail stands
    /// 0.0008 off its line, where its control point past the knot makes that 0.0012; the second turns back
    /// 1 off its line, where the point past the knot hides it. The same from either end, and with the leg's
    /// ends just inside the knots.
    #[test]
    fn a_leg_that_ends_at_a_smooth_knot_is_the_rail_s_up_to_there() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 3.0];
        let rail = |points: [[f64; 2]; 6], back: bool| {
            let mut points = points.map(|[x, y]| [x, 0.0, y]).to_vec();
            let mut knots = knots.to_vec();
            if back {
                points.reverse();
                knots = knots.iter().rev().map(|k| 3.0 - k).collect();
            }
            let knots = KnotVector::new(2, knots).expect("knots");
            NurbsCurve::new(knots, points, None).expect("a curve")
        };
        let slight = [
            [-2.0, -2.0],
            [-1.0, -1.0],
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0024],
            [3.0, 0.0048],
        ];
        let turning = [
            [-2.0, -2.0],
            [-1.0, -1.0],
            [0.0, 0.0],
            [1.0, 0.0005],
            [-1.0, 0.0],
            [-3.0, 0.0],
        ];
        for (points, right) in [(slight, true), (turning, false)] {
            for back in [false, true] {
                let rail = rail(points, back);
                for near in [0.0, 1e-9] {
                    let ends = [1.0 + near, 2.0 - near];
                    let [a, b] = if back { ends.map(|t| 3.0 - t) } else { ends };
                    for (a, b) in [(a, b), (b, a)] {
                        let budget = &mut Budget::new(100);
                        let got = runs_straight(&rail, a, b, 1e-3, budget, &Stop::new());
                        assert_eq!(got, Ok(right), "{points:?} {back} {near}");
                    }
                }
            }
        }
    }

    /// A turn too slight for the tolerance to show over its legs is no corner to draw, but is one to
    /// refine beside.
    #[test]
    fn a_slight_turn_is_a_corner_only_as_drawn() {
        let slight = 1e-3;
        assert!(slight > CORNER);
        let rail = polyline(&[[0.0, 0.0], [0.0, 10.0], [10.0 * slight, 20.0]]).expect("a polyline");
        for (tol, drawn, want) in [(2e-3, true, false), (2e-3, false, true), (1e-3, true, true)] {
            let got = turns(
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
                    let got = turns(&r, 1.0, tol, drawn, budget, stop);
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

/// The [loop](rounds) with a spacing of its own.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod spacings {
    use core::sync::atomic::{AtomicUsize, Ordering};

    use scx_num::units::Length;
    use scx_nurbs_surface::fit::Edge;
    use scx_nurbs_surface::skin::{Skin, skin};

    use super::*;

    /// One rail, a parabola 4 off its chord, along the start of two lines 10 apart; a station is the
    /// skin's row moved to it. `halt` is set as soon as a station is asked for.
    struct Bowed<'a> {
        rail: [NurbsCurve<3>; 1],
        halt: Option<&'a Stop>,
    }

    fn curve(points: &[[f64; 3]]) -> NurbsCurve<3> {
        let p = points.len() - 1;
        let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points.to_vec(), None).unwrap()
    }

    fn start_of(curve: &NurbsCurve<3>) -> [f64; 3] {
        *curve.points().first().unwrap()
    }

    impl Guides for Bowed<'_> {
        fn rails(&self) -> &[NurbsCurve<3>] {
            &self.rail
        }

        fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
            let [_, _, z] = start_of(wire.curve);
            let t = z / 10.0;
            Ok(vec![RailNode { t, u: 0.0 }])
        }

        fn station(
            &self,
            _: usize,
            f: f64,
            row: &NurbsCurve<3>,
        ) -> Result<NurbsCurve<3>, LoftError> {
            if let Some(halt) = self.halt {
                halt.set();
            }
            let [rail] = &self.rail;
            let to = rail.point(f, Approach::Above)?;
            let from = start_of(row);
            let moved = row.points().iter();
            let moved = moved.map(|p| core::array::from_fn(|i| p[i] + to[i] - from[i]));
            let knots = row.knot_vector().clone();
            Ok(NurbsCurve::new(knots, moved.collect(), None)?)
        }
    }

    /// The loop's answer with the stations at `at` of the way, or without a spacing, and how often the
    /// spacing was asked.
    fn run(at: Option<f64>, budget: &mut Budget, halt: bool) -> (Result<Rounds, LoftError>, usize) {
        let stop = Stop::new();
        let rail = [curve(&[[0.0; 3], [8.0, 0.0, 5.0], [0.0, 0.0, 10.0]])];
        let halt = halt.then_some(&stop);
        let guides = Bowed { rail, halt };
        let start = [(0.0, (0, 0.0)), (1.0, (0, 1.0))].map(|(v, place)| {
            let z = 10.0 * v;
            let curve = curve(&[[0.0, 0.0, z], [10.0, 0.0, z]]);
            Start { curve, place, v }
        });
        let through = |wires: &CompatibleCurves<3>,
                       v: &[f64],
                       _: &[usize],
                       _: &[(usize, f64)],
                       _: &mut Budget,
                       _: &Stop| {
            let ends = Skin::Open {
                start: Edge::Point,
                end: Edge::Point,
            };
            Ok(skin(wires, v, (v.len() - 1).min(3), &ends)?)
        };
        let asked = AtomicUsize::new(0);
        let spaced = |wires: &CompatibleCurves<3>| {
            asked.fetch_add(1, Ordering::Relaxed);
            assert_eq!(wires.count(), 3);
            Ok(vec![0.0, at.unwrap(), 1.0])
        };
        let tolerance = Accuracy::new(Length::from_mm(1e-4)).unwrap();
        let spacing: Option<&Spacing<'_>> = if at.is_some() { Some(&spaced) } else { None };
        let (around, start) = (Around::Open, Vec::from(start));
        let got = rounds(
            start,
            1.0,
            &guides,
            Skins::Guided,
            tolerance,
            &through,
            around,
            spacing,
            budget,
            &stop,
        );
        (got, asked.into_inner())
    }

    /// Halfway along, the one station gives the parabola. On its neighbour's parameter there is no skin
    /// through it: the bound is the one two wires had, and so is their count.
    #[test]
    fn stations_put_together_are_refused_by_the_last_skin_measured() {
        let budget = &mut Budget::unlimited();
        let (done, asked) = run(Some(0.5), budget, false);
        assert_eq!((done.unwrap().wires, asked), (3, 1));
        for (at, first) in [(0.0, 1), (1.0, 2)] {
            let (stuck, asked) = run(Some(at), budget, false);
            assert_eq!(asked, 1);
            let Err(LoftError::Refused(LoftRefusal::StationsTogether {
                wire,
                wires,
                rail,
                asked,
                reached: Some(reached),
            })) = stuck.map(|_| ())
            else {
                panic!("stations at {at} are together")
            };
            assert_eq!((wire, wires, rail, asked), (first, 2, 0, 1e-4));
            // The parabola is 4 off the two wires' flat skin, and the bound proved no more than half
            // as much again.
            assert!((4.0..6.0).contains(&reached), "{reached}");
        }
    }

    /// The three wires of two points are paid for before their spacing is asked: with a unit less, or
    /// stopped while a station is made, it is not.
    #[test]
    fn a_spacing_is_paid_for_before_it_is_asked() {
        let used = |at| {
            let mut budget = Budget::new(1 << 40);
            assert!(run(at, &mut budget, false).0.is_ok());
            budget.used()
        };
        assert_eq!(used(Some(0.5)), used(None) + 6);
        let mut budget = Budget::new(1 << 40);
        // The first round and the payment alone.
        assert!(run(Some(0.0), &mut budget, false).0.is_err());
        let paid = budget.used();
        let (enough, asked) = run(Some(0.0), &mut Budget::new(paid), false);
        assert!(matches!(enough, Err(LoftError::Refused(_))));
        assert_eq!(asked, 1);
        let (short, asked) = run(Some(0.0), &mut Budget::new(paid - 1), false);
        assert!(matches!(short, Err(LoftError::Exhausted(_))));
        assert_eq!(asked, 0);
        let (stopped, asked) = run(Some(0.5), &mut budget, true);
        assert!(matches!(stopped, Err(LoftError::Stopped(_))));
        assert_eq!(asked, 0);
    }
}
