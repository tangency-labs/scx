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
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_nurbs::{CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, span_bound};

use super::build::{Loft, LoftCertificate, LoftFaces, Plan, RailHeld, RailSpan};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::grid::Flat;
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
    let mut budget = cx.budget();
    let made = loft_guided_within(sections, how, guides, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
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
    let plan = Plan::new(sections, how, &[], *doc, budget, stop)?;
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
    let skin = |wires: &CompatibleCurves<3>, v: &[f64]| plan.skin(wires, v);
    let done = rounds(
        start,
        plan.walls() as f64,
        guides,
        tolerance,
        &skin,
        budget,
        stop,
    )?;
    // The skin's flat walls are their planes, as a section loft's (the pin's railed skin goes
    // through `create_skin_primitive`, which runs `flat_walls_as_planes`, WR-782): a side a
    // rail keeps in its plane ([`rails`](super::rails)) is that plane.
    let zone = cx.doc.resolution().zone().mm();
    let (body, faces) = plan.body(*cx.doc, &done.skinned.surface, Flat::Solid(zone))?;
    if let Some(owed) = faces.cuts.owed {
        cx.scratch.owe(owed, None);
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            collapsed: faces.collapsed,
            sources: faces.cuts.sources(&plan.sources),
            certificate: LoftCertificate {
                through: done.skinned.through,
                wires: done.wires,
                spans: done.spans,
                held: done.held,
            },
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
    /// Every rail's bound on every span of it.
    pub(super) spans: Vec<RailSpan>,
    /// The guides' rails held through a section's point ([`Guides::held`]).
    pub(super) held: Vec<RailHeld>,
}

/// How a round skins its wires at their parameters.
pub(super) type SkinOf<'a> =
    dyn Fn(&CompatibleCurves<3>, &[f64]) -> Result<Skinned<3>, LoftError> + 'a;

/// The [module](self)'s loop from the wires `start` (on `u` in `[0, n]`), each round's skin
/// made by `skin`.
pub(super) fn rounds(
    start: Vec<Start>,
    n: f64,
    guides: &dyn Guides,
    tolerance: Accuracy,
    skin: &SkinOf<'_>,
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
    loop {
        let curves: Vec<NurbsCurve<3>> = wires.iter().map(|w| w.curve.clone()).collect();
        let compatible = CompatibleCurves::from_curves(&curves)?;
        let v: Vec<f64> = wires.iter().map(|w| w.v).collect();
        let skinned = skin(&compatible, &v)?;
        let spans = certify(&skinned.surface, rails, &wires, tolerance, budget, stop)?;
        let mut failing: Vec<usize> = spans
            .iter()
            .filter(|s| !within(s.bound, tol))
            .map(|s| s.wires[0])
            .collect();
        failing.dedup();
        if !failing.is_empty() && wires.len() >= MAX_WIRES {
            return Err(past_cap(&spans, tol, wires.len()));
        }
        if failing.is_empty() {
            return Ok(Rounds {
                skinned,
                wires: wires.len(),
                spans,
                held: guides.held(),
            });
        }
        failing.truncate(MAX_WIRES - wires.len());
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
            added.push(Held {
                curve,
                place: (span, f),
                v,
                nodes,
            });
        }
        wires.extend(added);
        wires.sort_by(|x, y| x.v.total_cmp(&y.v));
    }
}

/// The refusal of a loop at [`MAX_WIRES`] `wires` with a span of `spans` still not proved
/// within `tol` (the pin's `skin_and_certify`): [`LoftError::Unbounded`] for the first span
/// with no bound at all, else [`LoftRefusal::RailPastStationCap`] with the largest bound the
/// last skin proved.
fn past_cap(spans: &[RailSpan], tol: f64, wires: usize) -> LoftError {
    let mut reached = 0.0_f64;
    for s in spans {
        match s.bound {
            SpanBound::Bounded(x) => reached = reached.max(x.mm()),
            SpanBound::Unbounded => {
                return LoftError::Unbounded {
                    rail: s.rail,
                    span: s.wires[0],
                };
            }
        }
    }
    LoftError::Refused(LoftRefusal::RailPastStationCap {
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

/// Every rail's bound on every span between neighbouring wires of `skin`.
fn certify(
    skin: &NurbsSurface<3>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RailSpan>, LoftError> {
    let dom = skin.domain();
    let mut out = Vec::with_capacity(rails.len() * wires.len());
    for (i, pair) in wires.windows(2).enumerate() {
        let [a, b] = pair else { continue };
        let piece = Extent2d::from_bounds(dom.x_min(), a.v, dom.x_max(), b.v)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let span = skin.restrict(&piece)?;
        for (rail, r) in rails.iter().enumerate() {
            let (Some(na), Some(nb)) = (a.nodes.get(rail), b.nodes.get(rail)) else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            let nodes = [
                Node {
                    t: na.t,
                    uv: Point2::new(na.u, a.v),
                },
                Node {
                    t: nb.t,
                    uv: Point2::new(nb.u, b.v),
                },
            ];
            let bound = span_bound(&span, r, nodes[0], nodes[1], tol, budget, stop)?;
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
