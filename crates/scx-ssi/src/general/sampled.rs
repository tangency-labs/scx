// Written for solidcorex. Apache-2.0.
//! The pin's sampled span test and the Hermite refit of a loose traced branch (row `BO40`,
//! moved here from the Boolean for `PT16b` so the local replace takes the same test): a
//! branch whose certificate is looser than the caller's bar is re-traced by Hermite cubic
//! spans and judged by the pin's `test_span_accuracy`. A sampled test, not a bound: a
//! caller that takes the result records it Sampled, owing what [`Taken::owed`] names
//! (`Owed::TracedSpan`, or `Owed::TangentContact` where the surfaces touch on the branch,
//! row `PT13f`).

use std::sync::Arc;

use scx_algo::krawczyk::solve4;
use scx_curve::{COSINE_TOL, Curve2, INNER_POLE_ZONE};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Owed, Unproved};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::round_up;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::Surface;

use super::local::Local;
use super::rim_curves::{branch_reach, crossing_reach, other_crossing};
use super::traced::{End, Ends, Node, NodeKind};
use crate::analytic::Contact;
use crate::error::SsiError;

/// A loose branch as the pin's intersector would emit it: re-traced by Hermite cubic spans
/// whose ends are points of the intersection (the pin marches Hermite cubics, so its curves
/// have few spans where the certified march's chords, at a sag within half the bar, have
/// thousands). The branch only guides: each span end is its point solved onto both surfaces
/// ([`onto`]), and each span is kept where the pin's span test passes on it, else halved
/// ([`hermite_spans`]); the whole is then judged by [`sampled_deviation`]. `None` where the
/// spans do not pass ([`MAX_HERMITE_SPANS`] reached, a span that cannot be halved or an end
/// that does not solve) or the test fails: the branch is then refused as before. `contact`
/// is the trace's own proof of how the surfaces meet along the branch. The pin's near-tangent
/// point solve ([`refit_keeping`] with a sampled arm's licence) is not taken: its callers take no
/// branch where the surfaces touch, and the solve would only mark such ends.
pub fn refit(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], Taken)>, SsiError> {
    refit_keeping(
        curve,
        pcurves,
        contact,
        &[],
        surfaces,
        tol,
        None,
        None,
        [false; 2],
        budget,
        stop,
    )
}

/// [`refit`], keeping the spans `walls` names as traced (ruling 12-12 "PF3006 slice 2 refit
/// of a loose branch through a crossing strip", option (A)): spans proved against the walls
/// inside a crossing stretch's coincidence strip ([`Certificate::walls`]: each span's end
/// points, which are points of `curve` at its knots, and its proved bound). Their bound is
/// an enclosure, within the coincidence of both surfaces over the whole span, so they are
/// neither re-traced nor sampled; the rest of the branch is re-traced between them, each
/// piece ending exactly at a kept span's end (its point and derivative as traced, not
/// solved: inside the strip the crossing the solve seeks is ill-conditioned, no finer than
/// `tol / rate`). The deviation taken is the larger of the re-traced pieces' sampled one and
/// the kept spans' bounds. A named span not found at a knot of `curve` is not kept (its part
/// is re-traced as before).
///
/// With `pin`, a decision site's sampled arm's licence (the arm runs under
/// `Proofs::Sample` only), the ends and spans beside a near-tangent crossing are taken as
/// the pin's point solve and span test take them (row PF4442, [`onto`], [`Span3::pin_measure`]),
/// owing `Owed::TangentContact`; without it they are not.
///
/// With `held`, the pcurves are held to the bounded directions of the surfaces' domains, as the
/// pin clamps each point its span test evaluates: each span's points are clamped
/// ([`into_domains`]) before the span is tested, so the deviation taken is the held pcurves'. A
/// span whose curve grazes a side can have a control point well past it, and clamping that
/// moves the image by far more than rounding: the test then halves the span (row PF6984). A
/// span `walls` names whose own control points the clamp would move is not kept: its bound
/// is of the pcurves as traced, so it is re-traced as any other, decided before any re-trace.
///
/// `held` is how far the hold may leave an image. The surfaces' crossing can itself run past a
/// side, by up to the coincidence, where that side was fitted to it (a bevel's rail, which the
/// crossing with the rail's own surface follows). A span's end there that the hold leaves past
/// `tol` stays past it however the span is halved. A span with such an end is judged in two
/// parts, chosen from its ends before its samples ([`held_off`]): its curve and its images as
/// solved by `tol`, as any other span, and its held images by `held`: how far each stands from the
/// curve and the two from each other, in space, which is recorded ([`Taken::past`]).
/// With `held` no more than `tol`, no span is.
///
/// An end `shared` names (its start first, [`shared_side_ends`]) is a node on a side both
/// surfaces share, where they touch: every curve of the answer ends there. The crossing is a
/// double root there, and Newton stops wherever the residual falls under its bar, up to the
/// root of that bar away: on a loft's flat wall and a cone off its round end, from uv `1.6e-6`
/// apart on the two, it stopped `3.1e-6` from the node on one body and `3.0e-4` on another
/// whose cone's axis stands `5.5e-12` beside the loft's (row PF7191). Where the node is on both
/// surfaces within `tol` and they touch at the end's own feet ([`feet`], [`touches`]), the end is
/// the node: on the shared side it is a solution as it stands, and where the two sides are apart
/// within the coincidence (a cone's circle `3e-6` beside a loft's, the node `5.7e-7` off each,
/// row PF7392) it is where the other curves end, its distance from the two recorded. Its direction is
/// the branch's own; else it is solved as any other end. That direction is sampled, not proved,
/// and the answer says so in [`Taken`]: it owes `Owed::TangentContact`. What the edge then
/// records depends on why the boolean's `Found::traced` asked for the refit. A branch re-traced
/// because its certificate is loose keeps that debt. One already within the bar, re-traced only
/// into the pin's Hermite form (`pin_form`, under Sample), takes from the refit its deviation
/// alone and records the march's own sampled decision (`Basis::Decided`, `Owed::MarchCert`),
/// which covers the kept end too. The pin ends such a trace the same way: at the shared side's
/// point, with the tangent it came with (`shared_boundary_end`,
/// `intersect/surface_intersector/p3.rs`).
///
/// [`Certificate::walls`]: super::traced::Certificate::walls
#[allow(clippy::too_many_arguments)]
pub fn refit_keeping(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    contact: Contact,
    walls: &[([Point3; 2], f64)],
    surfaces: [&Surface; 2],
    tol: f64,
    pin: Option<&Licence<'_>>,
    held: Option<f64>,
    shared: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], Taken)>, SsiError> {
    // The refit runs on the call's own budget (row PF6291, one behaviour per operation): its
    // work is bounded by the geometry alone, never by a share of what the call has left, so
    // whether a branch is refitted does not depend on the limit. With M =
    // [`MAX_HERMITE_SPANS`], each charged turn of [`hermite_spans`] either halves a span
    // (`out` + `ahead` grows by one, below M) or accepts one (moved from `ahead` to `out`,
    // at most M), so one nonempty interval charges at most 2M - 1 turns (as the pin's march
    // bounds its spans); kept strip spans can leave several intervals, and they all draw on
    // this one balance. Where the old quarter share sufficed the units charged are the same.
    // A limit that cannot pay for the refit is the call's exhaustion (`SsiError::Budget`), as
    // `march::on_share` rules for the march's own work.
    refit_within(
        curve,
        pcurves,
        contact,
        walls,
        surfaces,
        tol,
        pin.is_some(),
        held,
        shared,
        budget,
        stop,
    )
}

/// [`refit_keeping`] on the call's budget; `pin` with a sampled arm's licence, `hold` its `held`.
#[allow(clippy::too_many_arguments)]
fn refit_within(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    contact: Contact,
    walls: &[([Point3; 2], f64)],
    surfaces: [&Surface; 2],
    tol: f64,
    pin: bool,
    hold: Option<f64>,
    shared: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], Taken)>, SsiError> {
    let [Curve2::Nurbs(na), Curve2::Nurbs(nb)] = pcurves else {
        return Ok(None);
    };
    let uv: [&NurbsCurve<2>; 2] = [na, nb];
    let knots = FullKnots::of(surfaces, budget, stop)?;
    let d = curve.domain();
    let (kept, held) =
        kept_spans(curve, uv, walls, surfaces, tol, hold.is_some()).unwrap_or_default();
    // A branch with kept strip spans runs through a crossing strip: its re-traced pieces'
    // spans inside the strip are judged by both walls ([`strip_sample`]).
    let strip = !kept.is_empty();
    // Where the certificate proved spans against the walls, kept or not (PF3776, ruling
    // 12-13): their parameter extents, merged.
    let walled_t = walls_extents(curve, walls);
    // The pieces between the kept spans, each re-traced; a piece's end at a kept span is
    // fixed there.
    let mut spans: Vec<Span3> = Vec::new();
    let mut tangent = false;
    let mut from = (d.min(), None);
    let pieces = kept.iter().map(|k| Some(*k)).chain([None]);
    for k in pieces {
        let to = k.map_or_else(|| (d.max(), None), |k| (k.from, k.residual[0]));
        if to.0 > from.0 {
            let Some((got, touched)) = hermite_spans(
                curve,
                uv,
                contact,
                surfaces,
                tol,
                [from.0, to.0],
                [from.1, to.1],
                strip,
                &walled_t,
                pin,
                hold,
                [
                    shared[0] && from.0 == d.min() && from.1.is_none(),
                    shared[1] && to.0 == d.max() && to.1.is_none(),
                ],
                &knots,
                budget,
                stop,
            )?
            else {
                return Ok(None);
            };
            spans.extend(got);
            tangent |= touched;
        }
        if let Some(k) = k {
            spans.push(k);
            from = (k.to, k.residual[1]);
        }
    }
    let (Some(c3), Some(pa), Some(pb)) = (
        chain(&spans, |s| s.space),
        chain(&spans, |s| s.uv.0),
        chain(&spans, |s| s.uv.1),
    ) else {
        return Ok(None);
    };
    let pcurves = [pa, pb].map(|p| Curve2::Nurbs(Arc::new(p)));
    let skip: Vec<[f64; 2]> = kept.iter().map(|k| [k.from, k.to]).collect();
    let walled: Vec<([f64; 2], [Option<f64>; 2])> = spans
        .iter()
        .filter(|s| s.strip && !s.walls)
        .map(|s| ([s.from, s.to], s.residual))
        .collect();
    let by_walls: Vec<[f64; 2]> = spans
        .iter()
        .filter(|s| s.walls)
        .map(|s| [s.from, s.to])
        .collect();
    let by_pin: Vec<[f64; 2]> = spans
        .iter()
        .filter(|s| s.pin_measure && !s.walls && !s.strip)
        .map(|s| [s.from, s.to])
        .collect();
    let past: Vec<([f64; 2], f64)> = spans
        .iter()
        .filter_map(|s| s.past.map(|dev| ([s.from, s.to], dev)))
        .collect();
    Ok(deviation_except(
        &c3, &pcurves, surfaces, tol, &skip, &walled, &by_walls, &by_pin, &past,
    )
    .map(|t| {
        // An end placed where the surfaces touch owes the tangent proof too.
        let taken = Taken {
            dev: t.dev.max(held),
            owed: if tangent {
                Owed::TangentContact
            } else {
                t.owed
            },
            past: t.past,
        };
        (c3, pcurves, taken)
    }))
}

/// The spans of `curve` (and its pcurves `uv`, on its knots) that `walls` names with a
/// bound within the caller's bar `tol`, as traced: each knot span whose two ends are the
/// points of one entry, its Bezier points, in order; and the largest bound of those kept. A
/// span proved only looser than the bar is re-traced as any other (decided from its proved
/// bound, before any re-trace), and so, with `hold`, is one with a pcurve control point outside
/// its surface's domain ([`into_domains`]): the bound is of the pcurve as traced, not of the
/// one held (row PF6984). A point is at a knot where it is the curve's point there to
/// the rounding of the points' size. A span whose end borders a re-traced piece is kept only
/// where that end is within the bar by the samples' measure ([`sample_deviation`]). `None`
/// where the curve's spans cannot be read (none kept: the whole is re-traced).
fn kept_spans(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    walls: &[([Point3; 2], f64)],
    surfaces: [&Surface; 2],
    tol: f64,
    hold: bool,
) -> Option<(Vec<Span3>, f64)> {
    if walls.is_empty() {
        return None;
    }
    let breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let (b3, ba, bb) = (
        bezier_spans(curve)?,
        bezier_spans(uv[0])?,
        bezier_spans(uv[1])?,
    );
    if b3.len() + 1 != breaks.len() || ba.len() != b3.len() || bb.len() != b3.len() {
        return None;
    }
    let p3 = |p: &([f64; 3], f64)| Point3::new(p.0[0], p.0[1], p.0[2]);
    let polys = |s: &[([f64; 2], f64)]| -> Option<[[f64; 2]; 4]> {
        let [a, b, c, d] = s else { return None };
        Some([a.0, b.0, c.0, d.0])
    };
    let mut kept = Vec::new();
    for (i, w) in breaks.windows(2).enumerate() {
        let (&[from, to], Some(s), Some(a), Some(b)) = (w, b3.get(i), ba.get(i), bb.get(i)) else {
            continue;
        };
        let [q0, q1, q2, q3] = s.as_slice() else {
            continue;
        };
        let (start, end) = (p3(q0), p3(q3));
        let same = |x: Point3, y: Point3| {
            x.distance(y) <= 16.0 * f64::EPSILON * x.max_dimension().max(y.max_dimension())
        };
        let Some(bound) = walls.iter().find_map(|([p, q], d)| {
            (*d <= tol
                && ((same(*p, start) && same(*q, end)) || (same(*q, start) && same(*p, end))))
            .then_some(*d)
        }) else {
            continue;
        };
        let (Some(ua), Some(ub)) = (polys(a), polys(b)) else {
            continue;
        };
        let inside = |p: [[f64; 2]; 4], s: &Surface| p.iter().all(|&q| into_domains(q, s) == q);
        if hold && !(inside(ua, surfaces[0]) && inside(ub, surfaces[1])) {
            continue;
        }
        // The walls proof encloses the span's points, not its direction: a span whose end
        // derivative runs against its own chord, on the curve or on either pcurve (a hook at
        // a node the strip leaves undirected, a fold the trims' check reads), is re-traced as
        // any other, decided from its Bezier points before any re-trace.
        let flat = |p: [[f64; 2]; 4]| p.map(|[u, v]| [u, v, 0.0]);
        if [[q0.0, q1.0, q2.0, q3.0], flat(ua), flat(ub)]
            .iter()
            .any(folds)
        {
            continue;
        }
        kept.push((
            Span3 {
                from,
                to,
                space: [q0.0, q1.0, q2.0, q3.0],
                uv: (ua, ub),
                strip: false,
                walls: false,
                residual: [Some(bound); 2],
                pin_measure: false,
                past: None,
            },
            bound,
        ));
    }
    // A re-traced piece ends exactly at a kept span's end, so that end must pass the measure
    // the piece is judged by: a strip span split at wall points ends at points within the
    // coincidence of both walls, which may stand past the bar from the crossing the samples
    // solve for, and a piece ending there never passes however it is halved (ruling 12-12
    // after wedge-open-10 (c)). A kept span whose end borders a re-traced piece and is past
    // the bar there is not kept (decided from its end, before any re-trace); the next span
    // in is then read the same way.
    let d = curve.domain();
    let past = |k: &Span3, at_start: bool| {
        let ([p0, .., p3], [a0, .., a3], [b0, .., b3]) = (k.space, k.uv.0, k.uv.1);
        let (p, a, b) = if at_start { (p0, a0, b0) } else { (p3, a3, b3) };
        let uv = [Point2::new(a[0], a[1]), Point2::new(b[0], b[1])];
        sample_deviation(Point3::new(p[0], p[1], p[2]), uv, surfaces).is_none_or(|x| x.dev > tol)
    };
    loop {
        let n = kept.len();
        let mut drop = None;
        for (i, (k, _)) in kept.iter().enumerate() {
            let before = i.checked_sub(1).and_then(|j| kept.get(j));
            let starts = k.from > d.min() && before.is_none_or(|(b, _)| b.to != k.from);
            let after = kept.get(i + 1);
            let ends = k.to < d.max() && after.is_none_or(|(a, _)| a.from != k.to);
            if (starts && past(k, true)) || (ends && past(k, false)) {
                drop = Some(i);
                break;
            }
        }
        match drop {
            Some(i) if i < n => {
                kept.remove(i);
            }
            _ => break,
        }
    }
    let held = kept.iter().fold(0.0_f64, |h, (_, b)| h.max(*b));
    Some((kept.into_iter().map(|(k, _)| k).collect(), held))
}

/// The parameter extents of `curve`'s knot spans that `walls` names, whatever their bound
/// (each span's end points are one entry's, to the rounding of the points' size, as
/// [`kept_spans`] reads them), merged where they meet: where the certificate proved the
/// branch against both walls (PF3776, ruling 12-13). Empty where none is found.
fn walls_extents(curve: &NurbsCurve<3>, walls: &[([Point3; 2], f64)]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    if walls.is_empty() {
        return out;
    }
    let breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let Some(b3) = bezier_spans(curve) else {
        return out;
    };
    let same = |x: Point3, y: Point3| {
        x.distance(y) <= 16.0 * f64::EPSILON * x.max_dimension().max(y.max_dimension())
    };
    for (w, s) in breaks.windows(2).zip(&b3) {
        let (&[from, to], [q0, .., q3]) = (w, s.as_slice()) else {
            continue;
        };
        let [a, b] = [q0.0, q3.0].map(|p| Point3::new(p[0], p[1], p[2]));
        let named = walls
            .iter()
            .any(|([p, q], _)| (same(*p, a) && same(*q, b)) || (same(*q, a) && same(*p, b)));
        if !named {
            continue;
        }
        match out.last_mut() {
            Some(l) if l[1] == from => l[1] = to,
            _ => out.push([from, to]),
        }
    }
    out
}

/// Whether a cubic Bezier span `p` folds back at an end: an end derivative (`p[1] - p[0]`,
/// `p[3] - p[2]`) that does not run along the span's chord `p[3] - p[0]` (a non-positive
/// dot product), or the chord vanishing.
fn folds(p: &[[f64; 3]; 4]) -> bool {
    let v = |a: [f64; 3], b: [f64; 3]| Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    let chord = v(p[0], p[3]);
    chord.dot(chord) == 0.0 || chord.dot(v(p[0], p[1])) <= 0.0 || chord.dot(v(p[2], p[3])) <= 0.0
}

/// What the pin's sampled span test took: the branch's sampled deviation, in mm, and the
/// proof its record owes. [`Owed::TracedSpan`] where every sample was solved onto the
/// intersection to first order, or inside a crossing strip judged by both walls with the
/// strip's half-width taken ([`strip_sample`]); [`Owed::TangentContact`] where the surfaces touch on the
/// branch (a tangent node or contact line, row `PT13f`): a sample or a span end whose
/// normals are parallel ([`SAMPLED_PARALLEL`]) is judged by the pin's measure alone (the
/// surface points within `tol` of each other and of the curve), as the pin's
/// `test_span_accuracy` judges every span, with no normal-angle test. Every span keeps the
/// pin's tangent turn, [`PIN_SPAN_TURN`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Taken {
    /// What the branch is recorded within, in mm (row PF7070): over its spans, the larger of
    /// - the largest deviation of a sample, with the sag between the samples, and
    /// - each image's distance from the curve and the images' from each other, at the span's two
    ///   ends too, with the sag between the points
    ///
    /// ([`record`], as the march's own record is read, row PF3824). The samples alone admit the
    /// branch, as the pin's do, so this can pass the bar they are held to, up to twice it. A
    /// reading, not a bound: it is judged by second differences.
    pub dev: f64,
    /// The proof a record of the branch owes.
    pub owed: Owed,
    /// Whether an image is held off its crossing past the bar ([`refit_keeping`], `held`). The
    /// refit then did not bring the branch within the bar, and the caller's record states no less
    /// than the branch's own certificate did.
    pub past: bool,
}

/// The pin's bound on the turn of a traced span's 3D tangent (`test_span_accuracy`'s
/// `this_ang_tol_rad`, 20 degrees by default), in radians: tested on every span longer than
/// the tolerance, as the pin tests it (PF3111).
pub(crate) const PIN_SPAN_TURN: f64 = 20.0 * (std::f64::consts::PI / 180.0);

/// The angle within which the pin takes two surfaces' normals as nearly parallel
/// (`local_surface_intersect_at`'s `three_degrees`, `surface/surface/p11.rs`; the tracer's
/// `deg2rad(3.0)`, `compute_point_values` step 7), in radians: under `Proofs::Sample`
/// [`onto`] then takes the guide's point within the tolerance, or the surfaces' contact
/// beside the end (row PF4442).
const PIN_NEAR_TANGENT: f64 = 3.0 * (std::f64::consts::PI / 180.0);

/// The most Hermite spans a refit makes: [`scx_nurbs::fit::MAX_CONTROL_POINTS`] control
/// points of the chain.
const MAX_HERMITE_SPANS: usize = scx_nurbs::fit::MAX_CONTROL_POINTS / 3;

/// One end of a Hermite span: the point and the first derivative of the curve and of each
/// pcurve at a parameter.
#[derive(Clone, Copy)]
struct Jet<const D: usize> {
    at: [f64; D],
    d1: [f64; D],
}

/// A span's end on the curve and its two pcurves.
#[derive(Clone, Copy)]
struct Ends3 {
    t: f64,
    space: Jet<3>,
    uv: (Jet<2>, Jet<2>),
    /// Placed where the surfaces touch ([`onto`]; the derivative is the branch's own or the
    /// line of contact's), or, under `Proofs::Sample`, the guide's point taken by the pin's
    /// measure where no crossing settles beside a near-tangent one ([`PIN_NEAR_TANGENT`]): a
    /// span between two such ends is then judged by the pin's measure alone
    /// ([`Span3::pin_measure`]).
    tangent: bool,
    /// Placed where the normals are within [`NEAR_PARALLEL`] of parallel: beside a tangent
    /// node, where the guide's derivative is no guide ([`hermite_spans`]).
    near: bool,
    /// In a crossing strip ([`hermite_spans`]'s `strip`): a kept strip span's end, or a point
    /// where the walls' strip at the tolerance is wider than it ([`onto`]).
    strip: bool,
    /// The point's recorded distance to each wall: its residual as [`onto`] solved it, or
    /// a kept span's proved bound (its residuals on both surfaces, [`kept_spans`]); `None`
    /// where it is the guide's point, not solved. On a branch through a crossing strip, its
    /// distance to the crossing: at least that, and the strip's half-width at the point
    /// ([`crossing_reach`]); `None` where that is not proved.
    residual: Option<f64>,
}

/// Normals closer to parallel than this (the squared sine of their angle) are beside a
/// tangent node: an end of the branch there is oriented by its span's chord, not by the
/// guide's derivative, which turns at the node the guide was joined through (row `PT13f`).
const NEAR_PARALLEL: f64 = 1e-8;

/// A Hermite span's Bezier points on the curve and its two pcurves, over `[from, to]`.
#[derive(Clone, Copy)]
struct Span3 {
    from: f64,
    to: f64,
    space: [[f64; 3]; 4],
    uv: ([[f64; 2]; 4], [[f64; 2]; 4]),
    /// Re-traced in a crossing strip, its samples judged by [`strip_sample`] (both ends in
    /// the strip, [`hermite_spans`]).
    strip: bool,
    /// Re-traced inside spans the certificate proved against the walls (PF3776, ruling
    /// 12-13): its samples judged by their distance to both walls ([`walls_sample`]).
    walls: bool,
    /// Each end's recorded distance to the walls ([`Ends3::residual`]).
    residual: [Option<f64>; 2],
    /// Under `Proofs::Sample`, both ends placed where the surfaces touch or nearly do
    /// ([`Ends3::tangent`]): its samples
    /// judged by the pin's measure alone ([`pin_sample`], row PF4442), as the pin's
    /// `test_span_accuracy` judges every span. The first-order solve the rest are also held to
    /// (row `PT16b`) has no conditioning there: its crossing lies the gap over the normals'
    /// angle away (20980#8: a gap of `5e-9` read as `5.8e-6`).
    pin_measure: bool,
    /// On a span with an end the hold leaves past the bar ([`held_off`]): what its samples read
    /// with the pcurves as solved ([`record`]).
    past: Option<f64>,
}

/// How far apart the images of the span's end `e` and its point stand with the pcurves held to
/// the domains, the largest of the three distances ([`refit_keeping`], `held`).
fn held_off(e: &Ends3, surfaces: [&Surface; 2]) -> f64 {
    let [x, y, z] = e.space.at;
    let p = Point3::new(x, y, z);
    let [a, b] = [(e.uv.0.at, surfaces[0]), (e.uv.1.at, surfaces[1])].map(|(q, s)| {
        let [u, v] = into_domains(q, s);
        s.point(Point2::new(u, v))
    });
    a.distance(p).max(b.distance(p)).max(a.distance(b))
}

/// The jet of `c` at `t`, on the side `side` picks.
fn jet<const D: usize>(c: &NurbsCurve<D>, t: f64, side: Approach) -> Option<Jet<D>> {
    let [at, d1] = c.derivs::<2>(t, side).ok()?;
    Some(Jet { at, d1 })
}

/// The ends at `t`, each curve on the side `side` picks.
fn ends_at(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    t: f64,
    side: Approach,
) -> Option<Ends3> {
    let [a, b] = uv;
    Some(Ends3 {
        t,
        space: jet(curve, t, side)?,
        uv: (jet(a, t, side)?, jet(b, t, side)?),
        tangent: false,
        near: false,
        strip: false,
        residual: None,
    })
}

/// A knot line of one of the two surfaces: which, across which axis, at what parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Line {
    side: usize,
    axis: usize,
    at: f64,
}

impl Line {
    /// `uv` moved onto the line across it.
    fn put(self, uv: &mut [Point2; 2]) {
        if let Some(q) = uv.get_mut(self.side) {
            if self.axis == 0 {
                q.x = self.at;
            } else {
                q.y = self.at;
            }
        }
    }

    /// The equation of the line in the four parameters, in mm on its surface by the partials
    /// `cols`: its row, and how far `uv` is off it.
    fn row(self, cols: [Vec3; 4], uv: [Point2; 2]) -> ([f64; 4], f64) {
        let i = 2 * self.side + self.axis;
        let [a, b] = uv;
        let speed = cols.get(i).map_or(0.0, |c| c.length());
        let x = [a.x, a.y, b.x, b.y].get(i).copied().unwrap_or(self.at);
        let row = core::array::from_fn(|j| if j == i { speed } else { 0.0 });
        (row, (x - self.at) * speed)
    }
}

/// How many knots, or points of a guide, are read for a unit of work.
const READS: u64 = 64;

/// The knots and the guide's points read so far: a unit of work paid, and the stop polled, for each
/// [`READS`] of them, before they are read.
#[derive(Default)]
pub(super) struct Reads(u64);

impl Reads {
    pub(super) fn pay(
        &mut self,
        more: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SsiError> {
        let paid = self.0 / READS;
        self.0 += more;
        let units = self.0 / READS - paid;
        if units > 0 {
            stop.check().map_err(|_| SsiError::Stopped)?;
            budget.charge(units)?;
        }
        Ok(())
    }
}

/// The knots of the two surfaces, by surface and axis and in order, that its first partials may jump
/// across: strictly inside the domain, of a multiplicity no less than the degree. None for a surface
/// that is no net.
struct FullKnots([[Vec<f64>; 2]; 2]);

impl FullKnots {
    /// Read once for a refit: every knot of the nets is walked, those left out too, and paid for
    /// ([`Reads`]).
    fn of(surfaces: [&Surface; 2], budget: &mut Budget, stop: &Stop) -> Result<Self, SsiError> {
        stop.check().map_err(|_| SsiError::Stopped)?;
        let mut reads = Reads::default();
        let mut out = Self(Default::default());
        for (s, lines) in surfaces.into_iter().zip(&mut out.0) {
            for (axis, lines) in lines.iter_mut().enumerate() {
                let Some(kv) = knots_across(s, axis) else {
                    continue;
                };
                let d = kv.domain();
                for (k, mult) in kv.breakpoints() {
                    reads.pay(mult as u64, budget, stop)?;
                    if mult >= kv.degree() && d.min() < k && k < d.max() {
                        lines.push(k);
                    }
                }
            }
        }
        Ok(out)
    }

    /// Those of surface `side`, by axis.
    fn on(&self, side: usize) -> [&[f64]; 2] {
        let [a, b] = &self.0;
        let [u, v] = if side == 0 { a } else { b };
        [u, v]
    }
}

/// The knots of `s` along `axis`; none for a surface that is no net.
fn knots_across(s: &Surface, axis: usize) -> Option<&KnotVector> {
    match s {
        Surface::Nurbs(n) => Some(n.knot_vector(if axis == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        })),
        _ => None,
    }
}

/// The wider of the two cells of `kv` beside its knot `k`.
pub(super) fn wider_cell(kv: &KnotVector, k: f64) -> f64 {
    let below = kv.breakpoints_down_from(k).map(|b| b.0).find(|&x| x < k);
    let above = kv.breakpoints_from(k).map(|b| b.0).find(|&x| x > k);
    let (lo, hi) = (below.unwrap_or(k), above.unwrap_or(k));
    (k - lo).max(hi - k)
}

/// `q` moved on to the line `k` across `axis`.
fn on_line(q: Point2, axis: usize, k: f64) -> Point2 {
    if axis == 0 {
        Point2::new(k, q.y)
    } else {
        Point2::new(q.x, k)
    }
}

/// Whether the first partials of `s` at `q`, on the line across `axis` there, jump across it: enough
/// for a [`corner`], and enough to matter over the wider cell beside the line ([`LEAST`]). Beside a pole every line of the one family is near every point, and the partial across
/// them is all rounding.
fn leaps(s: &Surface, q: Point2, axis: usize) -> bool {
    let Some(kv) = knots_across(s, axis) else {
        return false;
    };
    let read = |side: Approach| {
        let mut from = [Approach::Above; 2];
        if let Some(x) = from.get_mut(axis) {
            *x = side;
        }
        let j = s.jet::<1>(q, from);
        if axis == 0 { j.get(1, 0) } else { j.get(0, 1) }
    };
    let (Some(a), Some(b)) = (read(Approach::Below), read(Approach::Above)) else {
        return false;
    };
    let cell = wider_cell(kv, if axis == 0 { q.x } else { q.y });
    let off = (a - b).length();
    corner(off, a.length().max(b.length())) && off * cell > LEAST
}

/// The lines of `lines` ([`FullKnots::on`] of `s`) that its partials jump across ([`leaps`]) within
/// `within` of its point at `q`: `(axis, at)`, of each family the nearest at or below `q` and the
/// nearest above it.
fn lines_by<'a>(
    s: &'a Surface,
    lines: [&'a [f64]; 2],
    q: Point2,
    within: f64,
) -> impl Iterator<Item = (usize, f64)> + 'a {
    let p = s.point(q);
    let families = [q.x, q.y].into_iter().zip(lines).enumerate();
    families.flat_map(move |(axis, (x, lines))| {
        let (upto, past) = lines.split_at(lines.partition_point(|&k| k <= x));
        let nearest = upto.last().into_iter().chain(past.first());
        nearest.filter_map(move |&k| {
            let on = on_line(q, axis, k);
            let near = on == q || s.point(on).distance(p) <= within;
            (near && leaps(s, on, axis)).then_some((axis, k))
        })
    })
}

/// Where to read the partials of `s` that a curve at `q` heading along `d1` in its parameters has from
/// there on: `q`, from above. On a line of [`lines_by`], or within `within` of one, on the line, from
/// the side the curve heads to; past the last such line there.
fn headed(
    s: &Surface,
    lines: [&[f64]; 2],
    q: Point2,
    d1: [f64; 2],
    within: f64,
) -> (Point2, [Approach; 2]) {
    let (mut at, mut from) = (q, [Approach::Above; 2]);
    for (axis, k) in lines_by(s, lines, q, within) {
        let [dx, dy] = d1;
        let (d, x, side) = if axis == 0 {
            (dx, &mut at.x, &mut from[0])
        } else {
            (dy, &mut at.y, &mut from[1])
        };
        // up the knots the last met stands, down them the first
        if d >= 0.0 {
            (*x, *side) = (k, Approach::Above);
        } else if *side == Approach::Above {
            (*x, *side) = (k, Approach::Below);
        }
    }
    (at, from)
}

/// The places where the guide passes a line that the first partials jump across (`met`, [`by_lines`]),
/// in order: the branch's end there as it arrives and as it
/// leaves, solved on the line by `solve`. The two are one point. A line where that does not settle is
/// left out, and passed over as any other place.
///
/// Where the branch itself turns a corner sharper than the check of a curve allows, not its image
/// alone, the line is passed over too: the refit rounds the corner within the tolerance, or fails.
///
/// Lines met within [`LEAST`] of one another are met in one point: the branch arrives as before the
/// first and leaves as after the last. One met that near an end of the branch is that end, which reads
/// its partials past it ([`headed`]).
fn corners(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    [lo, hi]: [f64; 2],
    met: &[(Line, f64)],
    solve: impl Fn(f64, Approach, Line) -> Option<Ends3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[Ends3; 2]>, SsiError> {
    let mut ended: Vec<[Ends3; 2]> = Vec::new();
    for &(line, t) in met {
        stop.check().map_err(|_| SsiError::Stopped)?;
        budget.charge(2)?;
        let ends = [Approach::Below, Approach::Above].map(|a| solve(t, a, line));
        if let [Some(mut arrives), Some(mut leaves)] = ends
            && jumps(&arrives, &leaves, line.side)
            && !turns(&arrives, &leaves)
            && let Some(along) = way(curve, &arrives)
        {
            // The guide passes the line up to its own distance from the crossing before or after the
            // crossing does: the end is where its point stands.
            arrives.t += along;
            leaves.t = arrives.t;
            ended.push([arrives, leaves]);
        }
    }
    ended.sort_by(|[a, _], [b, _]| a.t.total_cmp(&b.t));
    // `e` at the place of `first`, at its own speeds
    let from = |first: &Ends3, e: Ends3| Ends3 {
        t: first.t,
        space: Jet {
            at: first.space.at,
            ..e.space
        },
        uv: (
            Jet {
                at: first.uv.0.at,
                ..e.uv.0
            },
            Jet {
                at: first.uv.1.at,
                ..e.uv.1
            },
        ),
        ..e
    };
    let mut out: Vec<[Ends3; 2]> = Vec::new();
    for [arrives, leaves] in ended {
        match out.last_mut() {
            Some([first, last]) if !apart(first, &arrives) => *last = from(first, leaves),
            _ => out.push([arrives, from(&arrives, leaves)]),
        }
    }
    // One at an end of the branch is that end.
    let ends =
        [(lo, Approach::Above), (hi, Approach::Below)].map(|(t, a)| ends_at(curve, uv, t, a));
    out.retain(|[a, _]| lo < a.t && a.t < hi && ends.iter().flatten().all(|e| apart(e, a)));
    Ok(out)
}

/// How far along the guide's parameter from `e`'s the point of `e` stands.
fn way(curve: &NurbsCurve<3>, e: &Ends3) -> Option<f64> {
    let g = jet(curve, e.t, Approach::Above)?;
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let d = v(g.d1);
    let t = (v(e.space.at) - v(g.at)).dot(d) / d.dot(d);
    t.is_finite().then_some(t)
}

/// Whether the branch turns by more than the check of a curve allows at a knot ([`COSINE_TOL`]).
fn turns(arrives: &Ends3, leaves: &Ends3) -> bool {
    let [a, b] = [arrives, leaves].map(|e| {
        let [x, y, z] = e.space.d1;
        Vec3::new(x, y, z)
    });
    a.dot(b) < COSINE_TOL * a.length() * b.length()
}

/// Whether a velocity that changes by `off` at a knot line, of size `speed`, turns a corner there that a
/// span must end on: by more than the sine of the angle the check of a curve allows at a knot
/// ([`COSINE_TOL`], one degree).
///
/// A refit within the tolerance `tol` rounds a corner of the part `d = off / speed` on a radius of about
/// `8 tol / d^2`: at one degree a quarter of a millimetre, thousands of times what the check of a trim
/// asks. The nets the kernel fits itself have such small ones at every full knot, from the fit (1e-5 to
/// 1e-3 of the speed on a chamfer's), and no span need end there.
fn corner(off: f64, speed: f64) -> bool {
    off * off > (1.0 - COSINE_TOL * COSINE_TOL) * speed * speed
}

/// Whether the image on surface `side` leaves at a velocity other than it arrives with, by more than
/// a refit runs over ([`corner`]).
fn jumps(arrives: &Ends3, leaves: &Ends3, side: usize) -> bool {
    let [a, b] = [arrives, leaves].map(|e| {
        let [x, y] = if side == 0 { e.uv.0.d1 } else { e.uv.1.d1 };
        Vec3::new(x, y, 0.0)
    });
    corner((a - b).length(), a.length().max(b.length()))
}

/// Whether a span may lie between the ends `a` and `b`: they are farther apart than [`LEAST`].
fn apart(a: &Ends3, b: &Ends3) -> bool {
    let [p, q] = [a, b].map(|e| Point3::from(e.space.at));
    a.t != b.t && p.distance(q) > LEAST
}

/// The least length of a span: a shorter one is an inner pole to the check of a curve
/// ([`INNER_POLE_ZONE`]), rounding of the length included.
pub(super) const LEAST: f64 = INNER_POLE_ZONE * (1.0 + 1e-6);

/// How near a line of [`FullKnots`] a point at `p` is on it: the rounding of a solved point, eight
/// units in the last place of its size.
fn rounding(p: Point3) -> f64 {
    8.0 * f64::EPSILON * (1.0 + p.max_dimension())
}

/// One coordinate of a guide's image read from place to place.
#[derive(Clone, Copy, Default)]
pub(super) struct Walk {
    /// The last place's parameter and coordinate.
    last: Option<(f64, f64)>,
    /// The parameter of the first of the places up to the last that all have its coordinate.
    since: f64,
    /// The coordinate of the place before those.
    before: Option<f64>,
}

impl Walk {
    /// On to the place `t` of coordinate `x`: the lines of `lines` passed from one side to the other
    /// since the last place, each with where: the place itself for one the guide stood on, else the two
    /// places it lies between.
    pub(super) fn on<'l>(
        &mut self,
        t: f64,
        x: f64,
        lines: &'l [f64],
    ) -> impl Iterator<Item = (f64, [f64; 2])> + 'l {
        let (mut stood, mut between) = (None, (<&[f64]>::default(), [t, t]));
        match self.last {
            Some((_, was)) if was == x => {}
            Some((from, was)) => {
                let i = lines.partition_point(|&k| k < was);
                stood = (lines.get(i).copied())
                    .filter(|&k| k == was && self.before.is_some_and(|b| (b < k) != (x < k)))
                    .map(|k| (k, [self.since; 2]));
                let past = lines.partition_point(|&k| k <= was.min(x));
                let upto = lines.partition_point(|&k| k < was.max(x));
                between = (lines.get(past..upto).unwrap_or_default(), [from, t]);
                (self.before, self.since) = (Some(was), t);
            }
            None => self.since = t,
        }
        self.last = Some((t, x));
        let (inside, places) = between;
        stood
            .into_iter()
            .chain(inside.iter().map(move |&k| (k, places)))
    }
}

/// The lines of [`FullKnots`] of either surface that its partials jump across ([`leaps`]) where the
/// guide passes them, each with the guide's parameter there, and whether there is any, there or within
/// [`LEAST`] of an end of the guide: where none is, every place is read as on a net without such lines.
///
/// The guide's image is read at its ends and at its knots between them, and a line is passed where
/// two neighbouring places lie on its two sides: one passed twice between two places is not seen.
// perf: a net with a full knot inside reads the guide's image at its knots, and halves for each line
// passed; only the lines between two places are looked at.
fn by_lines(
    uv: [&NurbsCurve<2>; 2],
    [lo, hi]: [f64; 2],
    surfaces: [&Surface; 2],
    knots: &FullKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<(Line, f64)>, bool), SsiError> {
    let mut reads = Reads::default();
    let mut met = Vec::new();
    let mut near = false;
    for (side, (s, pc)) in surfaces.into_iter().zip(uv).enumerate() {
        let lines = knots.on(side);
        if lines.iter().all(|l| l.is_empty()) {
            continue;
        }
        let mut walks = [Walk::default(); 2];
        let mut found: Vec<(Line, f64)> = Vec::new();
        let mut ends: Option<[Point2; 2]> = None;
        let inner = pc.knot_vector().breakpoints_from(lo).map(|(k, _)| k);
        let inner = inner.filter(|&k| lo < k).take_while(|&k| k < hi);
        for t in core::iter::once(lo).chain(inner).chain([hi]) {
            reads.pay(1, budget, stop)?;
            let Ok([x, y]) = pc.point(t, Approach::Above) else {
                continue;
            };
            let q = Point2::new(x, y);
            ends = Some(ends.map_or([q; 2], |[first, _]| [first, q]));
            for (axis, ((walk, x), lines)) in walks.iter_mut().zip([x, y]).zip(lines).enumerate() {
                for (at, places) in walk.on(t, x, lines) {
                    let t = passes(pc, places, axis, at, &mut reads, budget, stop)?;
                    reads.pay(4, budget, stop)?;
                    let q = pc.point(t, Approach::Above).ok();
                    let q = q.map(|[x, y]| on_line(Point2::new(x, y), axis, at));
                    if q.is_some_and(|q| leaps(s, q, axis)) {
                        found.push((Line { side, axis, at }, t));
                    }
                }
            }
        }
        // by line, and each line's in the guide's order
        found.sort_by(|(a, _), (b, _)| (a.axis.cmp(&b.axis)).then(a.at.total_cmp(&b.at)));
        met.append(&mut found);
        near |= (ends.into_iter().flatten()).any(|q| lines_by(s, lines, q, LEAST).next().is_some());
    }
    let lined = near || !met.is_empty();
    Ok((met, lined))
}

/// The parameter where the coordinate `axis` of `pc` passes `at` between the two places `[a, b]`, on
/// its two sides: found by halving. `a` where they are one place, on the line.
fn passes(
    pc: &NurbsCurve<2>,
    [mut a, mut b]: [f64; 2],
    axis: usize,
    at: f64,
    reads: &mut Reads,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, SsiError> {
    if a == b {
        return Ok(a);
    }
    let off = |t: f64| {
        let q = pc.point(t, Approach::Above).ok()?;
        q.get(axis).map(|x| x - at)
    };
    let was = off(a);
    loop {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            return Ok(b);
        }
        reads.pay(1, budget, stop)?;
        if (off(m).zip(was)).is_some_and(|(x, was)| x != 0.0 && (x < 0.0) == (was < 0.0)) {
            a = m;
        } else {
            b = m;
        }
    }
}

/// The branch's ends at `t` solved onto the intersection of `surfaces`, as the pin's
/// `SurfaceLocalSurfaceIntersect` solves each traced point: Newton on the four unknowns of
/// both pcurves' points, `S_A(u, v) = S_B(s, t)` and the middle of the two on the plane
/// through the branch's point across its tangent, from the pcurves' points (at most
/// [`ONTO_STEPS`] steps, while each step is at most half the last after the first two). The
/// point is the middle of the two surface points; the curve's derivative is along
/// `n_A x n_B`, on the branch's side and of its speed, and each pcurve's is the uv velocity
/// on its surface that gives it. A side whose guide point is off the branch's point by more
/// than `tol` starts from the foot of that point where its surface has a closed form (a
/// guide beside a sphere's pole, PF2231). `None` where Newton does not settle within a
/// sixteenth of `tol` (beside a NURBS surface's pole, where its chart is singular and the uv
/// steps do not contract): the branch then stays refused. With `pin` (the refit under
/// `Proofs::Sample`, [`refit_keeping`]), two of the pin's rules hold beside a near-tangent
/// crossing (the normals within [`PIN_NEAR_TANGENT`] of parallel, a transversal branch). Where
/// Newton does not settle the guide's point is taken where its surface points are within
/// `tol` of each other and of the branch's point, marked `tangent`, its residual that measure
/// (row PF4442). The pin's local point solve (`Surface::local_surface_intersect_at`,
/// `surface/surface/p11.rs`) solves to four times the tolerance, keeps its best point (its
/// guess included, `LocalSolveNd::solve_it`) and takes it under the distance tolerance, not a
/// sixteenth of it; beside a near-tangent crossing the nets may not cross at all (20980#8:
/// `5e-7` apart, normals `4e-15` to `5e-4` from parallel), and Newton's later iterates run
/// off the branch (by `1e-4`, past any point the edge can join), so the guess is the point
/// taken. And a settled end there is moved to where the surfaces are parallel, when the
/// contact solve ([`touching`]) settles from it, marked `tangent`, its direction the line of
/// contact's: the pin's tracer seeks a parallel point beside every crossing point whose
/// normals are within three degrees (`SurfaceIntersector::compute_point_values` step 7,
/// `intersect/surface_intersector/p2.rs`, `surface_local_surface_solve_normalize`), and takes
/// the previous point's tangent only where none is found and the normals are within
/// `EFF_ZERO_RAD` of parallel (here [`SAMPLED_PARALLEL`], below). Past the pin, any end whose
/// normals are within that angle and is no contact takes the branch's own derivative and is
/// marked `tangent`: the normals' line there is the gap over the angle, and on 20980#8 it
/// swings `0.3` to `0.5` rad between ends `5e-6` apart, a kink the body check refuses
/// (`CurveShape:Radius`, `TrimShape:Sharp`); main took that rib as traced and checked clean.
/// An scx rule kept for review (pin-shape; the pin's own route there is row PF4505). On a
/// branch proved a tangency ([`Contact::Tangent`]) the point is first solved as the surfaces' contact
/// ([`touching`]), marked `tangent`, and as a crossing only where that has no root. Where the
/// surfaces touch at the point (their normals parallel, [`SAMPLED_PARALLEL`]: a tangent
/// node, where two branches cross) `n_A x n_B` has no direction, and beside one it is
/// rounding that turns off the branch by more than the pin's span turn
/// ([`PIN_SPAN_TURN`]): the derivative is then the branch's own, moved into the first
/// surface's tangent plane, and the end is marked `tangent` (row `PT13f`, [`Taken`]).
/// With `strip` (the branch runs through a crossing strip, [`refit_keeping`]), an end where
/// the strip of the walls within its own distances to them of each other is wider than
/// `tol` ([`crossing_reach`], read along the branch's derivative) is marked `strip`, and its
/// derivative is the branch's own the same way (ruling 12-12 "PF3006 strip samples", (c)):
/// inside the strip the crossing, and the normals' line through it, is defined no finer than
/// the strip's width. Not marked `tangent` for that: the normals are not parallel there.
/// Sampled: the strip read at the end ([`crossing_reach`], `Owed::NetGap`). With `walls` (the
/// end lies inside spans the branch's certificate proved against the walls) the end is in
/// the strip whatever its reach (PF3776, ruling 12-13). With `node` (an end of a crossing
/// branch at a node on a side both surfaces share, [`refit_keeping`]) the point is the
/// branch's own, not solved, where it lies on both surfaces within `tol` and they touch there.
#[allow(clippy::too_many_arguments)]
fn onto(
    e: Ends3,
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    chord: Option<Vec3>,
    side: Approach,
    [strip, walls]: [bool; 2],
    pin: bool,
    node: bool,
    line: Option<Line>,
    lined: Option<&FullKnots>,
) -> Option<Ends3> {
    let node = node && contact == Contact::Transversal;
    let v3 = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let x0 = Point3::new(e.space.at[0], e.space.at[1], e.space.at[2]);
    let n = Vec3::from(v3(e.space.d1).normalized()?);
    let mut uv = [e.uv.0.at, e.uv.1.at].map(|[u, v]| Point2::new(u, v));
    // PF2231: a side whose guide point lies off the branch's point by more than `tol` (a
    // pcurve beside a sphere's pole, where the march's chart is singular and its uv runs
    // ahead of the curve) starts from the foot of the branch's point instead, where its
    // surface has a closed-form foot (an analytic kind: no search, no budget). From the
    // guide's uv Newton steps across the chart and does not settle; from the foot it does.
    for (q, s) in uv.iter_mut().zip(surfaces) {
        if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
            && s.point(*q).distance(x0) > tol
            && let Ok(Some(f)) = s.chart_parameters(
                x0,
                Some(*q),
                f64::INFINITY,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        {
            *q = f;
        }
    }
    if let Some(l) = line {
        l.put(&mut uv);
    }
    // On a line the net's partials may jump across, those of the piece the span lies on.
    let place = |k: usize, q: Point2, within: Option<f64>| {
        let s = surfaces.get(k)?;
        let Some(knots) = lined else {
            return Some((q, [Approach::Above; 2]));
        };
        let d1 = if k == 0 { e.uv.0.d1 } else { e.uv.1.d1 };
        let d1 = if side == Approach::Below {
            d1.map(|x| -x)
        } else {
            d1
        };
        Some(headed(
            s,
            knots.on(k),
            q,
            d1,
            within.unwrap_or_else(|| rounding(s.point(q))),
        ))
    };
    let partials = |k: usize, q: Point2| {
        let s = surfaces.get(k)?;
        let (at, from) = place(k, q, None)?;
        let j = s.jet::<1>(at, from);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    let mut last = f64::INFINITY;
    let mut settled = None;
    let mut best: Option<f64> = None;
    // Where the surfaces touch along the branch the crossing is a double root, which Newton
    // nears slowly or not at all; the contact there is a simple one.
    let mut touch = match contact {
        Contact::Tangent => touching(x0, n, uv, surfaces, tol),
        Contact::Transversal => None,
    };
    if let Some(t) = &touch {
        uv = t.uv;
        // The contact's residual: the middle's distance to either surface point.
        let r = surfaces[0].point(uv[0]).distance(t.at);
        settled = Some((
            t.at,
            t.d1,
            r.max(surfaces[1].point(uv[1]).distance(t.at)),
            uv,
        ));
    }
    // A node on both surfaces is a solution already, of a system singular where they touch. Read
    // at the end's own feet, not at the node's stored uv: the walls may read parallel at that and
    // cross at a small angle here, where the solve is regular (`rod_into_thread`'s rods moved
    // three microns down: the sine of their normals 7.5e-6; at a loft's node 3.5e-9).
    // Held to `tol`, as the pin holds its junction (`shared_boundary_end`), not to the bar of a
    // solved end: the side is shared within the coincidence, so the node stands off the surfaces
    // by what the two sides are apart (row PF7392), and that distance is the end's residual.
    if node
        && let Some((at, residual)) = feet(x0, uv, surfaces).filter(|f| f.1 <= tol)
        && touches(at, surfaces) == Some(true)
    {
        let d1 = [
            partials(0, at[0]).map(|(_, u, v)| (u, v))?,
            partials(1, at[1]).map(|(_, u, v)| (u, v))?,
        ];
        settled = Some((x0, d1, residual, at));
    }
    let steps = if settled.is_some() { 0 } else { ONTO_STEPS };
    for step in 0..steps {
        let (pa, au, av) = partials(0, uv[0])?;
        let (pb, bu, bv) = partials(1, uv[1])?;
        let d = pa - pb;
        let m = pa + (pb - pa) * 0.5;
        // Held on a knot line, the point is where the crossing meets the line, not the plane.
        let (row, plane) = match line {
            Some(l) => l.row([au, av, bu, bv], uv),
            None => ([au, av, bu, bv].map(|c| 0.5 * c.dot(n)), (m - x0).dot(n)),
        };
        // Once within the bar, a step that grows the residual is not taken: the solve ends at
        // the iterate it left, as the pin's `LocalSolveNd` keeps its best solution and stops
        // when the error grows past a good enough one. At a near-tangent crossing (the
        // Jacobian nearly singular) such a step leaves the bar by orders of magnitude, or
        // runs on to the walls' other crossing beside it (wedge-review-1 item 1).
        let off = d.length().max(plane.abs());
        if best.is_some_and(|b| off > b) {
            break;
        }
        if off <= tol / 16.0 {
            best = Some(off);
            settled = Some((
                m,
                [(au, av), (bu, bv)],
                m.distance(pa).max(m.distance(pb)),
                uv,
            ));
        }
        let a = [
            [au.x, av.x, -bu.x, -bv.x],
            [au.y, av.y, -bu.y, -bv.y],
            [au.z, av.z, -bu.z, -bv.z],
            row,
        ];
        let Ok([du, dv, ds, dt]) = solve4(&a, &[-d.x, -d.y, -d.z, -plane]) else {
            break;
        };
        let size = du.abs().max(dv.abs()).max(ds.abs()).max(dt.abs());
        if !size.is_finite() || (step >= 2 && size > 0.5 * last) {
            break;
        }
        let scale = uv[0]
            .x
            .abs()
            .max(uv[0].y.abs())
            .max(uv[1].x.abs())
            .max(uv[1].y.abs())
            + 1.0;
        if size <= 4.0 * f64::EPSILON * scale {
            break;
        }
        last = size;
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
        if let Some(l) = line {
            l.put(&mut uv);
        }
    }
    // Beside a near-tangent crossing where Newton did not settle: the guide's point, where it
    // is within `tol` by the pin's measure (the pin's acceptance, row PF4442, fn docs).
    let mut guided = false;
    if pin && settled.is_none() && contact == Contact::Transversal {
        let guide = [e.uv.0.at, e.uv.1.at].map(|[u, v]| Point2::new(u, v));
        if let (Some((pa, au, av)), Some((pb, bu, bv))) =
            (partials(0, guide[0]), partials(1, guide[1]))
            && let (Some(na), Some(nb)) = (au.cross(av).normalized(), bu.cross(bv).normalized())
            && Vec3::from(na).dot(Vec3::from(nb)).abs() >= scx_num::fmath::cos(PIN_NEAR_TANGENT)
        {
            let gap = pa.distance(pb).max(pa.distance(x0)).max(pb.distance(x0));
            if gap <= tol {
                // its claim is the measure read, not the solve's bar
                settled = Some((pa + (pb - pa) * 0.5, [(au, av), (bu, bv)], gap, guide));
                guided = true;
            }
        }
    }
    // The pin's seek of a point where the surfaces are parallel beside a near-tangent crossing
    // (row PF4442, fn docs): where the contact solve settles from the end, the end is that
    // contact, its direction the line of contact's.
    if pin
        && touch.is_none()
        && contact == Contact::Transversal
        && let Some((_, [(au, av), (bu, bv)], _, at)) = settled
        && let (Some(na), Some(nb)) = (au.cross(av).normalized(), bu.cross(bv).normalized())
        && Vec3::from(na).dot(Vec3::from(nb)).abs() >= scx_num::fmath::cos(PIN_NEAR_TANGENT)
        && let Some(t) = touching(x0, n, at, surfaces, tol)
    {
        let r = surfaces[0].point(t.uv[0]).distance(t.at);
        settled = Some((
            t.at,
            t.d1,
            r.max(surfaces[1].point(t.uv[1]).distance(t.at)),
            t.uv,
        ));
        touch = Some(t);
    }
    let (m, mut d1, residual, at) = settled?;
    uv = at;
    // A line met nearer the end than a span may be short ([`LEAST`]) gets no end of its own: the
    // branch leaves this one at the speed it has past that line.
    if lined.is_some() && touch.is_none() {
        for (k, (q, d)) in at.into_iter().zip(&mut d1).enumerate() {
            let (on, from) = place(k, q, Some(LEAST))?;
            if (on, from) != place(k, q, None)? {
                let j = surfaces.get(k)?.jet::<1>(on, from);
                *d = (j.get(1, 0)?, j.get(0, 1)?);
            }
        }
    }
    let [(au, av), (bu, bv)] = d1;
    // PF1280: an end on a surface's pole (a sphere's, a NURBS surface's collapsed side)
    // takes that surface's singular parameter, normal and uv velocity in the limit along
    // the branch (the pin's `StepBackFromSingularity` with `pole_singular_parameter`):
    // the partials there are degenerate and give neither.
    let leaving = {
        let d = chord.unwrap_or(n);
        if side == Approach::Below { -d } else { d }
    };
    let [sa, sb] = surfaces;
    let poles = [
        PoleLimit::of(sa, uv[0], leaving),
        PoleLimit::of(sb, uv[1], leaving),
    ];
    for (q, p) in uv.iter_mut().zip(&poles) {
        if let Some(p) = p {
            *q = p.uv;
        }
    }
    let normal = |p: &Option<PoleLimit>, su: Vec3, sv: Vec3| match p {
        Some(p) => Some(p.normal),
        None => su.cross(sv).normalized().map(Vec3::from),
    };
    let (na, nb) = (normal(&poles[0], au, av)?, normal(&poles[1], bu, bv)?);
    let cross = na.cross(nb);
    // The direction the normals' line must keep to: the chord's where one is given.
    let toward = chord.and_then(Vec3::normalized).map_or(n, Vec3::from);
    let near = cross.dot(cross) < NEAR_PARALLEL;
    // Inside a crossing strip the normals' line is no finer a guide than the strip's width:
    // the end takes the branch's own derivative, as where the normals are parallel.
    // The end's reach to the crossing on a branch through a crossing strip: the strip's
    // half-width at its own distances to the walls ([`crossing_reach`]), read once for both
    // the test and the end's residual.
    let reach = if strip {
        crossing_reach(surfaces, uv, n, strip_gap(m, uv, surfaces).1)
    } else {
        None
    };
    // Inside a span the certificate proved against the walls the end is in the strip
    // whatever its reach (PF3776, ruling 12-13).
    let in_strip = walls || reach.is_some_and(|w| w > tol);
    // The normals' line, where it has a direction and keeps to the branch within the pin's
    // span turn; beside a tangent node it is rounding and turns off the branch. Under
    // `pin`, not where the normals are within the pin's near-tangent angle
    // ([`PIN_NEAR_TANGENT`], row PF4442, an scx rule, not the pin's: fn docs, PF4505): there the
    // crossing's direction is the gap over the angle, and the line swings by tenths of a
    // radian from one end to the next (20980#8: `0.3` rad within `5e-6` mm, a curve radius
    // under the check's).
    let near_tangent = pin && na.dot(nb).abs() >= scx_num::fmath::cos(PIN_NEAR_TANGENT);
    let normals = (cross.dot(cross) > SAMPLED_PARALLEL && !near_tangent)
        .then(|| au.cross(av).cross(bu.cross(bv)).normalized())
        .flatten()
        .map(Vec3::from)
        .filter(|c| c.dot(toward).abs() >= scx_num::fmath::cos(PIN_SPAN_TURN));
    // A point of the contact solve is no crossing, whatever the normals' angle: its gap is
    // computed, not proved, and it owes the contact's proof; so does the guide's point taken
    // by the pin's measure.
    let tangent = touch.is_some() || normals.is_none() || guided;
    let along = if let Some(c) = normals.filter(|_| !in_strip) {
        c
    } else if let Some(c) = touch
        .map(|t| t.along)
        .filter(|c| c.dot(toward).abs() >= scx_num::fmath::cos(PIN_SPAN_TURN))
    {
        c
    } else {
        let d = chord.unwrap_or_else(|| v3(e.space.d1));
        Vec3::from((d - na * d.dot(na)).normalized()?)
    };
    let speed = v3(e.space.d1).length();
    let t = if along.dot(toward) < 0.0 {
        -along
    } else {
        along
    } * speed;
    let velocity = |su: Vec3, sv: Vec3| {
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        let (ru, rv) = (su.dot(t), sv.dot(t));
        (det > 0.0 && det.is_finite()).then(|| [(c * ru - b * rv) / det, (a * rv - b * ru) / det])
    };
    Some(Ends3 {
        t: e.t,
        space: Jet {
            at: [m.x, m.y, m.z],
            d1: [t.x, t.y, t.z],
        },
        uv: (
            Jet {
                at: uv[0].to_array(),
                d1: poles[0]
                    .as_ref()
                    .map_or_else(|| velocity(au, av), |p| p.velocity(t))?,
            },
            Jet {
                at: uv[1].to_array(),
                d1: poles[1]
                    .as_ref()
                    .map_or_else(|| velocity(bu, bv), |p| p.velocity(t))?,
            },
        ),
        tangent,
        near,
        strip: in_strip,
        // On a branch through a crossing strip the end stands from the crossing by up to
        // its reach, not by its distance to the walls (wedge-review-1 item 2): its residual
        // is the larger, and none where the reach is not proved.
        residual: if strip {
            reach.map(|w| w.max(residual))
        } else {
            Some(residual)
        },
    })
}

/// An end on a pole of a surface: the point's parameters there in the limit along the
/// branch, as the pin's `StepBackFromSingularity` takes them (the singular parameter by
/// `pole_singular_parameter`, `FindDegenParamForDirection`), here at the limit itself rather
/// than a step back: the parameter along the collapsed iso line whose crossing iso line
/// leaves the pole along the branch, the surface's limit normal there, and the partial
/// across the pole at that parameter, the one that does not vanish.
pub(super) struct PoleLimit {
    /// The point's parameters, the singular one replaced by the limit's.
    pub(super) uv: Point2,
    /// The limit normal.
    pub(super) normal: Vec3,
    /// Which parameter is singular (runs along the collapsed iso line).
    singular: ParamAxis,
    /// The partial across the pole, along the other parameter.
    pub(super) across: Vec3,
}

impl PoleLimit {
    /// The limit at `uv` of `s` where `uv` lies on one of its poles and a branch leaves it
    /// along `leaving`; `None` off a pole, on a kind of pole not read here (a cone's apex,
    /// a torus's or a procedural surface's), or where the limit cannot be taken.
    pub(super) fn of(s: &Surface, uv: Point2, leaving: Vec3) -> Option<Self> {
        let d = Vec3::from(leaving.normalized()?);
        match s {
            Surface::Sphere(k) => {
                let pole = k.poles().into_iter().find(|p| p.v == uv.y)?;
                let at = |u: f64| Point2::new(u, pole.v);
                let across = |q: Point2| s.jet::<1>(q, [Approach::Above; 2]).get(0, 1);
                // The meridian leaving the pole along `d` is the one through the point the
                // tangent `d` points at: a surface of revolution's nearest point keeps the
                // azimuth. The partial across the pole sets the scale.
                let scale = across(uv)?.length();
                let foot = k.invert(pole.point + d * scale, None);
                let u = foot.foot().at.x;
                // The period's image nearest the point's own parameter (its side of the seam).
                let u = u + (uv.x - u).round();
                let q = at(u);
                Some(Self {
                    uv: q,
                    normal: Vec3::from(k.normal(q)),
                    singular: ParamAxis::U,
                    across: across(q)?,
                })
            }
            Surface::Nurbs(n) => {
                let dom = n.domain();
                let (lo, hi) = (dom.min(), dom.max());
                let side = Boundary::ALL.into_iter().find(|&b| {
                    let on = match b {
                        Boundary::UMin => uv.x == lo.x,
                        Boundary::UMax => uv.x == hi.x,
                        Boundary::VMin => uv.y == lo.y,
                        Boundary::VMax => uv.y == hi.y,
                    };
                    on && n.boundary_collapsed(b, 0.0).unwrap_or(false)
                })?;
                let (singular, near, into) = match side {
                    Boundary::UMin => (ParamAxis::V, uv.y, [1.0, 0.0]),
                    Boundary::UMax => (ParamAxis::V, uv.y, [-1.0, 0.0]),
                    Boundary::VMin => (ParamAxis::U, uv.x, [0.0, 1.0]),
                    Boundary::VMax => (ParamAxis::U, uv.x, [0.0, -1.0]),
                };
                let param = n
                    .pole_param_toward(side, [d.x, d.y, d.z], near, 0.0)
                    .ok()?
                    .param;
                let q = match singular {
                    ParamAxis::U => Point2::new(param, uv.y),
                    ParamAxis::V => Point2::new(uv.x, param),
                };
                let normal = n.pole_normal([q.x, q.y], into, 0.0).ok()?.normal;
                let toward = |x: f64| {
                    if x < 0.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let jet = s.jet::<1>(q, [toward(into[0]), toward(into[1])]);
                let across = match singular {
                    ParamAxis::U => jet.get(0, 1)?,
                    ParamAxis::V => jet.get(1, 0)?,
                };
                Some(Self {
                    uv: q,
                    normal: Vec3::new(normal[0], normal[1], normal[2]),
                    singular,
                    across,
                })
            }
            _ => None,
        }
    }

    /// The uv velocity that gives the 3D velocity `t` at the pole: along the parameter
    /// across it only (the singular one stays at the limit's).
    pub(super) fn velocity(&self, t: Vec3) -> Option<[f64; 2]> {
        let a = self.across.dot(self.across);
        let r = t.dot(self.across) / a;
        (a > 0.0 && r.is_finite()).then_some(match self.singular {
            ParamAxis::U => [0.0, r],
            ParamAxis::V => [r, 0.0],
        })
    }
}

/// A point where two surfaces touch, as [`touching`] places it.
struct Touching {
    /// The middle of the two surface points.
    at: Point3,
    uv: [Point2; 2],
    /// Each surface's first partials there.
    d1: [(Vec3, Vec3); 2],
    /// The unit direction of the line of contact.
    along: Vec3,
}

/// The surfaces' contact on the plane through `x0` across `n`, from `uv`: Newton on
/// `S_A - S_B` along `n` and along `e` (across the branch in the first surface), the middle
/// of the two points on the plane, and the unit normals' parts along `e` equal. On that
/// plane the two sections then have parallel tangents and their points are nearest each
/// other, a simple root wherever their curvatures differ, where the crossing [`onto`] solves
/// is a double one (the surfaces touch along a whole branch, research 88 `PF692`). The line of
/// contact's direction is the root's derivative as the plane moves. `None` where it does not
/// settle in [`ONTO_STEPS`] steps or the two points are farther apart than a sixteenth of `tol`
/// ([`onto`]'s bar): the surfaces then do not touch there.
fn touching(
    x0: Point3,
    n: Vec3,
    mut uv: [Point2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
) -> Option<Touching> {
    let mut frame: Option<(Vec3, f64)> = None;
    let mut within_bar = None;
    for _ in 0..ONTO_STEPS {
        let [a, b] = [turn(surfaces[0], uv[0])?, turn(surfaces[1], uv[1])?];
        let (e, same) = if let Some(f) = frame {
            f
        } else {
            let f = (
                Vec3::from(a.n.cross(n).normalized()?),
                if a.n.dot(b.n) < 0.0 { -1.0 } else { 1.0 },
            );
            *frame.insert(f)
        };
        let (d, m) = (a.p - b.p, a.p + (b.p - a.p) * 0.5);
        let plane = (m - x0).dot(n);
        let j = [
            [a.su.dot(n), a.sv.dot(n), -b.su.dot(n), -b.sv.dot(n)],
            [a.su.dot(e), a.sv.dot(e), -b.su.dot(e), -b.sv.dot(e)],
            [
                0.5 * a.su.dot(n),
                0.5 * a.sv.dot(n),
                0.5 * b.su.dot(n),
                0.5 * b.sv.dot(n),
            ],
            [
                a.nu.dot(e),
                a.nv.dot(e),
                -same * b.nu.dot(e),
                -same * b.nv.dot(e),
            ],
        ];
        let off = (a.n - b.n * same).dot(e);
        let [du, dv, ds, dt] = solve4(&j, &[-d.dot(n), -d.dot(e), -plane, -off]).ok()?;
        // How far the step moves the two surface points.
        let moved = (a.su * du + a.sv * dv)
            .length()
            .max((b.su * ds + b.sv * dt).length());
        let on_bar = d.length() <= tol / 16.0 && plane.abs() <= tol / 16.0;
        let here = |j: &[[f64; 4]; 4]| {
            let [tu, tv, _, _] = solve4(j, &[0.0, 0.0, 1.0, 0.0]).ok()?;
            Some(Touching {
                at: m,
                uv,
                d1: [(a.su, a.sv), (b.su, b.sv)],
                along: Vec3::from((a.su * tu + a.sv * tv).normalized()?),
            })
        };
        if moved <= tol * CONTACT_STEP {
            return if on_bar { here(&j) } else { None };
        }
        // A point on both surfaces and the plane within the bar, as `onto`'s own Newton
        // settles one: where the contact is of a higher order than the solve's (the two
        // sections' curvatures equal there, rig 23057 tilted -1e-10 at the cylinder's rim),
        // the steps along the branch do not shrink, though each lands within the bar.
        if on_bar {
            within_bar = here(&j).or(within_bar);
        }
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
    }
    within_bar
}

/// The feet of `p` on the two surfaces beside `uv`, and its larger distance from them: Gauss
/// steps in each surface's own tangent plane, which settle at once for a point on it. `None`
/// where a surface has no tangent plane there.
fn feet(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2]) -> Option<([Point2; 2], f64)> {
    let foot = |s: &Surface, mut q: Point2| {
        for _ in 0..FOOT_STEPS {
            let t = turn(s, q)?;
            let (a, b, c) = (t.su.dot(t.su), t.su.dot(t.sv), t.sv.dot(t.sv));
            let (det, d) = (a * c - b * b, p - t.p);
            let (ru, rv) = (t.su.dot(d), t.sv.dot(d));
            q = Point2::new(q.x + (c * ru - b * rv) / det, q.y + (a * rv - b * ru) / det);
        }
        let off = s.point(q).distance(p);
        off.is_finite().then_some((q, off))
    };
    let ([a, b], [ua, ub]) = (surfaces, uv);
    let ((qa, da), (qb, db)) = (foot(a, ua)?, foot(b, ub)?);
    Some(([qa, qb], da.max(db)))
}

/// The Gauss steps [`feet`] takes: each squares the distance left for a point on the surface,
/// and the guide starts within microns of it.
const FOOT_STEPS: usize = 3;

/// The share of the tolerance a step of [`touching`] moves its points by when it has settled.
const CONTACT_STEP: f64 = 1e-3;

/// A surface's point, first partials, unit normal and the normal's partials.
pub(super) struct Turn {
    pub(super) p: Point3,
    pub(super) su: Vec3,
    pub(super) sv: Vec3,
    pub(super) n: Vec3,
    pub(super) nu: Vec3,
    pub(super) nv: Vec3,
}

/// `s` at `uv` to second order, or `None` where it has no normal there.
pub(super) fn turn(s: &Surface, uv: Point2) -> Option<Turn> {
    let j = s.jet::<2>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
    let c = su.cross(sv);
    let n = Vec3::from(c.normalized()?);
    let size = c.length();
    let of = |d: Vec3| (d - n * d.dot(n)) / size;
    Some(Turn {
        p: s.point(uv),
        su,
        sv,
        n,
        nu: of(suu.cross(sv) + su.cross(suv)),
        nv: of(suv.cross(sv) + su.cross(svv)),
    })
}

/// The most Newton steps [`onto`] takes.
const ONTO_STEPS: usize = 16;

/// The cubic Hermite span from `a` to `b` over a parameter step `h`, as Bezier points.
fn hermite<const D: usize>(a: &Jet<D>, b: &Jet<D>, h: f64) -> [[f64; D]; 4] {
    let off = |p: [f64; D], d: [f64; D], k: f64| {
        let mut o = p;
        for (x, v) in o.iter_mut().zip(d) {
            *x += v * k;
        }
        o
    };
    [
        a.at,
        off(a.at, a.d1, h / 3.0),
        off(b.at, b.d1, -h / 3.0),
        b.at,
    ]
}

/// The cubic Bezier `p` at `s` in `[0, 1]`.
fn bezier3<const D: usize>(p: &[[f64; D]; 4], s: f64) -> [f64; D] {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let mut out = [0.0; D];
    for (q, wi) in p.iter().zip(w) {
        for (o, x) in out.iter_mut().zip(q) {
            *o += wi * x;
        }
    }
    out
}

/// The derivative of the cubic Bezier `p` at `s` in `[0, 1]`, per unit of `s`.
fn bezier3_d1<const D: usize>(p: &[[f64; D]; 4], s: f64) -> [f64; D] {
    let r = 1.0 - s;
    let w = [
        -3.0 * r * r,
        3.0 * r * (r - 2.0 * s),
        3.0 * s * (2.0 * r - s),
        3.0 * s * s,
    ];
    let mut out = [0.0; D];
    for (q, wi) in p.iter().zip(w) {
        for (o, x) in out.iter_mut().zip(q) {
            *o += wi * x;
        }
    }
    out
}

/// The pin's march of Hermite spans (`sm_TraceCurve` with `TestSpanAccuracy`) over the
/// branch's parameter, with the branch as its predictor: each span a Hermite cubic of the
/// curve and its two pcurves through their ends solved onto the intersection ([`onto`]),
/// tested at [`SPAN_SAMPLES`] points (the pcurves' surface points within `tol` of each
/// other and of the curve's point, the pin's test, and the sample's first-order deviation
/// within `tol`, the test the whole is judged by), and halved at its middle parameter
/// where the test fails. The spans in order, and whether an end or a sample of one was
/// placed where the surfaces touch ([`Taken`]). Every span longer than `tol` also keeps the
/// pin's tangent turn, [`PIN_SPAN_TURN`] (PF3111); `None` where more than [`MAX_HERMITE_SPANS`]
/// are needed, a failing span's middle is not inside it, or an end does not solve; a budget
/// that runs out is the caller's exhaustion (an error), never `None` (row PF6291). The pin
/// passes a span shorter than `1/1500` of the interval untested; here every span is tested,
/// and the span count bounds the work instead.
///
/// With `strip` (the branch runs through a crossing strip, [`refit_keeping`]), a span both
/// of whose ends are in the strip (a kept strip span's end, or a point where the walls'
/// strip at `tol` is wider than `tol`, [`onto`]) has its samples judged by their
/// distance to both walls ([`strip_sample`], ruling 12-12 "PF3006 slice 2 aslant
/// regression", option (c)), not by the first-order solve, and is marked so the whole is
/// judged the same way: inside the strip the crossing that solve seeks is defined no finer
/// than the strip's width. The route is decided from the span's ends, before its samples.
#[allow(clippy::too_many_arguments)]
fn hermite_spans(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    contact: Contact,
    surfaces: [&Surface; 2],
    tol: f64,
    [lo, hi]: [f64; 2],
    fixed: [Option<f64>; 2],
    strip: bool,
    walled: &[[f64; 2]],
    pin: bool,
    hold: Option<f64>,
    shared: [bool; 2],
    knots: &FullKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<Span3>, bool)>, SsiError> {
    let uv_of = uv;
    // Inside the spans the certificate proved against the walls (PF3776, ruling 12-13): an
    // end there is in strip mode and a span wholly there is judged by its distance to both
    // walls, decided from the certificate, not from the solved point.
    let (met, lined) = by_lines(uv, [lo, hi], surfaces, knots, budget, stop)?;
    let lined = lined.then_some(knots);
    let in_walls = |t: f64| walled.iter().any(|&[l, h]| l <= t && t <= h);
    let covered = |a: f64, b: f64| walled.iter().any(|&[l, h]| l <= a && b <= h);
    // An end is in the strip where it is a kept strip span's (fixed) or the walls' strip is
    // wide there; read only on a branch through a crossing strip.
    let solved = |t: f64, side: Approach| {
        ends_at(curve, uv, t, side).and_then(|e| {
            onto(
                e,
                contact,
                surfaces,
                tol,
                None,
                side,
                [strip, in_walls(t)],
                pin,
                false,
                None,
                lined,
            )
        })
    };
    // An end of the branch at a node on a side both surfaces share ([`refit_keeping`]).
    let at_node = |t: f64| (shared[0] && t == lo) || (shared[1] && t == hi);
    // The branch's own ends take the guide's derivative from inside any speck span there
    // ([`inside_specks`], row `PF3473`).
    let solved_end = |t: f64, side: Approach| {
        let mut e = ends_at(curve, uv, t, side)?;
        let k = inside_specks(curve, t, side, tol);
        if k != t {
            let d = ends_at(curve, uv, k, side)?;
            e.space.d1 = d.space.d1;
            e.uv.0.d1 = d.uv.0.d1;
            e.uv.1.d1 = d.uv.1.d1;
        }
        onto(
            e,
            contact,
            surfaces,
            tol,
            None,
            side,
            [strip, in_walls(t)],
            pin,
            at_node(t),
            None,
            lined,
        )
    };
    // An end at a kept span ([`refit_keeping`]) is the traced point, not solved. Its residual
    // is its reach to the crossing: the strip's half-width there at twice the kept span's
    // proved bound (its distance to each wall), at least that bound; none where the reach is
    // not proved (wedge-review-1 item 2).
    let end_at = |t: f64, side: Approach, fixed: Option<f64>| {
        if let Some(bound) = fixed {
            ends_at(curve, uv, t, side).map(|e| {
                let [a, b] = [e.uv.0.at, e.uv.1.at].map(|[u, v]| Point2::new(u, v));
                let along = Vec3::new(e.space.d1[0], e.space.d1[1], e.space.d1[2]);
                Ends3 {
                    strip,
                    residual: crossing_reach(surfaces, [a, b], along, 2.0 * bound)
                        .map(|w| w.max(bound)),
                    ..e
                }
            })
        } else {
            solved_end(t, side)
        }
    };
    // An end of the branch at a tangent node (an end placed where the surfaces touch or
    // nearly do, or one whose span is within the tolerance, a piece inside the node's
    // group) takes its
    // direction from the span's chord instead of the guide's: the guide turns at the node
    // it was joined through, the normals' line there is rounding, and the chord tends to
    // the branch's own direction as the span halves. The imprint orders the edges leaving
    // the node by it.
    let at_chord = |e: &Ends3, side: Approach, from: &Ends3, to: &Ends3| {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let c = v(to.space.at) - v(from.space.at);
        ends_at(curve, uv, e.t, side).and_then(|f| {
            onto(
                f,
                contact,
                surfaces,
                tol,
                Some(c),
                side,
                [strip, in_walls(e.t)],
                pin,
                at_node(e.t),
                None,
                lined,
            )
        })
    };
    // Held before the span is tested, so what is tested is what is kept (row PF6984).
    let in_domain = |p: [[f64; 2]; 4], s: &Surface| {
        if hold.is_some() {
            p.map(|q| into_domains(q, s))
        } else {
            p
        }
    };
    let Some(mut last) = end_at(lo, Approach::Above, fixed[0]) else {
        return Ok(None);
    };
    let Some(end) = end_at(hi, Approach::Below, fixed[1]) else {
        return Ok(None);
    };
    // The span ends still ahead, the nearest last (the pin's stack). Where the branch passes a knot
    // line its net's first partials jump across, its image there turns a corner, however smooth the
    // surface and the branch are: a span ends on the line, and the next leaves it at the speed of the
    // net's next piece.
    // perf: two point solves for each such line passed.
    let solve = |t: f64, side: Approach, line: Line| {
        ends_at(curve, uv, t, side).and_then(|e| {
            let flags = [strip, in_walls(t)];
            onto(
                e,
                contact,
                surfaces,
                tol,
                None,
                side,
                flags,
                pin,
                false,
                Some(line),
                Some(knots),
            )
        })
    };
    let corners = corners(curve, uv, [lo, hi], &met, solve, budget, stop)?;
    let mut ahead = vec![end];
    // The corners still ahead, in order: a span is accepted up to each in turn.
    let mut to_come = corners.iter().peekable();
    ahead.extend(corners.iter().rev().map(|[arrives, _]| *arrives));
    let mut out = Vec::new();
    let mut touched = false;
    while let Some(&next) = ahead.last() {
        stop.check().map_err(|_| SsiError::Stopped)?;
        // A limit that cannot pay for the next span is the call's exhaustion, never a branch
        // left unrefitted (row PF6291).
        budget.charge(1)?;
        // A span is short where the guide between its ends stays within `tol` of one, not
        // where its ends alone are: a closed branch's two ends are one point, and the chord
        // between them is rounding with no direction, which turned the refit's end
        // derivatives against the branch (PF2717: a needle's wall met by a curved sheet, a
        // loop from its seam node round to it, refitted with a hook at each end).
        let short = |a: &Ends3, b: &Ends3| {
            let v = |x: [f64; 3]| Vec3::new(x[0], x[1], x[2]);
            (v(a.space.at) - v(b.space.at)).length() <= tol
                && guide_within(curve, a.t, b.t, a.space.at, tol)
        };
        // A chord across the surfaces' common normal (a span of a contact line too long
        // for its chord to lie in the tangent plane) gives no direction: the span is halved.
        let mut chordless = false;
        if last.t == lo && fixed[0].is_none() && (last.near || last.tangent || short(&last, &next))
        {
            match at_chord(&last, Approach::Above, &last, &next) {
                Some(e) => last = e,
                None => chordless = true,
            }
        }
        if !chordless
            && next.t == hi
            && fixed[1].is_none()
            && (next.near || next.tangent || short(&next, &last))
        {
            match at_chord(&next, Approach::Below, &last, &next) {
                Some(e) => {
                    if let Some(top) = ahead.last_mut() {
                        *top = e;
                    }
                }
                None => chordless = true,
            }
        }
        let Some(&next) = ahead.last() else { break };
        let h = next.t - last.t;
        let mut span = Span3 {
            from: last.t,
            to: next.t,
            space: hermite(&last.space, &next.space, h),
            uv: (
                in_domain(hermite(&last.uv.0, &next.uv.0, h), surfaces[0]),
                in_domain(hermite(&last.uv.1, &next.uv.1, h), surfaces[1]),
            ),
            strip: last.strip && next.strip,
            walls: covered(last.t, next.t),
            residual: [last.residual, next.residual],
            pin_measure: pin && last.tangent && next.tangent,
            past: None,
        };
        // An end the hold leaves past the bar ([`refit_keeping`], `held`; row PF8770): the span is
        // judged as solved by the bar and as held by the hold's own.
        let past = hold.filter(|&most| {
            most > tol
                && !(span.walls || span.strip || span.pin_measure)
                && [last, next].iter().any(|e| held_off(e, surfaces) > tol)
        });
        let solved_uv = (
            hermite(&last.uv.0, &next.uv.0, h),
            hermite(&last.uv.1, &next.uv.1, h),
        );
        // The pin's test (the surface points within `tol` of each other and of the curve's
        // point) and the first-order solve [`sampled_deviation`] judges the whole by: a span
        // the pin's test alone passes could fail the whole (row `PT16b`), so it is halved, as
        // is one with a sample the solve cannot place.
        let mut tangent = last.tangent || next.tangent;
        let mut as_solved = 0.0_f64;
        let judged = if past.is_some() { solved_uv } else { span.uv };
        let at = |uv: &([[f64; 2]; 4], [[f64; 2]; 4]), s: f64| {
            let ([ua, va], [ub, vb]) = (bezier3(&uv.0, s), bezier3(&uv.1, s));
            [Point2::new(ua, va), Point2::new(ub, vb)]
        };
        let feet = |s: f64| at(&judged, s);
        // perf: the samples again in each piece of a wall the span passes into (row PF8424).
        let pieces = pieces_passed([0.0, 1.0], feet, surfaces, tol);
        let told = pieces.is_some();
        let mut inner = (pieces.into_iter().flatten())
            .flat_map(|w| (1..SPAN_POINTS - 1).map(move |i| span_point(w, i)));
        let within = told
            && inner.all(|s| {
                let [x, y, z] = bezier3(&span.space, s);
                let uv = feet(s);
                let apart = surfaces[0].point(uv[0]).distance(surfaces[1].point(uv[1]));
                let p = Point3::new(x, y, z);
                if off_guide((curve, uv_of), last.t + h * s, (p, uv), surfaces, tol) {
                    return false;
                }
                if span.walls {
                    return walls_sample(p, uv, surfaces, tol).is_some_and(|d| {
                        tangent |= d.tangent;
                        true
                    });
                }
                if span.strip {
                    let [dx, dy, dz] = bezier3_d1(&span.space, s);
                    let ends = [
                        (last.space.at, last.residual),
                        (next.space.at, next.residual),
                    ]
                    .map(|([x, y, z], r)| (Point3::new(x, y, z), r));
                    return strip_sample(p, uv, Vec3::new(dx, dy, dz), surfaces, tol, ends)
                        .is_some_and(|d| {
                            tangent |= d.tangent;
                            true
                        });
                }
                if span.pin_measure {
                    tangent = true;
                    return pin_sample(p, uv, surfaces) <= tol;
                }
                apart <= tol
                    && sample_deviation(p, uv, surfaces).is_some_and(|d| {
                        tangent |= d.tangent;
                        as_solved = as_solved.max(d.dev);
                        d.dev <= tol
                    })
            });
        // the held images by what will be recorded of them ([`span_record`])
        let within = within
            && past.is_none_or(|most| {
                let held = |s: f64| at(&span.uv, s);
                pieces_passed([0.0, 1.0], held, surfaces, tol).is_some_and(|w| {
                    w.into_iter().all(|w| {
                        let mut read = [[0.0_f64; SPAN_POINTS]; 3];
                        let [ra, rb, rab] = &mut read;
                        for (i, ((a, b), ab)) in ra.iter_mut().zip(rb).zip(rab).enumerate() {
                            let s = span_point(w, i);
                            let p = Point3::from(bezier3(&span.space, s));
                            let [ua, ub] = held(s);
                            let (qa, qb) = (surfaces[0].point(ua), surfaces[1].point(ub));
                            (*a, *b, *ab) = (qa.distance(p), qb.distance(p), qa.distance(qb));
                        }
                        // a reading that is no number passes nothing
                        read.iter()
                            .all(|c| c.iter().all(|d| d.is_finite()) && record(c) <= most)
                    })
                })
            });
        // The readings' sag is at most a quarter of the largest ([`deviation_except`]).
        span.past = past.map(|_| 1.25 * as_solved);
        // The pin's tangent turn (its first test of a span, on every span: PF3111), on a span
        // longer than the tolerance: a span whose ends' tangents turn past
        // [`PIN_SPAN_TURN`] is halved even where the samples pass, as the pin halves it (on a
        // small crossing circle the samples alone pass spans of 22.5 degrees). A shorter span
        // within the measure is within the tolerance whatever its ends' turn.
        // perf: more spans where the branch bends (PF3111 slow-down, measured in 88).
        let turned = || {
            let [a, b] = [last.space.d1, next.space.d1].map(|d| Vec3::new(d[0], d[1], d[2]));
            let [p, q] = [last.space.at, next.space.at].map(|d| Vec3::new(d[0], d[1], d[2]));
            (q - p).length() > tol
                && a.normalized().zip(b.normalized()).is_none_or(|(a, b)| {
                    Vec3::from(a).dot(Vec3::from(b)) < scx_num::fmath::cos(PIN_SPAN_TURN)
                })
        };
        if !chordless && within && !turned() {
            touched |= tangent;
            out.push(span);
            let corner = to_come.next_if(|[arrives, _]| arrives.t == next.t);
            last = corner.map_or(next, |[_, leaves]| *leaves);
            ahead.pop();
            continue;
        }
        let mid = last.t + h / 2.0;
        if out.len() + ahead.len() >= MAX_HERMITE_SPANS || mid <= last.t || mid >= next.t {
            return Ok(None);
        }
        let Some(m) = solved(mid, Approach::Above) else {
            return Ok(None);
        };
        ahead.push(m);
    }
    Ok(Some((out, touched)))
}

/// Whether the sample `at` of a span re-traced from `guide` (the point and its feet on the
/// walls), at the guide's parameter `t`, is on another curve of the intersection than the guide
/// (row PF8424): farther than `tol` from the guide's point there, the walls crossing the other
/// way round. A line that lies beside another and leaves it for a stretch shorter than the span
/// has the other's points under the span there, and they are on both walls. Not read where the
/// walls touch at either.
fn off_guide(
    (curve, uv): (&NurbsCurve<3>, [&NurbsCurve<2>; 2]),
    t: f64,
    (p, feet): (Point3, [Point2; 2]),
    surfaces: [&Surface; 2],
    tol: f64,
) -> bool {
    let Some(g) = ends_at(curve, uv, t, Approach::Above) else {
        return false;
    };
    let [x, y, z] = g.space.at;
    if p.distance(Point3::new(x, y, z)) <= tol {
        return false;
    }
    let [[ua, va], [ub, vb]] = [g.uv.0.at, g.uv.1.at];
    let round = |feet: [Point2; 2]| {
        let ([wa, wb], [ua, ub]) = (surfaces, feet);
        let na = wa.normal(ua, [Approach::Above; 2]);
        let nb = wb.normal(ub, [Approach::Above; 2]);
        let along = Vec3::from(na?).cross(Vec3::from(nb?));
        (along.dot(along) > SAMPLED_PARALLEL).then_some(along)
    };
    let guide = round([Point2::new(ua, va), Point2::new(ub, vb)]);
    guide.zip(round(feet)).is_some_and(|(g, s)| g.dot(s) < 0.0)
}

/// Where the guide's derivative at its end `t` is read (`side` [`Approach::Above`] at its
/// start, [`Approach::Below`] at its end): past every knot span at that end whose control
/// points lie within `tol` of the end point ([`guide_within`]), at the knot where the guide
/// leaves them (`t` itself where there is none). Such a span is a speck the march closed on
/// the end node with (row `PF3473`: a step of 6.4e-12 onto the node at coordinates of 1e5,
/// its points a rounding apart): its derivative is that rounding over its length (9.6 times
/// the branch's speed there), and a Hermite span ending on it overshot the end and came back
/// along the crossing, a fold every sample still finds on both surfaces. Inside the speck
/// the guide is within `tol` of the end, so the derivative where it leaves it is the
/// branch's own at the end, to the bar the refit is held to. `t` where no inner knot of the
/// guide is within `tol` of the end point.
fn inside_specks(curve: &NurbsCurve<3>, t: f64, side: Approach, tol: f64) -> f64 {
    let Ok(p) = curve.point(t, side) else {
        return t;
    };
    let (d, kv) = (curve.domain(), curve.knot_vector());
    let knots = curve.knots();
    let mut k = t;
    loop {
        let Ok(i) = kv.span(k, side) else {
            return k;
        };
        // the span's other knot, inside the domain
        let next = match side {
            Approach::Below => knots.get(i).copied(),
            Approach::Above => knots.get(i + 1).copied(),
        };
        let Some(next) = next.filter(|x| *x > d.min() && *x < d.max() && *x != k) else {
            return k;
        };
        if !guide_within(curve, next, k, p, tol) {
            return k;
        }
        k = next;
    }
}

/// Whether `curve` between the parameters `a` and `b` stays within `tol` of `p`: every
/// control point of the knot spans covering them does, and the curve there lies in their
/// hull (its weights positive). One pass over those points; `false` where a parameter is
/// not finite.
fn guide_within(curve: &NurbsCurve<3>, a: f64, b: f64, p: [f64; 3], tol: f64) -> bool {
    let kv = curve.knot_vector();
    let (lo, hi) = (a.min(b), a.max(b));
    let (Ok(first), Ok(last)) = (kv.span(lo, Approach::Above), kv.span(hi, Approach::Below)) else {
        return false;
    };
    let q = Point3::new(p[0], p[1], p[2]);
    curve
        .points()
        .get(first.saturating_sub(curve.degree())..=last)
        .is_some_and(|pts| {
            pts.iter()
                .all(|c| Point3::new(c[0], c[1], c[2]).distance(q) <= tol)
        })
}

/// The C1 cubic through the spans' Bezier points that `pick` takes, each span between its
/// own two knots (each inner break a triple knot), on the branch's parameter.
fn chain<const D: usize>(
    spans: &[Span3],
    pick: impl Fn(&Span3) -> [[f64; D]; 4],
) -> Option<NurbsCurve<D>> {
    let (first, rest) = spans.split_first()?;
    let mut knots = vec![first.from; 4];
    let mut points = pick(first).to_vec();
    for s in rest {
        knots.extend([s.from; 3]);
        points.extend(pick(s).into_iter().skip(1));
    }
    let last = rest.last().unwrap_or(first);
    knots.extend([last.to; 4]);
    let kv = KnotVector::new(3, knots).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// How many points of each span the sampled span test checks: the pin's `NUM_TEST_POINTS`.
pub const SPAN_SAMPLES: u32 = 5;

/// Normals closer to parallel than this (the squared sine of their angle) leave the
/// sampled span test no plane pair to solve: the surfaces touch there, and the sample is
/// judged by the pin's measure alone ([`Taken`], `Owed::TangentContact`).
const SAMPLED_PARALLEL: f64 = 1e-12;

/// The pin's sampled span test (`intersect::surface_intersector::test_span_accuracy`,
/// ported for BO40): on each knot span of `curve`, [`SPAN_SAMPLES`] interior points, each
/// the curve's point `p` and each pcurve's point `S_i(uv_i(t))` on its surface. The
/// intersection near `p` is solved to first order on the plane across the curve (the two
/// tangent planes at the surface points and the plane through `p` across `n_a x n_b`, as
/// the pin's local point solve does by Newton); the deviation at the sample is the largest
/// of `p`'s distance from that point and from both surface points. The branch's deviation,
/// where every sample is within `tol`; `None` where one is not, where a pcurve is not on
/// the curve's parameter. Where the normals are parallel (a tangent contact the solve
/// cannot place) the sample is the pin's measure alone, and the result owes
/// `Owed::TangentContact` ([`Taken`]). A sampled test, not a bound: the result is Sampled.
pub fn sampled_deviation(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
) -> Option<Taken> {
    deviation_except(curve, pcurves, surfaces, tol, &[], &[], &[], &[], &[])
}

/// [`sampled_deviation`] on every knot span but those `skip` names (each its two knots):
/// the spans [`refit_keeping`] keeps, whose bound is proved. A skipped span is read only for
/// whether the surfaces touch on it ([`touches`], at its samples and its ends): the result
/// then owes `Owed::TangentContact` as a sampled span's would. A span `walled` names (each
/// its two knots: re-traced inside a crossing strip, [`hermite_spans`]) has its samples
/// judged by both walls ([`strip_sample`]), and its deviation is theirs. A span `by_walls`
/// names (re-traced inside spans the certificate proved against the walls) has its samples
/// judged by their distance to both walls alone ([`walls_sample`]). A span `by_pin` names
/// (re-traced between two ends where the surfaces touch or nearly do, [`Span3::pin_measure`])
/// has its samples judged by the pin's measure alone ([`pin_sample`]), and owes the tangent
/// proof. A span `past` names (with an end the hold leaves past `tol`, [`Span3::past`]) was judged
/// as solved, and is recorded within what it read so and what its held images read here.
///
/// The samples admit a span against `tol`; what is recorded of it is read apart ([`Taken::dev`],
/// row PF7070). That is at most 1.25 times the largest reading, second differences of readings in
/// `[0, m]` being at most `2 m`: `1.25 tol` where every reading is within `tol`. The samples do not
/// ask that of all of them: where the surfaces cross at an angle a sample does not read the two
/// images' distance from each other, which can pass `tol` with both images within it, and no
/// sample reads the span's ends. An image recorded past twice `tol` (the zone, where the bar is
/// half of it) is `None`, never a large number.
/// An end's distance to the crossing is not read: beside a touch it is the gap over the normals'
/// angle, no accuracy of the curve.
// perf: row PF7070: seven more readings of both images a span, once a refit (no normals).
#[allow(clippy::too_many_arguments)]
fn deviation_except(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    skip: &[[f64; 2]],
    walled: &[([f64; 2], [Option<f64>; 2])],
    by_walls: &[[f64; 2]],
    by_pin: &[[f64; 2]],
    past: &[([f64; 2], f64)],
) -> Option<Taken> {
    let d = curve.domain();
    if pcurves
        .iter()
        .any(|p| !matches!(p.domain(), ParamDomain::Bounded(pd) if pd == d))
    {
        return None;
    }
    let mut breaks: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| k >= d.min() && k <= d.max())
        .collect();
    breaks.dedup();
    let mut worst = 0.0_f64;
    let mut tangent = false;
    let feet = |t: f64| [pcurves[0].point(t), pcurves[1].point(t)];
    for w in breaks.windows(2) {
        let &[k0, k1] = w else { continue };
        if skip.contains(&[k0, k1]) {
            // A kept span's bound is proved and its samples are not judged; but where the
            // surfaces touch on it (its ends included: a strip span runs up to the touch
            // node) its record owes the tangent proof all the same, as a sampled span's
            // does. Read by the caller's net shift, which divides by the faces' angle
            // except at a contact (ruling 12-12 after wedge-open-10 (a)).
            for i in 0..SPAN_POINTS {
                let t = span_point([k0, k1], i);
                tangent |= touches([pcurves[0].point(t), pcurves[1].point(t)], surfaces)?;
            }
            continue;
        }
        // perf: read again in each piece of a wall the span passes into (row PF8424).
        let read = pieces_passed([k0, k1], feet, surfaces, tol)?;
        if let Some((_, dev)) = past.iter().find(|(k, _)| *k == [k0, k1]) {
            for &w in &read {
                let held = span_record(curve, pcurves, surfaces, w, &[], tol)?;
                worst = worst.max(held).max(*dev);
            }
            continue;
        }
        if by_walls.contains(&[k0, k1]) {
            for &[a, b] in &read {
                let mut devs = [0.0_f64; SPAN_SAMPLES as usize];
                for (i, at) in (1..).zip(&mut devs) {
                    let t = span_point([a, b], i);
                    let uv = feet(t);
                    let [x, y, z] = curve.point(t, Approach::Above).ok()?;
                    let dev = walls_sample(Point3::new(x, y, z), uv, surfaces, tol)?;
                    *at = dev.dev;
                    tangent |= dev.tangent;
                }
                worst = worst.max(span_record(curve, pcurves, surfaces, [a, b], &devs, tol)?);
            }
            continue;
        }
        if by_pin.contains(&[k0, k1]) {
            tangent = true;
            for &[a, b] in &read {
                let mut devs = [0.0_f64; SPAN_SAMPLES as usize];
                for (i, at) in (1..).zip(&mut devs) {
                    let t = span_point([a, b], i);
                    let uv = feet(t);
                    let [x, y, z] = curve.point(t, Approach::Above).ok()?;
                    let dev = pin_sample(Point3::new(x, y, z), uv, surfaces);
                    if dev.is_nan() || dev > tol {
                        return None;
                    }
                    *at = dev;
                }
                worst = worst.max(span_record(curve, pcurves, surfaces, [a, b], &devs, tol)?);
            }
            continue;
        }
        let walls = walled.iter().find(|(k, _)| *k == [k0, k1]);
        let in_strip = walls.is_some();
        let ends = if let Some((_, [ra, rb])) = walls {
            let [a, b] = [k0, k1].map(|k| curve.point(k, Approach::Above));
            let (Ok([ax, ay, az]), Ok([bx, by, bz])) = (a, b) else {
                return None;
            };
            [
                (Point3::new(ax, ay, az), *ra),
                (Point3::new(bx, by, bz), *rb),
            ]
        } else {
            [(Point3::ORIGIN, None); 2]
        };
        for &[a, b] in &read {
            let mut devs = [0.0_f64; SPAN_SAMPLES as usize];
            for (i, at) in (1..).zip(&mut devs) {
                let t = span_point([a, b], i);
                let uv = feet(t);
                let dev = if in_strip {
                    let [[x, y, z], [dx, dy, dz]] = curve.derivs::<2>(t, Approach::Above).ok()?;
                    strip_sample(
                        Point3::new(x, y, z),
                        uv,
                        Vec3::new(dx, dy, dz),
                        surfaces,
                        tol,
                        ends,
                    )?
                } else {
                    let [x, y, z] = curve.point(t, Approach::Above).ok()?;
                    let dev = sample_deviation(Point3::new(x, y, z), uv, surfaces)?;
                    if dev.dev > tol {
                        return None;
                    }
                    dev
                };
                *at = dev.dev;
                tangent |= dev.tangent;
            }
            worst = worst.max(span_record(curve, pcurves, surfaces, [a, b], &devs, tol)?);
        }
    }
    Some(if tangent {
        Taken {
            dev: worst,
            owed: Owed::TangentContact,
            past: !past.is_empty(),
        }
    } else {
        Taken {
            dev: worst,
            owed: Owed::TracedSpan,
            past: !past.is_empty(),
        }
    })
}

/// What a sampled span is recorded within ([`Taken::dev`], row PF7070), from its samples'
/// deviations `devs` and its images read at its ends too. `None` where an image reads past twice
/// `tol`, or a point does not evaluate.
fn span_record(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    span: [f64; 2],
    devs: &[f64],
    tol: f64,
) -> Option<f64> {
    let read = images(curve, pcurves, surfaces, span)?;
    let on = read.iter().fold(0.0_f64, |m, col| m.max(record(col)));
    (on <= 2.0 * tol).then(|| on.max(record(devs)))
}

/// Whether an end of a branch with ends `ends` is one of `nodes` where the surfaces touch
/// (their normals parallel, [`SAMPLED_PARALLEL`], as the samples read it): the end a refit
/// cannot place, the crossing solve there being a double root. Sampled, as the samples' own
/// reading is; `false` where a normal is undefined.
#[must_use]
pub fn ends_at_touch(ends: &Ends, nodes: &[Node], surfaces: [&Surface; 2]) -> bool {
    let Ends::Open { start, end } = *ends else {
        return false;
    };
    [start, end].iter().any(|e| match *e {
        End::Node(k) => nodes
            .get(k)
            .is_some_and(|n| touches(n.uv, surfaces) == Some(true)),
        End::Rim(_) => false,
    })
}

/// Which ends of a branch with ends `ends` (its start, its end) are a node on a side both
/// surfaces share ([`NodeKind::Stretch`]) where they touch ([`touches`]): the pin's junction of
/// a trace with such a side (`shared_boundary_end`). [`refit_keeping`] keeps such an end.
#[must_use]
pub fn shared_side_ends(ends: &Ends, nodes: &[Node], surfaces: [&Surface; 2]) -> [bool; 2] {
    let Ends::Open { start, end } = *ends else {
        return [false; 2];
    };
    [start, end].map(|e| match e {
        End::Node(k) => nodes
            .get(k)
            .is_some_and(|n| n.kind == NodeKind::Stretch && touches(n.uv, surfaces) == Some(true)),
        End::Rim(_) => false,
    })
}

/// Whether a branch whose pcurves are `pcurves` runs along a seam of one of its `surfaces`:
/// every one of nine samples of a pcurve lies within `within` (mm) of the surface's seam
/// in a direction where the domain's two sides (a periodic direction's base and a period on)
/// are one curve (each within `within` of the other at five stations). Read on the traced pcurves, before any re-trace (row PF5119).
///
/// The march's sampled arm re-traces a transversal branch as the pin's Hermite spans
/// (PF4809), moving the curve by up to the approximation tolerance, half the zone; a branch
/// lying within the zone of a seam along its whole length (a notch's wall `8.9e-6` beside a
/// torus's seam meridian, #25023 / pin #19261 at `d = 1e-6`) can then stand past the zone
/// and no longer read along the seam's edge, where Prove reads it so and the seam's stretch
/// stands for it. The pin reads that run at its intersection tolerance and grows the seam
/// edge's tolerance to it (`3.6e-5` in that case), which scx does not (D10).
///
/// perf: at most 2 x 2 x (5 + 9) surface points per branch, only under the sampled arm.
#[must_use]
pub fn runs_along_seam(pcurves: &[Curve2; 2], surfaces: [&Surface; 2], within: f64) -> bool {
    let near = |a: Point3, b: Point3| (a - b).length() <= within;
    // A direction's two sides: a bounded one's ends, a periodic one's base and a period on.
    let span = |d: &ParamDomain| match *d {
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        _ => None,
    };
    pcurves.iter().zip(surfaces).any(|(p, s)| {
        let ParamDomain::Bounded(t) = p.domain() else {
            return false;
        };
        let dom = s.domain();
        [(&dom.u, &dom.v), (&dom.v, &dom.u)]
            .into_iter()
            .enumerate()
            .any(|(axis, (across, other))| {
                let (Some(a), Some(o)) = (span(across), span(other)) else {
                    return false;
                };
                let at = |x: f64, w: f64| {
                    s.point(if axis == 0 {
                        Point2::new(x, w)
                    } else {
                        Point2::new(w, x)
                    })
                };
                let closes = (0..=4).all(|i| {
                    let w = o.min() + (o.max() - o.min()) * f64::from(i) / 4.0;
                    near(at(a.min(), w), at(a.max(), w))
                });
                closes
                    && (0..=8).all(|i| {
                        let q = p.point(t.min() + (t.max() - t.min()) * f64::from(i) / 8.0);
                        let w = if axis == 0 { q.y } else { q.x };
                        let on = s.point(q);
                        near(on, at(a.min(), w)) || near(on, at(a.max(), w))
                    })
            })
    })
}

/// `uv` held to the bounded directions of `surface`'s domain (a periodic or unbounded direction
/// is left as it is), as the pin clamps every point its march places or tests
/// (`SurfaceIntersector`'s `uv_domains[i].clamp_point`).
fn into_domains([u, v]: [f64; 2], surface: &Surface) -> [f64; 2] {
    let into = |d: &ParamDomain, x: f64| match *d {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => x.max(from),
        ParamDomain::AtMost { to, .. } => x.min(to),
        _ => x,
    };
    let dom = surface.domain();
    [into(&dom.u, u), into(&dom.v, v)]
}

/// The pcurves of a branch kept as traced ([`ends_at_touch`]) held to the bounded directions of
/// their `surfaces`' domains, and what the images of the spans that moved read. Each NURBS
/// pcurve's control points are clamped ([`into_domains`]): a traced end may stand past a rim by
/// the solve's rounding, and the curve lies in the convex hull of its control points, so it is
/// inside the domain.
///
/// `on` is what the branch's certificate states of each pcurve as traced, in mm. It says nothing
/// of a span the clamp moved, whose control point may have stood well past a side the curve only
/// grazes, so each such span is read again (row PF6984): each image's distance from `curve`
/// and the two images' distance from each other, at the span's [`SPAN_POINTS`] with the sag
/// between them ([`record`]). An image may stand off by the larger of `zone` and what was
/// stated of it, the two apart by the larger of `zone` and what was stated of both. The sag is
/// waived for a debt past the zone that was stated and is there ([`Channel::judged`]). The
/// curve's own distance from the intersection is not asked here.
///
/// All are read in a frame at the branch ([`Local::about`]), where a coordinate the clamp does
/// not touch adds no rounding. Each reading is known to what the move into it may have rounded
/// ([`Local::surface`], [`Local::curve_in`]), and every comparison is made at the worst of that;
/// nothing is allowed for rounding, so a branch far from the origin is judged as one beside it,
/// and an excess that cannot be told from rounding is refused; so is a branch with a surface
/// that has no such move.
///
/// The number is the largest reading, 0 where nothing moved: read by samples, not proved, as
/// the sampled arm's record is. `None`, for the caller to refuse the branch, where an image
/// stands farther off, a point or its distance is not finite, or a clamped pcurve cannot be
/// built.
#[must_use]
pub fn held_as_traced(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    on: [f64; 2],
    surfaces: [&Surface; 2],
    zone: f64,
) -> Option<([Curve2; 2], f64)> {
    let mut held = pcurves.clone();
    for (p, s) in held.iter_mut().zip(surfaces) {
        let Curve2::Nurbs(n) = p else { continue };
        let points: Vec<[f64; 2]> = n.points().iter().map(|&q| into_domains(q, s)).collect();
        if points.as_slice() == n.points() {
            continue;
        }
        let weights = n.weights().map(<[f64]>::to_vec);
        let c = NurbsCurve::new(n.knot_vector().clone(), points, weights).ok()?;
        *p = Curve2::Nurbs(Arc::new(c));
    }
    let mut most = 0.0_f64;
    if held == *pcurves {
        return Some((held, most));
    }
    let [ona, onb] = on;
    let stated = [ona, onb, ona + onb];
    let first = Point3::from(*curve.points().first()?);
    let (lo, hi) = curve.points().iter().fold((first, first), |(l, h), &p| {
        let p = Point3::from(p);
        (
            Point3::new(l.x.min(p.x), l.y.min(p.y), l.z.min(p.z)),
            Point3::new(h.x.max(p.x), h.y.max(p.y), h.z.max(p.z)),
        )
    });
    let hull = Extent3d::from_corners(lo, hi)?;
    // the curve and the surfaces, and what the move may have rounded of each
    let here = match Local::about(hull) {
        Some(l) => {
            let [sa, sb] = surfaces;
            let ((c, oc), (sa, oa), (sb, ob)) =
                (l.curve_in(curve)?, l.surface(sa)?, l.surface(sb)?);
            Some((c, sa, sb, [oa + oc, ob + oc, oa + ob]))
        }
        None => None,
    };
    let (curve, surfaces, slack) =
        here.as_ref()
            .map_or((curve, surfaces, [0.0; 3]), |(c, sa, sb, off)| {
                let up = |x: f64| if x > 0.0 { round_up(x) } else { x };
                (c, [sa, sb], off.map(up))
            });
    let breaks: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let same: [[bool; 2]; SPAN_POINTS] = core::array::from_fn(|i| {
            let t = span_point([a, b], i);
            let ([ha, hb], [pa, pb]) = (&held, pcurves);
            [ha.point(t) == pa.point(t), hb.point(t) == pb.point(t)]
        });
        if same == [[true; 2]; SPAN_POINTS] {
            continue;
        }
        // as held and as traced
        let [now_a, now_b, now_ab] = images(curve, &held, surfaces, [a, b])?;
        let [was_a, was_b, was_ab] = images(curve, pcurves, surfaces, [a, b])?;
        let [sa, sb, sab] = slack;
        let read = [
            (now_a, was_a, same.map(|[a, _]| a), sa),
            (now_b, was_b, same.map(|[_, b]| b), sb),
            (now_ab, was_ab, same.map(|[a, b]| a && b), sab),
        ];
        for ((now, before, same, slack), stated) in read.into_iter().zip(stated) {
            let channel = Channel {
                now,
                before,
                same,
                slack,
            };
            most = most.max(channel.judged(stated, zone)?);
        }
    }
    Some((held, most))
}

/// One distance read along a span [`held_as_traced`] holds to the domain, at its
/// [`SPAN_POINTS`].
#[derive(Clone, Copy, Debug)]
struct Channel {
    /// The readings of the images as held.
    now: [f64; SPAN_POINTS],
    /// The readings of the images as traced.
    before: [f64; SPAN_POINTS],
    /// Where both read the same points of the surfaces, so the two distances are one number
    /// whatever `slack` is.
    same: [bool; SPAN_POINTS],
    /// How far at most a reading stands from the distance it reads, either way; 0 where the
    /// move into the frame was exact.
    slack: f64,
}

impl Channel {
    /// What the held images are recorded within ([`record_within`]), or `None` where that is
    /// past both `zone` and `stated` and is no debt of the branch as traced.
    ///
    /// It is one, and its sag is waived, where the distances at the points read are certainly
    /// so: each held one within `stated` and no larger than the traced one there, and one of
    /// the traced past `zone`. Each comparison is of the least the traced distance can be with
    /// the most the held one can, except where the two are the same distance.
    fn judged(&self, stated: f64, zone: f64) -> Option<f64> {
        // an exact reading is its own bound, so a tie stays one
        let (most, least) = if self.slack > 0.0 {
            let most = |d: f64| round_up(d + self.slack);
            (
                self.now.map(most),
                self.before.map(|d| (d - self.slack).next_down()),
            )
        } else {
            (self.now, self.before)
        };
        let d = record_within(&self.now, self.slack);
        let debt = least.iter().any(|&o| o > zone)
            && (most.iter().zip(&least).zip(&self.same))
                .all(|((&d, &o), &same)| d <= stated && (same || d <= o));
        (d <= zone.max(stated) || debt).then_some(d)
    }
}

/// [`record`] of readings `col` that each stand within `slack` of the distance they read: the
/// largest that rule gives for any such distances, rounded up. A second difference of them is
/// off by up to `4 slack`. [`record`] itself, to the bit, where `slack` is 0. Of the points
/// read only, as [`record`] is.
fn record_within(col: &[f64], slack: f64) -> f64 {
    if slack <= 0.0 {
        return record(col);
    }
    let most = col.iter().fold(0.0_f64, |m, &x| m.max(x));
    let bend = col.windows(3).fold(0.0_f64, |m, w| match *w {
        [a, b, c] => {
            let ends = a + c;
            let over = round_up(round_up(ends) - 2.0 * b);
            m.max(over).max(round_up(2.0 * b - ends.next_down()))
        }
        _ => m,
    });
    let sag = round_up(round_up(bend + 4.0 * slack) / 8.0);
    round_up(round_up(most + slack) + sag)
}

/// The `i`-th of the [`SPAN_POINTS`] equally spaced points of the span `[a, b]`. The first and
/// the last are `a` and `b` themselves: `a + (b - a)` may round to a number beside `b`, which can
/// read far from the end where a weight is large (row PF7070). Every reading of a span takes its
/// points from here, so the samples and the images are read at the same ones.
pub(super) fn span_point([a, b]: [f64; 2], i: usize) -> f64 {
    if i == 0 {
        a
    } else if i + 1 >= SPAN_POINTS {
        b
    } else {
        // usize to f64: a point's index, exact
        #[allow(clippy::cast_precision_loss)]
        let (i, n) = (i as f64, (SPAN_POINTS - 1) as f64);
        a + (b - a) * i / n
    }
}

/// What the images of `pcurves` read over the span `span` of `curve`, at its [`SPAN_POINTS`]:
/// each image's distance from the curve, then the two images' from each other. `None` where a
/// point does not evaluate or a distance is not finite.
fn images(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    span: [f64; 2],
) -> Option<[[f64; SPAN_POINTS]; 3]> {
    let mut read = [[0.0_f64; SPAN_POINTS]; 3];
    for i in 0..SPAN_POINTS {
        let t = span_point(span, i);
        let [x, y, z] = curve.point(t, Approach::Above).ok()?;
        let p = Point3::new(x, y, z);
        let qa = surfaces[0].point(pcurves[0].point(t));
        let qb = surfaces[1].point(pcurves[1].point(t));
        for (col, d) in read
            .iter_mut()
            .zip([qa.distance(p), qb.distance(p), qa.distance(qb)])
        {
            if !d.is_finite() {
                return None;
            }
            if let Some(c) = col.get_mut(i) {
                *c = d;
            }
        }
    }
    Some(read)
}

/// Whether the surfaces touch at `uv` (their normals parallel, [`SAMPLED_PARALLEL`], as
/// [`sample_deviation`] reads it). `None` where a normal is undefined.
fn touches(uv: [Point2; 2], surfaces: [&Surface; 2]) -> Option<bool> {
    let [sa, sb] = surfaces;
    let [ua, ub] = uv;
    let na = Vec3::from(sa.normal(ua, [Approach::Above; 2])?);
    let nb = Vec3::from(sb.normal(ub, [Approach::Above; 2])?);
    let along = na.cross(nb);
    Some(along.dot(along) <= SAMPLED_PARALLEL)
}

/// For the curve's point `p` and each pcurve's point `uv` on its surface: the pin's measure
/// (the largest of `p`'s distances from the two surface points and theirs from each other)
/// and `p`'s distances from them in all, taken at least the rounding of the point's size (a
/// point on both walls to the rounding): `p` is a crossing of the walls each moved by its
/// distance.
fn strip_gap(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2]) -> (f64, f64) {
    let [sa, sb] = surfaces;
    let [qa, qb] = [sa.point(uv[0]), sb.point(uv[1])];
    let (da, db) = (qa.distance(p), qb.distance(p));
    let on = da.max(db).max(qa.distance(qb));
    (on, (da + db).max(16.0 * f64::EPSILON * p.max_dimension()))
}

/// One sample inside a crossing strip ([`hermite_spans`]): the curve's point `p`, each
/// pcurve's point `uv` on its surface and the curve's direction `along` there. Judged by its
/// distance to both walls (ruling 12-12 "PF3006 slice 2 aslant regression", option (c)): the
/// pin's measure within `tol`; `None` otherwise. The deviation recorded is at least the
/// distance to the nearest crossing on the sample's own side of the walls ([`branch_reach`],
/// ruling 12-12 "PF3006 strip samples", (a)): the branch is fixed, so the other side's
/// crossing is not where this edge can lie. Where that is not proved (beside a tangent
/// node, where the walls' slope across the branch falls to zero and the bend turns them
/// apart before they cross, or where the bend is not enclosed with one sign), the crossing
/// is no farther than the nearer of the span's ends `ends`, each a point within its recorded
/// residual of the crossing ([`Ends3::residual`]: the larger of its distance to the walls and
/// the strip's half-width there): the sample's distance to that end plus the end's residual is
/// taken (ruling 12-12 "PF3006 slice 2 strip samples where `branch_reach` proves nothing"),
/// over the ends with a residual recorded; `None` where neither has one. Sampled: at the
/// samples, read at `p`'s feet ([`branch_reach`], `Owed::NetGap`). Marked `tangent` where
/// the normals are parallel, as [`sample_deviation`] marks it.
pub(super) fn strip_sample(
    p: Point3,
    uv: [Point2; 2],
    along: Vec3,
    surfaces: [&Surface; 2],
    tol: f64,
    ends: [(Point3, Option<f64>); 2],
) -> Option<Sample> {
    let (on, gap) = strip_gap(p, uv, surfaces);
    if on.is_nan() || on > tol {
        return None;
    }
    // Not a fallback: branch_reach proves no crossing on this side, and the bound is then
    // read from the ends, each a crossing to its residual.
    let reach = match branch_reach(surfaces, uv, along, gap) {
        Some(r) => r,
        None => ends
            .iter()
            .filter_map(|&(q, r)| Some(p.distance(q) + r?))
            .reduce(f64::min)?,
    };
    Some(Sample {
        dev: on.max(reach),
        tangent: touches(uv, surfaces)?,
    })
}

/// One sample inside spans the certificate proved against the walls (PF3776, ruling 12-13):
/// the curve's point `p` and each pcurve's point `uv` on its surface, judged by its distance
/// to both walls, the pin's measure (the largest of `p`'s distances from the two surface
/// points and theirs from each other), within `tol`; `None` otherwise. That is what the
/// certificate proves there (`CurveBound::ToSurfaces`): inside the strip a point within the
/// coincidence of both walls may stand up to `tol / rate` from their crossing, which is
/// defined no finer. Marked `tangent` where the normals are parallel, as
/// [`sample_deviation`] marks it.
fn walls_sample(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2], tol: f64) -> Option<Sample> {
    let (on, _) = strip_gap(p, uv, surfaces);
    if on.is_nan() || on > tol {
        return None;
    }
    Some(Sample {
        dev: on,
        tangent: touches(uv, surfaces)?,
    })
}

/// One sample's deviation, and whether the surfaces touch there (the pin's measure alone).
#[derive(Clone, Copy)]
pub(super) struct Sample {
    pub(super) dev: f64,
    pub(super) tangent: bool,
}

/// What one sample reads: each surface's point at its pcurve's point and that point's distance
/// from the curve's, and the first-order distance from the curve's point to the intersection
/// (`None` where the normals are parallel, [`SAMPLED_PARALLEL`]).
#[derive(Clone, Copy)]
struct Parts {
    at: [Point3; 2],
    on: [f64; 2],
    /// `n_a x n_b`.
    along: Vec3,
    delta: Option<f64>,
}

/// What the sample at the curve's point `p` and each pcurve's point `uv` reads ([`Parts`]):
/// the intersection near `p` solved to first order from the two tangent planes and the plane
/// through `p` across `n_a x n_b`. `None` where a normal is undefined.
fn parts(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2]) -> Option<Parts> {
    let mut on = [(Point3::ORIGIN, Vec3::ZERO); 2];
    for (o, (uv, s)) in on.iter_mut().zip(uv.into_iter().zip(surfaces)) {
        let n = s.normal(uv, [Approach::Above; 2])?;
        *o = (s.point(uv), Vec3::from(n));
    }
    let [(sa, na), (sb, nb)] = on;
    let along = na.cross(nb);
    let den = along.dot(along);
    // Not `den > SAMPLED_PARALLEL`: a NaN `den` solves (to NaN), as it always has.
    let delta = if den <= SAMPLED_PARALLEL {
        None
    } else {
        Some(((nb.cross(along) * na.dot(sa - p) + along.cross(na) * nb.dot(sb - p)) / den).length())
    };
    Some(Parts {
        at: [sa, sb],
        on: [sa.distance(p), sb.distance(p)],
        along,
        delta,
    })
}

/// The pin's measure of one sample (`test_span_accuracy`, `intersect/surface_intersector/p1.rs`):
/// the largest of the two surface points' distance from each other and from the curve's
/// point `p`, each pcurve's point `uv` on its surface. NaN where a point is not a number.
fn pin_sample(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2]) -> f64 {
    let [qa, qb] = [surfaces[0].point(uv[0]), surfaces[1].point(uv[1])];
    [qa.distance(qb), qa.distance(p), qb.distance(p)]
        .into_iter()
        .fold(0.0, |m: f64, x| {
            if m.is_nan() || x.is_nan() {
                f64::NAN
            } else {
                m.max(x)
            }
        })
}

/// One sample of [`sampled_deviation`]: the curve's point `p` and each pcurve's point `uv`
/// on its surface ([`parts`]): the largest of `p`'s distance from the first-order intersection
/// point and from both surface points. Where the normals are parallel the surfaces touch and
/// there is no plane pair to solve: the pin's measure alone (the largest of the surface
/// points' distances from each other and from `p`), marked `tangent`. `None` where a normal
/// is undefined or the deviation is not a number.
pub(super) fn sample_deviation(
    p: Point3,
    uv: [Point2; 2],
    surfaces: [&Surface; 2],
) -> Option<Sample> {
    let Parts { at, on, delta, .. } = parts(p, uv, surfaces)?;
    let [sa, sb] = at;
    let on = on[0].max(on[1]);
    let Some(delta) = delta else {
        let dev = on.max(sa.distance(sb));
        return (!dev.is_nan()).then_some(Sample { dev, tangent: true });
    };
    let dev = delta.max(on);
    (!dev.is_nan()).then_some(Sample {
        dev,
        tangent: false,
    })
}

/// The sampled arm of the decision site `DecisionSite::MarchCert` (row PF3302): `march` run
/// with the march's sampled rule (its spans taken by the pin's span test, [`span_reading`]),
/// its answer unproved by the fork's licence `lic`.
///
/// # Errors
///
/// `march`'s.
pub(super) fn march_spans<T, E>(
    lic: &Licence<'_>,
    march: impl FnOnce(super::march::Rule) -> Result<T, E>,
) -> Result<Unproved<T>, E> {
    march(super::march::Rule::sampled(lic)).map(|t| lic.unproved(t))
}

/// What the pin's span test reads of a marched span, and what the span is recorded within: the
/// sampled arm of the decision site `DecisionSite::MarchCert` (row PF3302; the march's `Rule`).
///
/// The test (`on`, `dist`) reads the [`SPAN_SAMPLES`] inner points the pin's
/// `test_span_accuracy` reads (the curve's point and each pcurve's point): the largest distance
/// of the curve's point from each surface's point (the residual the Prove arm encloses), and
/// the largest of the first-order distance to the intersection and the surface points'
/// distance from each other (the pin's measure alone where the normals are parallel).
///
/// The record (`bound`, row PF3824) reads the same three quantities at the span's two ends
/// too, and adds to each the sag between the samples read from their own second differences: a quantity of
/// second derivative at most `M` that is at most `m` at points `h` apart is at most
/// `m + M h^2 / 8` between them, and `M h^2` is read as the largest
/// `|q[i-1] - 2 q[i] + q[i+1]|` over the seven equally spaced points. The pin's test alone
/// passes over what lies between its samples and at the span's ends: a rib cut's span
/// peaking between two samples read 0.1% low, and one whose end node lay off the crossing
/// read under half its peak (research 88, PF3824). Readings, not proofs: the record stays
/// `Decided`. A node end's distance to the intersection (`NodeRec::err`) is a bound, not a
/// reading, and is not taken: it would loosen the record past the approximation tolerance
/// the cut is refused over, and change the body the pin's test builds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct SpanReading {
    /// The largest distance of the curve from the first surface's point, then the second's,
    /// at the inner samples.
    pub(super) on: [f64; 2],
    /// The largest distance of the curve from the intersection at the inner samples, as read.
    pub(super) dist: f64,
    /// What the span is recorded within: `on`, then `dist`, over the ends and inner samples
    /// with the sag between them.
    pub(super) bound: ([f64; 2], f64),
    /// The most the walls part between a sample on another curve and the span's own
    /// ([`own_crossing`]), 0 where none is: what is left of that where the span is held to the
    /// walls and not to their crossing.
    pub(super) apart: f64,
}

impl SpanReading {
    /// Whether the samples say where the span's own curve is (row PF8424). In a crossing strip
    /// one may be on another crossing, the two one curve there, but not where the walls part by
    /// more than the coincidence `tol` between them, or by a distance not known; out of it, one
    /// whose own crossing is not read has no reading.
    pub(super) fn held(&self, in_strip: bool, tol: f64) -> bool {
        if in_strip {
            self.apart <= tol
        } else {
            self.dist.is_finite()
        }
    }
}

/// The span's points read by [`span_reading`]: its two ends and the [`SPAN_SAMPLES`] inner
/// points, equally spaced.
pub(super) const SPAN_POINTS: usize = SPAN_SAMPLES as usize + 2;

/// `span` cut wherever its feet on the walls, `feet` at a parameter of it, pass into another
/// piece of one: past a line of its net's knots. Samples say what lies between them only where
/// each wall is one polynomial there, so every reading of a span takes its [`SPAN_POINTS`] in
/// each part: a rise of one wall between two knots, over `0.27` of a span of `10`, was between two samples of
/// the whole (row PF8424). The feet are followed from one of the span's points to the next: a
/// line passed and passed back between two of them is not seen, nor is one the feet leave by no
/// more than `within`: a span along a wall's side has its feet on the side's line, their
/// rounding to either side of it. The whole span where none is passed, and for walls with no net;
/// `None` where a wall's lines cannot be told ([`scx_nurbs_surface::NurbsSurface::knot_lines`]).
pub(super) fn pieces_passed(
    span: [f64; 2],
    feet: impl Fn(f64) -> [Point2; 2],
    surfaces: [&Surface; 2],
    within: f64,
) -> Option<Vec<[f64; 2]>> {
    let read: [(f64, [Point2; 2]); SPAN_POINTS] = core::array::from_fn(|i| {
        let t = span_point(span, i);
        (t, feet(t))
    });
    let mut cuts = vec![span[0], span[1]];
    for (k, surface) in surfaces.into_iter().enumerate() {
        let net = match surface {
            Surface::Nurbs(n) => &**n,
            Surface::Procedural(p) => p.net(),
            _ => continue,
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let along = |&[a, b]: &[Point2; 2]| {
                let uv = if k == 0 { a } else { b };
                match axis {
                    ParamAxis::U => uv.x,
                    ParamAxis::V => uv.y,
                }
            };
            let (lo, hi) = read
                .iter()
                .map(|(_, uv)| along(uv))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                });
            for line in net.knot_lines(axis, lo, hi)?.map(|l| l.at) {
                // Which side of the line a point's foot stands on, clear of it by more than the
                // tolerance; `None` on it.
                let clear = |uv: &[Point2; 2]| {
                    let foot = if k == 0 { uv[0] } else { uv[1] };
                    let on = match axis {
                        ParamAxis::U => Point2::new(line, foot.y),
                        ParamAxis::V => Point2::new(foot.x, line),
                    };
                    (surface.point(foot).distance(surface.point(on)) > within)
                        .then(|| along(uv) < line)
                };
                let mut last: Option<(f64, bool)> = None;
                for (t, uv) in &read {
                    let Some(below) = clear(uv) else { continue };
                    let Some((from, before)) = last.replace((*t, below)) else {
                        continue;
                    };
                    if before == below {
                        continue;
                    }
                    let (mut a, mut b) = (from, *t);
                    loop {
                        let mid = 0.5 * (a + b);
                        if mid <= a || mid >= b {
                            break;
                        }
                        if (along(&feet(mid)) < line) == before {
                            a = mid;
                        } else {
                            b = mid;
                        }
                    }
                    cuts.push(b);
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let pieces = cuts.iter().zip(cuts.iter().skip(1));
    Some(pieces.map(|(&a, &b)| [a, b]).collect())
}

/// [`SpanReading`] of the span whose point and feet on `surfaces` at `s`, from 0 to 1, are
/// `at`, read in each piece of the walls it passes ([`pieces_passed`]). `way` is the sign of
/// `n_a x n_b` along the curve the span is of, where it is known ([`own_crossing`]), `tol` how far past a line passes it. `None`
/// where a reading is not a number.
// perf: seven more samples for each line of knots a span passes (row PF8424).
pub(super) fn span_reading(
    at: impl Fn(f64) -> (Point3, [Point2; 2]),
    surfaces: [&Surface; 2],
    way: Option<f64>,
    tol: f64,
) -> Option<SpanReading> {
    let mut whole: Option<SpanReading> = None;
    for w in pieces_passed([0.0, 1.0], |s| at(s).1, surfaces, tol)? {
        let points = core::array::from_fn(|i| at(span_point(w, i)));
        let r = piece_reading(&points, surfaces, way)?;
        whole = Some(whole.map_or(r, |m| SpanReading {
            on: [m.on[0].max(r.on[0]), m.on[1].max(r.on[1])],
            dist: m.dist.max(r.dist),
            bound: (
                [
                    m.bound.0[0].max(r.bound.0[0]),
                    m.bound.0[1].max(r.bound.0[1]),
                ],
                m.bound.1.max(r.bound.1),
            ),
            apart: m.apart.max(r.apart),
        }));
    }
    whole
}

/// How far the span's own curve is from a sample that lies on another, the walls crossing the
/// other way round there: `along` is `n_a x n_b` at the sample's feet `uv`, turned to the way
/// it runs along the span's curve, `to` the span's direction there, and `dist` how far the
/// sample reads from the crossing it is beside (row PF8424). A curve of the intersection keeps
/// `n_a x n_b` on one side of its tangent between two touches, so where the sign is the other
/// the crossing beside the sample is not the span's, whose own lies past where the walls'
/// slopes are one ([`other_crossing`]). `dist` and 0 where the sign is the span's; else the
/// distance and how far the walls part on the way, both infinite where the other crossing cannot
/// be read: another curve was seen, and nothing says the walls stay together up to it.
fn own_crossing(
    uv: [Point2; 2],
    along: Vec3,
    to: Vec3,
    dist: f64,
    surfaces: [&Surface; 2],
) -> (f64, f64) {
    if along.dot(to) >= 0.0 {
        return (dist, 0.0);
    }
    other_crossing(surfaces, uv, along, dist)
        .map_or((f64::INFINITY, f64::INFINITY), |(off, depth)| {
            (off + dist, depth)
        })
}

/// [`SpanReading`] of a part of a span in one piece of each wall, from its points `points`
/// (its start, the inner samples, its end, each the curve's point and each pcurve's point) on
/// `surfaces`. `None` where a reading is not a number. A sample with no normal (a pole) reads
/// the pin's measure alone there (row PF3905: inner samples too, as the pin's test reads no
/// normal).
fn piece_reading(
    points: &[(Point3, [Point2; 2]); SPAN_POINTS],
    surfaces: [&Surface; 2],
    way: Option<f64>,
) -> Option<SpanReading> {
    // each quantity (`on` from each surface, then `dist`) at each point
    let (mut q, mut parted) = ([[0.0_f64; SPAN_POINTS]; 3], 0.0_f64);
    for (i, &(p, uv)) in points.iter().enumerate() {
        // no normal (a pole, or a singular point of a net beside a crossing node): the
        // surface points alone, the pin's measure (`test_span_accuracy` reads only the
        // surface points' distances from each other and from the curve; row PF3905)
        let read = parts(p, uv, surfaces).unwrap_or_else(|| {
            let [sa, sb] = [surfaces[0].point(uv[0]), surfaces[1].point(uv[1])];
            Parts {
                at: [sa, sb],
                on: [sa.distance(p), sb.distance(p)],
                along: Vec3::ZERO,
                delta: None,
            }
        });
        let Parts {
            at,
            on,
            along,
            delta,
        } = read;
        let [sa, sb] = at;
        let [oa, ob] = on;
        let apart = sa.distance(sb);
        let dist = delta.unwrap_or_else(|| oa.max(ob)).max(apart);
        if dist.is_nan() || delta.is_some_and(f64::is_nan) || oa.is_nan() || ob.is_nan() {
            return None;
        }
        // The neighbours' chord is the span's way at an inner sample.
        let chord = i
            .checked_sub(1)
            .and_then(|j| Some(points.get(i + 1)?.0 - points.get(j)?.0));
        let (dist, between) = match (way, delta, chord) {
            (Some(way), Some(_), Some(to)) => own_crossing(uv, along * way, to, dist, surfaces),
            _ => (dist, 0.0),
        };
        parted = parted.max(between);
        for (col, v) in q.iter_mut().zip([oa, ob, dist]) {
            if let Some(x) = col.get_mut(i) {
                *x = v;
            }
        }
    }
    let inner = |col: &[f64; SPAN_POINTS]| {
        col.iter()
            .skip(1)
            .take(SPAN_POINTS - 2)
            .fold(0.0_f64, |m, &x| m.max(x))
    };
    let [qa, qb, qd] = &q;
    Some(SpanReading {
        on: [inner(qa), inner(qb)],
        dist: inner(qd),
        bound: ([record(qa), record(qb)], record(qd)),
        apart: parted,
    })
}

/// What a quantity read at a span's equally spaced points `col` (its ends among them) is
/// recorded within ([`SpanReading::bound`]): the largest reading plus the sag between the
/// points read from their second differences (`M h^2 / 8`).
pub(crate) fn record(col: &[f64]) -> f64 {
    let most = col.iter().fold(0.0_f64, |m, &x| m.max(x));
    let sag = col.windows(3).fold(0.0_f64, |m, w| match *w {
        [a, b, c] => m.max((a - 2.0 * b + c).abs()),
        _ => m,
    });
    most + sag / 8.0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Row PF3824: the record of a span ([`span_reading`]) covers what the pin's test passes
    /// over. Two planes crossing along the x axis, the span's points standing off the first by
    /// `h(t)`: a hump peaking between two inner samples is recorded within its peak though the
    /// inner samples read under it, and a span leaving the crossing towards its end is recorded
    /// within its end's distance though the inner samples read under it.
    #[test]
    fn a_span_record_covers_a_peak_between_its_samples_and_its_ends() {
        use scx_num::frame::Frame;
        use scx_surface::Plane;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let floor = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
        ));
        // (u, v) on the wall is (u, 0, -v)
        let wall = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
        ));
        let read = |h: &dyn Fn(f64) -> f64| {
            let points: [(Point3, [Point2; 2]); SPAN_POINTS] = std::array::from_fn(|i| {
                let t = i as f64 / (SPAN_POINTS - 1) as f64;
                let z = h(t);
                (
                    Point3::new(t, 0.0, z),
                    [Point2::new(t, 0.0), Point2::new(t, -z)],
                )
            });
            piece_reading(&points, [&floor, &wall], None).unwrap()
        };
        let peak = 1e-5;
        // a parabola peaking at t = 7/12, between the samples at 3/6 and 4/6
        let hump = |t: f64| {
            let x = (t - 7.0 / 12.0) / 0.6;
            peak * (1.0 - x * x)
        };
        let r = read(&hump);
        assert!(
            r.dist < peak && r.on[0] < peak,
            "the inner samples read under the peak"
        );
        let slack = 1e-12 * peak;
        assert!(r.bound.1 + slack >= peak, "{} under {peak}", r.bound.1);
        assert!(
            r.bound.0[0] + slack >= peak,
            "{} under {peak}",
            r.bound.0[0]
        );
        assert!(r.bound.0[1] <= slack, "the points lie on the wall");
        // rising to the span's end
        let rise = |t: f64| peak * t;
        let r = read(&rise);
        assert!(r.dist < peak);
        assert!(r.bound.1 + slack >= peak, "{} under {peak}", r.bound.1);
        // on the crossing: nothing to record
        let r = read(&|_| 0.0);
        assert!(r.bound.1 <= slack && r.dist <= slack);
    }

    /// Row PF7070 (t2): a span is read at its ends themselves. On `[0.2, 0.9]` the last station
    /// formed as `a + (b - a)` is one place short of `b`, and with a first weight of 2^54 the wall's
    /// image reads there 0.62 of the bar where its end stands 2.4 off: past the zone, refused.
    #[test]
    fn a_span_is_read_at_its_ends_themselves() {
        for [a, b] in [[0.2, 0.9], [0.1, 0.9], [-0.7, 0.1]] {
            assert_eq!(span_point([a, b], 0), a);
            assert_eq!(span_point([a, b], SPAN_POINTS - 1), b);
        }
        assert_ne!(0.2 + (0.9 - 0.2), 0.9);
        let tol = 1e-6;
        let kv = || KnotVector::new(1, vec![0.2, 0.2, 0.9, 0.9]).unwrap();
        let w = || Some(vec![scx_num::fmath::powi(2.0, 54), 1.0]);
        let uv = |y: f64| {
            let c = NurbsCurve::new(kv(), vec![[0.0, 0.0], [10.0, y]], w()).unwrap();
            Curve2::Nurbs(Arc::new(c))
        };
        let curve = NurbsCurve::new(kv(), vec![[0.0; 3], [10.0, 0.0, 0.0]], w()).unwrap();
        let [floor, wall] = floor_and_wall();
        let on = [uv(0.0), uv(-2.4 * tol)];
        let read = images(&curve, &on, [&floor, &wall], [0.2, 0.9]).unwrap();
        assert!(read[0].iter().all(|d| *d < 1e-14), "{read:?}");
        for col in &read[1..] {
            assert!((col[SPAN_POINTS - 1] - 2.4 * tol).abs() < 1e-14, "{col:?}");
            assert!(col[..SPAN_POINTS - 1].iter().all(|d| *d < 1e-14), "{col:?}");
        }
        assert_eq!(sampled_deviation(&curve, &on, [&floor, &wall], tol), None);
    }

    /// Row PF7070 (t2): a record can pass 1.25 times the bar with both images within it. The two
    /// slide along the crossing by `0.9 tol` at mid span, either way: each sample reads `0.9 tol`,
    /// the images stand `1.8 tol` apart, and the parabola's sag, `1.8 tol / 36`, comes on top.
    #[test]
    fn images_that_slide_apart_are_recorded_as_far_as_they_stand() {
        let tol = 1e-6;
        let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // the middle control of `10 t + s 4 t (1 - t)`
        let uv = |s: f64| {
            let c = NurbsCurve::new(
                kv(),
                vec![[0.0, 0.0], [5.0 + 2.0 * s, 0.0], [10.0, 0.0]],
                None,
            );
            Curve2::Nurbs(Arc::new(c.unwrap()))
        };
        let line = vec![[0.0; 3], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
        let curve = NurbsCurve::new(kv(), line, None).unwrap();
        let [floor, wall] = floor_and_wall();
        let on = [uv(0.9 * tol), uv(-0.9 * tol)];
        let taken = sampled_deviation(&curve, &on, [&floor, &wall], tol).unwrap();
        assert!((taken.dev - 1.85 * tol).abs() < 1e-14, "{taken:?}");
    }

    /// The planes `z = 0` and `y = 0`, crossing along the x axis, which is `u` on both. The wall's
    /// `v` runs down.
    fn floor_and_wall() -> [Surface; 2] {
        use scx_num::frame::Frame;
        use scx_surface::Plane;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let on = |n| Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, x).unwrap()));
        [on(Vec3::new(0.0, 0.0, 1.0)), on(Vec3::new(0.0, 1.0, 0.0))]
    }

    /// Row PF6984 (t2): a record of readings that each stand within `e` of their distance covers
    /// the record of any such distances. Three equal readings `a` of `a - e, a + e, a - e` read
    /// no sag, and the distances themselves are recorded within `a + 1.5 e`.
    #[test]
    fn a_record_of_uncertain_readings_covers_their_second_differences() {
        // exact in binary: every number below is a small multiple of `e`
        let (a, e) = (1.0 / 65536.0, 1.0 / 1_048_576.0);
        let worst = record(&[a - e, a + e, a - e]);
        assert_eq!(worst, a + 1.5 * e);
        for sign in [1.0, -1.0] {
            let true_at = |i: usize| a + sign * if i.is_multiple_of(2) { -e } else { e };
            let col: [f64; SPAN_POINTS] = std::array::from_fn(true_at);
            assert!(record_within(&[a; SPAN_POINTS], e) >= record(&col));
        }
        let told = record_within(&[a; 3], e);
        assert!((worst..worst + 1e-18).contains(&told), "{told} {worst}");
        // no uncertainty: the reading's bits
        let col = [0.1 * a, 0.7 * a, 0.3 * a, 0.9 * a];
        assert_eq!(record_within(&col, 0.0), record(&col));
    }

    /// Row PF6984 (t2): the sag of a debt past the zone is waived only where the debt is
    /// certain at the readings' uncertainty `e`: a traced distance past the zone, every held one
    /// within what was stated, none larger than the traced one there.
    #[test]
    fn a_debt_is_waived_its_sag_only_where_it_is_certain() {
        let zone = 1.0 / 65536.0;
        let e = zone / 64.0;
        // one point stands `rise` over the rest, so there is a sag past what is stated
        let bent = |base: f64, rise: f64| {
            let mut col = [base; SPAN_POINTS];
            col[3] += rise;
            col
        };
        let ask = |now, before, same: bool, slack: f64, stated: f64| {
            let same = [same; SPAN_POINTS];
            Channel {
                now,
                before,
                same,
                slack,
            }
            .judged(stated, zone)
        };
        let peak = 1.5 * zone;
        let col = bent(peak - 8.0 * e, 8.0 * e);
        // exact readings: a tie is a tie, and what was stated may be the peak itself
        assert_eq!(ask(col, col, false, 0.0, peak), Some(record(&col)));
        // a last place more than it was, or than was stated, is not
        let grown = col.map(f64::next_up);
        assert_eq!(ask(grown, col, false, 0.0, 1.01 * peak), None);
        assert_eq!(ask(col, col, false, 0.0, peak.next_down()), None);

        // uncertain by `e`: equal readings may hide a growth of `2 e`
        let stated = peak + e + e / 1024.0;
        assert!(record_within(&col, e) > stated);
        assert_eq!(ask(col, col, false, e, stated), None);
        // and do not where the clamp did not move that image: they are one distance
        assert_eq!(ask(col, col, true, e, stated), Some(record_within(&col, e)));
        // nor where every held reading is more than `2 e` under the traced one
        let above = |by: f64| col.map(|d| d + by);
        assert_eq!(ask(col, above(2.0 * e), false, e, stated), None);
        assert!(ask(col, above(2.0 * e + e / 1024.0), false, e, stated).is_some());
        // within what was stated at the most it can be, the same distance or not
        assert_eq!(ask(col, col, true, e, peak + e), None);
        assert_eq!(ask(col, above(4.0 * e), false, e, peak + e), None);

        // a traced reading less than `e` past the zone need not have been outside it
        let near = |past: f64| bent(zone + past - 8.0 * e, 8.0 * e);
        let stated = zone + 1.5 * e;
        assert!(record_within(&near(e / 2.0), e) > stated);
        assert_eq!(ask(near(e / 2.0), near(e / 2.0), true, e, stated), None);
        let (past, stated) = (e + e / 1024.0, zone + 2.0 * e + e / 256.0);
        assert!(record_within(&near(past), e) > stated);
        assert!(ask(near(past), near(past), true, e, stated).is_some());
    }

    /// Row PF8424: samples of a span that lie on another crossing, the walls crossing the other
    /// way round there. `y = s (s^2 - g^2)` meets `y = 0` along `s = 0` and `s = g`, `2 g^3 / (3
    /// sqrt 3)` = 4.8e-5 apart between for `g` 0.05, and does not bend at `s = 0`, so how far they
    /// part is not read there: in a strip as out of one the span is not held. `y = c s (s - g)`
    /// bends: 4.1e-5 apart for `g` 0.05, not held; far within the coincidence for `g` 2e-5, the
    /// two one curve, held in a strip. Read the way the walls do cross there, each is held.
    #[test]
    fn a_strip_is_not_held_by_another_crossing_the_walls_may_part_before() {
        use scx_num::frame::Frame;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Plane;
        // y = 0, its (u, v) the point (u, 0, -v)
        let flat = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        // x = s over 0 to 1, y the cubic of Bezier values `y`, z = v
        let net = |y: [f64; 4]| {
            let points = (0_u32..)
                .zip(y)
                .flat_map(|(i, y)| [0.0, 1.0].map(|z| [f64::from(i) / 3.0, y, z]))
                .collect();
            let knots = |d: usize| {
                KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap()
            };
            let net = Net::new(4, 2, points).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots(3), knots(1), net, None).unwrap(),
            ))
        };
        let cubic = |g: f64| net([0.0, -g * g / 3.0, -2.0 * g * g / 3.0, 1.0 - g * g]);
        let c = 0.0656;
        let bent = |g: f64| net([0.0, -c * g / 3.0, c * (1.0 - 2.0 * g) / 3.0, c * (1.0 - g)]);
        let tol = 1e-5;
        for (what, wall, in_strip) in [
            ("cubic", cubic(0.05), false),
            ("deep", bent(0.05), false),
            ("shallow", bent(2e-5), true),
        ] {
            // along s = 0
            let at = |s: f64| {
                let z = 0.4 + 0.1 * s;
                (
                    Point3::new(0.0, 0.0, z),
                    [Point2::new(0.0, -z), Point2::new(0.0, z)],
                )
            };
            let walls = [&flat, &wall];
            let [na, nb] = [
                flat.normal(at(0.0).1[0], [Approach::Above; 2]),
                wall.normal(at(0.0).1[1], [Approach::Above; 2]),
            ]
            .map(|n| Vec3::from(n.unwrap()));
            let own = na.cross(nb).z.signum();
            let read = |way: f64| span_reading(at, walls, Some(way), tol).unwrap();
            let same = read(own);
            assert!(
                same.held(true, tol) && same.held(false, tol),
                "{what}: {same:?}"
            );
            let other = read(-own);
            assert!(other.on.iter().all(|&o| o <= 1e-12), "{what}: {other:?}");
            assert_eq!(other.held(true, tol), in_strip, "{what}: {other:?}");
            // the crossing the cubic turns away from is not read: no distance holds it
            assert!(
                what != "cubic" || !other.held(false, tol),
                "{what}: {other:?}"
            );
        }
    }

    /// Row PF3905: an inner sample with no normal (a cone's apex, as the cabin's crossing node
    /// sits on a singular point of its net) reads the pin's measure, the surface points alone,
    /// as an end does. A generator of a cone through its apex on the plane holding its axis:
    /// the third sample is the apex, and the span reads on both surfaces.
    #[test]
    fn an_inner_sample_with_no_normal_reads_the_surface_points() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Cone, Plane};
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cone = Surface::Cone(
            Cone::new(
                Frame::new(Point3::ORIGIN, z, x).unwrap(),
                Length::from_mm(0.0),
                core::f64::consts::FRAC_PI_4,
                Sense::Forward,
            )
            .unwrap(),
        );
        // (u, v) on the wall is (u, 0, -v)
        let wall = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
        ));
        // the generator (v, 0, v): u = 0 on the cone, the apex at v = 0
        let points: [(Point3, [Point2; 2]); SPAN_POINTS] = std::array::from_fn(|i| {
            let v = (i as f64 - 2.0) / (SPAN_POINTS - 1) as f64;
            (
                Point3::new(v, 0.0, v),
                [Point2::new(0.0, v), Point2::new(v, -v)],
            )
        });
        assert!(cone.normal(points[2].1[0], [Approach::Above; 2]).is_none());
        let r = piece_reading(&points, [&cone, &wall], None).expect("the apex reads");
        let slack = 1e-12;
        assert!(r.on.iter().all(|&o| o <= slack), "{:?}", r.on);
        assert!(r.dist <= slack && r.bound.1 <= slack, "{r:?}");
    }

    /// A span folds where an end derivative does not run along its chord: the rot-frame
    /// hook of `rod_into_thread`'s turned rod (the first span of a section leaving the touch,
    /// its first control point stepping back against the chord) folds; a straight span and
    /// one bent well within a right angle do not; a span with no chord folds.
    #[test]
    fn a_span_whose_end_runs_against_its_chord_folds() {
        let hook = [
            [
                6.744_895_167_803_039,
                1.221_612_998_719_746_4,
                -0.362_707_016_191_953_7,
            ],
            [
                6.744_662_121_038_191,
                1.222_014_510_930_629_5,
                -0.362_575_295_876_901_9,
            ],
            [
                6.744_937_921_395_859,
                1.221_175_960_588_970_7,
                -0.363_412_504_019_728_47,
            ],
            [
                6.744_860_061_769_691,
                1.221_042_929_929_819,
                -0.363_869_793_658_611_7,
            ],
        ];
        assert!(folds(&hook));
        let straight = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
        ];
        assert!(!folds(&straight));
        let bent = [
            [0.0, 0.0, 0.0],
            [1.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
            [3.0, 0.0, 0.0],
        ];
        assert!(!folds(&bent));
        assert!(folds(&[[1.0, 2.0, 3.0]; 4]));
    }

    /// The C1 cubic chain along x through the knots `ts` (each inner one triple), its points
    /// at `x = t`, the last joint moved to `x = last` (a speck span where `last` is a
    /// rounding past the joint before it).
    fn chain_along_x(ts: &[f64], last: f64) -> NurbsCurve<3> {
        let mut knots = vec![ts[0]; 4];
        let mut points = vec![[ts[0], 0.0, 0.0]];
        for w in ts.windows(2) {
            let (a, b) = (w[0], w[1]);
            let end = if b == ts[ts.len() - 1] { last } else { b };
            let h = end - a;
            points.extend([
                [a + h / 3.0, 0.0, 0.0],
                [a + 2.0 * h / 3.0, 0.0, 0.0],
                [end, 0.0, 0.0],
            ]);
            knots.extend([b; 3]);
        }
        knots.push(ts[ts.len() - 1]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
    }

    #[test]
    fn a_guide_s_speck_end_span_is_read_from_inside() {
        // row PF3473: the guide closes on its end node with a span 6.4e-12 long whose points
        // are a rounding apart; its derivative there is that rounding over the length. The
        // end's derivative is read at the knot where the guide leaves the speck
        let t = 1.0 + 6.4e-12;
        let c = chain_along_x(&[0.0, 0.5, 1.0, t], 1.0 + 2e-11);
        let [_, d1] = c.derivs::<2>(t, Approach::Below).unwrap();
        assert!(d1[0] > 3.0, "{d1:?}");
        assert_eq!(inside_specks(&c, t, Approach::Below, 1e-6), 1.0);
        let [_, d1] = c.derivs::<2>(1.0, Approach::Below).unwrap();
        assert!((d1[0] - 1.0).abs() < 1e-12, "{d1:?}");
        // the start has no speck: read there
        assert_eq!(inside_specks(&c, 0.0, Approach::Above, 1e-6), 0.0);
        // a span longer than the bar is no speck
        assert_eq!(inside_specks(&c, t, Approach::Below, 1e-12), t);
        // two specks in a row are both passed; the whole guide never is
        let c = chain_along_x(&[0.0, 1.0, 1.0 + 1e-9, 1.0 + 2e-9], 1.0 + 2e-9);
        assert_eq!(inside_specks(&c, 1.0 + 2e-9, Approach::Below, 1e-6), 1.0);
        let c = chain_along_x(&[0.0, 1e-9, 2e-9], 2e-9);
        assert_eq!(inside_specks(&c, 2e-9, Approach::Below, 1e-6), 1e-9);
    }

    /// A ball of radius 3 about the origin and a rod of radius `1 - thin` along z about (2, 0)
    /// touch from inside at (3, 0, 0), where their one curve `(2 + cos t, sin t,
    /// 2 sqrt(2) sin(t / 2))` crosses itself, its two arms not square to each other. The refit
    /// of the arm from that node on, the node's end told as one where they touch and its first
    /// `proved` of 32 spans as proved against both walls, looser than the bar, so re-traced.
    fn refit_from_the_touch(
        thin: f64,
        proved: usize,
    ) -> Option<(NurbsCurve<3>, [Curve2; 2], Taken)> {
        use scx_num::fmath::{cos, sin};
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Cylinder, Sphere};
        let about = |x: f64| {
            let (z, u) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            Frame::new(Point3::new(x, 0.0, 0.0), z, u).unwrap()
        };
        let a = Sphere::new(about(0.0), Length::from_mm(3.0), Sense::Forward).unwrap();
        let b = Cylinder::new(about(2.0), Length::from_mm(1.0 - thin), Sense::Forward).unwrap();
        let (a, b) = (Surface::Sphere(a), Surface::Cylinder(b));
        // The point's foot on `s` and its velocity there along `t`.
        let on = |s: &Surface, p: Point3, t: Vec3| {
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let uv = s.chart_parameters(p, None, f64::INFINITY, budget, stop);
            let uv = uv.unwrap().unwrap();
            let j = s.jet::<1>(uv, [Approach::Above; 2]);
            let (su, sv) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
            Jet {
                at: [uv.x, uv.y],
                d1: [t.dot(su) / su.dot(su), t.dot(sv) / sv.dot(sv)],
            }
        };
        let high = 2.0 * core::f64::consts::SQRT_2;
        let at = |t: f64| {
            let p = Point3::new(2.0 + cos(t), sin(t), high * sin(t / 2.0));
            let d = Vec3::new(-sin(t), cos(t), high / 2.0 * cos(t / 2.0));
            let space = Jet {
                at: [p.x, p.y, p.z],
                d1: [d.x, d.y, d.z],
            };
            (space, on(&a, p, d), on(&b, p, d))
        };
        let n = 32;
        let h = 0.5 / f64::from(n);
        let spans: Vec<Span3> = (0..n)
            .map(|i| {
                let (from, to) = (f64::from(i) * h, f64::from(i + 1) * h);
                let ((p, pa, pb), (q, qa, qb)) = (at(from), at(to));
                Span3 {
                    from,
                    to,
                    space: hermite(&p, &q, h),
                    uv: (hermite(&pa, &qa, h), hermite(&pb, &qb, h)),
                    strip: false,
                    walls: false,
                    residual: [None; 2],
                    pin_measure: false,
                    past: None,
                }
            })
            .collect();
        let curve = chain(&spans, |s| s.space).unwrap();
        let uv = [
            chain(&spans, |s| s.uv.0).unwrap(),
            chain(&spans, |s| s.uv.1).unwrap(),
        ]
        .map(|c| Curve2::Nurbs(Arc::new(c)));
        let walls: Vec<([Point3; 2], f64)> = spans
            .iter()
            .take(proved)
            .map(|s| {
                let [p, .., q] = s.space.map(|[x, y, z]| Point3::new(x, y, z));
                ([p, q], 6e-6)
            })
            .collect();
        refit_keeping(
            &curve,
            &uv,
            Contact::Transversal,
            &walls,
            [&a, &b],
            5e-6,
            None,
            None,
            [true, false],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// Row PF7191: a branch's end at a node on both surfaces, where they touch, is the node to
    /// the bit, and owes the tangent proof.
    #[test]
    fn an_end_at_a_shared_side_s_touch_is_the_node() {
        let (curve, _, taken) = refit_from_the_touch(0.0, 0).unwrap();
        let [x, y, z] = curve.point(curve.domain().min(), Approach::Above).unwrap();
        let off = Point3::new(x, y, z).distance(Point3::new(3.0, 0.0, 0.0));
        assert!(off < 1e-12, "{off:e}");
        assert!(taken.dev <= 5e-6, "{:e}", taken.dev);
        assert_eq!(taken.owed, Owed::TangentContact);
    }

    /// Row PF7392: with the rod `1e-6` thinner the node stands that far off it, past the bar of a
    /// solved end (`tol / 16`, 3.1e-7) and within `tol`, and the crossing passes beside it, so
    /// the march proves the spans there against the walls. The end is still the node, and the
    /// answer's deviation counts the distance.
    #[test]
    fn an_end_at_a_node_the_sides_stand_apart_at_is_the_node() {
        let (curve, _, taken) = refit_from_the_touch(1e-6, 4).unwrap();
        let [x, y, z] = curve.point(curve.domain().min(), Approach::Above).unwrap();
        let off = Point3::new(x, y, z).distance(Point3::new(3.0, 0.0, 0.0));
        assert!(off < 1e-12, "{off:e}");
        assert!((1e-6..=5e-6).contains(&taken.dev), "{:e}", taken.dev);
        assert_eq!(taken.owed, Owed::TangentContact);
    }

    /// The control: with the rod `2e-5` thinner, twice the resolution, the two do not
    /// touch there and no curve of theirs starts at the node. Told that they do, the refit
    /// still finds no end and gives nothing.
    #[test]
    fn an_end_said_to_be_a_node_where_the_surfaces_stand_apart_is_refused() {
        assert!(refit_from_the_touch(2e-5, 4).is_none());
    }
}
