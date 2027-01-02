// Written for solidcorex. Apache-2.0.
//! What is scored of a pair once it is answered: the curves it may cross along, and the boundaries
//! on a surface its faces share (module doc of [`cross`](super)).

use core::cell::OnceCell;

use scx_brep::{EdgeId, Face, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_ssi::analytic::{Contact, Intersection, IntersectionCurve};
use scx_ssi::general::{Branch, CurveBound, OnSurface, SharedRegion, Traced};
use scx_surface::{Bracket, Surface};

use super::apart::stand_apart;
use super::closed_form::{ClosedForm, Simpler};
use super::joints::Joints;
use super::meeting::{Ended, Meeting};
use super::trace::{Answers, Before};
use super::{
    Bound, FlatRead, Halt, Item, Lean, Pair, Scope, Target, beside, between, branch_within,
    claim_of, counted, crossing_runs, crown, parting, scored, settles, shallow, span_of_box, spend,
    stretches_in, unshared,
};
use crate::clearance::Place;
use crate::error::CheckError;
use crate::findings::{Finding, Why};
use crate::gaps::{Found, NEAR};

/// A crossing branch's 3D curve, the branch, and how far it lies from the intersection.
pub(super) type Fitted<'t> = (Curve, &'t Branch, Length);

/// A crossing branch's 3D curve, as the curve kind the scores read, with its distance from
/// the intersection. A contact's bound is of the surfaces alone, and cannot widen a score.
/// Nor can a crossing's whose place is not claimed: it leaves the pair unsettled (module doc,
/// "A crossing with no place").
pub(super) fn fitted(traced: &[Traced]) -> Vec<Fitted<'_>> {
    traced
        .iter()
        .flat_map(|t| &t.branches)
        .filter_map(|b| scored(b).map(|d| (Curve::Nurbs(b.curve.clone()), b, d)))
        .collect()
}

impl<'b> Pair<'b> {
    /// What the crossing of the faces of `meeting` is scored on: `fitted` are its traced crossings,
    /// and `before` is what was read before it was traced.
    pub(super) fn of(
        meeting: &Meeting<'b>,
        form: &ClosedForm,
        fitted: &[Fitted<'_>],
        before: Before,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let &Meeting {
            body,
            a,
            b,
            allowed,
            ..
        } = meeting;
        let Before {
            grazes,
            runs,
            trims,
        } = before;
        // A closed form's curve stands off only where it answers a near pair.
        let off = match &form.closed {
            Some(Intersection::Pieces { curves, .. }) => {
                (curves.iter().map(|c| claim_of(counted(c, allowed)))).fold(0.0, f64::max)
            }
            _ => 0.0,
        };
        let claims = fitted.iter().map(|(_, _, c)| claim_of(*c));
        let flat = leans([a, b], form.simpler.as_ref());
        let mut corners = meeting.corners().to_vec();
        if let Err(h) = crossing_runs(
            body,
            [a.surface(), b.surface()],
            &mut corners,
            body.resolution().zone().mm(),
            &mut || spend(budget, stop),
        ) {
            return meeting.halt(h, out);
        }
        Ok(Self {
            body,
            faces: [a, b],
            bounds: meeting.bounds.clone(),
            caps: meeting.boxes.map(span_of_box),
            width: (NEAR * allowed * 0.25).max(f64::MIN_POSITIVE),
            allowed,
            settles: settles(allowed, claims.fold(off, f64::max)),
            offset: 0.0,
            kept: Vec::new(),
            corners,
            runs,
            trims,
            claim: fitted
                .iter()
                .map(|(_, _, c)| claim_of(*c))
                .fold(0.0, f64::max),
            locals: OnceCell::new(),
            grazes,
            flat,
        })
    }
}

/// Each NURBS face read as its plane, with that plane's normal, and each face read as a
/// cylinder, with that cylinder (module doc, "Flat faces as their planes", continuing
/// boundaries; "A net on its partner's cylinder").
fn leans([a, b]: [Face<'_>; 2], simpler: Option<&Simpler>) -> [Option<FlatRead>; 2] {
    match simpler {
        Some((_, planes, off)) => {
            let mut out = [None, None];
            for ((slot, face), plane) in out.iter_mut().zip([a, b]).zip(planes) {
                match (face.surface(), plane) {
                    (Surface::Nurbs(_), Surface::Plane(p)) => {
                        *slot = Some((Lean::Plane(p.frame().z().as_vec(), *off), OnceCell::new()));
                    }
                    // A wall asked as its cylinder beside a ball ([`ball_on_wall`]).
                    (Surface::Nurbs(_), Surface::Cylinder(_)) if off.is_some() => {
                        *slot = Some((Lean::Ball, OnceCell::new()));
                    }
                    (_, Surface::Cylinder(c)) => {
                        *slot = Some((Lean::Cylinder(*c), OnceCell::new()));
                    }
                    (Surface::Nurbs(_), Surface::Sphere(_)) => {
                        *slot = Some((Lean::Ball, OnceCell::new()));
                    }
                    _ => {}
                }
            }
            out
        }
        None => [None, None],
    }
}

/// What is scored for the crossing of a pair.
pub(super) struct ToScore<'s> {
    /// The crossings answered, and after them the faces' boundaries on a surface they share, each
    /// against the other face.
    pub(super) items: Vec<Item<'s>>,
    /// How many of the items are crossings answered.
    pub(super) before: usize,
    /// Whether the two faces are one surface anywhere.
    pub(super) coincident: bool,
}

/// What is scored for the crossing of `pair`. The pair ends here where the faces are proved to cross, to
/// lie on each other or to stand apart.
pub(super) fn items<'s, 'b: 's>(
    meeting: &Meeting<'b>,
    joints: &Joints,
    form: &'s ClosedForm,
    answers: &Answers,
    fitted: &'s [Fitted<'s>],
    pair: &Pair<'b>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<ToScore<'s>, Ended> {
    let &Meeting { a, b, allowed, .. } = meeting;
    let limit = meeting.limit();
    let &Joints {
        ref shared, apart, ..
    } = joints;
    let shared_bounds: Vec<&Bound<'_>> = pair.bounds[0]
        .iter()
        .filter(|x| shared.contains(&x.edge))
        .collect();
    let mut items: Vec<Item<'s>> = Vec::new();
    let coincident = of_closed_form(
        meeting,
        joints,
        form,
        pair,
        &shared_bounds,
        &mut items,
        budget,
        stop,
        out,
    )?;
    of_branches(
        meeting,
        fitted,
        pair,
        &shared_bounds,
        &mut items,
        budget,
        stop,
        out,
    )?;
    let one = OneSurface::of(
        meeting,
        coincident,
        answers,
        pair,
        &shared_bounds,
        budget,
        stop,
    )?;
    let before = items.len();
    // Two faces the closed forms' tolerance reads as one surface may stand the resolution apart
    // (module doc, "Exactly the resolution").
    if one.coincident && shared.is_empty() && meeting.corners().is_empty() {
        match stand_apart([a, b], limit, budget, stop) {
            Ok(Place::Two) => return Err(Ended::Answered),
            Ok(Place::Open) => {
                out.undecided.push(meeting.open(Why::Precision));
                return Err(Ended::Answered);
            }
            Ok(Place::One) => {}
            Err(h) => return meeting.halt(h, out),
        }
    }
    if one.coincident {
        one.boundaries(shared, pair, &mut items);
        if items.len() == before && !apart && !answers.unsettled {
            return laid(meeting, pair, budget, stop, out);
        }
    }
    // Two faces that part slowly from an edge they share: the shared piece is the tip of the wedge
    // between them, and the rims in it cross nothing (module `parting`, row PF13385).
    // perf: asked before the rims are scored, which for such a pair can take the whole budget.
    if items.len() > before && !shared.is_empty() && !answers.unsettled {
        let part = parting::faces_only_part(
            [a.surface(), b.surface()],
            [&pair.bounds[0].list, &pair.bounds[1].list],
            shared,
            [allowed, meeting.zone],
            budget,
            stop,
        );
        match part {
            Err(h) => return meeting.halt(h, out),
            Ok(false) => {}
            Ok(true) => items.truncate(before),
        }
    }
    Ok(ToScore {
        items,
        before,
        coincident: one.coincident,
    })
}

/// Adds the crossing curves of the closed form, where it answers the pair, to `items`; whether it finds
/// the faces one surface.
fn of_closed_form<'s>(
    meeting: &Meeting<'_>,
    joints: &Joints,
    form: &'s ClosedForm,
    pair: &Pair<'_>,
    shared_bounds: &[&Bound<'_>],
    items: &mut Vec<Item<'s>>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<bool, Ended> {
    let &Meeting {
        a,
        b,
        zone,
        size,
        allowed,
        ..
    } = meeting;
    let smooth_joint = joints.smooth_joint;
    let mut coincident = false;
    match &form.closed {
        Some(Intersection::Pieces { curves, .. }) => {
            shallow_crossings(meeting, curves, pair, budget, stop, out)?;
            // Which sides of a ball and its wall hold no crossing (module doc, "A ball and its
            // wall a rounding off"), asked at the first circle left beside a smooth joint.
            let mut sides: Option<Option<beside::Sides>> = None;
            for c in curves.iter().filter(|c| c.contact == Contact::Transversal) {
                let claim = claim_of(counted(c, allowed));
                let spans = unshared(
                    &c.curve,
                    c.span,
                    shared_bounds,
                    // Followed by where the curve is, not by where the true branch may be: a wider
                    // reach would leave a crossing beside the edge unscored.
                    2.0 * allowed + claim_of(c.near),
                    None,
                    None,
                    budget,
                    stop,
                );
                let spans = match spans {
                    Ok(s) => s,
                    Err(h) => return meeting.halt(h, out),
                };
                if spans.is_empty() {
                    continue;
                }
                if smooth_joint && matches!(c.curve, Curve::Circle(_)) {
                    let known = match sides.take() {
                        Some(known) => known,
                        None => match beside::sides([a, b], (allowed, zone, size), budget, stop) {
                            Ok(read) => read,
                            Err(h) => return meeting.halt(h, out),
                        },
                    };
                    let clear = known.as_ref().is_some_and(|k| k.clears(&c.curve));
                    sides = Some(known);
                    if clear {
                        continue;
                    }
                }
                for (s0, s1) in spans {
                    items.push(Item {
                        claim,
                        placed: branch_within(c, allowed).is_some()
                            || c.on_surfaces.is_none_or(|d| d < c.near),
                        ..Item::on(&c.curve, s0, s1)
                    });
                }
            }
        }
        // Only a piece with width makes the faces one surface, as for the traced answer: a
        // closed form's piece of no width (two extrusions of one circle meeting end to end
        // along a ruling, PF2021) is a touch.
        Some(Intersection::Coincident(pieces)) => {
            coincident = pieces
                .iter()
                .any(|o| o.has_width(form.charted_on(meeting)[0], allowed));
        }
        _ => {}
    }
    Ok(coincident)
}

/// A shallow but genuine crossing may be tagged tangent by the sweep intersector's angular policy.
/// A further witness may reject the pair, but never declare a pair clean.
/// One left open stays in `out` whatever the other places of the pair turn out to be
/// ([`Undecided::FacesCross`](crate::findings::Undecided::FacesCross)).
fn shallow_crossings(
    meeting: &Meeting<'_>,
    curves: &[IntersectionCurve],
    pair: &Pair<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), Ended> {
    let &Meeting {
        a,
        b,
        ia,
        ib,
        allowed,
        ..
    } = meeting;
    if [a, b]
        .iter()
        .all(|face| matches!(face.surface(), Surface::Nurbs(_)))
    {
        let mut shallow_open = false;
        for c in curves
            .iter()
            .filter(|c| c.contact == Contact::Tangent && matches!(c.curve, Curve::Line(_)))
        {
            let mut pending = vec![c.span];
            while let Some(span) = pending.pop() {
                let mid = span.mid();
                let p = c.curve.point(mid);
                let radius = shallow::witness([a, b], p, allowed, budget, stop);
                if stop.check().is_err() {
                    return Err(CheckError::Cancelled.into());
                }
                if budget.used() > budget.limit() {
                    return meeting.halt(Halt::Exhausted, out);
                }
                let Some(shallow::Witness { radius, resolved }) = radius else {
                    continue;
                };
                // A shared vertex owns the whole witness ball. If its
                // record ends along the ruling, try the exposed halves
                // independently. Convexity holds a straight half with
                // both ends in the same record. Every new candidate
                // must still pass the full interior root proof.
                if let Some(k) = pair.corners.iter().find(|k| k.holds_point(p, radius)) {
                    if span.min() < mid && mid < span.max() {
                        for end in [span.max(), span.min()] {
                            if !k.holds_point(c.curve.point(end), 0.)
                                && let Some(part) = Extent1d::new(end.min(mid), end.max(mid))
                            {
                                pending.push(part);
                            }
                        }
                    }
                    continue;
                }
                let mut lo = f64::INFINITY;
                for k in [0, 1] {
                    match pair.signed(k, p, Some(UvSide::Inside), budget, stop) {
                        Ok((v, ..)) => {
                            lo = lo.min((Ivl::from(v.lo) - Ivl::from(radius)).lo);
                        }
                        Err(h) => return meeting.halt(h, out),
                    }
                }
                if lo > allowed
                    && let Some(depth) = Bracket::new(lo, f64::INFINITY)
                {
                    if resolved
                        && pair.corners.iter().all(|k| {
                            k.holds().is_none_or(|r| {
                                (p - k.at).length() > (r + radius) * (1. + 4. * f64::EPSILON)
                            })
                        })
                    {
                        out.list.push(Finding::FacesCross {
                            a: ia,
                            b: ib,
                            witness: p,
                            depth,
                            allowed: Length::from_mm(allowed),
                        });
                        return Err(Ended::Answered);
                    }
                    // A narrow root does not settle the other rulings
                    // or the branches still to be scored below.
                    if !shallow_open {
                        out.undecided.push(meeting.open(Why::Enclosure));
                        shallow_open = true;
                    }
                }
            }
        }
    }
    Ok(())
}

/// Adds the traced crossings to `items`, without what follows an edge the faces share.
fn of_branches<'s>(
    meeting: &Meeting<'_>,
    fitted: &'s [Fitted<'s>],
    pair: &Pair<'_>,
    shared_bounds: &[&Bound<'_>],
    items: &mut Vec<Item<'s>>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), Ended> {
    let &Meeting { a, b, allowed, .. } = meeting;
    for (curve, br, c) in fitted {
        let claim = claim_of(*c);
        let tol = 2.0 * allowed + claim;
        // A branch follows a shared edge only on the edge's own sheet of each face (module
        // doc, "Followed edges"): the edge's pcurve on each face, and the branch's, at each
        // sample and its foot.
        // perf: two surface points per follow sample of a branch near a shared edge.
        let sheet = |bd: &Bound<'_>, t: f64, s: f64| {
            let edge_uv = [
                bd.uv,
                pair.bounds[1]
                    .iter()
                    .find(|x| x.edge == bd.edge)
                    .and_then(|x| x.uv),
            ];
            let q = bd.curve.point(t);
            // A closed branch's feet are unwrapped past its ends.
            let d = br.curve.domain();
            let s = if (d.min()..=d.max()).contains(&s) {
                s
            } else {
                d.min() + (s - d.min()).rem_euclid(d.max() - d.min())
            };
            [a.surface(), b.surface()]
                .into_iter()
                .zip(edge_uv)
                .zip(&br.pcurves)
                .all(|((surface, on_edge), on_branch)| {
                    on_edge.is_none_or(|e| {
                        let mid = between(surface, e.point(t), on_branch.point(s));
                        (surface.point(mid) - q).length() <= tol
                    })
                })
        };
        let spans = unshared(
            curve,
            br.curve.domain(),
            shared_bounds,
            tol,
            Some(allowed - claim),
            Some(&sheet),
            budget,
            stop,
        );
        let residual = br.certificate.on_surface.map(|o| match o {
            OnSurface::Exact => 0.0,
            OnSurface::Within(r) => r.mm(),
        });
        for (s0, s1) in match spans {
            Ok(s) => s,
            Err(h) => return meeting.halt(h, out),
        } {
            items.push(Item {
                claim,
                branch: Some((&br.pcurves, residual)),
                away: br.certificate.away,
                placed: matches!(br.certificate.curve, CurveBound::ToIntersection(_)),
                ..Item::on(curve, s0, s1)
            });
        }
    }
    Ok(())
}

/// Where the two faces are one surface.
struct OneSurface {
    /// Whether they are anywhere.
    coincident: bool,
    /// Whether that is read over the whole faces.
    whole: bool,
    /// Else the places of the asks that found it.
    near: Vec<Scope>,
}

impl OneSurface {
    /// What `answers` say of it; `coincident` is the closed form's answer.
    fn of(
        meeting: &Meeting<'_>,
        mut coincident: bool,
        answers: &Answers,
        pair: &Pair<'_>,
        shared_bounds: &[&Bound<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, CheckError> {
        let &Meeting { a, allowed, .. } = meeting;
        // Only a shared piece with width makes the faces one surface there; one of no width is
        // where the patches only touch within the coincidence (`Overlap::has_width`, as the
        // boolean reads it), and the faces' boundaries are not asked against each other for it.
        let wide = |r: &SharedRegion| match r {
            SharedRegion::Polygon(o) => o.has_width(a.surface(), allowed),
            SharedRegion::InBothFaces(_) => true,
        };
        // A closed form's shared piece (or the one surface a tied fold is proved on) is read over
        // the whole faces; a traced one only where its ask lies (module doc, "A shared piece found
        // by an ask").
        let mut whole = coincident;
        let mut near: Vec<Scope> = Vec::new();
        let (mut wedge, mut clear) = (false, Vec::new());
        for (n, (t, (images, pad))) in answers.traced.iter().zip(&answers.scopes).enumerate() {
            if t.coincident.iter().any(wide) {
                // Two rounds beside the crossing of their rails are no one surface (module `crown`).
                let read = match answers.crowned.get(&n) {
                    Some(c) => c.read(pair, shared_bounds, budget, stop)?,
                    None => crown::Reading::Open,
                };
                match read {
                    crown::Reading::Wedge => {
                        wedge = true;
                        continue;
                    }
                    crown::Reading::Clear => {
                        clear.push((images, pad));
                        continue;
                    }
                    crown::Reading::Open => {}
                }
                coincident = true;
                match Scope::of(images, pad + 2.0 * allowed) {
                    Some(x) => near.push(x),
                    None => whole = true,
                }
            }
        }
        // Beside no wedge of the pair, a shared piece they have no edge at is scored as any.
        for (images, pad) in clear.iter().filter(|_| !wedge) {
            coincident = true;
            match Scope::of(images, *pad + 2.0 * allowed) {
                Some(x) => near.push(x),
                None => whole = true,
            }
        }
        Ok(Self {
            coincident,
            whole,
            near,
        })
    }

    /// Adds each face's boundary there, but the `shared` edges, to `items`, against the other face.
    fn boundaries<'b>(&self, shared: &[EdgeId], pair: &Pair<'b>, items: &mut Vec<Item<'b>>) {
        for (k, other) in [(0, 1), (1, 0)] {
            let mine = pair.bounds.get(k).map_or(&[][..], |v| &v[..]);
            for bd in mine.iter().filter(|x| !shared.contains(&x.edge)) {
                let all = (bd.over.min(), bd.over.max());
                let stretches = if self.whole {
                    vec![all]
                } else {
                    stretches_in(&self.near, bd.curve, all)
                };
                for (s0, s1) in stretches {
                    items.push(Item {
                        target: Target::Against(other),
                        uv: bd.uv,
                        ..Item::on(bd.curve, s0, s1)
                    });
                }
            }
        }
    }
}

/// One surface, the same edges bounding both: the faces are one region or
/// its complement, and faces that leave a shared edge apart are not one.
fn laid<T>(
    meeting: &Meeting<'_>,
    pair: &Pair<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<T, Ended> {
    let &Meeting {
        ia, ib, allowed, ..
    } = meeting;
    let laid = match pair.laid(budget, stop) {
        Ok(l) => l,
        Err(h) => return meeting.halt(h, out),
    };
    match laid {
        Some((witness, depth)) => out.list.push(Finding::FacesCross {
            a: ia,
            b: ib,
            witness,
            depth,
            allowed: Length::from_mm(allowed),
        }),
        None => out.undecided.push(meeting.open(Why::Enclosure)),
    }
    Err(Ended::Answered)
}
