// Written for solidcorex. Apache-2.0.
//! Whether the faces of shells apart touch, where they do not cross (module doc of
//! [`cross`](super), "Shells touching").

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_ssi::analytic::{Contact, Intersection};
use scx_ssi::general::{CurveBound, SharedRegion, Traced};

use super::closed_form::ClosedForm;
use super::meeting::Meeting;
use super::{Item, Outcome, Pair, Touch, claim_of, halt, kept, rims, scored, unplaced};
use crate::error::CheckError;
use crate::findings::{Finding, Undecided};
use crate::gaps::Found;

impl Touch {
    /// Faces of shells that share neither and meet at a vertex, on no edge: their contacts too
    /// (module doc, shells touching).
    pub(super) fn of(meeting: &Meeting<'_>, form: &ClosedForm, traced: &[Traced]) -> Self {
        let &Meeting { a, allowed, .. } = meeting;
        let (closed, charted_on) = (&form.closed, form.charted_on(meeting));
        let mut t = Self {
            curves: Vec::new(),
            points: Vec::new(),
        };
        if let Some(Intersection::Pieces { curves, points }) = closed {
            for c in curves.iter().filter(|c| c.contact != Contact::Transversal) {
                t.curves.push((c.curve.clone(), c.near, c.span));
            }
            t.points.extend(points.iter().map(|p| (p.point, 0.0)));
        }
        if let Some(Intersection::Coincident(pieces)) = closed {
            let [on, _] = charted_on;
            for o in pieces.iter().filter(|o| !o.has_width(on, allowed)) {
                t.points.extend(o.on_a.iter().map(|&q| (on.point(q), 0.0)));
            }
        }
        for tr in traced {
            for br in &tr.branches {
                if let CurveBound::ToSurfaces(d) = br.certificate.curve
                    && !unplaced(br)
                    && scored(br).is_none()
                {
                    t.curves
                        .push((Curve::Nurbs(br.curve.clone()), d, br.curve.domain()));
                }
            }
            t.points.extend(tr.touches.iter().map(|p| (p.point, 0.0)));
            // A shared piece of no width is a touch (module doc, coincident surfaces).
            for r in &tr.coincident {
                if let SharedRegion::Polygon(o) = r
                    && !o.has_width(a.surface(), allowed)
                {
                    t.points
                        .extend(o.on_a.iter().map(|&q| (a.surface().point(q), 0.0)));
                }
            }
        }
        t
    }
}

/// Scores the contact of two faces that do not cross: every one of `items`, scored for the crossing,
/// and `touch` besides. `pair` is what the crossing was scored on.
pub(super) fn contact<'s>(
    meeting: &Meeting<'_>,
    pair: Pair<'_>,
    mut items: Vec<Item<'s>>,
    touch: &'s Touch,
    in_closed_form: bool,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let &Meeting {
        body,
        a,
        b,
        ia,
        ib,
        size,
        allowed,
        ..
    } = meeting;
    let limit = meeting.limit();
    let touch_open = |why| Undecided::ShellsTouch {
        a: ia,
        b: ib,
        allowed: Length::from_mm(allowed),
        why,
    };
    // What the strips cut off before the pair was traced is asked by the rims (module doc); a
    // closed form was asked whole.
    let edges = pair.bounds.clone();
    let asked = if in_closed_form {
        None
    } else {
        let (rims, at) = (edges.each_ref().map(|b| &***b), (allowed, size, limit));
        match rims::ask(body, [a, b], rims, meeting.corners(), at, budget, stop) {
            Ok(r) => Some(r),
            Err(h) => return halt(h, touch_open, out),
        }
    };
    match &asked {
        Some(rims::Rims::Touch(witness)) => {
            out.list.push(Finding::ShellsTouch {
                a: ia,
                b: ib,
                witness: *witness,
                allowed: Length::from_mm(allowed),
            });
            return Ok(());
        }
        // No crossing item holds a contact but a shared vertex's (module `rims`, row PF7315).
        Some(rims::Rims::Clear) => items.clear(),
        Some(rims::Rims::Open(..)) | None => {}
    }
    let left_open = |asked: &Option<rims::Rims<'_>>, out: &mut Found| {
        if let Some(rims::Rims::Open(why, _)) = asked {
            out.undecided.push(touch_open(*why));
        }
        Ok(())
    };
    if items.is_empty() && touch.curves.is_empty() && touch.points.is_empty() {
        return left_open(&asked, out);
    }
    // The faces do not cross: whether their shells touch (module doc). Every item scored for
    // the crossing, and the contacts besides.
    let crossings = items.len();
    for c in &touch.curves {
        items.push(Item {
            claim: claim_of(c.1),
            ..Item::on(&c.0, c.2.min(), c.2.max())
        });
    }
    let pair = Pair {
        offset: 2.0 * allowed,
        kept: kept(meeting.corners(), allowed),
        ..pair
    };
    let mut touched = pair.touch(&items, &touch.points, budget, stop)?;
    // A closed form's crossing line may stay by both faces for some way past a shared vertex they
    // leave at a small angle: the rims say whether they leave (module doc, "Shells touching").
    // perf: PF6547: the rims' search on a pair whose closed form does not clear it of a touch.
    let asked = if asked.is_none() && !matches!(touched, Outcome::Clean) {
        let (rims, at) = (
            pair.bounds.each_ref().map(|b| &***b),
            (allowed, size, limit),
        );
        match rims::ask(body, [a, b], rims, meeting.corners(), at, budget, stop) {
            Ok(r) => {
                if matches!(r, rims::Rims::Clear) {
                    items.drain(..crossings);
                    touched = pair.touch(&items, &touch.points, budget, stop)?;
                }
                Some(r)
            }
            Err(h) => return halt(h, touch_open, out),
        }
    } else {
        asked
    };
    let reach = Length::from_mm(allowed);
    match touched {
        Outcome::Clean => return left_open(&asked, out),
        Outcome::Over { witness, .. }
            if asked.as_ref().is_some_and(|r| {
                let (rims, at) = (pair.bounds.each_ref().map(|b| &***b), [allowed, pair.width]);
                r.vertex_owns(witness, rims, at, budget, stop)
            }) =>
        {
            return left_open(&asked, out);
        }
        Outcome::Over { witness, .. } => out.list.push(Finding::ShellsTouch {
            a: ia,
            b: ib,
            witness,
            allowed: reach,
        }),
        Outcome::Open { why, .. } => out.undecided.push(Undecided::ShellsTouch {
            a: ia,
            b: ib,
            allowed: reach,
            why,
        }),
    }
    Ok(())
}
