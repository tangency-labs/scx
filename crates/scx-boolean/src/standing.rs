// Written for solidcorex. Apache-2.0.
//! What an edge records once an operation has it bound a face on another surface than the one it
//! was made on (rows PF8506, PF8592): a face merged into another, a lens collapsed, an edge of one
//! operand along an edge or in a face of the other. Its record is of the walls it had: it says
//! nothing of how far the edge stands off the new one.

use std::sync::Arc;

use scx_brep::{Draft, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_surface::{Aim, Bracket, GapError, Short, Surface, curve_surface_gap_then};

use crate::error::{BooleanDefect, BooleanError};

/// Makes the record of the draft's `edge` one of `surface` too, which a face it bounds is about to
/// be written on: by the edge's certified gap from it, as [`restated`] says. An edge that states no
/// length is left as it is: that says within the resolution, which the loops writer holds it to.
// perf: one gap search for each edge that states a length, to a 1024th of the zone, carried on
// only where that does not decide whether the record holds as it is. The search has a budget of its
// own ([`work`]), charged to the operation as one unit: running out leaves the record owing
// its proof ([`Owed::OtherWallGap`]), not the operation refused.
// A net's took 3.4M instructions, 7.6 % of a union with 41 of them.
pub(crate) fn restate(
    draft: &mut Draft,
    edge: EdgeId,
    surface: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(view) = draft.edge(edge) else {
        return Err(BooleanError::Defect(BooleanDefect::Draft));
    };
    let g = view.geometry();
    let (EdgeShape::Curve { curve, interval }, Some(had)) = (&g.shape, g.accuracy.as_deref())
    else {
        return Ok(());
    };
    let Some(acc) = had.stated().map(|a| a.length().mm()) else {
        return Ok(());
    };
    let covered = proved(had, acc);
    budget.charge(1)?;
    let aim = Aim::Width(zone / 1024.0);
    let gap = match curve_surface_gap_then(
        curve,
        interval,
        surface,
        aim,
        if covered > 0.0 {
            Aim::Against(covered)
        } else {
            aim
        },
        |b| covered > 0.0 && b.lower() <= covered && b.upper() > covered,
        &mut work(curve),
        stop,
    ) {
        // Both hold the gap, so their common part does.
        Ok((first, Some(then))) => Bracket::new(
            first.lower().max(then.lower()),
            first.upper().min(then.upper()),
        ),
        Ok((first, None)) => Some(first),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => return Err(BooleanError::Cancelled),
        Err(GapError::Undecided { reached, .. }) => Some(reached),
        Err(_) => None,
    };
    // How far apart copies of the points read may stand: a gap no wider is rounding, not a wall.
    let scale = [interval.min(), interval.max()]
        .map(|t| curve.point(t))
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max);
    let now = restated(had, gap, zone, rounding_of_copies(scale).mm());
    if let Some(now) = now {
        let slot = &mut draft
            .edge_mut(edge)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
            .accuracy;
        scx_brep::op::rewrite(slot, Some(Arc::new(now)));
    }
    Ok(())
}

/// The points the search of a curve's gap evaluates at most: as a use's own search has
/// (`scx_brep`'s `gap_work`), by the knots, since every span is read before anything is bounded.
fn work(curve: &Curve) -> Budget {
    let knots = match curve {
        Curve::Nurbs(n) => n.knots().len(),
        _ => 0,
    };
    Budget::new(4096_u64.saturating_add(8_u64.saturating_mul(knots as u64)))
}

/// The distance `r`, which states the length `acc`, is of: its certificate's own bound, else `acc`.
const fn proved(r: &Recorded, acc: f64) -> f64 {
    match r.basis {
        Basis::Certified(c) | Basis::Unproven(c) => c.bound.mm(),
        Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => acc,
    }
}

/// What an edge recorded as `had` records once it bounds a wall whose distance from it the bracket
/// `gap` holds (`None`: no search bounds it). `None` where `had` stays: it holds as it is, or says
/// nothing of a distance from a wall (no length, or its ends' alone). `rounding` is how far apart
/// copies of its points may stand.
///
/// - The gap proved within what `had` is of, or past it but of no more than `rounding`, or proved
///   past it and bounded within the edge's reach (its length, at least the `zone`) and a 1024th of
///   the zone: [`farther`], by the gap's upper end. The end itself is certified, never less.
/// - Proved past it with a wider bracket: the zone, at least, owing the proof ([`owing`]).
/// - Proved past the reach: the length as it was, for the loops writer to refuse the edge or record
///   its gap, and owing the proof, so no certificate of the old walls is left whatever it does.
/// - Undecided: the length as it was, owing the proof. Nothing shows it short, and nothing proves it
///   of the new wall.
fn restated(had: &Recorded, gap: Option<Bracket>, zone: f64, rounding: f64) -> Option<Recorded> {
    let acc = had.stated()?.length().mm();
    if let Basis::Certified(c) | Basis::Unproven(c) = had.basis
        && matches!(c.claim, Claim::EndsAtVertex(_))
    {
        return None;
    }
    let (covered, reach) = (proved(had, acc), acc.max(zone));
    let now = match gap {
        Some(g) if g.upper() <= covered.max(rounding) => {
            return farther(had, g.upper());
        }
        Some(g) if g.lower() > covered && g.upper() <= reach + zone / 1024.0 => {
            return farther(had, g.upper());
        }
        Some(g) if g.lower() > covered && g.lower() <= reach => owing(had, zone)?,
        _ => owing(had, 0.0)?,
    };
    (now != *had).then_some(now)
}

/// `had` with a length of at least `least`, owing its distance from the wall it bounds now
/// ([`Owed::OtherWallGap`]) beside what it owed. A certificate of the walls it had goes.
fn owing(had: &Recorded, least: f64) -> Option<Recorded> {
    Some(Recorded {
        acc: Accuracy::new(had.acc.length().max(Length::from_mm(least)))?,
        basis: Basis::Sampled {
            owed: Owed::OtherWallGap,
        }
        .join(had.basis),
    })
}

/// What an edge recorded as `had` records once it bounds another wall, proved to lie
/// within `far` of it: its curve and the surfaces it bounds now. `None` where the record says
/// nothing of a distance from them (no length stated, or its ends' alone), or holds as it is.
///
/// A certificate of the crossing of the old walls, or of each of them, still bounds the wall kept.
/// With `far` it bounds both walls by the larger, each on its own: where they cross is not known
/// from it. The length stated is no less than before.
pub(crate) fn farther(had: &Recorded, far: f64) -> Option<Recorded> {
    let acc = had.stated()?.length();
    let far = Length::from_mm(far);
    let on_walls = |bound: Length, method: Method| Cert {
        claim: Claim::CurveOnSurfaces,
        bound,
        method,
        reads: Reads::NONE,
    };
    let of = |c: Cert| {
        if c.bound > far {
            on_walls(c.bound, c.method)
        } else {
            on_walls(far, Method::Interval)
        }
    };
    let basis = match had.basis {
        Basis::Certified(c) | Basis::Unproven(c) if matches!(c.claim, Claim::EndsAtVertex(_)) => {
            return None;
        }
        Basis::Certified(c)
            if matches!(c.claim, Claim::CurveToIntersection | Claim::CurveOnSurfaces) =>
        {
            Basis::Certified(of(c))
        }
        // a certificate of anything else proves no distance from the wall kept
        Basis::Certified(c) | Basis::Unproven(c) => Basis::Unproven(of(c)),
        kept @ (Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_)) => kept,
    };
    let least = match basis {
        Basis::Certified(c) | Basis::Unproven(c) => c.bound,
        Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => far,
    };
    let now = Recorded {
        acc: Accuracy::new(acc.max(least))?,
        basis,
    };
    (now != *had).then_some(now)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each kind of record an edge may have, carried to a wall proved within 5e-6: the certificate
    /// covers both walls whatever the length beside it, and claims no crossing of them; a wider
    /// length, an owed proof and a length not stated stay (PF8506).
    #[test]
    fn a_certificate_is_not_kept_for_another_wall() {
        let mm = Length::from_mm;
        let rec = |acc: f64, basis: Basis| Recorded {
            acc: Accuracy::new(mm(acc)).unwrap(),
            basis,
        };
        let cert = |claim: Claim, bound: f64, method: Method| Cert {
            claim,
            bound: mm(bound),
            method,
            reads: Reads::NONE,
        };
        let far = 5e-6;
        let read = Reads::new(&[7]).unwrap();
        let (cross, walls) = (Claim::CurveToIntersection, Claim::CurveOnSurfaces);
        // the length, the certificate's bound and method: before, and on the two walls
        for ((acc, bound), (acc_now, bound_now, method)) in [
            ((2e-12, 2e-12), (far, far, Method::Interval)),
            ((8e-6, 2e-12), (8e-6, far, Method::Interval)),
            ((8e-6, 6e-6), (8e-6, 6e-6, Method::Krawczyk)),
        ] {
            for claim in [cross, walls] {
                let had = Cert {
                    reads: read,
                    ..cert(claim, bound, Method::Krawczyk)
                };
                let want = cert(walls, bound_now, method);
                assert_eq!(
                    farther(&rec(acc, Basis::Certified(had)), far),
                    Some(rec(acc_now, Basis::Certified(want))),
                    "{acc:e} {bound:e} {claim:?}"
                );
                assert_eq!(
                    farther(&rec(acc, Basis::Unproven(had)), far),
                    Some(rec(acc_now, Basis::Unproven(want))),
                    "{acc:e} {bound:e} {claim:?}, not proved"
                );
            }
        }
        // a certificate already of each wall, and wide enough, is the same one
        let held = rec(8e-6, Basis::Certified(cert(walls, 6e-6, Method::Interval)));
        assert_eq!(farther(&held, far), None);
        // a proof of something else is none of the wall kept
        let net = Basis::Certified(cert(Claim::NetToDefinition, 1e-9, Method::Interval));
        let want = Basis::Unproven(cert(walls, far, Method::Interval));
        assert_eq!(farther(&rec(1e-9, net), far), Some(rec(far, want)));
        let owed = Owed::NurbsEdgeFoot;
        for basis in [Basis::Measured, Basis::Stated, Basis::Sampled { owed }] {
            assert_eq!(farther(&rec(1e-9, basis), far), Some(rec(far, basis)));
            assert_eq!(farther(&rec(8e-6, basis), far), None);
        }
        // no length stated, and one of the edge's ends alone
        assert_eq!(farther(&rec(0.0, Basis::Sampled { owed }), far), None);
        let end = Claim::EndsAtVertex(scx_num::cert::EdgeEnd::End);
        let ends = Basis::Certified(cert(end, 1e-9, Method::Interval));
        assert_eq!(farther(&rec(1e-9, ends), far), None);
    }

    /// A gap past the record is never certified as less than it is, however small: a line certified
    /// to nothing on its walls and 2^-43 off another, 100 from the origin, where copies of its points
    /// stand up to 3.6e-13 apart (PF8592).
    #[test]
    fn a_gap_inside_the_rounding_of_copies_is_certified_as_it_is() {
        let (zone, gap) = (1e-5, 512.0 * f64::EPSILON);
        let rounding = rounding_of_copies(100.0).mm();
        assert!(gap < rounding);
        for bound in [0.0, 1e-14] {
            for lower in [gap, 0.0] {
                let got = restated(&on(bound, bound), Bracket::new(lower, gap), zone, rounding);
                assert_eq!(got, Some(on(gap, gap)), "{bound:e} {lower:e}");
            }
        }
    }

    /// Where the search leaves the record disproved, past the edge's reach or undecided, no
    /// certificate of the walls it had stays, also where the length does; what it owed stays (PF8592).
    #[test]
    fn a_record_no_search_holds_on_the_wall_owes_it() {
        let zone = 1e-5;
        let owed = Owed::OtherWallGap;
        let owes = |acc: f64| rec(acc, Basis::Sampled { owed });
        for (what, had, gap, want) in [
            (
                "disproved, wide",
                on(1.05 * zone, zone),
                (1.01 * zone, 1.1 * zone),
                1.05 * zone,
            ),
            ("short, wide", on(1e-7, 1e-7), (2e-6, 3e-5), zone),
            (
                "past the reach",
                on(1e-7, 1e-7),
                (2.0 * zone, 2.1 * zone),
                1e-7,
            ),
            ("undecided", on(2e-13, 2e-13), (0.0, 1.06e-5), 2e-13),
        ] {
            let got = restated(&had, Bracket::new(gap.0, gap.1), zone, 1e-13);
            assert_eq!(got, Some(owes(want)), "{what}");
        }
        assert_eq!(
            restated(&on(1e-7, 1e-7), None, zone, 1e-13),
            Some(owes(1e-7))
        );
        // an older debt is kept beside it, and a second look changes nothing
        let old = Basis::Sampled {
            owed: Owed::NurbsEdgeFoot,
        };
        let got = restated(&rec(1e-7, old), None, zone, 1e-13).unwrap();
        assert_eq!(got.basis, Basis::Sampled { owed }.join(old));
        assert_eq!(restated(&got, None, zone, 1e-13), None);
        // the ends' record says nothing of a wall
        let ends = Cert {
            claim: Claim::EndsAtVertex(scx_num::cert::EdgeEnd::End),
            bound: Length::from_mm(1e-9),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        assert_eq!(
            restated(&rec(1e-9, Basis::Certified(ends)), None, zone, 1e-13),
            None
        );
    }

    fn rec(acc: f64, basis: Basis) -> Recorded {
        Recorded {
            acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
            basis,
        }
    }

    /// Certified within `bound` of its walls, stating `acc`.
    fn on(acc: f64, bound: f64) -> Recorded {
        let cert = Cert {
            claim: Claim::CurveOnSurfaces,
            bound: Length::from_mm(bound),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        rec(acc, Basis::Certified(cert))
    }
}
