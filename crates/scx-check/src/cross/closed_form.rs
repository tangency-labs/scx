// Written for solidcorex. Apache-2.0.
//! What the closed forms answer of a pair of faces: asked of the faces' own surfaces, or of the
//! simpler ones the faces are proved to lie on (module doc of [`cross`](super)).

use std::borrow::Cow;

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length, coincident};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection};
use scx_ssi::general::March;
use scx_surface::{Closed, Surface};

use super::joints::Joints;
use super::meeting::{Ended, Kept, Meeting, Question};
use super::{
    asks_closed_forms, ball_on_wall, ball_section, balls, crossing_planes, flat_coincident, node,
    on_one_sphere, one_ball, one_surface_overlap, over_faces, stands_over,
};
use crate::clearance::Limit;
use crate::error::CheckError;
use crate::findings::{Undecided, Why};
use crate::gaps::Found;
use crate::pair_debt::PairDebt;

/// A closed form asked of other surfaces than the faces' own, with the two, and how far a net is
/// off its own at most where they are not one surface.
pub(super) type Simpler = (Intersection, [Surface; 2], Option<f64>);

/// What the closed forms answer of a pair.
pub(super) struct ClosedForm {
    /// The planes, cylinders or balls the faces were asked as, where they were.
    pub(super) simpler: Option<Simpler>,
    /// The answer; `None` where the pair is to be traced.
    pub(super) closed: Option<Intersection>,
}

impl ClosedForm {
    /// The answer for the pair `meeting`: the one it has already where a tied fold proved one
    /// (`proved_one`). A pair that two closed forms prove apart ends here.
    pub(super) fn of(
        meeting: &Meeting<'_>,
        joints: &Joints,
        question: Question,
        proved_one: Option<Intersection>,
        kept: &mut Kept<'_, '_>,
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<Self, Ended> {
        let &Meeting {
            a,
            b,
            accs,
            res,
            allowed,
            ea,
            eb,
            ..
        } = meeting;
        let same_net = question.same_net;
        // The closed-form intersection: one unit (already charged and asked for a tied fold).
        if proved_one.is_none() && budget.charge(1).is_err() {
            out.undecided.push(meeting.open(Why::Exhausted));
            return Err(Ended::Answered);
        }
        proved_apart(
            meeting,
            joints,
            question,
            proved_one.as_ref(),
            budget,
            stop,
            out,
        )?;
        let simpler = on_simpler_surfaces(
            meeting,
            joints,
            question,
            proved_one.as_ref(),
            kept,
            budget,
            stop,
            out,
        )?;
        let closed = if proved_one.is_some() {
            proved_one
        } else if let Some((x, _, _)) = &simpler {
            Some(x.clone())
        } else if asks_closed_forms(a.surface(), b.surface()) {
            on_own_surfaces(meeting, question, budget, stop, out)?
        } else if same_net || a.surface() == b.surface() {
            // One surface in one parameterization (module doc, "One NURBS surface"): the faces
            // share every point of both their uv boxes, and nothing else is asked.
            Some(Intersection::Coincident(one_surface_overlap(
                a.surface().domain(),
                ea,
                eb,
            )))
        } else {
            // Two nets that are extrusions along one line (row PF7702), as the builder's
            // intersector reads them: where their profiles touch, the trace of what the strips
            // leave ends on a contact it cannot tell from a crossing.
            // perf: one net's rows compared a pair of nets, the second's where the first is an
            // extrusion, in place of the pair's trace where both are.
            let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
            analytic::one_sweep(a.surface(), &ea, b.surface(), &eb, reach, res)
        };
        Ok(Self { simpler, closed })
    }

    /// The surfaces the closed form's pieces are charted on: the faces' own, or their planes.
    pub(super) const fn charted_on<'s>(&'s self, meeting: &'s Meeting<'_>) -> [&'s Surface; 2] {
        match &self.simpler {
            Some((_, [pa, pb], _)) => [pa, pb],
            None => [meeting.a.surface(), meeting.b.surface()],
        }
    }
}

/// Ends a pair that shares no edge where two balls are proved apart, or a net and a wall proved to
/// meet at the wall's rim alone.
fn proved_apart(
    meeting: &Meeting<'_>,
    joints: &Joints,
    question: Question,
    proved_one: Option<&Intersection>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), Ended> {
    let &Meeting {
        a,
        b,
        zone,
        size,
        allowed,
        ..
    } = meeting;
    let (shared, check_contact) = (&joints.shared, question.check_contact);
    // Two balls' faces with a plane between them, square to the line of the centres (module doc,
    // "Two balls side by side", row PF8798): their boxes may well meet.
    if shared.is_empty() && !check_contact && meeting.corners().is_empty() {
        match balls::apart([a, b], (allowed, zone, size), budget, stop) {
            Ok(true) => return Err(Ended::Answered),
            Ok(false) => {}
            Err(h) => return meeting.halt(h, out),
        }
    }
    // A net and a wall that share a vertex and no edge, the net over the wall's rim there (module
    // doc, "A net over a wall's rim", row PF13292): the search does not end where they touch.
    if shared.is_empty() && !check_contact && proved_one.is_none() {
        match stands_over::meets_at_a_rim([a, b], meeting.corners(), (allowed, zone), budget, stop)
        {
            Ok(true) => return Err(Ended::Answered),
            Ok(false) => {}
            Err(h) => return meeting.halt(h, out),
        }
    }
    Ok(())
}

/// The closed form of a pair asked of a ball, a plane or a cylinder in a net's place, where the
/// net is proved to lie on it.
fn on_simpler_surfaces(
    meeting: &Meeting<'_>,
    joints: &Joints,
    question: Question,
    proved_one: Option<&Intersection>,
    kept: &mut Kept<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<Option<Simpler>, Ended> {
    let &Meeting {
        a,
        b,
        accs,
        res,
        zone,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    let smooth_joint = joints.smooth_joint;
    let check_contact = question.check_contact;
    let by_distance = question.by_distance(meeting);
    let march = kept.cells.march();
    let ball = on_balls(meeting, check_contact, proved_one, march, budget, stop, out)?;
    Ok(if let Some((x, on, off)) = ball {
        Some((x, on, Some(off)))
    } else if proved_one.is_none() && smooth_joint && !asks_closed_forms(a.surface(), b.surface()) {
        // Two faces each a plane or a NURBS face proved flat, or a cylinder and a NURBS face
        // proved on a cylinder, meeting at a smooth joint (module doc, "Flat faces as their
        // planes", "A net on its partner's cylinder"): asked of the closed forms as those
        // surfaces, and taken only where that answer is that they are one surface. Decided from
        // the geometry before anything is asked; any other answer leaves the pair to be asked as
        // before.
        // perf: one plane or cylinder recognition per NURBS face in such a pair (kept for its
        // other pairs), and one closed form a pair, in place of the joint's trace where they are
        // one surface.
        let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
        flat_coincident(
            [(a, ea), (b, eb)],
            zone,
            reach,
            res,
            &mut kept.flats,
            stop,
            budget,
        )
        .map(|(x, planes)| (x, planes, None))
    } else if proved_one.is_none()
        && check_contact
        && !by_distance
        && !asks_closed_forms(a.surface(), b.surface())
    {
        // The strips cut round a shared vertex take a contact along a rim with them: two
        // flat faces at an angle are asked as their planes, whole (module doc, "Shells
        // touching").
        // perf: PF6386: a plane recognition of each net of a pair of shells apart that
        // share a vertex, in place of the pair's trace where both are flat.
        crossing_planes([(a, ea), (b, eb)], allowed, accs, res, stop, budget)
            .map(|(x, planes, off)| (x, planes, Some(off)))
    } else {
        None
    })
}

/// The closed form of a pair with a net proved a ball, with the surfaces asked and how far the net
/// is off its own.
fn on_balls(
    meeting: &Meeting<'_>,
    check_contact: bool,
    proved_one: Option<&Intersection>,
    march: March,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<Option<(Intersection, [Surface; 2], f64)>, Ended> {
    let &Meeting {
        a,
        b,
        ia,
        ib,
        accs,
        res,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    // A plane and a net proved a ball are asked as their closed form too, whole, unless their
    // contact is asked ("A ball's net on a plane", row PF7719): decided from the two surfaces
    // before anything is asked.
    let ball = if proved_one.is_none() && !check_contact {
        ball_section([(a, ea), (b, eb)], allowed, accs, res, stop, budget)
    } else {
        None
    };
    // So are a cylinder's wall and a net proved a ball that cross at an angle ("A ball's net on a
    // wall", row PF7719), traced on regular charts of the two: the refusal of that trace is the
    // pair's.
    let ball = if ball.is_none() && proved_one.is_none() && !check_contact {
        match ball_on_wall([(a, ea), (b, eb)], allowed, res, march, stop, budget) {
            Ok(x) => x,
            Err(SsiError::Stopped) => return Err(CheckError::Cancelled.into()),
            Err(SsiError::Budget(_)) => {
                out.undecided.push(meeting.open(Why::Exhausted));
                return Err(Ended::Answered);
            }
            Err(cause) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause,
                });
                return Err(Ended::Answered);
            }
        }
    } else {
        ball
    };
    // And two faces of one ball, a net among them ("Two nets of one ball", row PF8328).
    Ok(if ball.is_none() && proved_one.is_none() {
        one_ball([a, b], allowed, res, stop, budget)
    } else {
        ball
    })
}

/// The closed form of the faces' own surfaces, each of the kinds that are asked one
/// ([`asks_closed_forms`]); `None` where there is none, or it leaves the pair to the trace.
fn on_own_surfaces(
    meeting: &Meeting<'_>,
    question: Question,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<Option<Intersection>, Ended> {
    let &Meeting {
        body,
        a,
        b,
        ia,
        ib,
        accs,
        res,
        zone,
        allowed,
        ea,
        eb,
        ..
    } = meeting;
    let check_contact = question.check_contact;
    let by_distance = question.by_distance(meeting);
    // The closed forms read the same reach: the intersector's tolerance is the largest
    // of the resolution and the accuracies it is given, so both are given as the reach.
    let reach = Accuracy::new(Length::from_mm(allowed)).map_or(accs, |r| [r, r]);
    // One sphere on two frames (module doc, "One sphere on two frames"; row PF3090): the
    // second face asked as the first's sphere, over that sphere's whole domain. Decided
    // from the two spheres before anything is asked.
    let (sb, eb_on) = match on_one_sphere(a.surface(), b.surface(), allowed) {
        Some((s, bx)) => (Cow::Owned(s), bx),
        None => (Cow::Borrowed(b.surface()), eb),
    };
    // A ball and a cylinder a rounding off touching inside it (`node` module doc, row
    // PF10173): the reading that leaves out what the walls share about the touch, taken only
    // where the faces there are proved to lie side by side. That says nothing of how near two
    // faces come that share a corner alone: a pair scored for that is asked as any other.
    let mut near = None;
    if !check_contact || by_distance {
        near = analytic::near_node(a.surface(), &ea, b.surface(), &eb, reach, res);
    }
    if let Some(n) = &near {
        match node::side_by_side(body, [a, b], n, (allowed, zone), budget, stop) {
            Ok(true) => {}
            Ok(false) => near = None,
            Err(h) => return meeting.halt(h, out),
        }
    }
    let met = match near {
        Some(n) => Closed::Solved(n.answer),
        None => over_faces(a.surface(), &ea, &sb, &eb_on, reach, res),
    };
    // A thin lens between a ring and a rod read as one touch by five places of it (PF5039).
    // perf: the closed form once more, for a ring torus and a cylinder alone.
    let how = (analytic::ThinLens::Touch, analytic::Places::Stated);
    if matches!(met, Closed::Solved(_))
        && analytic::ring_rod_sides_sampled(a.surface(), &ea, &sb, &eb_on, reach, res, how)
    {
        out.owed
            .extend([ia, ib].map(|f| (f, PairDebt::RingRodSide)));
    }
    Ok(match met {
        // Partly one surface (an extrusion partly in a plane): the traced answer reads
        // its crossings and its coincidence together. Two planes or two cylinders that are so only at
        // the pair's reach (rounded up, or widened by the record of an edge or a vertex; the walls are
        // exact) are asked where the check reads one place, under the resolution (module doc,
        // "Exact walls").
        // perf: one closed form more for two such walls found one surface.
        Closed::Solved(x @ (Intersection::Mixed { .. } | Intersection::Coincident(_))) => {
            let mixed = matches!(x, Intersection::Mixed { .. });
            let walls = matches!(
                (a.surface(), &*sb),
                (Surface::Cylinder(_), Surface::Cylinder(_))
                    | (Surface::Plane(_), Surface::Plane(_))
            );
            let own = walls.then(|| {
                let zone = coincident(res, Accuracy::ZERO, Accuracy::ZERO);
                let one = Limit::new(zone.mm(), res, &meeting.far).any_way(budget);
                let one = Length::from_mm(one);
                analytic::intersect_within(a.surface(), &ea, &sb, &eb_on, one, res)
            });
            match own {
                Some(Closed::Solved(own @ Intersection::Pieces { .. })) => Some(own),
                Some(Closed::Solved(own @ Intersection::Empty)) if !check_contact => Some(own),
                _ if mixed => None,
                _ => Some(x),
            }
        }
        Closed::Solved(x) => Some(x),
        _ => None,
    })
}
