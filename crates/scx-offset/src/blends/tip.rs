// Written for solidcorex. Apache-2.0.
//! The round tip of a lug whose side moves (row `PF9592`, Brett's D156).
//!
//! The tip follows a moved side: it comes off, the sides are carried on to the edge they meet in,
//! however far that is, and it goes back at its own radius on their new edge. With sides close to
//! parallel it goes far, `d / sin(2 h)` for a side moved `d` and a lean of `h` each: 8.6 mm for 0.3 at 1
//! degree. Where the tip would not be whole there, as it runs back past the lug's own base or into a
//! hole, a side moved in cuts it where it stands and the cut is told
//! ([`WarningKind::RoundCutBySide`]), and one moved out is refused by name
//! ([`BlendWhy::TipCannotFollow`]): left where it is, the tip would stand back from that side by a step.
//!
//! Sides that are parallel as far as the lug's length can tell ([`scx_local::flats_close_up`]) meet
//! nowhere ([`between_parallels`]). Their tip is the half round of a link's end, which blends no edge: it
//! stays, with nothing said. The reader of rounds ([`scx_local::blend::identify`]) asks the same of a
//! round near half a turn.

use std::collections::BTreeSet;

use scx_blend::InsertError;
use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{Brep, Entity, EntityChanges, FaceId, Origin};
use scx_local::{DeleteRefusal, LocalCause, LocalError, LocalRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;

use super::{Carried, Past, feet, past_opening, turn};
use crate::error::{OffsetError, TipWhy};
use crate::extinct::plane_of;

/// Why the rounds that come off and go back did not, where `e` is the refusal of that; `None` of any
/// other error. A defect, a stop and a spent grant say nothing of the tip: they stand as they are.
pub(super) fn off_by(e: &OffsetError) -> Option<TipWhy> {
    match e {
        _ if !e.declines() || e.out_of_work() => None,
        OffsetError::Local(
            LocalError::Refused(LocalRefusal::Delete(_))
            | LocalError::Unsupported(LocalCause::Delete(_)),
        ) => Some(TipWhy::NoEdge),
        OffsetError::Reblend(InsertError::BreaksThrough(_)) => Some(TipWhy::Hole),
        OffsetError::Reblend(_) => Some(TipWhy::NoRoom),
        _ => None,
    }
}

/// Whether the refusal `e` ([`off_by`]) is that of `c`, one of `of` rounds: one that names it, or one
/// that names no face while `c` is the only round, or the one that would not be whole where it goes.
pub(super) fn named(
    body: &Brep,
    asks: &[(FaceId, Length)],
    (c, of): (&Carried, usize),
    e: &OffsetError,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    if off_by(e).is_none() {
        return Ok(false);
    }
    match e {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
            DeleteRefusal::GapDoesNotClose { faces, .. },
        ))) => Ok(faces.contains(&c.face)),
        OffsetError::Reblend(_) => Ok(of == 1
            || past_opening(body, asks, c, Past::Part, (&mut *budget, stop))?
            || past_side(body, asks, c, (budget, stop))?),
        _ => Ok(false),
    }
}

/// Those of `rounds` that are a lug's tip ([`feet::Feet::is_tip`]), the work read noted.
pub(super) fn of(
    rounds: &[&Carried],
    read: &mut feet::Feet<'_>,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut each = || {
        let mut tips = BTreeSet::new();
        for c in rounds {
            if read.is_tip(c, cx)? {
                tips.insert(c.face);
            }
        }
        Ok(tips)
    };
    let tips = each();
    read.note(cx);
    tips
}

/// Whether the round `c`, following its two plane sides as `asks` move them, would touch one of them
/// past where that side ends now: the furthest corner it has from the edge the two meet in.
pub(super) fn past_side(
    body: &Brep,
    asks: &[(FaceId, Length)],
    c: &Carried,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let [Some(a), Some(b)] = c.supports.map(|s| plane_of(body, s)) else {
        return Ok(false);
    };
    let moved = |s: FaceId| asks.iter().find(|k| k.0 == s).map_or(0.0, |k| k.1.mm());
    let [d1, d2] = c.supports.map(moved);
    let g = a.outward.dot(b.outward);
    let turn = (1.0 - g * g).sqrt();
    // each side, the other's normal, and how far the round goes along it, away from the edge they meet in
    let sides = [
        (c.supports[0], a, b.outward, (g * d1 - d2) / turn),
        (c.supports[1], b, a.outward, (g * d2 - d1) / turn),
    ];
    for (s, own, other, goes) in sides {
        // in the side's plane, square to the edge and away from it
        let back = (own.outward * g - other) / turn;
        let (mut rail, mut end) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for u in body.face(s).into_iter().flat_map(scx_brep::Face::uses) {
            feet::pay((&mut *budget, stop))?;
            let h = (u.start().point() - own.origin).dot(back);
            end = end.max(h);
            if u.edge().fins().any(|f| f.face == c.face) {
                rail = rail.max(h);
            }
        }
        if rail + goes >= end {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether one of the sides of `c` is gone from the offset with the face changes `done`: the round,
/// gone back, came to rest past its end.
pub(super) fn lost_side(
    done: &EntityChanges<FaceId>,
    c: &Carried,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let gone = c.supports;
    if !gone.iter().any(|s| done.removed.binary_search(s).is_ok()) {
        return Ok(false);
    }
    let mut budget = cx.budget();
    turn::charged(cx, &mut budget, |budget, stop| {
        let mut left = [false; 2];
        for (_, from) in &done.created {
            for o in from {
                feet::pay((&mut *budget, stop))?;
                if let Origin::Face(f) | Origin::Offset(Entity::Face(f)) = o {
                    for (s, left) in gone.iter().zip(&mut left) {
                        *left |= s == f;
                    }
                }
            }
        }
        Ok(gone
            .iter()
            .zip(left)
            .any(|(s, left)| !left && done.removed.binary_search(s).is_ok()))
    })
}

/// Whether the round `c` lies between two flat sides that are parallel as far as their length can tell
/// ([`scx_local::flats_close_up`]): the sides' extent square to the round's axis.
///
/// **Cost.** A unit for each corner read, up to the first that tells them apart.
pub(super) fn between_parallels(
    body: &Brep,
    c: &Carried,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let [Some(a), Some(b)] = c.supports.map(|s| plane_of(body, s)) else {
        return Ok(false);
    };
    let (n1, n2) = (a.outward, b.outward);
    if n1.dot(n2) >= 0.0 {
        return Ok(false);
    }
    let edge = n1.cross(n2);
    for (s, n) in c.supports.into_iter().zip([n1, n2]) {
        // (exactly parallel sides give no direction, and no length tells them apart)
        let along = n.cross(edge) * (1.0 / edge.length());
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in body.face(s).into_iter().flat_map(scx_brep::Face::uses) {
            feet::pay((&mut *budget, stop))?;
            let h = (u.start().point() - a.origin).dot(along);
            (lo, hi) = (lo.min(h), hi.max(h));
            if scx_local::flats_close_up(n1, n2, hi - lo, body.resolution()) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The warnings of the rounds `staying`: one for each side of each that moves.
pub(super) fn cut_by(
    asks: &[(FaceId, Length)],
    carried: &[Carried],
    staying: &BTreeSet<FaceId>,
) -> Vec<Warning> {
    let moves = |s: &FaceId| asks.iter().any(|a| a.0 == *s && a.1.mm() != 0.0);
    let cut = carried.iter().filter(|c| staying.contains(&c.face));
    let mut told: Vec<(FaceId, FaceId)> = cut
        .flat_map(|c| c.supports.into_iter().filter(moves).map(|s| (c.face, s)))
        .collect();
    told.sort_unstable();
    let warn = |(tip, side)| Warning {
        entity: Entity::Face(tip),
        kind: WarningKind::RoundCutBySide { side },
    };
    told.into_iter().map(warn).collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::blends::Route;
    use scx_blend::Size;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_check::Why;
    use scx_num::frame::Frame;
    use scx_surface::blend::Section;

    /// What is no refusal of the part: a defect, a stop, a spent grant, however deep.
    fn no_refusals(face: FaceId) -> [OffsetError; 6] {
        let undecided = OffsetError::FacesUndecided {
            a: face,
            b: face,
            why: Why::Exhausted,
        };
        let spent = Budget::new(0).charge(1).unwrap_err();
        [
            OffsetError::Reblend(InsertError::Full),
            OffsetError::Reblend(InsertError::Exhausted(spent)),
            OffsetError::Reblend(InsertError::Stopped),
            OffsetError::Exhausted,
            OffsetError::Stopped,
            undecided,
        ]
    }

    /// None of them is read as a tip that can't follow, of a lone round either, and after a first try
    /// that was refused or came out wrong the second's stands, never the first's answer nor the tip's
    /// refusal. A refusal of the second leaves the first's.
    #[test]
    fn a_defect_and_spent_work_stay_what_they_are() {
        let (doc, mm) = (Document::default(), Length::from_mm);
        let mut plain = PlainCx::new();
        let body = scx_make::block(&Frame::WORLD, [mm(3.0); 3], &mut plain.cx(&doc))
            .unwrap()
            .body;
        let face = body.faces().next().unwrap().id();
        let c = Carried {
            face,
            supports: [face; 2],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        for e in no_refusals(face) {
            assert_eq!(off_by(&e), None, "{e:?}");
            let work = (&mut Budget::unlimited(), &Stop::new());
            assert!(!named(&body, &[], (&c, 1), &e, work).unwrap(), "{e:?}");
            for wrong in [None, Some((face, TipWhy::NoRoom))] {
                let first = Err(OffsetError::NoSolid);
                let told = super::super::after_second(first, Err(e.clone()), wrong);
                assert_eq!(told.err(), Some(e.clone()), "{wrong:?}");
            }
        }
        let refused = || OffsetError::NoSolid;
        let told = |wrong| {
            super::super::after_second(Err(OffsetError::NoFaces), Err(refused()), wrong).err()
        };
        assert_eq!(told(None), Some(OffsetError::NoFaces));
        assert!(matches!(
            told(Some((face, TipWhy::NoRoom))),
            Some(OffsetError::Unsupported(_))
        ));
    }

    /// Two parallel sides are read whole, a unit a corner: the exact grant tells, one unit less runs out
    /// and a stop is a stop, in either order of the sides.
    #[test]
    fn parallel_sides_are_paid_for_corner_by_corner() {
        let (doc, mm) = (Document::default(), Length::from_mm);
        let mut plain = PlainCx::new();
        let body = scx_make::block(&Frame::WORLD, [mm(3.0); 3], &mut plain.cx(&doc))
            .unwrap()
            .body;
        let flats: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let out = |f: FaceId| plane_of(&body, f).unwrap().outward;
        let a = *flats.first().unwrap();
        let b = flats
            .iter()
            .copied()
            .find(|&f| out(a).dot(out(f)) < -0.5)
            .unwrap();
        for supports in [[a, b], [b, a]] {
            let c = Carried {
                face: a,
                supports,
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
                route: Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            };
            let read = |units: u64, stop: &Stop| {
                let mut budget = Budget::new(units);
                between_parallels(&body, &c, &mut budget, stop).map(|p| (p, budget.used()))
            };
            let go = Stop::new();
            assert_eq!(read(8, &go).unwrap(), (true, 8));
            for units in 0..8 {
                assert!(matches!(read(units, &go), Err(OffsetError::Exhausted)));
            }
            let halt = Stop::new();
            halt.set();
            assert!(matches!(read(8, &halt), Err(OffsetError::Stopped)));
        }
    }
}
