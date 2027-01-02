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
//!
//! A lug whose sides, tip or ends are nets is read as the planes and the cylinder they are
//! ([`read_nets`]), and answers as a lug made of those.

use std::collections::BTreeSet;

use scx_blend::InsertError;
use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{Brep, Entity, EntityChanges, Face, FaceId, Origin};
use scx_local::{DeleteRefusal, LocalCause, LocalError, LocalRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Carried, PIN_TANGENCY_DEG, Past, feet, nets, past_opening, rail_normal, turn};
use crate::between::outward_flat;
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

/// Whether the round `c`, following its two plane sides as `asks` move them, is shown to touch one of them
/// past where that side ends once all of `asks` are moved ([`end_of`]). `false` shows nothing: the end is not
/// told, or the two are nearer than the places are known.
pub(super) fn past_side(
    body: &Brep,
    asks: &[(FaceId, Length)],
    c: &Carried,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let [Some(a), Some(b)] = c.supports.map(|s| plane_of(body, s)) else {
        return Ok(false);
    };
    let [d1, d2] = c.supports.map(|s| by(asks, s));
    let (n1, n2) = (a.outward, b.outward);
    let (g, edge) = (n1.dot(n2), n1.cross(n2));
    // (not by `1 - g * g`, which rounds to nothing where the sides still close up)
    let turn = edge.length();
    if turn == 0.0 {
        return Ok(false);
    }
    // each side, the way along it square to the edge and away from it, and how far the round goes that way
    let sides = [
        (c.supports[0], n1.cross(edge) / turn, (g * d1 - d2) / turn),
        (c.supports[1], edge.cross(n2) / turn, (g * d2 - d1) / turn),
    ];
    for (s, back, goes) in sides {
        let Some([rail, end]) = end_of(body, asks, (s, c), back, (&mut *budget, stop))? else {
            return Ok(false);
        };
        // a unit normal is stored to some 1e-16
        let doubt = body.resolution().zone().mm() + goes.abs() * (1e-15 / turn);
        if rail + goes > end + doubt {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How far `asks` move the face `f`, out positive.
fn by(asks: &[(FaceId, Length)], f: FaceId) -> f64 {
    asks.iter().find(|k| k.0 == f).map_or(0.0, |k| k.1.mm())
}

/// How far along `back` the flat face `side` is touched by the round `c` as it stands, and how far the
/// side reaches once `asks` are moved: its furthest corner, each where the three planes that meet there
/// come to meet. `None` where a corner is not one of three planes, or where a face that is moved stands
/// beside one of those planes and not at the corner: it may come to bound the side instead.
fn end_of(
    body: &Brep,
    asks: &[(FaceId, Length)],
    (side, c): (FaceId, &Carried),
    back: Vec3,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<[f64; 2]>, OffsetError> {
    let (mut rail, mut end) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut bounds: BTreeSet<FaceId> = BTreeSet::new();
    for u in body.face(side).into_iter().flat_map(Face::uses) {
        let corner = u.start();
        let at = corner.point() - Point3::ORIGIN;
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        for e in corner.edges() {
            feet::pay((&mut *budget, stop))?;
            faces.extend(e.fins().map(|f| f.face));
        }
        if faces.contains(&c.face) {
            rail = rail.max(at.dot(back));
            continue;
        }
        let planes: Vec<(Vec3, f64)> = faces
            .iter()
            .filter_map(|&f| Some((plane_of(body, f)?.outward, by(asks, f))))
            .collect();
        let (3, [(n1, d1), (n2, d2), (n3, d3)]) = (faces.len(), planes.as_slice()) else {
            return Ok(None);
        };
        let volume = n1.dot(n2.cross(*n3));
        if volume.abs() < 1e-6 {
            return Ok(None);
        }
        let goes = (n2.cross(*n3) * *d1 + n3.cross(*n1) * *d2 + n1.cross(*n2) * *d3) / volume;
        end = end.max((at + goes).dot(back));
        bounds.extend(faces);
    }
    let moved = asks.iter().filter(|a| a.1.mm() != 0.0).map(|a| a.0);
    // (the round's other side meets this one past the round alone)
    for f in moved.filter(|f| !bounds.contains(f) && !c.supports.contains(f)) {
        for u in body.face(f).into_iter().flat_map(Face::uses) {
            feet::pay((&mut *budget, stop))?;
            if u.edge()
                .fins()
                .any(|n| n.face != side && bounds.contains(&n.face))
            {
                return Ok(None);
            }
        }
    }
    Ok((rail.is_finite() && end.is_finite()).then_some([rail, end]))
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
    Ok(n1.dot(n2) < 0.0 && !close_up(body, c.supports, [n1, n2], (budget, stop))?)
}

/// Whether the flat faces `sides`, their normals `normals`, close up over the length of one of them
/// ([`scx_local::flats_close_up`]).
fn close_up(
    body: &Brep,
    sides: [FaceId; 2],
    [n1, n2]: [Vec3; 2],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let edge = n1.cross(n2);
    for (s, n) in sides.into_iter().zip([n1, n2]) {
        // (exactly parallel sides give no direction, and no length tells them apart)
        let along = n.cross(edge) * (1.0 / edge.length());
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in body.face(s).into_iter().flat_map(Face::uses) {
            feet::pay((&mut *budget, stop))?;
            let h = (u.start().point() - Point3::ORIGIN).dot(along);
            (lo, hi) = (lo.min(h), hi.max(h));
            if scx_local::flats_close_up(n1, n2, hi - lo, body.resolution()) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// `body` with its nets read as the planes and rounds they are ([`scx_boolean::with_rounds`]), where one of
/// the faces `asked` is the flat side of a lug ([`lug_at`]) and a face of its tip or beside it is a net.
/// `None` where there is none, where the tip is no cylinder and its sides no planes to the approximation
/// tolerance, or where geometry promotion is off.
///
/// perf: a step for each use of an asked face and of a round beside it; where one of those is a net, what
/// tells the sides; then the reading of the body.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; those of the reading.
pub(super) fn read_nets(
    body: &Brep,
    asked: impl Iterator<Item = FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    // all of it noted, what the reading of the body charges too
    cx.counted(|cx| {
        let before = budget.used();
        let made = lug_nets(body, asked, budget, cx);
        (made, budget.used() - before)
    })
}

fn lug_nets(
    body: &Brep,
    asked: impl Iterator<Item = FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut lugs: Vec<[FaceId; 3]> = Vec::new();
    let mut seen: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    for side in asked {
        for u in body.face(side).into_iter().flat_map(Face::uses) {
            feet::pay((&mut *budget, cx.stop))?;
            for tip in u.edge().fins().map(|n| n.face) {
                let round = matches!(
                    body.face(tip).map(Face::surface),
                    Some(Surface::Cylinder(_) | Surface::Nurbs(_))
                );
                if tip != side && round && seen.insert([side, tip]) {
                    lugs.extend(lug_at(body, [side, tip], budget, cx)?);
                }
            }
        }
    }
    if lugs.is_empty() {
        return Ok(None);
    }
    let tips: BTreeSet<FaceId> = lugs.iter().map(|l| l[1]).collect();
    let proofs = cx.settings.proofs;
    let read = scx_boolean::with_rounds(body, &tips, cx.doc, proofs, budget, cx.stop).map_err(
        |e| match e {
            scx_boolean::BooleanError::Cancelled => OffsetError::Stopped,
            e => OffsetError::of_read(LocalError::Boolean(e)),
        },
    )?;
    Ok(read.filter(|read| {
        let surface = |f: FaceId| read.face(f).map(Face::surface);
        lugs.iter().any(|&[side, tip, other]| {
            matches!(surface(tip), Some(Surface::Cylinder(_)))
                && [side, other]
                    .iter()
                    .all(|&f| matches!(surface(f), Some(Surface::Plane(_))))
        })
    }))
}

/// The lug whose flat side `side` the round `tip` runs out of, with a net among `tip` and the faces beside
/// it, as its side, its tip and its other side: that one is flat too, smooth with the tip, faces the other
/// way ([`feet::Feet::is_tip`] has the angle), and the two close up ([`close_up`]).
fn lug_at(
    body: &Brep,
    [side, tip]: [FaceId; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<[FaceId; 3]>, OffsetError> {
    let net = |f: FaceId| matches!(body.face(f).map(Face::surface), Some(Surface::Nurbs(_)));
    let mut beside: BTreeSet<FaceId> = BTreeSet::new();
    for u in body.face(tip).into_iter().flat_map(Face::uses) {
        feet::pay((&mut *budget, cx.stop))?;
        beside.extend(u.edge().fins().map(|n| n.face).filter(|&g| g != tip));
    }
    if !(net(tip) || beside.iter().any(|&g| net(g))) {
        return Ok(None);
    }
    // the way out of the flat face `g`, where the tip is smooth with it
    let smooth = |g: FaceId, budget: &mut Budget| -> Result<Option<Vec3>, OffsetError> {
        let Some(face) = body.face(g) else {
            return Ok(None);
        };
        let Some((_, out)) = outward_flat(face, budget, cx.stop)? else {
            return Ok(None);
        };
        match rail_normal(body, tip, g, cx) {
            Ok(n) => {
                Ok((n.dot(out).abs() >= fmath::cos(nets::RAIL_DEG.to_radians())).then_some(out))
            }
            Err(e) if e.spent() => Err(e),
            Err(_) => Ok(None),
        }
    };
    let Some(n1) = smooth(side, budget)? else {
        return Ok(None);
    };
    for other in beside.into_iter().filter(|&g| g != side) {
        let Some(n2) = smooth(other, budget)? else {
            continue;
        };
        if n1.dot(n2) < -fmath::sin(PIN_TANGENCY_DEG.to_radians())
            && close_up(body, [side, other], [n1, n2], (&mut *budget, cx.stop))?
        {
            return Ok(Some([side, tip, other]));
        }
    }
    Ok(None)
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
        let flats: Vec<FaceId> = body.faces().map(Face::id).collect();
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
