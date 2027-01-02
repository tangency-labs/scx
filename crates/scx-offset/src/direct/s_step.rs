// Written for solidcorex. Apache-2.0.
//! Flats moved beside a round that runs into the next in an S, no wall between them (#3771).
//!
//! The round has no edge to be taken off to, so the move is the offset of the flats, which keeps such a
//! round on the body ([`crate::blends`]). A round picked with its flat goes with it at its radius, as one
//! that is not: moved apart both slide down the wall that opens, moved together it rolls on the next round.
//! That is what was asked only where the move is the flat's normal move and a slide of the round along its
//! own axis, which changes neither. Asked to go across its axis too, the round is not ours: the move goes
//! the general way, which puts it there or refuses.
//! Each face moved along its own normal ([`Motion::Offset`]), a round picked without the one it runs into
//! would part from that; as beside a wall, where it would part from the wall, that is refused by name.
//!
//! A flat moved until the wall between its round and the next is used up ends in the same S (#3892): that move is
//! the offset too, told from the wall's height before anything is made. Flats, rounds and walls on nets are read
//! as the surfaces they are for that.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Face, FaceId};
use scx_local::{LocalError, Meter, Motion, MoveRefusal, Moved, edge_look};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::join::{Join, offset_unsaid};
use crate::thin::outward_plane;

/// What [`s_step`] makes of a pick.
pub(super) enum Answer {
    /// The move, made.
    Made(Box<Done<Moved>>),
    /// It is no move of a flat beside an S: the general way.
    Other,
    /// This picked round of an S is asked to go across its axis: the general way puts it there, and what it
    /// can't is this round's to refuse ([`torn`]).
    Across(FaceId),
}

/// The error `e` of the general way for the round `r` asked across ([`Answer::Across`]): a refusal says that
/// the round would part from the one it runs into. A stop, the budget's end and a defect stay as they are.
pub(super) fn torn(r: FaceId, e: OffsetError) -> OffsetError {
    match e.kind() {
        ErrorKind::Refused | ErrorKind::Unsupported => {
            OffsetError::Local(LocalError::from(MoveRefusal::TouchesBlend {
                faces: vec![r],
            }))
        }
        _ => e,
    }
}

/// The move `by` of `faces`, flats and rounds beside them, where one of the flats rests on a round of an S;
/// [`Answer::Other`] for any other pick, and [`Answer::Across`] where a picked round is asked to go across its
/// axis too.
///
/// **Cost.** A step for each use of a picked flat, of a round beside it and of a wall beside that; where one of
/// those is a net, the reading of the body, and the look once more on what was read.
///
/// # Errors
///
/// Those of the offset; [`MoveRefusal::TouchesBlend`] for a round that would part from the one it runs into;
/// stopped or exhausted.
pub(super) fn s_step(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Answer, OffsetError> {
    // a turned flat makes no S
    if !matches!(by, Motion::Offset(_)) && by.translation().is_none() {
        return Ok(Answer::Other);
    }
    let mut budget = cx.budget();
    let read = crate::blends::read_in_s(body, faces.iter().copied(), &mut budget, cx)?;
    let body = read.as_ref().unwrap_or(body);
    let before = budget.used();
    let asks = asked(body, faces, by, &mut Meter::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used() - before);
    let (mut asks, mut body) = (asks?, body);
    // a wall used up on nets is told as one on the surfaces they are
    let walls = if matches!(asks, Asked::Not) && read.is_none() && cx.promotes() {
        cx.counted(|cx| {
            let before = budget.used();
            let made = read_at_walls(body, faces, &mut budget, cx);
            (made, budget.used() - before)
        })?
    } else {
        None
    };
    if let Some(read) = &walls {
        let before = budget.used();
        let again = asked(read, faces, by, &mut Meter::new(&mut budget, cx.stop));
        cx.scratch.note_charged(budget.used() - before);
        (asks, body) = (again?, read);
    }
    let asks = match asks {
        Asked::These(asks) => asks,
        Asked::Not => return Ok(Answer::Other),
        Asked::Across(r) => return Ok(Answer::Across(r)),
    };
    let made = cx.metered(&mut budget, |cx| {
        offset_unsaid(body, &asks, Join::Extend, cx)
    })?;
    Ok(Answer::Made(Box::new(made.kind())))
}

/// `body` with its nets read as the planes and rounds they are ([`scx_boolean::with_rounds`]), where a wall beside
/// a round of one of `faces` has another round across it and one of them is a net; `None` where there is none.
///
/// perf: a step for each use of one of `faces`, of a round beside it and of a wall beside that, each walked once; then
/// the reading of the body.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; those of the reading.
fn read_at_walls(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let surface = |f: FaceId| body.face(f).map(Face::surface);
    let net = |f: FaceId| matches!(surface(f), Some(Surface::Nurbs(_)));
    let curved =
        |f: FaceId| net(f) || matches!(surface(f), Some(Surface::Cylinder(_) | Surface::Torus(_)));
    let across = |f: FaceId, budget: &mut Budget| {
        let mut found: BTreeSet<FaceId> = BTreeSet::new();
        for u in body.face(f).into_iter().flat_map(Face::uses) {
            Meter::new(budget, cx.stop)
                .spend(edge_look(u.edge()))
                .map_err(OffsetError::of_read)?;
            found.extend(u.edge().fins().map(|n| n.face).filter(|&n| n != f));
        }
        Ok::<_, OffsetError>(found)
    };
    let mut nets: BTreeSet<FaceId> = BTreeSet::new();
    let mut found = false;
    let mut rounds: BTreeSet<FaceId> = BTreeSet::new();
    for &f in faces {
        Meter::new(budget, cx.stop)
            .spend(1)
            .map_err(OffsetError::of_read)?;
        nets.extend(Some(f).filter(|&f| net(f)));
        rounds.extend(across(f, budget)?.into_iter().filter(|&r| curved(r)));
    }
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for &r in &rounds {
        for wall in across(r, budget)? {
            if !walls.insert(wall) {
                continue;
            }
            let ends = across(wall, budget)?;
            let ends: Vec<FaceId> = ends.into_iter().filter(|&g| curved(g)).collect();
            if ends.len() > 1 {
                found = true;
                nets.extend(ends.into_iter().chain([r, wall]).filter(|&g| net(g)));
            }
        }
    }
    if !found || nets.is_empty() {
        return Ok(None);
    }
    let proofs = cx.settings.proofs;
    scx_boolean::with_rounds(body, &nets, cx.doc, proofs, budget, cx.stop).map_err(|e| match e {
        scx_boolean::BooleanError::Cancelled => OffsetError::Stopped,
        e => OffsetError::of_read(LocalError::Boolean(e)),
    })
}

/// The flats [`asked`] finds, each with its own way, or why it finds none.
enum Asked {
    These(Vec<(FaceId, Length)>),
    Not,
    Across(FaceId),
}

/// The picked flats, each with how far it goes out of the material: as they were picked, and by face.
#[derive(Default)]
struct Flats {
    /// In the order of the pick, a face picked twice there twice.
    list: Vec<(FaceId, Length)>,
    /// The first way of each, mm.
    by: BTreeMap<FaceId, f64>,
}

impl Flats {
    fn push(&mut self, f: FaceId, d: Length) {
        self.list.push((f, d));
        self.by.entry(f).or_insert_with(|| d.mm());
    }
}

/// What was picked.
#[derive(Default)]
struct Picks {
    flats: Flats,
    rounds: BTreeSet<FaceId>,
    /// Something else was picked too.
    others: bool,
}

fn is_round(body: &Brep, f: FaceId) -> bool {
    let s = body.face(f).map(Face::surface);
    matches!(s, Some(Surface::Cylinder(_) | Surface::Torus(_)))
}

/// `faces` told apart, with how far a move `by` takes each flat; `None` where that is no one way.
///
/// **Cost.** A step for each of `faces`, before it is read; it pays for the face's place in the index too.
fn picks(
    body: &Brep,
    faces: impl Iterator<Item = FaceId>,
    by: Motion,
    meter: &mut Meter<'_>,
) -> Result<Option<Picks>, OffsetError> {
    // how far a flat with this normal goes out of the material
    let out = |n: Vec3| match by {
        Motion::Offset(d) => Some(d),
        _ => by.translation().map(|t| Length::from_mm(n.dot(t))),
    };
    let mut all = Picks::default();
    for f in faces {
        meter.spend(1).map_err(OffsetError::of_read)?;
        match body.face(f).and_then(outward_plane) {
            Some((_, n)) => match out(n) {
                Some(d) => all.flats.push(f, d),
                None => return Ok(None),
            },
            None if is_round(body, f) => {
                all.rounds.insert(f);
            }
            None => all.others = true,
        }
    }
    Ok(Some(all))
}

/// The flats of [`s_step`] with how far each goes out of the material.
fn asked(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    meter: &mut Meter<'_>,
) -> Result<Asked, OffsetError> {
    let along = matches!(by, Motion::Offset(d) if d.mm() != 0.0);
    let round = |f: FaceId| is_round(body, f);
    let Some(all) = picks(body, faces.iter().copied(), by, meter)? else {
        return Ok(Asked::Not);
    };
    let Picks {
        flats,
        rounds: picked,
        others,
    } = all;
    if along {
        for &r in &picked {
            for u in body.face(r).into_iter().flat_map(Face::uses) {
                meter
                    .spend(edge_look(u.edge()))
                    .map_err(OffsetError::of_read)?;
                for far in u.edge().fins().map(|n| n.face) {
                    if far == r || !round(far) || picked.contains(&far) {
                        continue;
                    }
                    let s = scx_local::s_joint(body, r, far, meter);
                    if s.map_err(OffsetError::of_read)?.is_some() {
                        let torn = MoveRefusal::TouchesBlend { faces: vec![r] };
                        return Err(OffsetError::Local(LocalError::from(torn)));
                    }
                }
            }
        }
    }
    // (offset, a round picked goes the general move's way)
    if others || matches!(by, Motion::Offset(_)) && !picked.is_empty() {
        return Ok(Asked::Not);
    }
    // the rounds of an S beside a picked flat, and the pairs read
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    let mut read: BTreeSet<[FaceId; 3]> = BTreeSet::new();
    for &flat in flats.by.keys() {
        let Some(face) = body.face(flat) else {
            continue;
        };
        // one walk round each round, however many edges it shares with the flat
        let mut walked: BTreeSet<FaceId> = BTreeSet::new();
        for u in face.uses() {
            meter
                .spend(edge_look(u.edge()))
                .map_err(OffsetError::of_read)?;
            for r in u.edge().fins().map(|n| n.face).filter(|&r| round(r)) {
                if !walked.insert(r) {
                    continue;
                }
                for v in body.face(r).into_iter().flat_map(Face::uses) {
                    meter
                        .spend(edge_look(v.edge()))
                        .map_err(OffsetError::of_read)?;
                    for far in v.edge().fins().map(|n| n.face) {
                        if far == r || far == flat || !read.insert([flat, r, far]) {
                            continue;
                        }
                        if uses_up(body, [flat, r, far], &flats.by, meter)? {
                            if picked.contains(&r) && across(body, r, face, by) {
                                return Ok(Asked::Across(r));
                            }
                            near.insert(r);
                            continue;
                        }
                        if !round(far) {
                            continue;
                        }
                        let s = scx_local::s_joint(body, r, far, meter);
                        let s = s.map_err(OffsetError::of_read)?;
                        if s.is_some_and(|s| s.rests_on(face).is_some()) {
                            // (the general move answers for a round it asks elsewhere)
                            if picked.contains(&r) && across(body, r, face, by) {
                                return Ok(Asked::Across(r));
                            }
                            near.insert(r);
                        }
                    }
                }
            }
        }
    }
    let ours = !near.is_empty() && picked.is_subset(&near);
    Ok(if ours {
        Asked::These(flats.list)
    } else {
        Asked::Not
    })
}

/// Whether the moves `asks`, of each flat by its distance, use up the wall `wall` between the round `r` on `flat` and another round. False
/// where another asked flat is beside that one too, which then doesn't stay.
///
/// **Cost.** A step for each use of the wall, and of the two rounds for each round across it.
fn uses_up(
    body: &Brep,
    [flat, r, wall]: [FaceId; 3],
    asks: &BTreeMap<FaceId, f64>,
    meter: &mut Meter<'_>,
) -> Result<bool, OffsetError> {
    let surface = |f: FaceId| body.face(f).map(Face::surface);
    let level = matches!(
        surface(wall),
        Some(Surface::Plane(_) | Surface::Cylinder(_))
    );
    let Some(&d) = asks
        .get(&flat)
        .filter(|_| level && !asks.contains_key(&wall))
    else {
        return Ok(false);
    };
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for u in body.face(wall).into_iter().flat_map(Face::uses) {
        meter
            .spend(edge_look(u.edge()))
            .map_err(OffsetError::of_read)?;
        for far in u.edge().fins().map(|n| n.face) {
            let round = matches!(surface(far), Some(Surface::Cylinder(_) | Surface::Torus(_)));
            if !round || far == r || far == wall || !seen.insert(far) {
                continue;
            }
            let used = scx_local::wall_used_up(body, [r, wall, far], (flat, d), meter);
            if !used.map_err(OffsetError::of_read)? {
                continue;
            }
            let mut stays = true;
            for v in body.face(far).into_iter().flat_map(Face::uses) {
                meter
                    .spend(edge_look(v.edge()))
                    .map_err(OffsetError::of_read)?;
                stays &= !v.edge().fins().any(|n| asks.contains_key(&n.face));
            }
            if stays {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the translation `by` takes the round `r` elsewhere than the move of `flat` along its normal does:
/// what is left of it runs across the round's axis, by the resolution or more. True where that is not read.
fn across(body: &Brep, r: FaceId, flat: Face<'_>, by: Motion) -> bool {
    let axis = match body.face(r).map(Face::surface) {
        Some(Surface::Cylinder(c)) => c.frame().z().as_vec(),
        Some(Surface::Torus(t)) => t.frame().z().as_vec(),
        _ => return true,
    };
    let (Some(t), Some((_, n))) = (by.translation(), outward_plane(flat)) else {
        return true;
    };
    let left = t - n * n.dot(t);
    let off = (left - axis * axis.dot(left)).length();
    // (a move of exactly the resolution is one: row D190; the rest is the rounding of the products)
    off >= body.resolution().zone().mm() - 8.0 * f64::EPSILON * t.length()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment, Sense};

    const UP: Motion = Motion::Translate(Vec3::new(0.0, 0.0, 1.5));

    /// The step 7 high with two rounds of 3 and a wall 1 high between them, its underside folded into `n` flats.
    struct Step {
        body: Brep,
        under: Vec<FaceId>,
        lower: FaceId,
        upper: FaceId,
        wall: FaceId,
        near: FaceId,
    }

    fn step(n: usize) -> Step {
        let p = Point2::new;
        let under = |i: usize| p(40.0 * i as f64 / n as f64, 0.05 * (i % 2) as f64);
        let mut all: Vec<Segment> = (0..n)
            .map(|i| Segment::line(under(i), under(i + 1)))
            .collect();
        all.extend([
            Segment::line(under(n), p(40.0, 10.0)),
            Segment::line(p(40.0, 10.0), p(23.0, 10.0)),
            Segment::arc(p(23.0, 13.0), p(23.0, 10.0), p(20.0, 13.0), Sense::Reversed),
            Segment::line(p(20.0, 13.0), p(20.0, 14.0)),
            Segment::arc(p(17.0, 14.0), p(20.0, 14.0), p(17.0, 17.0), Sense::Forward),
            Segment::line(p(17.0, 17.0), p(0.0, 17.0)),
            Segment::line(p(0.0, 17.0), p(0.0, 0.0)),
        ]);
        let doc = Document::default();
        let region = Region::new(all, Vec::new(), doc.resolution()).unwrap();
        let at = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
        let mm = Length::from_mm;
        let span = scx_make::Span::new(mm(-30.0), mm(0.0));
        let made = scx_make::extrude(&region, &at, span, &mut PlainCx::new().cx(&doc)).unwrap();
        let body = made.body;
        let flats: Vec<(FaceId, Point3, Vec3)> = body
            .faces()
            .filter_map(|f| outward_plane(f).map(|(o, n)| (f.id(), o, n)))
            .collect();
        let one = |is: &dyn Fn(Point3, Vec3) -> bool| {
            let found: Vec<FaceId> = (flats.iter().filter(|f| is(f.1, f.2)).map(|f| f.0)).collect();
            assert_eq!(found.len(), 1);
            found[0]
        };
        let near = |c: &scx_surface::Cylinder| (c.frame().origin().x - 23.0).abs() < 1e-9;
        let near = (body.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if near(c)))
            .unwrap()
            .id();
        let under: Vec<FaceId> = (flats.iter().filter(|f| f.2.z < -0.5).map(|f| f.0)).collect();
        assert_eq!(under.len(), n);
        Step {
            lower: one(&|o, n| n.z > 0.5 && (o.z - 10.0).abs() < 1e-9),
            upper: one(&|o, n| n.z > 0.5 && (o.z - 17.0).abs() < 1e-9),
            wall: one(&|o, n| n.x > 0.5 && (o.x - 20.0).abs() < 1e-9),
            near,
            under,
            body,
        }
    }

    /// The answer for these picks moved up, and what it cost.
    fn ask(s: &Step, faces: &[FaceId]) -> (Option<Vec<FaceId>>, u64) {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let made = asked(&s.body, faces, UP, &mut Meter::new(&mut budget, &stop)).unwrap();
        let list = match made {
            Asked::These(asks) => Some(asks.into_iter().map(|a| a.0).collect()),
            Asked::Not => None,
            Asked::Across(r) => panic!("{r:?}"),
        };
        (list, budget.used())
    }

    /// A flat picked after or before many others uses the wall up, at one cost and in the order of the pick; not where
    /// the wall, or the flat beside the other round, is among the picks. The cost grows by one amount for each pick.
    #[test]
    fn a_wall_is_told_among_many_picks() {
        let costs = [16, 32, 64].map(|n| {
            let s = step(n);
            let with = |last: &[FaceId]| [&s.under[..], last].concat();
            let late = with(&[s.lower]);
            let early: Vec<FaceId> = late.iter().rev().copied().collect();
            let (made, cost) = ask(&s, &late);
            assert_eq!(made, Some(late));
            assert_eq!(ask(&s, &early), (Some(early.clone()), cost));
            for other in [s.wall, s.upper] {
                assert_eq!(ask(&s, &with(&[s.lower, other])).0, None);
                assert_eq!(ask(&s, &with(&[other, s.lower])).0, None);
            }
            cost
        });
        assert_eq!(costs[2] - costs[1], 2 * (costs[1] - costs[0]), "{costs:?}");
    }

    /// [`uses_up`] costs the same whether one flat is asked or many, and the first of two ways of a face counts.
    #[test]
    fn the_look_at_a_wall_does_not_depend_on_the_other_picks() {
        let s = step(64);
        let run = |flats: &Flats| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let meter = &mut Meter::new(&mut budget, &stop);
            let used = uses_up(&s.body, [s.lower, s.near, s.wall], &flats.by, meter).unwrap();
            (used, budget.used())
        };
        let mm = Length::from_mm;
        let of = |asks: &[(FaceId, f64)]| {
            let mut flats = Flats::default();
            for &(f, d) in asks {
                flats.push(f, mm(d));
            }
            assert_eq!(flats.list.len(), asks.len());
            flats
        };
        let alone = run(&of(&[(s.lower, 1.5)]));
        assert!(alone.0);
        let many: Vec<_> = s
            .under
            .iter()
            .map(|&f| (f, -1.5))
            .chain([(s.lower, 1.5)])
            .collect();
        assert_eq!(run(&of(&many)), alone);
        assert!(run(&of(&[(s.lower, 1.5), (s.lower, 0.5)])).0);
        assert!(!run(&of(&[(s.lower, 0.5), (s.lower, 1.5)])).0);
    }

    /// Listing the picks on a short grant ends as that, and at a stop as a stop, with no more of them read.
    #[test]
    fn the_list_of_picks_is_paid_and_hears_the_stop() {
        let s = step(16);
        let run = |grant: usize, stop_at: usize| {
            let (mut budget, stop) = (Budget::new(grant as u64), Stop::new());
            let mut read = 0;
            if stop_at == 0 {
                stop.set();
            }
            let faces = s.under.iter().copied().inspect(|_| {
                read += 1;
                if read == stop_at {
                    stop.set();
                }
            });
            let made = picks(&s.body, faces, UP, &mut Meter::new(&mut budget, &stop));
            let made = made
                .map(|p| p.unwrap().flats.by.len())
                .map_err(|e| e.kind());
            (made, read)
        };
        let never = usize::MAX;
        assert_eq!(run(16, never), (Ok(16), 16));
        for grant in 0..16 {
            assert_eq!(run(grant, never), (Err(ErrorKind::Exhausted), grant + 1));
        }
        assert_eq!(run(16, 0), (Err(ErrorKind::Cancelled), 1));
        assert_eq!(run(16, 7), (Err(ErrorKind::Cancelled), 7));
    }
}
