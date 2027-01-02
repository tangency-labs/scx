// Written for solidcorex. Apache-2.0.
//! The faces of a skinned sweep by the profile's segments and the path's pieces
//! ([`PathSwept::faces`](super::PathSwept::faces)).
//!
//! Each route of the skin knows its walls as it makes them: which segments of the profile a wall
//! runs over, and between which two sections. [`Parts`] holds them so, by the fractions of the
//! path those sections stand at, and follows them through the Boolean or the stitch that makes the
//! body. Only then are they put at the caller's own numbers: a segment's by [`Given`], a piece's by
//! the part of the path it takes.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Changes, FaceId, KeptIndex, Operand};
use scx_make::loft::{LoftFaces, LoftSheet};
use scx_make::{SweepFaces, Wall};
use scx_num::cert::Basis;
use scx_planar::{Segment, SourceMap};

use super::{PAID_AT_ONCE, PathSweepCause, Pay};

/// Which of the caller's segments each segment of the profile skinned was made of.
pub(super) struct Given {
    loops: Vec<GivenLoop>,
}

/// One loop of [`Given`].
struct GivenLoop {
    /// For each segment, in the order the profile skinned holds them, the segments given.
    of: Vec<Vec<usize>>,
    /// Whether the loop runs the other way from the one given.
    turned: bool,
    /// How many segments were given.
    count: usize,
}

impl Given {
    /// A profile as `maps` say, a map a loop. To be paid for, as [`Given::merged`]: a unit a segment.
    pub(super) fn new(maps: &[&SourceMap]) -> Self {
        let of = |map: &&SourceMap| GivenLoop {
            of: (0..)
                .map_while(|k| map.given_index(k).map(|g| vec![g]))
                .collect(),
            turned: map.turned(),
            count: map.given_len(),
        };
        Self {
            loops: maps.iter().map(of).collect(),
        }
    }

    /// The profile with runs of its segments made one: `given` as
    /// [`Straightened::given`](scx_make::Straightened::given), `maps` the new region's.
    pub(super) fn merged(&mut self, given: &[Vec<Vec<usize>>], maps: &[&SourceMap]) {
        for ((l, of), map) in self.loops.iter_mut().zip(given).zip(maps) {
            l.of.clone_from(of);
            l.turned = map.turned();
        }
    }

    /// The profile with each whole circle as its two halves ([`scx_make::halves`]), `before` its
    /// loops as they were.
    pub(super) fn halved(
        &mut self,
        before: &[&[Segment]],
        pay: Pay<'_>,
    ) -> Result<(), PathSweepCause> {
        pay(before.iter().map(|l| 1 + l.len()).sum())?;
        for (l, segments) in self.loops.iter_mut().zip(before) {
            let of = core::mem::take(&mut l.of);
            for (given, s) in of.into_iter().zip(*segments) {
                if matches!(s, Segment::Circle { .. }) {
                    l.of.push(given.clone());
                }
                l.of.push(given);
            }
        }
        Ok(())
    }
}

/// A face of a wall.
#[derive(Debug, Clone)]
struct Part {
    face: FaceId,
    /// The profile's loop, the outer one first.
    of: usize,
    /// The segments of the loop it runs over, as the profile skinned holds them.
    segments: Arc<[usize]>,
    /// The fractions of the path it runs between; round a closed path the second may be past 1.
    over: [f64; 2],
}

/// The faces of a skin, or of one of the bodies it is put together from.
#[derive(Debug, Clone, Default)]
pub(super) struct Parts {
    /// The cap at the path's start.
    pub(super) start: Vec<FaceId>,
    /// The cap at its end.
    pub(super) end: Vec<FaceId>,
    walls: Vec<Part>,
}

impl Parts {
    /// The walls of loop `of` lofted through sections, cut into faces at the fractions `at`: the
    /// first section's, each cut's and the last one's.
    pub(super) fn lofted(
        of: usize,
        faces: &LoftFaces,
        at: &[f64],
        pay: Pay<'_>,
    ) -> Result<Self, PathSweepCause> {
        let first = faces.sources.first().map_or(&[][..], Vec::as_slice);
        let mut columns: Vec<(FaceId, Arc<[usize]>)> = Vec::new();
        for (&face, over) in faces.walls.iter().zip(first) {
            pay(1 + over.len())?;
            columns.push((face, over.as_slice().into()));
        }
        Self::walls(of, &columns, at, pay)
    }

    /// As [`Parts::lofted`] for a sheet, whose curve `c` runs over the segments `runs[c]`.
    pub(super) fn sheet(
        of: usize,
        sheet: &LoftSheet,
        runs: &[Vec<usize>],
        at: &[f64],
        pay: Pay<'_>,
    ) -> Result<Self, PathSweepCause> {
        let mut columns = Vec::new();
        for f in &sheet.faces {
            pay(1 + f.sources.len())?;
            let first = f.sources.iter().filter(|c| c.section == 0);
            let over: Vec<&Vec<usize>> = first.filter_map(|c| runs.get(c.curve)).collect();
            pay(over.iter().map(|run| run.len()).sum())?;
            columns.push((f.face, over.into_iter().flatten().copied().collect()));
        }
        Self::walls(of, &columns, at, pay)
    }

    /// A cap's faces alone.
    pub(super) fn cap(faces: Vec<FaceId>, at_end: bool) -> Self {
        let mut out = Self::default();
        *(if at_end { &mut out.end } else { &mut out.start }) = faces;
        out
    }

    /// `columns`, each wall's faces one after another from the first section to the last: the order
    /// the loft promises ([`LoftFaces::walls`], [`LoftSheet::faces`]). Where a wall has not a face for
    /// each stretch between the cuts, none is told and each of its faces is named all the way. No
    /// loft asked for here makes one so: the cuts run across every wall (the tests of
    /// `tests/path_sweep_faces.rs` walk the pieces of cut skins and meet every face they name).
    fn walls(
        of: usize,
        columns: &[(FaceId, Arc<[usize]>)],
        at: &[f64],
        pay: Pay<'_>,
    ) -> Result<Self, PathSweepCause> {
        let (Some(&from), Some(&to)) = (at.first(), at.last()) else {
            return Ok(Self::default());
        };
        // told apart by their segments, each read against the next one's
        for block in columns.chunks(PAID_AT_ONCE) {
            pay(block.iter().map(|c| 1 + c.1.len()).sum())?;
        }
        let stretches = at.len() - 1;
        let mut walls = Vec::with_capacity(columns.len());
        for wall in columns.chunk_by(|a, b| a.1 == b.1) {
            let told = stretches > 0 && wall.len() % stretches == 0;
            for (i, (face, segments)) in wall.iter().enumerate() {
                let k = if told { i % stretches } else { 0 };
                let over = match (at.get(k), at.get(k + 1)) {
                    (Some(&a), Some(&b)) if told => [a, b],
                    _ => [from, to],
                };
                walls.push(Part {
                    face: *face,
                    of,
                    segments: Arc::clone(segments),
                    over,
                });
            }
        }
        Ok(Self {
            walls,
            ..Self::default()
        })
    }

    /// The faces of the body made of `bodies`, the first the one edited and each an operand by its
    /// place, once `changes` are done to them.
    pub(super) fn combined(
        bodies: Vec<Self>,
        changes: &Changes,
        pay: Pay<'_>,
    ) -> Result<Self, PathSweepCause> {
        let went = changes.faces.kept_index(&mut *pay)?;
        let mut out = Self::default();
        for (body, operand) in bodies.into_iter().zip(0..) {
            pay(1 + body.start.len() + body.end.len())?;
            let went = |f: FaceId| of_body(&went, Operand::from_raw(operand), f);
            out.start.extend(body.start.into_iter().flat_map(went));
            out.end.extend(body.end.into_iter().flat_map(went));
            for part in body.walls {
                pay(1)?;
                out.walls
                    .extend(went(part.face).into_iter().map(|face| Part {
                        face,
                        ..part.clone()
                    }));
            }
        }
        Ok(out)
    }

    /// The record of them: `pieces` the fractions of the path each of its pieces takes, a piece
    /// that takes several stretches with them in the order it runs through them. `least` is the part
    /// of the path a wall and a piece share at least where neither holds the other's middle: half the
    /// resolution, so that no wall is named for rounding and one that is cut a hair from a joint is.
    pub(super) fn record(
        mut self,
        given: &Given,
        (pieces, least): (&[Vec<[f64; 2]>], f64),
        basis: Option<Basis>,
        pay: Pay<'_>,
    ) -> Result<SweepFaces, PathSweepCause> {
        let segments: usize = given.loops.iter().map(|l| l.count).sum();
        pay(self.walls.len())?;
        // along the path, and within one stretch of it in the order the loop was given
        let place = |p: &Part| {
            let k = p.segments.first().copied().unwrap_or(0);
            let turned = given.loops.get(p.of).filter(|l| l.turned);
            turned.map_or(k, |l| l.of.len().saturating_sub(k + 1))
        };
        self.walls.sort_by(|a, b| {
            let along = a.over[0].total_cmp(&b.over[0]);
            along.then_with(|| place(a).cmp(&place(b)))
        });
        let along = Along::new(&self.walls, least);
        let mut walls = Vec::with_capacity(pieces.len());
        for piece in pieces {
            pay(1 + segments)?;
            let mut faces: Vec<Vec<Vec<FaceId>>> = (given.loops.iter())
                .map(|l| vec![Vec::new(); l.count])
                .collect();
            let mut seen = BTreeSet::new();
            for &stretch in piece {
                for part in along.over(stretch, pay)? {
                    let (Some(l), Some(to)) = (given.loops.get(part.of), faces.get_mut(part.of))
                    else {
                        continue;
                    };
                    for of in part.segments.iter().filter_map(|&k| l.of.get(k)) {
                        pay(1 + of.len())?;
                        for &g in of {
                            if let Some(named) = to.get_mut(g)
                                && seen.insert((part.of, g, part.face))
                            {
                                named.push(part.face);
                            }
                        }
                    }
                }
            }
            let walls_of = |l: Vec<Vec<FaceId>>| l.into_iter().map(wall_of).collect();
            walls.push(faces.into_iter().map(walls_of).collect());
        }
        Ok(SweepFaces {
            start: each_once(self.start),
            end: each_once(self.end),
            walls,
            corners: Vec::new(),
            basis,
            warnings: Vec::new(),
        })
    }
}

/// Walls in the order they begin, to be asked for by a stretch of the path.
struct Along<'a> {
    walls: &'a [Part],
    /// How far along the path each wall and those before it reach.
    reach: Vec<f64>,
    /// The least part of the path a wall and a stretch share ([`Parts::record`]).
    least: f64,
}

impl<'a> Along<'a> {
    fn new(walls: &'a [Part], least: f64) -> Self {
        let mut far = f64::NEG_INFINITY;
        let reach = walls.iter().map(|p| {
            far = far.max(p.over[1]);
            far
        });
        Self {
            reach: reach.collect(),
            walls,
            least,
        }
    }

    /// The walls `stretch` has a part of ([`shares`]) in the order it comes to them: one that runs
    /// on over the start of a closed path comes before those that begin after the start, and is
    /// looked at as it lies there, a whole path back.
    fn over(&self, stretch: [f64; 2], pay: Pay<'_>) -> Result<Vec<&'a Part>, PathSweepCause> {
        let [from, to] = stretch;
        let mut met: Vec<(f64, &Part)> = Vec::new();
        for round in [1.0, 0.0] {
            let first = self.reach.partition_point(|&r| r - round < from);
            let end = self.walls.partition_point(|p| p.over[0] - round <= to);
            let near = self.walls.get(first..end).unwrap_or_default();
            pay(1 + near.len())?;
            for p in near {
                let over = p.over.map(|u| u - round);
                if shares(stretch, over, self.least) {
                    met.push((over[0], p));
                }
            }
        }
        met.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(met.into_iter().map(|(_, p)| p).collect())
    }
}

/// The one entry `whole` for each of `pieces` pieces, paid for as it is copied: a unit a wall and a
/// unit a face of one in several.
pub(super) fn repeated(
    whole: &[Vec<Wall>],
    pieces: usize,
    pay: Pay<'_>,
) -> Result<Vec<Vec<Vec<Wall>>>, PathSweepCause> {
    let size = |w: &Wall| match w {
        Wall::Pieces(faces) => 1 + faces.len(),
        _ => 1,
    };
    let mut out = Vec::new();
    for _ in 0..pieces {
        let mut loops = Vec::with_capacity(whole.len());
        for walls in whole {
            pay(1)?;
            let mut copy = Vec::new();
            for block in walls.chunks(PAID_AT_ONCE) {
                pay(block.iter().map(size).sum())?;
                copy.extend_from_slice(block);
            }
            loops.push(copy);
        }
        out.push(loops);
    }
    Ok(out)
}

/// What the face `f` of the body `operand` went to: the first is the one edited, whose faces go by
/// their own numbers too.
fn of_body(went: &KeptIndex<FaceId>, operand: Operand, f: FaceId) -> Vec<FaceId> {
    let own = (operand.raw() == 0).then(|| went.of(f));
    let own = own.into_iter().flatten();
    each_once(own.chain(went.of_operand(operand, f)).collect())
}

/// `faces`, each the first time it comes.
fn each_once(mut faces: Vec<FaceId>) -> Vec<FaceId> {
    let mut seen = BTreeSet::new();
    faces.retain(|&f| seen.insert(f));
    faces
}

/// The wall of a segment that `faces` are left of: none where the rest of the body took it.
fn wall_of(faces: Vec<FaceId>) -> Wall {
    match *faces.as_slice() {
        [] => Wall::Buried,
        [f] => Wall::Face(f),
        [before, after] => Wall::Split { before, after },
        _ => Wall::Pieces(faces),
    }
}

/// Whether the stretch of the path between the fractions `piece` has a part of the wall `over`: they
/// share more than `least`, or some of it and one holds the other's middle, as a piece shorter
/// than that does. Two that only touch share nothing. Where one is so short that its two ends are
/// one number, it has a part of the other where it stands inside it or where it begins.
fn shares(piece: [f64; 2], over: [f64; 2], least: f64) -> bool {
    let middle = |[a, b]: [f64; 2]| 0.5 * (a + b);
    let holds = |[a, b]: [f64; 2], x: f64| a <= x && x <= b;
    let stands = |[a, b]: [f64; 2], x: f64| a <= x && (x < b || (x == b && x >= 1.0));
    if piece[0] >= piece[1] {
        return stands(over, piece[0]);
    }
    if over[0] >= over[1] {
        return stands(piece, over[0]);
    }
    let shared = piece[1].min(over[1]) - piece[0].max(over[0]);
    shared > 0.0 && (shared > least || holds(over, middle(piece)) || holds(piece, middle(over)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_make::MakeError;
    use scx_make::loft::LoftError;
    use scx_num::budget::{Budget, Stop};

    use super::super::paid;
    use super::*;

    /// Half the resolution on a path of 5 m.
    const LEAST: f64 = 1.0e-9;

    /// Walls of one segment over the fractions `at`, numbered from 0 on.
    fn walls(at: &[[f64; 2]]) -> Vec<Part> {
        let part = |(k, &over): (u32, &[f64; 2])| Part {
            face: FaceId::from_raw(k),
            of: 0,
            segments: [0].into(),
            over,
        };
        (0..).zip(at).map(part).collect()
    }

    /// The numbers of the walls a stretch names.
    fn named(walls: &[Part], stretch: [f64; 2]) -> Vec<u32> {
        let over = Along::new(walls, LEAST)
            .over(stretch, &mut |_| Ok(()))
            .unwrap();
        over.iter().map(|p| p.face.raw()).collect()
    }

    /// A piece names a wall over it, beside it at a joint it does not, and round the end of a
    /// closed path it does again.
    #[test]
    fn a_piece_names_the_walls_it_shares_a_part_with() {
        let piece = [0.25, 0.5];
        for (over, yes) in [
            ([0.0, 1.0], true),
            ([0.375, 0.75], true),
            ([0.5, 0.75], false),
            ([0.0, 0.25], false),
            ([0.75, 1.375], true),
            ([0.75, 1.25], false),
        ] {
            let held = named(&walls(&[over]), piece);
            assert_eq!(!held.is_empty(), yes, "{over:?}");
        }
        // a piece shorter than the rounding passed over is on the wall about it
        assert!(shares([0.5, 0.5 + 1.0e-12], [0.25, 0.75], LEAST));
        // one over it by more than the least, and by less
        assert!(shares(piece, [0.5 - 2.0 * LEAST, 0.75], LEAST));
        assert!(!shares(piece, [0.5 - 0.5 * LEAST, 0.75], LEAST));
    }

    /// A stretch comes first to the wall over the start of a closed path, and names one that runs
    /// all the way round at both of its ends, for the record to take once.
    #[test]
    fn walls_are_named_in_the_order_they_are_met() {
        let round = walls(&[[0.25, 0.5], [0.5, 0.75], [0.75, 1.25]]);
        let once = |stretch| {
            let mut all = named(&round, stretch);
            all.dedup();
            all
        };
        assert_eq!(once([0.0, 0.6]), [2, 0, 1]);
        assert_eq!(once([0.6, 1.0]), [1, 2]);
        assert_eq!(once([0.0, 1.0]), [2, 0, 1, 2]);
    }

    /// The first of a path's pieces may be so short that it is lost beside 1: it names the wall it
    /// lies on, over the start or from it, and none that only ends or begins where it does.
    #[test]
    fn a_short_piece_names_no_wall_it_only_touches() {
        let cut_at_the_start = walls(&[[0.0, 0.5], [0.5, 1.0]]);
        let runs_over_it = walls(&[[0.25, 0.75], [0.75, 1.25]]);
        for short in [1.0e-14, 1.5e-16, 1.0e-17] {
            assert_eq!(named(&cut_at_the_start, [0.0, short]), [0], "{short}");
            assert_eq!(named(&runs_over_it, [0.0, short]), [1], "{short}");
        }
        let last = [1.0 - f64::EPSILON, 1.0];
        assert_eq!(named(&cut_at_the_start, last), [1]);
        assert_eq!(named(&runs_over_it, last), [1]);
        // its two ends one number
        for (at, wall) in [(0.0, 0), (0.25, 0), (0.5, 1), (1.0, 1)] {
            assert_eq!(named(&cut_at_the_start, [at, at]), [wall], "{at}");
        }
    }

    /// A path of `n` pieces with a wall of its own on each.
    fn piecewise(n: usize, pay: Pay<'_>) -> Result<SweepFaces, PathSweepCause> {
        let share =
            |k: usize| f64::from(u32::try_from(k).unwrap()) / f64::from(u32::try_from(n).unwrap());
        let at: Vec<[f64; 2]> = (0..n).map(|k| [share(k), share(k + 1)]).collect();
        let given = Given {
            loops: vec![GivenLoop {
                of: vec![vec![0]],
                turned: false,
                count: 1,
            }],
        };
        let parts = Parts {
            walls: walls(&at),
            ..Parts::default()
        };
        let pieces: Vec<Vec<[f64; 2]>> = at.iter().map(|&s| vec![s]).collect();
        parts.record(&given, (&pieces, LEAST), None, pay)
    }

    /// What `step` cost whole and how often it asked. On every smaller grant of `grants` it is
    /// `Exhausted`, and a stop that comes at any of its asks ends it there.
    fn paid_and_stopped<T>(
        step: impl Fn(Pay<'_>) -> Result<T, PathSweepCause>,
        grants: impl Fn(u64) -> Vec<u64>,
    ) -> u64 {
        let run = |grant: u64, last: usize| {
            let (mut budget, stop, mut asks) = (Budget::new(grant), Stop::new(), 0);
            let made = step(&mut |n| {
                asks += 1;
                if asks > last {
                    stop.set();
                }
                paid(n, &mut budget, &stop)
            });
            (made.map(|_| ()), asks, budget.used())
        };
        let (made, asks, cost) = run(u64::MAX, usize::MAX);
        made.unwrap();
        run(cost, usize::MAX).0.unwrap();
        for grant in grants(cost) {
            let short = run(grant, usize::MAX).0;
            let spent = matches!(
                short,
                Err(PathSweepCause::Make(MakeError::Loft(LoftError::Exhausted(
                    _
                ))))
            );
            assert!(spent, "{grant}: {short:?}");
        }
        for last in 0..asks {
            let (made, asked, _) = run(u64::MAX, last);
            assert!(
                matches!(made, Err(PathSweepCause::Make(MakeError::Stopped(_)))),
                "{last}: {made:?}"
            );
            assert_eq!(asked, last + 1, "no work is begun after the stop");
        }
        cost
    }

    /// The names are paid for as the path grows, four times for four times the pieces.
    #[test]
    fn naming_is_paid_for_and_stops() {
        let cost = |n: usize| {
            let faces = piecewise(n, &mut |_| Ok(())).unwrap();
            for (k, piece) in (0..).zip(&faces.walls) {
                assert_eq!(piece, &[[Wall::Face(FaceId::from_raw(k))]]);
            }
            paid_and_stopped(|pay| piecewise(n, pay), |all| vec![0, all / 2, all - 1])
        };
        let (one, four) = (cost(100), cost(400));
        assert!(four <= 4 * one + 8, "{one} {four}");
    }

    /// One entry for the whole path is copied for each piece as it is paid for, the faces of a wall
    /// in several counted, and a stop ends it between two blocks of walls.
    #[test]
    fn an_entry_is_repeated_as_it_is_paid_for() {
        let face = FaceId::from_raw;
        let long = vec![Wall::Face(face(1)); 2 * PAID_AT_ONCE + 1];
        let whole = [long, vec![Wall::Pieces((0..300).map(face).collect())]];
        let copies = repeated(&whole, 3, &mut |_| Ok(())).unwrap();
        assert_eq!(copies, vec![whole.to_vec(); 3]);
        let cost = paid_and_stopped(
            |pay| repeated(&whole, 3, pay),
            |all| vec![0, 1, all / 3, all / 2, all - 1],
        );
        let once = (1 + 2 * PAID_AT_ONCE + 1) + (1 + 301);
        assert_eq!(cost, 3 * once as u64);
    }

    /// Halving a loop's circles is paid for by its segments, before they are read.
    #[test]
    fn halving_is_paid_for() {
        let side = Segment::line(
            scx_num::vector2d::Point2::new(0.0, 0.0),
            scx_num::vector2d::Point2::new(1.0, 0.0),
        );
        let sides = [side; 5];
        let cost = paid_and_stopped(
            |pay| {
                let mut given = Given { loops: Vec::new() };
                given.halved(&[&sides[..]], pay)
            },
            |all| (0..all).collect(),
        );
        assert_eq!(cost, 6);
    }
}
