// Written for solidcorex. Apache-2.0.
//! Whole sides' straight runs (PF2632): before a joined sweep, each run of lines that carry on
//! one another in a straight line, where the joins ask for it, becomes the one line it is, as
//! the pin's `whole_side_pieces` merges them (`merged_lines(continues_straight)`, #1788) and as
//! [`extrude_joined`](crate::extrude_joined) does (PF2619, [`continues_straight`]). The swept
//! profile then has one segment there, so the run makes one plane, one ruled wall or one
//! revolution, and every segment of the run names that wall in [`SweepFaces`].

use scx_brep::FaceId;
use scx_planar::{Region, Segment};

use super::walls::SweepFaces;
use crate::MakeError;
use crate::extrude::{continues_straight, loops_of};
use crate::revolve::Wall;

/// A profile with its straight runs merged ([`merged`]).
pub(super) struct Merged {
    /// The merged profile, each loop given as the original was, from a segment no run
    /// carries on through.
    pub region: Region,
    /// Its joins, by loop, as given to it: each merged line's as its run's first segment's.
    pub joins: Vec<Vec<bool>>,
    /// For each original loop, each given segment's index in the merged loop.
    pub from: Vec<Vec<usize>>,
}

/// `profile` with each run of lines that `joins` joins and that carry on straight
/// ([`continues_straight`]) made one line; `None` where no such run is asked. A joint at a
/// pinch stays (the pinch is a vertex of more than one loop there).
pub(super) fn merged(profile: &Region, joins: &[Vec<bool>]) -> Result<Option<Merged>, MakeError> {
    if !joins.iter().flatten().any(|&j| j) {
        return Ok(None);
    }
    let pinches = profile.pinches();
    let mut any = false;
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    let mut new_joins = Vec::new();
    let mut from = Vec::new();
    for (k, (lp, turned, _)) in loops_of(profile).enumerate() {
        let stored = lp.segments();
        let n = stored.len();
        // the loop as given to `Region::new`
        let given: Vec<Segment> = if turned {
            stored.iter().rev().map(Segment::reversed).collect()
        } else {
            stored.to_vec()
        };
        let asked = |i: usize| joins.get(k).and_then(|l| l.get(i)).copied() == Some(true);
        let merges = |i: usize| {
            n > 1
                && asked(i)
                && given
                    .get((i + n - 1) % n)
                    .zip(given.get(i))
                    .is_some_and(|(a, b)| continues_straight(a, b) && !pinches.contains(&b.start()))
        };
        // start where no run carries on into (a closed loop cannot be one straight run)
        let start = (0..n).find(|&i| !merges(i)).unwrap_or(0);
        let mut segs: Vec<Segment> = Vec::with_capacity(n);
        let mut lj = Vec::with_capacity(n);
        let mut map = vec![0; n];
        for j in 0..n {
            let i = (start + j) % n;
            let Some(&s) = given.get(i) else { continue };
            if j > 0 && merges(i) {
                if let Some(last) = segs.last_mut() {
                    *last = Segment::line(last.start(), s.end());
                }
                any = true;
            } else {
                segs.push(s);
                lj.push(asked(i));
            }
            if let Some(m) = map.get_mut(i) {
                *m = segs.len().saturating_sub(1);
            }
        }
        loops.push(segs);
        new_joins.push(lj);
        from.push(map);
    }
    if !any {
        return Ok(None);
    }
    let mut it = loops.into_iter();
    let outer = it.next().unwrap_or_default();
    let holes: Vec<Vec<Segment>> = it.collect();
    let res = profile.resolution();
    let region = if pinches.is_empty() {
        Region::new(outer, holes, res)?
    } else {
        Region::with_pinches(outer, holes, res)?
    };
    Ok(Some(Merged {
        region,
        joins: new_joins,
        from,
    }))
}

/// `faces`, made from the merged profile, named by the original profile's segments through
/// `from`: each segment of a straight run names the run's wall.
pub(super) fn named(mut faces: SweepFaces, from: &[Vec<usize>]) -> SweepFaces {
    let spread_walls = |per_loop: &[Vec<Wall>]| -> Vec<Vec<Wall>> {
        from.iter()
            .zip(per_loop)
            .map(|(map, walls)| map.iter().filter_map(|&m| walls.get(m).copied()).collect())
            .collect()
    };
    faces.walls = faces.walls.iter().map(|p| spread_walls(p)).collect();
    for c in &mut faces.corners {
        c.leads = c
            .leads
            .iter()
            .map(|per_loop| -> Vec<Vec<FaceId>> {
                from.iter()
                    .zip(per_loop)
                    .map(|(map, leads)| map.iter().filter_map(|&m| leads.get(m).copied()).collect())
                    .collect()
            })
            .collect();
    }
    faces
}
