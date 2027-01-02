// Written for solidcorex. Apache-2.0.
//! An operation's results by the segments its caller gave (PF6690).
//!
//! A region or a chain may hold a segment given as several pieces
//! ([`scx_planar::SourceMap`]). Inside, an operation counts every piece, the way the loop was
//! given. Its caller knows only the segments it gave, so the joins it asks for are read for the
//! pieces on the way in ([`joins_of_region`]), and on the way out each wall and each refusal is
//! put at its given segment. Where nothing was split, both numbers are one and nothing is copied.

use std::borrow::Cow;

use scx_brep::FaceId;
use scx_planar::{LoopId, Polycurve, Region, Segment, SegmentRef, SourceMap, one_wall_over_cut};

use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{ExtrudeFaces, loops_of};
use crate::revolve::Wall;
use crate::screw::ScrewFault;
use crate::sweep::SweepFaces;

/// The maps of `region`'s loops, the outer one first.
fn maps(region: &Region) -> impl Iterator<Item = &SourceMap> {
    core::iter::once(region.outer())
        .chain(region.holes())
        .map(scx_planar::Loop::sources)
}

/// Whether the wall goes on from stored segment `k - 1` of a loop over the cut to its `k`.
fn over_cut(segments: &[Segment], k: usize) -> bool {
    let before = k.checked_sub(1).and_then(|b| segments.get(b));
    before
        .zip(segments.get(k))
        .is_some_and(|(a, b)| one_wall_over_cut(a, b))
}

/// `joins`, as given for `region`'s segments, for every piece of its loops: a segment's later
/// pieces go on the ones before them where one wall can ([`one_wall_over_cut`]).
pub fn joins_of_region<'a>(region: &Region, joins: &'a [Vec<bool>]) -> Cow<'a, [Vec<bool>]> {
    if !maps(region).any(SourceMap::is_split) {
        return Cow::Borrowed(joins);
    }
    let of = |(k, (l, _, _)): (usize, (&scx_planar::Loop, _, _))| {
        joins_of_loop(l, joins.get(k).map_or(&[][..], Vec::as_slice))
    };
    Cow::Owned(loops_of(region).enumerate().map(of).collect())
}

/// [`joins_of_region`] for one loop.
pub fn joins_of_loop(l: &scx_planar::Loop, joins: &[bool]) -> Vec<bool> {
    l.sources()
        .built_joins(joins, |i| over_cut(l.segments(), i))
}

/// [`joins_of_region`] for a chain.
pub fn joins_of_chain<'a>(chain: &Polycurve, joins: &'a [bool]) -> Cow<'a, [bool]> {
    if chain.sources().is_split() {
        let cut = |i| over_cut(chain.segments(), i);
        Cow::Owned(chain.sources().built_joins(joins, cut))
    } else {
        Cow::Borrowed(joins)
    }
}

/// For each segment `merged` holds, by loop, the segments given to `profile` it was made of (a
/// merged region holds each segment as it was made, none split):
/// `from` is, for each loop of `profile`, each segment's place in the merged loop, both counted the
/// way the loop was given.
pub(crate) fn given_of_merged(
    profile: &Region,
    merged: &Region,
    from: &[Vec<usize>],
) -> Vec<Vec<Vec<usize>>> {
    maps(merged)
        .zip(maps(profile))
        .zip(from)
        .map(|((new, old), from)| {
            let mut given = vec![Vec::new(); from.len()];
            for (built, &run) in from.iter().enumerate() {
                if let (Some(of), Some(g)) = (given.get_mut(run), old.given_of_built(built))
                    // the pieces of one segment come one after another
                    && of.last() != Some(&g)
                {
                    of.push(g);
                }
            }
            (0..new.given_len())
                .map(|k| {
                    let run = new.given_index(k).and_then(|m| given.get_mut(m));
                    run.map_or_default(core::mem::take)
                })
                .collect()
        })
        .collect()
}

/// The walls of a region's pieces, by loop, as each given segment's.
pub(crate) fn walls_of_region(region: &Region, built: Vec<Vec<Wall>>) -> Vec<Vec<Wall>> {
    let maps = maps(region);
    built.into_iter().zip(maps).map(by_given).collect()
}

/// The walls of a chain's pieces as each given segment's.
pub(crate) fn walls_of_chain(chain: &Polycurve, built: Vec<Wall>) -> Vec<Wall> {
    by_given((built, chain.sources()))
}

fn by_given((built, map): (Vec<Wall>, &SourceMap)) -> Vec<Wall> {
    if !map.is_split() {
        return built;
    }
    map.by_given(built)
        .into_iter()
        .map(|w| one_wall(&w))
        .collect()
}

/// The walls of one segment's pieces, first to last, as the segment's: their one wall where they
/// share it, else every face in order.
fn one_wall(pieces: &[Wall]) -> Wall {
    let mut left = pieces.iter();
    let first = left.next().cloned().unwrap_or(Wall::OnAxis);
    if left.all(|w| *w == first) {
        return first;
    }
    let mut faces = Vec::new();
    for f in pieces.iter().flat_map(Wall::faces) {
        if !faces.contains(&f) {
            faces.push(f);
        }
    }
    match *faces.as_slice() {
        [] => Wall::Buried,
        [one] => Wall::Face(one),
        _ => Wall::Pieces(faces),
    }
}

/// A sweep's `faces` by a region's pieces, its walls and its corners' leads, as each given
/// segment's.
pub(crate) fn sweep_of_region(region: &Region, faces: &mut SweepFaces) {
    sweep_back(faces, &maps(region).map(|m| (m, false)).collect::<Vec<_>>());
}

/// [`sweep_of_region`] for a chain.
pub(crate) fn sweep_of_chain(chain: &Polycurve, faces: &mut SweepFaces) {
    sweep_back(faces, &[(chain.sources(), false)]);
}

/// `faces`, a sweep's by the pieces of `rebuilt`, a region made from the segments `held` holds, by
/// the pieces of `held` counted the way it was given.
pub(crate) fn sweep_as_held(rebuilt: &Region, held: &Region, faces: &mut SweepFaces) {
    let turned = maps(held).map(SourceMap::turned);
    sweep_back(faces, &maps(rebuilt).zip(turned).collect::<Vec<_>>());
}

/// The walls and leads of `faces`, each loop's by the pieces of its map, as the map's given
/// segments', the other way round where the flag says so.
fn sweep_back(faces: &mut SweepFaces, loops: &[(&SourceMap, bool)]) {
    if !loops.iter().any(|(m, turn)| *turn || m.is_split()) {
        return;
    }
    for piece in &mut faces.walls {
        for (walls, (map, turn)) in piece.iter_mut().zip(loops) {
            *walls = by_given((core::mem::take(walls), map));
            if *turn {
                walls.reverse();
            }
        }
    }
    for corner in &mut faces.corners {
        for (leads, (map, turn)) in corner.leads.iter_mut().zip(loops) {
            // no entry past the last segment that leaves something: each has its place first
            let mut of = map.by_given(core::mem::take(leads));
            of.resize(map.given_len(), Vec::new());
            *leads = of.iter().map(|pieces| each_once(pieces)).collect();
            if *turn {
                leads.reverse();
            }
        }
    }
}

/// The faces of one segment's pieces in order, each once.
fn each_once(pieces: &[Vec<FaceId>]) -> Vec<FaceId> {
    let mut faces = Vec::new();
    for f in pieces.iter().flatten() {
        if !faces.contains(f) {
            faces.push(*f);
        }
    }
    faces
}

/// The one face of each given segment of a loop, from its pieces' `built`.
///
/// # Errors
///
/// [`Unsupported::SplitWall`] naming a segment, `at` of its index, whose pieces have more.
pub(crate) fn one_face<T: Copy + PartialEq>(
    map: &SourceMap,
    built: Vec<T>,
    at: impl Fn(usize) -> SegmentRef,
) -> Result<Vec<T>, MakeError> {
    if !map.is_split() {
        return Ok(built);
    }
    let slots = map.by_given(built).into_iter().enumerate();
    slots
        .map(|(segment, faces)| match faces.split_first() {
            None => Err(MakeError::Defect(Defect::Interval)),
            Some((&first, rest)) if rest.iter().all(|f| *f == first) => Ok(first),
            Some(_) => Err(MakeError::Unsupported(Unsupported::SplitWall {
                at: at(segment),
            })),
        })
        .collect()
}

/// `faces`, an extrusion's of `region` by its pieces, by the segments given.
///
/// # Errors
///
/// As [`one_face`].
pub(crate) fn faces_of_region(
    region: &Region,
    faces: ExtrudeFaces,
) -> Result<ExtrudeFaces, MakeError> {
    if !maps(region).any(SourceMap::is_split) {
        return Ok(faces);
    }
    let walls = faces.walls.into_iter().zip(loops_of(region));
    let walls = walls
        .map(|(built, (l, _, in_loop))| {
            one_face(l.sources(), built, |segment| SegmentRef {
                in_loop,
                segment,
            })
        })
        .collect::<Result<_, _>>()?;
    Ok(ExtrudeFaces { walls, ..faces })
}

/// `e`, a refusal of `region`'s sweep, naming the segment given.
pub fn error_of_region(e: MakeError, region: &Region) -> MakeError {
    renamed(e, |at| {
        let map = region.in_loop(at.in_loop)?.sources();
        map.given_of_built(at.segment)
    })
}

/// [`error_of_region`] for a chain.
pub fn error_of_chain(e: MakeError, chain: &Polycurve) -> MakeError {
    renamed(e, |at| chain.sources().given_of_built(at.segment))
}

/// `e`, a refusal of the sweep of `rebuilt`, a region made from the segments `held` holds, naming
/// the piece of `held` counted the way it was given ([`sweep_as_held`]).
pub(crate) fn error_as_held(e: MakeError, rebuilt: &Region, held: &Region) -> MakeError {
    renamed(e, |at| {
        let stored = rebuilt
            .in_loop(at.in_loop)?
            .sources()
            .given_of_built(at.segment)?;
        stored_as_built(
            held,
            SegmentRef {
                segment: stored,
                ..at
            },
        )
    })
}

/// The number of `held`'s segment `at` counted the way its loop was given.
fn stored_as_built(held: &Region, at: SegmentRef) -> Option<usize> {
    let l = held.in_loop(at.in_loop)?;
    if l.sources().turned() {
        l.segments().len().checked_sub(at.segment + 1)
    } else {
        Some(at.segment)
    }
}

/// `e`, a refusal naming the segments `held` holds as it holds them, naming its pieces counted the
/// way they were given.
pub(crate) fn error_of_held(e: MakeError, held: &Region) -> MakeError {
    renamed(e, |at| stored_as_built(held, at))
}

/// `at`'s loop among a region's, the outer one first.
pub(crate) const fn loop_index(at: SegmentRef) -> usize {
    match at.in_loop {
        LoopId::Outer => 0,
        LoopId::Hole(h) => h + 1,
    }
}

/// `e` with each profile segment it names given by `given`, its loop kept. A refusal that names
/// one is listed here.
pub(crate) fn renamed(e: MakeError, given: impl Fn(SegmentRef) -> Option<usize>) -> MakeError {
    let name = |at: SegmentRef| SegmentRef {
        segment: given(at).unwrap_or(at.segment),
        ..at
    };
    match e {
        MakeError::Refused(Refusal::Profile(e)) => {
            MakeError::Refused(Refusal::Profile(e.renamed(name)))
        }
        MakeError::Unsupported(Unsupported::Profile(e)) => {
            MakeError::Unsupported(Unsupported::Profile(e.renamed(name)))
        }
        MakeError::Refused(Refusal::CrossesAxis { at }) => {
            MakeError::Refused(Refusal::CrossesAxis { at: name(at) })
        }
        MakeError::Refused(Refusal::Screw(ScrewFault::Axis { at })) => {
            MakeError::Refused(Refusal::Screw(ScrewFault::Axis { at: name(at) }))
        }
        MakeError::Unsupported(Unsupported::Segment(at)) => {
            MakeError::Unsupported(Unsupported::Segment(name(at)))
        }
        MakeError::Unsupported(Unsupported::SpindleTorus { at }) => {
            MakeError::Unsupported(Unsupported::SpindleTorus { at: name(at) })
        }
        MakeError::Unsupported(Unsupported::EllipseTouch { at }) => {
            MakeError::Unsupported(Unsupported::EllipseTouch { at: name(at) })
        }
        e => e,
    }
}
