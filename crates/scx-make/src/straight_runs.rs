// Written for solidcorex. Apache-2.0.
//! A region's joined straight runs merged into the one line each is (row PF3213): the profile
//! a drafted extrusion takes where its caller names pieces of one drawn side, as the pin's
//! taper merges the lines that carry on one another in a straight line before drafting
//! (`kernel-solidcore` `smlib_tapered`: `merged_lines(continues_straight)`, #1788), so the run
//! gets one sloped wall where the straight extrusion ([`crate::extrude_joined`]) gets one
//! plane.

use scx_planar::{PlanarError, Region, Segment, SegmentRef};

use crate::extrude::{continues_straight, hold_straight, joins_in_loop, loops_of, runs_of};

/// A region with its joined straight runs merged ([`straight_runs`]): the merged region, and
/// the way between its segments and the segments as given.
#[derive(Debug, Clone)]
pub struct StraightRuns {
    /// The region, each joined run of lines that carry on straight one line, each loop in the
    /// order and sense the given region runs it.
    pub region: Region,
    /// For each loop (outer first) and each segment as given to [`Region::new`], the index of
    /// its run's segment in `region`'s loop.
    merged: Vec<Vec<usize>>,
    /// For each loop and each segment of `region`, the given index of the last segment of its
    /// run along the loop (the one whose end is the run's end).
    last: Vec<Vec<usize>>,
    /// As `last`, the first segment of its run (the one whose start is the run's start).
    first: Vec<Vec<usize>>,
}

impl StraightRuns {
    /// The segment of [`StraightRuns::region`] that segment `segment` of loop `l` as given
    /// (loop 0 the outer, `1 + k` hole `k`) is part of.
    #[must_use]
    pub fn merged(&self, l: usize, segment: usize) -> Option<usize> {
        self.merged.get(l).and_then(|m| m.get(segment)).copied()
    }

    /// The segment as given whose end is the end of segment `segment` of loop `l` of
    /// [`StraightRuns::region`]: the last of its run along the loop.
    #[must_use]
    pub fn last_given(&self, l: usize, segment: usize) -> Option<usize> {
        self.last.get(l).and_then(|m| m.get(segment)).copied()
    }

    /// The segment as given whose start is the start of segment `segment` of loop `l` of
    /// [`StraightRuns::region`]: the first of its run along the loop.
    #[must_use]
    pub fn first_given(&self, l: usize, segment: usize) -> Option<usize> {
        self.first.get(l).and_then(|m| m.get(segment)).copied()
    }

    /// Whether any run was merged: `false` where the region is the one given.
    #[must_use]
    pub fn any_merged(&self) -> bool {
        self.merged
            .iter()
            .zip(&self.last)
            .any(|(m, last)| m.len() != last.len())
    }
}

/// `region` with each run that `joins` names (as [`crate::extrude_joined`] reads them:
/// `joins[l][i]` where segment `i` of loop `l`, as given, goes on segment `i - 1`; a segment the
/// region holds as several pieces counts as that many, [`crate::joins_of_region`]) merged into
/// one line where its lines carry on one another straight ([`continues_straight`], the pin's
/// bar), as far as that line follows them ([`hold_straight`]). Every other joint stays: an arc, a circle and a free-form piece keep their own
/// segments, as the pin's taper keeps them (it joins no free-form pieces).
///
/// # Errors
///
/// The merged region's own checks ([`Region::new`], [`Region::with_pinches`] for a region
/// with pinches); a merged line is the run's chord, which passes every joint of the run within
/// the resolution, so a region the given one passed passes here unless a run's merge moves
/// it across the resolution. They name the segments as given, a run by its last.
pub fn straight_runs(region: &Region, joins: &[Vec<bool>]) -> Result<StraightRuns, PlanarError> {
    if !joins.iter().flatten().any(|&j| j) {
        // nothing joined: the region as given, each segment its own run
        let ids = |n: usize| (0..n).collect::<Vec<usize>>();
        let counts = loops_of(region).map(|(l, _, _)| l.segments().len());
        let maps: Vec<Vec<usize>> = counts.map(ids).collect();
        return Ok(StraightRuns {
            region: region.clone(),
            merged: maps.clone(),
            last: maps.clone(),
            first: maps,
        });
    }
    let mut loops: Vec<Vec<Segment>> = Vec::with_capacity(1 + region.holes().len());
    let mut merged = Vec::with_capacity(loops.capacity());
    let mut last: Vec<Vec<usize>> = Vec::with_capacity(loops.capacity());
    let mut first = Vec::with_capacity(loops.capacity());
    for (k, (l, turned, _)) in loops_of(region).enumerate() {
        let segs = l.segments();
        let n = segs.len();
        let mut joined = joins_in_loop(joins.get(k).map_or(&[], Vec::as_slice), turned, n);
        for (i, j) in joined.iter_mut().enumerate() {
            *j = *j
                && segs
                    .get((i + n - 1) % n)
                    .zip(segs.get(i))
                    .is_some_and(|(a, b)| continues_straight(a, b));
        }
        hold_straight(&mut joined, segs, region.resolution().zone().mm());
        // the region's loop order to the given order and back
        let given = |i: usize| if turned { n - 1 - i } else { i };
        let mut out = Vec::with_capacity(n);
        let mut to = vec![0; n];
        let mut ends = Vec::with_capacity(n);
        let mut starts = Vec::with_capacity(n);
        for run in runs_of(&joined, n) {
            let (Some(&a), Some(&b)) = (run.first(), run.last()) else {
                continue;
            };
            let (Some(sa), Some(sb)) = (segs.get(a), segs.get(b)) else {
                continue;
            };
            let m = out.len();
            out.push(if a == b {
                *sa
            } else {
                Segment::line(sa.start(), sb.end())
            });
            for &i in &run {
                if let Some(slot) = to.get_mut(given(i)) {
                    *slot = m;
                }
            }
            // turned, the run's last along the region's loop is the first as given
            ends.push(given(b));
            starts.push(given(a));
        }
        loops.push(out);
        merged.push(to);
        last.push(ends);
        first.push(starts);
    }
    let mut it = loops.into_iter();
    let outer = it.next().unwrap_or_default();
    let holes: Vec<Vec<Segment>> = it.collect();
    let region = if region.pinches().is_empty() {
        Region::new(outer, holes, region.resolution())
    } else {
        Region::with_pinches(outer, holes, region.resolution())
    }
    .map_err(|e| {
        e.renamed(|at| {
            let l = crate::pieces::loop_index(at);
            let segment = last.get(l).and_then(|m| m.get(at.segment)).copied();
            SegmentRef {
                segment: segment.unwrap_or(at.segment),
                ..at
            }
        })
    })?;
    Ok(StraightRuns {
        region,
        merged,
        last,
        first,
    })
}
