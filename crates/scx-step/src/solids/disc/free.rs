// Written for solidcorex. Apache-2.0.
//! A disc or a ring swept along a path that is free somewhere: parts of an ellipse or a parabola, splines
//! of degree 2 or 3, and the lines and arcs between them ([`Way`]).
//!
//! 0. **It has no corner**: where one run of the path ends the next goes on, as far as a disc so wide
//!    tells, and where the path comes back to its start it goes on as it began. What rounded numbers
//!    leave of a joint is taken out of it, or else the disc goes forward by more than that right beside it.
//! 1. **No two sections meet** ([`clear`]): the path bends less than the disc is wide, wherever the
//!    disc goes, and where it comes back it keeps clear of itself.
//! 2. **The walls** ([`wall`]) are cylinders along lines and tori along arcs, and else cubics in the
//!    path's own parameter through the circles at stations. Each carries a bound of how far it is from the tube, between the stations too, and a
//!    proof that it has no fold; it has more stations where that is too much or there is none.
//! 3. **The solid** ([`solid`]) is laid out: the walls, the circles between them, their seams and
//!    the caps. A circle is an exact one.

mod clear;
mod solid;
mod wall;

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::{FrameError, MakeError, Refusal, is_smooth_joint};
use scx_num::budget::Budget;

use crate::curves::directrix::way::{Joint, Piece, Way};
use crate::import::{BuildError, DirectrixFault, Note};

/// The ring of `radii` (a disc where that has no hole) swept along `way`, for the solid `#node`; all
/// round it where its ends are no more than `allowed` (mm) apart. The disc is up to `ends` from where the
/// file has it at either end of the path, and no point of the solid may be farther off than `allowed`;
/// how far one is at most is told in the note.
///
/// # Errors
///
/// [`BuildError::Directrix`] at the curve where the disc reaches the centre of a bend
/// ([`DirectrixFault::Tight`]), the path has a corner ([`DirectrixFault::Corner`]) or a wall is not
/// proved near enough ([`DirectrixFault::Wall`]) or free of folds ([`DirectrixFault::FoldUndecided`]);
/// [`BuildError::Solid`] where a run starts more than the zone from the end of the one before, or the
/// path is not proved to keep clear of itself;
/// [`BuildError::Exhausted`] past `work` and [`BuildError::Cancelled`] once the stop is set.
pub(super) fn tube(
    mut way: Way,
    radii: (f64, Option<f64>),
    [ends, allowed]: [f64; 2],
    cx: &mut Cx<'_>,
    work: &mut Budget,
    node: u64,
) -> Result<(Brep, Vec<Note>), BuildError> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let stop = cx.stop;
    let (radius, inner) = radii;
    // Each run is looked at all along before it is moved.
    let pieces = way.runs.iter().map(|run| run.pieces.len()).sum::<usize>();
    super::charge(pieces.saturating_mul(Piece::LOOKS.into()), stop, work)?;
    way.closed |= way.opening().is_some_and(|gap| gap <= allowed);
    let (way, ends) = match way.aligned(radius, allowed - ends) {
        Some((aligned, by)) => (aligned, ends + by),
        None => (way, ends),
    };
    let fault = |at: usize, cause| {
        let run = way.runs.get(at);
        let entity = run.map_or(node, |run| run.entity);
        BuildError::Directrix { entity, cause }
    };
    let solid = |cause: MakeError| super::super::solid_error(node, cause);
    // One a quarter of the way to the centre or to the other wall does not reach that.
    let thin = inner.map_or(radius, |inner| inner.min(radius - inner));
    let most = (allowed - ends).min(0.25 * zone.min(thin));
    if most.is_nan() || most <= 0.0 {
        return Err(fault(0, DirectrixFault::Unsure));
    }
    let cells = {
        let mut spend = |n| super::charge(n, stop, work);
        let cells = clear::regular(&way, radius, zone, &mut spend)?;
        let cells = cells.map_err(|(at, cause)| fault(at, cause))?;
        // Each looks at the path on both sides of it.
        spend(2 * way.runs.len())?;
        let joints = match way.joints() {
            Ok(joints) => joints,
            // Where the way of a joint is not known, nothing there is.
            Err(at) => {
                let (at, cause) = clear::undecided(&way, &cells, at, &mut spend)?;
                return Err(fault(at, cause));
            }
        };
        for &Joint { at, gap, ways, .. } in &joints {
            if gap > zone {
                return Err(solid(FrameError::Gap { index: at, gap }.into()));
            }
            let [from, to] = ways;
            if !is_smooth_joint(from, to, radius, res) {
                return Err(fault(at, DirectrixFault::Corner(super::angle(from, to))));
            }
        }
        let jumps = clear::joined(&way, &joints, &cells, [radius, zone], &mut spend)?;
        let jumps = jumps.map_err(|(at, cause)| fault(at, cause))?;
        clear::keeps_clear(&cells, &jumps, way.closed, [radius, zone], &mut spend)?.map_err(
            |[first, second]| {
                let why = Refusal::MeetsItself { first, second };
                solid(MakeError::Refused(why))
            },
        )?;
        cells.all
    };
    let mut tubes = Vec::new();
    for radius in std::iter::once(radius).chain(inner) {
        let mut spend = |n| super::charge(n, stop, work);
        let made = wall::fit(&way, &cells, radius, [0.1 * zone, most], stop, &mut spend)?;
        tubes.push(made.map_err(|(at, cause)| fault(at, cause))?);
    }
    let by = tubes.iter().flatten().map(|w| w.by).fold(0.0, f64::max);
    let body = cx
        .metered(work, |cx| solid::of(&tubes, way.closed, cx))
        .map_err(solid)?;
    let by = (ends + by).next_up();
    Ok((body, vec![Note::DirectrixMoved { solid: node, by }]))
}
