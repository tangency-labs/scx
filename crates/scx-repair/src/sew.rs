// Written for solidcorex. Apache-2.0.
//! Sewing within a gap (research 75 §7, RP5): a body's open edges that pair within `gap`
//! made one, over [`scx_stitch::sew_within`].
//!
//! **What is sewn.** The body is cut into its pieces and stitched as
//! [`sew_within`](scx_stitch::sew_within) says: ends of open edges within `gap` are one
//! vertex (raised, `Measured`, to how far the merge moves them), and two open edges of
//! different pieces with the same ends whose certified symmetric gap is within `gap` are one
//! edge, keeping one of the pair's curves. Its uses on the dropped faces are the curve's
//! projections, each bound the certified gap (`PcurveOnSurface`); the kept edge's accuracy
//! is raised to the largest, recorded in `report.raised`: an accuracy it measurably has. The pin's factors (`GlueEdgesGeneral`'s
//! twice the gap, the stitch tolerance's `widest * 1.05`) are not ported (75 R3). The body's
//! resolution and every other edge stay as they were.
//!
//! **What is not.** Every pair the sew leaves is an item, in order of its lowest input edge:
//!
//! - [`SewCause::TooFar`]: two open edges of the result, each the other's nearest, whose
//!   certified symmetric gap is past `gap` but within the ratio limit; the cause carries the
//!   bracket, and [`SewCause::resize`] the gap that would sew it;
//! - [`SewCause::Ambiguous`] and [`SewCause::Undecided`]: what the stitch left
//!   ([`scx_stitch::Left`]), an edge with two partners or a gap no budget share decided;
//! - [`SewCause::Flush`]: closed bodies told apart where they stand flush whose stitch was refused
//!   ([`scx_stitch::StitchReport::flush`]), before the open edges it leaves.
//!
//! An open edge with no partner within the ratio limit is a boundary, not an item.
//!
//! **The gap.** Finite, above zero and below the ratio limit (`MAX_ACCURACY_RATIO` times the
//! zone): a sewn edge's accuracy is at most the gap, and an accuracy at the limit is a
//! finding of the check's. The pin caps the gap at 1 mm; here the cap is the document's.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity};
use scx_num::budget::Budget;
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_stitch::{Left, Sewn, StitchError, Want, sew_within};
use scx_surface::{Aim, Bracket, GapError, Short, curve_curve_gap};

use crate::error::{RepairCause, RepairDefect, RepairError, SewCause};
use crate::heal::OnItemFailure;

/// The width a too-far pair's gap is searched to: this times the gap.
const WIDTH: f64 = 1e-3;

/// `body`'s open edges sewn within `gap` (see the [module](self)).
///
/// Items are the pairs the sew leaves, in order of their lowest input edge; `on_failure`
/// says what one does (01 §5.2). Under [`OnItemFailure::Skip`] the sewn body is returned with
/// each in `report.skipped` (round 1: a pair left is left whatever the others do, so one pass
/// is the fixpoint). A body with no open edge is returned as it is.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
///   [`RepairCause::Gap`] for a gap not finite, not above zero, or at the ratio limit;
/// - [`RepairCause::Stitch`] for what the stitch refuses or cannot do yet (a piece with two
///   vertices within `gap`, a join whose kept curve has no projection the pcurve writer
///   gives);
/// - by `on_failure`: [`RepairError::Cause`] with the lowest item's [`SewCause`], or
///   [`RepairError::Items`] with every one;
/// - [`RepairError::Exhausted`] when the budget runs out, [`RepairError::Cancelled`] when
///   `cx.stop` is set; [`RepairError::Defect`] for the stitch's own failure.
pub fn sew(
    body: &Brep,
    gap: Length,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<SewCause>, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    let limit = MAX_ACCURACY_RATIO * res.zone().mm();
    let g = gap.mm();
    if !(g.is_finite() && g > 0.0 && g < limit) {
        return Err(RepairError::Cause(RepairCause::gap(
            gap,
            Length::from_mm(limit),
        )));
    }
    let sewn = sew_within(body, gap, Want::Closed, cx).map_err(stitch_error)?;
    let mut budget = cx.budget();
    let mut items = left(&sewn, gap)?;
    items.extend(too_far(&sewn, g, limit, &mut budget, cx.stop)?);
    items.sort_by_key(SewCause::lowest);
    let skipped: Vec<Skipped<SewCause>> = items
        .into_iter()
        .enumerate()
        .map(|(item, cause)| Skipped {
            item,
            round: 1,
            cause,
        })
        .collect();
    let skipped = match on_failure {
        OnItemFailure::Stop => match skipped.into_iter().next() {
            Some(s) => return Err(RepairError::Cause(RepairCause::Sew(s.cause))),
            None => Vec::new(),
        },
        OnItemFailure::Collect if !skipped.is_empty() => {
            return Err(RepairError::Items(
                skipped
                    .into_iter()
                    .map(|s| Skipped {
                        item: s.item,
                        round: s.round,
                        cause: RepairCause::Sew(s.cause),
                    })
                    .collect(),
            ));
        }
        OnItemFailure::Collect | OnItemFailure::Skip => skipped,
    };
    let done = sewn.done;
    let report = done.report;
    Ok(Done::new(
        done.body,
        done.changes,
        Report::new(
            report.warnings,
            skipped,
            report.raised,
            report.work.saturating_add(budget.used()),
        ),
    ))
}

/// The stitch's error as the repair's: its budget and stop as the repair's own, its own
/// failure a defect, the rest the cause.
fn stitch_error(e: StitchError) -> RepairError {
    match e {
        // No item comes before the stitch.
        StitchError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        StitchError::Cancelled => RepairError::Cancelled,
        StitchError::Defect(_) => RepairError::Defect(RepairDefect::Stitch(Box::new(e))),
        e => RepairError::Cause(RepairCause::Stitch(e)),
    }
}

/// The input edge a result edge is (a piece of), or itself where the stitch did not touch
/// it (the pieces keep the input's ids).
fn input(sewn: &Sewn, e: EdgeId) -> EdgeId {
    sewn.inputs.get(&e).copied().unwrap_or(e)
}

/// What the stitch left, by input edges.
fn left(sewn: &Sewn, gap: Length) -> Result<Vec<SewCause>, RepairError> {
    let mut out = Vec::new();
    for l in &sewn.report.left {
        match l {
            Left::Ambiguous { edge, partners } => {
                let mut partners: Vec<EdgeId> = partners.iter().map(|&p| input(sewn, p)).collect();
                partners.sort_unstable();
                out.push(SewCause::Ambiguous {
                    edge: input(sewn, *edge),
                    partners,
                });
            }
            Left::Undecided {
                edge,
                with,
                lower,
                upper,
                ..
            } => {
                let with = match *with {
                    Entity::Edge(w) => Entity::Edge(input(sewn, w)),
                    other => other,
                };
                out.push(SewCause::Undecided {
                    edge: input(sewn, *edge),
                    with,
                    gap: Bracket::new(lower.mm(), upper.mm())
                        .ok_or(RepairError::Defect(RepairDefect::Draft))?,
                    allowed: gap,
                });
            }
            // A later kind of what the stitch leaves: not a pair this sew names.
            _ => {}
        }
    }
    // First, so that it comes before the open edges it is the cause of.
    if let Some(why) = &sewn.report.flush
        && let Some(edge) = out.iter().map(SewCause::lowest).min()
    {
        let why = why.clone();
        out.insert(0, SewCause::Flush { edge, why });
    }
    Ok(out)
}

/// The result's open edges that pair past `gap`: each the other's nearest by certified
/// symmetric gap, that gap past `gap` and within `limit` (mm). Candidates are the pairs
/// whose boxes come within `limit` (found through a grid, so about linear in the open
/// edges for edges small against the zone's span); every candidate pair is a budget charge.
fn too_far(
    sewn: &Sewn,
    gap: f64,
    limit: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Vec<SewCause>, RepairError> {
    too_far_with(sewn, gap, limit, budget, stop, candidate_pairs)
}

/// [`too_far`] over the pairs `pairs` names: for the boxes and the limit, every pair `(i, j)`,
/// `i < j`, whose boxes come within the limit, in order (and perhaps more).
fn too_far_with(
    sewn: &Sewn,
    gap: f64,
    limit: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
    pairs: impl Fn(&[Extent3d], f64) -> Vec<(usize, usize)>,
) -> Result<Vec<SewCause>, RepairError> {
    let body = &sewn.done.body;
    let named: std::collections::BTreeSet<EdgeId> = sewn
        .report
        .left
        .iter()
        .flat_map(|l| match l {
            Left::Ambiguous { edge, partners } => {
                let mut v = partners.clone();
                v.push(*edge);
                v
            }
            Left::Undecided { edge, with, .. } => match with {
                Entity::Edge(w) => vec![*edge, *w],
                _ => vec![*edge],
            },
            _ => Vec::new(),
        })
        .collect();
    let mut open = Vec::new();
    for &id in &sewn.open {
        if named.contains(&id) {
            continue;
        }
        let e = body
            .edge(id)
            .ok_or(RepairError::Defect(RepairDefect::Draft))?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let bx = e
            .bounding_box()
            .ok_or(RepairError::Defect(RepairDefect::Draft))?;
        open.push((id, curve, *interval, bx));
    }
    let aim = Aim::Width(WIDTH * gap);
    // Each edge's nearest partner within the limit: (the bracket, the partner).
    let mut nearest: BTreeMap<usize, (Bracket, usize)> = BTreeMap::new();
    let boxes: Vec<Extent3d> = open.iter().map(|o| o.3).collect();
    {
        for (i, j) in pairs(&boxes, limit) {
            let (Some(a), Some(b)) = (open.get(i), open.get(j)) else {
                continue;
            };
            stop.check().map_err(|_| RepairError::Cancelled)?;
            budget
                .charge(1)
                .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
            if a.3.min_distance(&b.3) > limit {
                continue;
            }
            let mut both: Option<Bracket> = None;
            for (x, y) in [(a, b), (b, a)] {
                let r = match curve_curve_gap(x.1, &x.2, y.1, &y.2, aim, budget, stop) {
                    Ok(r) => r,
                    Err(GapError::Undecided { why, reached }) => match why {
                        Short::Exhausted(_) => {
                            return Err(RepairError::Exhausted { item: 0, work: 0 });
                        }
                        Short::Stopped => return Err(RepairError::Cancelled),
                        _ => reached,
                    },
                    Err(_) => {
                        both = None;
                        break;
                    }
                };
                both = Some(match both {
                    None => r,
                    Some(p) => Bracket::new(p.lower().max(r.lower()), p.upper().max(r.upper()))
                        .ok_or(RepairError::Defect(RepairDefect::Draft))?,
                });
                if r.lower() > limit {
                    both = None;
                    break;
                }
            }
            let Some(both) = both.filter(|b| b.lower() <= limit) else {
                continue;
            };
            for (k, other) in [(i, j), (j, i)] {
                let better = nearest
                    .get(&k)
                    .is_none_or(|(n, _)| both.upper() < n.upper());
                if better {
                    nearest.insert(k, (both, other));
                }
            }
        }
    }
    let mut out = Vec::new();
    for (&i, &(bracket, j)) in &nearest {
        let mutual = nearest.get(&j).is_some_and(|&(_, back)| back == i);
        // Each pair once, from its lower index; a pair the sew could have made is the
        // stitch's (left or joined), not too far.
        if !mutual || i > j || bracket.exceeds(gap) != Some(true) {
            continue;
        }
        let (Some(a), Some(b)) = (open.get(i), open.get(j)) else {
            continue;
        };
        let (x, y) = (input(sewn, a.0), input(sewn, b.0));
        out.push(SewCause::TooFar {
            edges: [x.min(y), x.max(y)],
            gap: bracket,
            allowed: Length::from_mm(gap),
        });
    }
    Ok(out)
}

/// The most cells a box is entered in; a larger one is compared with every other box.
const MAX_CELLS: i64 = 64;

/// Every pair `(i, j)`, `i < j`, of `boxes` whose boxes come within `limit` of each other,
/// in `(i, j)` order, and no pair that cannot: the boxes are entered in a grid of cells, each
/// grown by `limit / 2`, and two boxes within `limit` share a cell. The cell is the larger
/// of `limit` and the median box's longest side, so a pair is found in about the boxes of
/// its own neighbourhood; a box in more than [`MAX_CELLS`] cells (a long edge, or a box not
/// finite) is paired with every other. The pairs the grid names are a superset of the ones
/// within `limit`: the caller tests each box distance.
fn candidate_pairs(boxes: &[Extent3d], limit: f64) -> Vec<(usize, usize)> {
    let n = boxes.len();
    let side = |b: &Extent3d| {
        (b.x_max() - b.x_min())
            .max(b.y_max() - b.y_min())
            .max(b.z_max() - b.z_min())
    };
    let mut sides: Vec<f64> = boxes.iter().map(side).filter(|s| s.is_finite()).collect();
    sides.sort_by(f64::total_cmp);
    let median = sides.get(sides.len() / 2).copied().unwrap_or(0.0);
    let cell = limit.max(median);
    let grow = 0.51 * limit;
    let at = |v: f64| (v / cell).floor();
    let mut cells: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    let mut big: Vec<usize> = Vec::new();
    for (i, b) in boxes.iter().enumerate() {
        let lo = [b.x_min(), b.y_min(), b.z_min()].map(|v| at(v - grow));
        let hi = [b.x_max(), b.y_max(), b.z_max()].map(|v| at(v + grow));
        let mut span = [(0_i64, 0_i64); 3];
        let finite = span.iter_mut().zip(lo).zip(hi).all(|((s, l), h)| {
            let ok = l.is_finite() && h.is_finite() && l.abs() < 1e15 && h.abs() < 1e15;
            if ok {
                *s = (l as i64, h as i64);
            }
            ok
        });
        let span = finite.then_some(span);
        let Some(span) = span else {
            big.push(i);
            continue;
        };
        let count: i64 = span
            .iter()
            .map(|&(l, h)| h - l + 1)
            .try_fold(1_i64, i64::checked_mul)
            .unwrap_or(i64::MAX);
        if count > MAX_CELLS {
            big.push(i);
            continue;
        }
        for x in span[0].0..=span[0].1 {
            for y in span[1].0..=span[1].1 {
                for z in span[2].0..=span[2].1 {
                    cells.entry([x, y, z]).or_default().push(i);
                }
            }
        }
    }
    let mut found: std::collections::BTreeSet<(usize, usize)> = std::collections::BTreeSet::new();
    for members in cells.values() {
        for (k, &i) in members.iter().enumerate() {
            for &j in members.iter().skip(k + 1) {
                found.insert((i.min(j), i.max(j)));
            }
        }
    }
    for &b in &big {
        for o in 0..n {
            if o != b {
                found.insert((b.min(o), b.max(o)));
            }
        }
    }
    found.into_iter().collect()
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::pedantic,
        clippy::unwrap_used,
        clippy::panic,
        clippy::indexing_slicing
    )]

    use std::collections::BTreeMap;

    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, Draft, EdgeId, RegionId, ShellRecord, VertexId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent3d::Extent3d;
    use scx_num::frame::Frame;
    use scx_num::math::Affine;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_stitch::{Want, gather, sew_within};
    use scx_testkit::bodies::made;

    use super::{SewCause, candidate_pairs, too_far_with};

    type Pairs = fn(&[Extent3d], f64) -> Vec<(usize, usize)>;

    const ZONE: f64 = 1e-4;
    const SIDE: f64 = 10.0;
    const DELTA: f64 = 0.05;

    fn doc() -> Document {
        Document::with_resolution(Resolution::new(Length::from_mm(ZONE)).unwrap())
    }

    /// The top face of a 10 mm block as a sheet, translated by `(x, y, 0)`.
    fn square(d: &Document, x: f64, y: f64) -> Brep {
        let made = made::block(&Frame::WORLD, [SIDE, SIDE, 1.0].map(Length::from_mm), d).unwrap();
        let body = &made.body;
        let f = body.face(made.faces.top).unwrap();
        let mut dr = Draft::new();
        let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        let mut rec = f.record().clone();
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            let e = u.edge;
            if let Some(&n) = es.get(&e) {
                u.edge = n;
                continue;
            }
            let mut g = body.edge(e).unwrap().geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = *vs.entry(v).or_insert_with(|| {
                    dr.add_vertex(body.vertex(v).unwrap().record().clone())
                        .unwrap()
                });
            }
            let n = dr.add_edge(g).unwrap();
            es.insert(e, n);
            u.edge = n;
        }
        rec.sides = [shell, shell];
        dr.add_face(rec).unwrap();
        dr.transform(&Affine::translation(Vec3::new(x, y, 0.0)), d)
            .unwrap();
        dr.finish(d).map_err(|u| u.cause).unwrap().0
    }

    /// `n` x `n` squares `DELTA` apart: 4 n^2 open edges, `2 n (n - 1)` facing pairs.
    fn grid(n: usize, d: &Document) -> Brep {
        let pitch = SIDE + DELTA;
        let squares: Vec<Brep> = (0..n * n)
            .map(|k| square(d, (k % n) as f64 * pitch, (k / n) as f64 * pitch))
            .collect();
        let refs: Vec<&Brep> = squares.iter().collect();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
        gather(&refs, &mut cx).unwrap().body
    }

    fn all_pairs(boxes: &[Extent3d], _limit: f64) -> Vec<(usize, usize)> {
        let n = boxes.len();
        (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .collect()
    }

    /// The too-far items and the pair checks charged, by the grid and by all pairs.
    fn both(n: usize) -> (Vec<SewCause>, u64, Vec<SewCause>, u64) {
        let d = doc();
        let body = grid(n, &d);
        let gap = 0.01;
        let limit = 1000.0 * ZONE;
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let sewn = sew_within(&body, Length::from_mm(gap), Want::Closed, &mut cx).unwrap();
        let run = |pairs: Pairs| {
            let mut b = Budget::unlimited();
            let r = too_far_with(&sewn, gap, limit, &mut b, &stop, pairs).unwrap();
            (r, b.used())
        };
        let (a, wa) = run(candidate_pairs);
        let (b, wb) = run(all_pairs);
        (a, wa, b, wb)
    }

    #[test]
    fn the_grid_finds_what_all_pairs_find_on_a_split_grid_of_patches() {
        for n in [2, 4, 8] {
            let (a, _, b, _) = both(n);
            assert_eq!(a.len(), 2 * n * (n - 1), "{n}");
            assert!(a.iter().all(|c| matches!(c, SewCause::TooFar { .. })));
            assert_eq!(a, b, "{n}");
        }
    }

    #[test]
    fn the_candidates_are_every_pair_within_the_limit_and_in_order() {
        // Boxes scattered by a fixed generator, some long and one not finite.
        let mut s = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1_u64 << 53) as f64
        };
        let limit = 0.1;
        for round in 0..6 {
            let mut boxes = Vec::new();
            for k in 0..300 {
                let (x, y, z) = (next() * 20.0, next() * 20.0, next() * 2.0);
                let (w, h) = if k % 50 == 7 {
                    (next() * 18.0, 0.05)
                } else {
                    (next() * 0.8, next() * 0.8)
                };
                let lo = Point3::new(x, y, z);
                let hi = Point3::new(x + w, y + h, z + next() * 0.2);
                boxes.push(Extent3d::from_corners(lo, hi).unwrap());
            }
            let want: Vec<(usize, usize)> = all_pairs(&boxes, limit)
                .into_iter()
                .filter(|&(i, j)| boxes[i].min_distance(&boxes[j]) <= limit)
                .collect();
            let got = candidate_pairs(&boxes, limit);
            assert!(got.windows(2).all(|w| w[0] < w[1]), "{round}");
            let kept: Vec<(usize, usize)> = got
                .iter()
                .copied()
                .filter(|&(i, j)| boxes[i].min_distance(&boxes[j]) <= limit)
                .collect();
            assert_eq!(kept, want, "{round}");
            assert!(got.len() < boxes.len() * boxes.len() / 2, "{round}");
        }
    }

    #[test]
    fn the_pair_checks_grow_about_linearly() {
        pair_checks(&[4, 16]);
    }

    /// The same at 64 x 64 patches (16384 open edges); about 100 s, so on request.
    #[test]
    #[ignore = "slow: builds 4096 patches"]
    fn the_pair_checks_at_four_thousand_patches() {
        pair_checks(&[4, 16, 64]);
    }

    fn pair_checks(sizes: &[usize]) {
        // Candidate pairs the grid names, and the work (pair charges and gap searches) the
        // too-far search spends, against all pairs of the open edges.
        println!("n, open edges, grid candidates, all pairs, work with the grid:");
        let mut last: f64 = 0.0;
        for &n in sizes {
            let d = doc();
            let body = grid(n, &d);
            let limit = 1000.0 * ZONE;
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let sewn = sew_within(&body, Length::from_mm(0.01), Want::Closed, &mut cx).unwrap();
            let seen = std::sync::Mutex::new((0_usize, 0_usize));
            let mut b = Budget::unlimited();
            let r = too_far_with(&sewn, 0.01, limit, &mut b, &stop, |bx, l| {
                let c = candidate_pairs(bx, l);
                *seen.lock().unwrap() = (c.len(), bx.len());
                c
            })
            .unwrap();
            assert_eq!(r.len(), 2 * n * (n - 1));
            let (c, m) = *seen.lock().unwrap();
            let all = m * (m - 1) / 2;
            println!("  {n}, {m}, {c}, {all}, {}", b.used());
            assert!(c < all || n == 4);
            // Candidates per open edge stay level as the grid grows.
            let per = c as f64 / m as f64;
            if n > 4 {
                assert!(per < 1.5 * last.max(1.0), "{per} against {last}");
            }
            last = per;
        }
    }
}
